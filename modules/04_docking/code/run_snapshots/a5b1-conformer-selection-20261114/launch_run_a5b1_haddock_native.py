"""Supervise a bounded HADDOCK native-reference job in an ASCII scratch directory."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import time

import psutil
from Bio.PDB import PDBIO, PDBParser
from audit_a5b1_haddock_native import restore_observed_receptor, topology_audit


def profile_config(profile, stage):
    if profile == 'legacy':
        return ''
    if profile != 'rgd_mechanism_v1':
        raise ValueError('Unsupported explicit reference profile')
    text = 'hbond_fname = "metal_lower_bounds.tbl"\n'
    if stage == 'rigidbody':
        return text+'hbond_scale = 1000\n'
    return text+''.join(f'hbond_{phase} = 1000\n' for phase in ('hot','cool1','cool2','cool3'))


def empty_distance_selection_logs(run):
    found=[]
    for output in sorted(run.glob('*/*.out*')):
        if output.parent.name=='0_topoaa':
            continue  # Donor topology logs are not a new docking execution.
        text=(gzip.decompress(output.read_bytes()).decode(errors='replace') if output.suffix=='.gz'
              else output.read_text(errors='replace'))
        if 'One of the two selections has no atoms' in text:
            found.append(str(output.relative_to(run.parent)))
    return found


def inject_frozen_selection(work, parent, plan_path):
    """Inject a predeclared subset into restart stage 3; never rescore by truth."""
    from haddock.libs.libontology import ModuleIO
    plan=json.loads(plan_path.read_text())
    manifest_path=Path(plan['selection_manifest'])
    if hashlib.sha256(manifest_path.read_bytes()).hexdigest()!=plan['selection_manifest_sha256']:
        raise ValueError('Frozen diversity selection changed')
    manifest=json.loads(manifest_path.read_text())
    if (manifest['native_answer_used'] is not False or Path(manifest['parent']).resolve()!=parent.resolve()
            or hashlib.sha256((parent/'job.json').read_bytes()).hexdigest()!=manifest['parent_job_sha256']):
        raise ValueError('Diversity selection has a different parent or uses a native answer')
    chosen=plan['new_starting_models']
    reused=plan['reused_starting_models']
    all_selected=[r['file'] for r in manifest['selected']]
    if (len(chosen)!=3 or len(reused)!=1 or len(set(chosen+reused))!=4
            or set(chosen+reused)!=set(all_selected)):
        raise ValueError('Expected three new starts and exactly one reused completed control')
    for name,expected in manifest['all_64_PDB_sha256'].items():
        if hashlib.sha256((parent/'run/1_rigidbody'/name).read_bytes()).hexdigest()!=expected:
            raise ValueError('Frozen parent pose changed: '+name)
    io=ModuleIO()
    io.load(parent/'run/1_rigidbody/io.json')
    model_map={m.file_name:m for m in io.output}
    def rebase(obj, directory):
        obj.path=str(directory.resolve())
        obj.full_name=str(directory/obj.file_name)
        obj.rel_path=Path('..',directory.name,obj.file_name)
    for model in io.output:
        rebase(model,work/'run/1_rigidbody')
        for topology in model.topology:
            rebase(topology,work/'run/0_topoaa')
    selected=[model_map[name] for name in chosen]
    injected=ModuleIO()
    injected.add(io.output,mode='i')
    injected.add(selected,mode='o')
    target=work/'run/2_seletop'
    target.mkdir()
    injected.save(target)
    (target/'params.cfg').write_text('[seletop]\nselect = 3\nsort_ascending = true\n')
    record={'selection_rule':manifest['rule'],'selection_manifest_sha256':plan['selection_manifest_sha256'],
            'module_execution':'Custom frozen selection injected; HADDOCK restarts at flexref stage 3',
            'selected_new':[{'file':m.file_name,'seed':m.seed,'original_score':m.score} for m in selected],
            'reused_not_recomputed':reused,'native_answer_used':False}
    (work/'selection_injection.json').write_text(json.dumps(record,indent=2)+'\n')
    return record


def refinement_config(stage, seed):
    if stage not in ('refine', 'flexref'):
        raise ValueError('Unknown refinement stage')
    module = 'emref' if stage == 'refine' else 'flexref'
    text = ('\n[seletop]\nselect = 4\nsort_ascending = true\n'
            f'\n[{module}]\nnseg1 = 0\nnseg2 = 1\nseg_sta_2_1 = 1\nseg_end_2_1 = 5\n'
            f'sampling_factor = 1\niniseed = {seed}\nunambig_fname = "receptor_internal.tbl"\n')
    if stage == 'refine':
        text += 'nemsteps = 200\n'
    else:
        text += ('nfle = 1\nfle_seg_1 = "B"\nfle_sta_1 = 1\nfle_end_1 = 5\n'
                 'mdsteps_rigid = 2000\nmdsteps_cool1 = 2000\n'
                 'mdsteps_cool2 = 4000\nmdsteps_cool3 = 4000\ndebug = true\n')
    return text


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, required=True)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--scratch', type=Path, required=True)
    parser.add_argument('--executable', type=Path, required=True)
    parser.add_argument('--stage', choices=['topology', 'rigidbody', 'refine', 'flexref'], required=True)
    parser.add_argument('--from-job', type=Path)
    parser.add_argument('--condition', choices=['site', 'blind'], default='site')
    parser.add_argument('--sampling', type=int, default=64)
    parser.add_argument('--seed', type=int, default=917)
    parser.add_argument('--minutes', type=int, default=30)
    parser.add_argument('--profile',choices=['legacy','rgd_mechanism_v1'],default='legacy')
    parser.add_argument('--reuse-topology-from',type=Path)
    parser.add_argument('--selection-plan',type=Path)
    args = parser.parse_args()
    is_refinement = args.stage in ('refine', 'flexref')
    if is_refinement and args.from_job is None:
        parser.error('Refinement requires --from-job')
    if args.reuse_topology_from and args.stage != 'rigidbody':
        parser.error('Topology reuse is only supported for a new rigidbody reference condition')
    if args.selection_plan and (args.stage!='flexref' or args.profile!='rgd_mechanism_v1'):
        parser.error('Frozen diversity selection is restricted to the RGD flexref control')
    if args.profile!='legacy':
        if args.stage not in ('rigidbody','flexref') or args.condition!='site':
            parser.error('Mechanism-guided prototype supports site rigidbody/flexref reference jobs only')
        declared = json.loads((args.inputs/'rules_profile.json').read_text())
        if declared['id']!=args.profile or json.loads((args.inputs/'input_manifest.json').read_text())['ligand_sequence']!='RGDNP':
            parser.error('The mechanism-guided prototype is restricted to the declared RGDNP reference')
        controls = json.loads((args.inputs.parent/'static_controls.json').read_text())
        if not controls['passed']:
            parser.error('All frozen static controls must pass before sampling')
        frozen = json.loads((args.inputs.parent/'preparation_provenance.json').read_text())['input_hashes']
        for name,expected in frozen.items():
            if hashlib.sha256((args.inputs/name).read_bytes()).hexdigest()!=expected:
                parser.error('Reference inputs changed after frozen static checks: '+name)
    if not str(args.scratch).isascii() or not 1 <= args.sampling <= 256 or not 1 <= args.minutes <= 30:
        parser.error('ASCII scratch path, sampling 1..256, deadline 1..30 minutes required')
    if not 1 <= args.seed <= 99999-args.sampling:
        parser.error('Use a CNS-probed base seed with model seeds <= 99999; date-sized seeds alias in this CNS build')
    root, work = args.root.resolve(), args.scratch.resolve()
    root.mkdir(parents=True, exist_ok=False)
    work.mkdir(parents=True, exist_ok=False)
    input_hashes = {}
    input_names = ['receptor.pdb', 'peptide_ensemble.pdb', 'site_prior.tbl', 'receptor_internal.tbl', 'input_manifest.json']
    if args.profile!='legacy':
        input_names += ['metal_lower_bounds.tbl','rules_profile.json']
    for name in input_names:
        source = args.inputs/name
        shutil.copyfile(source, work/name)
        shutil.copyfile(source, root/name)
        input_hashes[name] = hashlib.sha256(source.read_bytes()).hexdigest()
    if is_refinement:
        parent = json.loads((args.from_job/'job.json').read_text())
        completed = json.loads((args.from_job/'supervision.json').read_text())
        if (parent['stage']!='rigidbody' or parent['seed']!=args.seed or parent['condition']!=args.condition
                or parent['sampling']!=args.sampling or parent['input_sha256']!=input_hashes
                or parent.get('profile','legacy')!=args.profile
                or completed['exit_code']!=0 or completed['timed_out'] or not completed['input_context_gate_passed']):
            raise ValueError('Refinement parent is incomplete or differs in inputs/seed/condition/sampling')
    peptide = 'peptide_ensemble.pdb'
    if args.stage == 'topology':
        model = PDBParser(QUIET=True).get_structure('independent', work/peptide)[0]
        io = PDBIO()
        io.set_structure(model)
        io.save(str(work/'peptide_single.pdb'))
        peptide = 'peptide_single.pdb'
    config = ('run_dir = "run"\nmode = "local"\nncores = 4\npostprocess = false\nclean = false\n'
              f'molecules = ["receptor.pdb", "{peptide}"]\n\n'
              '[topoaa]\nlog_level = "normal"\n'
              '[topoaa.mol2]\ncharged_nter = true\ncharged_cter = true\n')
    topology_config = config
    if args.stage in ('rigidbody','refine','flexref'):
        config += (f'\n[rigidbody]\nsampling = {args.sampling}\niniseed = {args.seed}\n'
                   'unambig_fname = "receptor_internal.tbl"\nrandrot = true\nseparate = true\n')
        config += ('ambig_fname = "site_prior.tbl"\nrandremoval = false\n' if args.condition == 'site'
                   else 'cmrest = true\n')
        config += profile_config(args.profile,'rigidbody')
    if is_refinement:
        config += refinement_config(args.stage, args.seed)
        if args.selection_plan:
            config=config.replace('[seletop]\nselect = 4\n','[seletop]\nselect = 3\n')
        config += ('ambig_fname = "site_prior.tbl"\nrandremoval = false\n' if args.condition == 'site'
                   else 'cmrest = true\n')
        config += profile_config(args.profile,args.stage)
        shutil.copytree(args.from_job/'run',work/'run')
        if args.selection_plan:
            injection=inject_frozen_selection(work,args.from_job,args.selection_plan)
            shutil.copyfile(work/'selection_injection.json',root/'selection_injection.json')
    elif args.reuse_topology_from:
        donor = json.loads((args.reuse_topology_from/'job.json').read_text())
        completed = json.loads((args.reuse_topology_from/'supervision.json').read_text())
        chemistry_files = ['receptor.pdb','peptide_ensemble.pdb','input_manifest.json']
        if (donor['stage']!='rigidbody' or completed['exit_code']!=0 or completed['timed_out']
                or not completed['input_context_gate_passed']
                or any(donor['input_sha256'][name]!=input_hashes[name] for name in chemistry_files)):
            raise ValueError('Reusable topology donor has different chemistry or incomplete execution')
        (work/'run').mkdir()
        shutil.copytree(args.reuse_topology_from/'run/0_topoaa',work/'run/0_topoaa')
    (work/'workflow.cfg').write_text(config, encoding='ascii')
    (work/'topology.cfg').write_text(topology_config, encoding='ascii')
    shutil.copyfile(work/'workflow.cfg', root/'workflow.cfg')
    command = ([str(args.executable), 'workflow.cfg', '--restart', '3' if args.selection_plan else '2'] if is_refinement
               else [str(args.executable), 'topology.cfg'])
    metadata = {'kind': 'haddock3_native_reference', 'stage': args.stage, 'condition': args.condition,
                'profile':args.profile,'topology_reused_from':str(args.reuse_topology_from) if args.reuse_topology_from else None,
                'selection_plan':str(args.selection_plan) if args.selection_plan else None,
                'selection_plan_sha256':hashlib.sha256(args.selection_plan.read_bytes()).hexdigest() if args.selection_plan else None,
                'sampling': args.sampling if args.stage != 'topology' else 0, 'seed': args.seed,
                'inputs': str(args.inputs), 'input_sha256': input_hashes, 'scratch': str(work),
                'parent_job': str(args.from_job) if args.from_job else None,
                'command': command, 'deadline_seconds': args.minutes*60,
                'code_sha256':{name:hashlib.sha256((Path(__file__).parent/name).read_bytes()).hexdigest()
                               for name in (Path(__file__).name,'audit_a5b1_haddock_native.py')},
                'native_peptide_coordinate_file_supplied_to_docking': False,
                'binding_or_activation_validated': False}
    if args.stage == 'flexref':
        metadata['seed_semantics'] = 'HADDOCK flexref inherits each selected parent PDBFile.seed when present; iniseed is not an override.'
        metadata['native_peptide_atom_pair_restraints_added'] = False
    (root/'job.json').write_text(json.dumps(metadata, indent=2)+'\n')
    env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               PATH=str(args.executable.parent)+os.pathsep+os.environ.get('PATH', ''))
    start, rows, timed_out = time.monotonic(), [], False
    with (root/'stdout.log').open('w') as out, (root/'stderr.log').open('w') as err:
        def execute(cmd, phase):
            nonlocal timed_out
            with (root/'commands.jsonl').open('a') as commands:
                commands.write(json.dumps({'phase':phase,'command':cmd,'cwd':str(work)})+'\n')
            proc = subprocess.Popen(cmd, cwd=work, stdout=out, stderr=err, env=env, start_new_session=True)
            with (root/'telemetry.jsonl').open('a') as telemetry:
              while proc.poll() is None:
                try:
                    processes = [psutil.Process(proc.pid), *psutil.Process(proc.pid).children(recursive=True)]
                    rss = sum(p.memory_info().rss for p in processes if p.is_running())
                except psutil.Error:
                    rss = None
                row = {'phase': phase, 'elapsed_seconds': time.monotonic()-start, 'available_bytes': psutil.virtual_memory().available,
                       'process_tree_RSS_bytes': rss}
                rows.append(row)
                telemetry.write(json.dumps(row)+'\n')
                telemetry.flush()
                if time.monotonic()-start > args.minutes*60:
                    timed_out = True
                    os.killpg(proc.pid, signal.SIGTERM)
                    break
                time.sleep(5)
            try:
                return proc.wait(timeout=15)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
                return proc.wait(timeout=15)
        code = 0 if is_refinement or args.reuse_topology_from else execute(command, 'topology')
        audit = None
        if code == 0:
            topo = work/'run/0_topoaa'
            before = topology_audit(args.inputs, topo)
            restoration = (restore_observed_receptor(args.inputs, topo) if not is_refinement and not args.reuse_topology_from
                           else {'already_restored_in_parent_job':str(args.from_job or args.reuse_topology_from)})
            audit = topology_audit(args.inputs, topo)
            (root/'context_audit.json').write_text(json.dumps({'before':before,'restoration':restoration,'after':audit},indent=2)+'\n')
            if not audit['passed']:
                code = 90
            elif args.stage == 'rigidbody':
                code = execute([str(args.executable), 'workflow.cfg', '--restart', '1'], 'rigidbody')
            elif is_refinement:
                code = execute(command, args.stage)
    if (work/'run').exists():
        shutil.copytree(work/'run', root/'run')
    empty_selection_files = empty_distance_selection_logs(work/'run')
    if empty_selection_files:
        code=91
    result = {'exit_code': code, 'timed_out': timed_out, 'elapsed_seconds': time.monotonic()-start,
              'empty_distance_selection_logs':empty_selection_files,
              'sampled_process_tree_RSS_peak_bytes': max((r['process_tree_RSS_bytes'] or 0 for r in rows), default=0),
              'sampled_available_memory_min_bytes': min((r['available_bytes'] for r in rows), default=None),
              'input_context_gate_passed': audit['passed'] if audit else False,
              'artifact_integrity_or_pose_gate_passed': False}
    (root/'supervision.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result))
    return 0 if code == 0 and result['input_context_gate_passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
