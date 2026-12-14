"""Archive the bounded benchmark without double-counting copied rigid-body files."""
import argparse
import csv
import hashlib
import importlib.metadata
import json
from pathlib import Path
import haddock
from audit_a5b1_haddock_native import ligand_geometry_audit


def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def summarize(root, candidate_source):
    jobs = []
    for path in sorted(root.glob('*/job.json')):
        folder = path.parent
        job = read(path)
        if not (folder/'supervision.json').exists():
            raise ValueError(f'Unfinished job: {folder.name}')
        supervision = read(folder/'supervision.json')
        safe = job['seed'] in (917,48271)
        stage = job['stage']
        poses = folder/('run/1_rigidbody' if stage=='rigidbody' else 'run/3_emref')
        actual = list(poses.glob('*.pdb')) if stage!='topology' else []
        ligand_checks = [ligand_geometry_audit(p) for p in actual] if safe else []
        if safe:
            (folder/'ligand_geometry_audit.json').write_text(json.dumps(ligand_checks,indent=2)+'\n')
        unique = len({hashlib.sha256(''.join(line[12:54] for line in p.read_text().splitlines()
                           if line.startswith(('ATOM','HETATM'))).encode()).hexdigest() for p in actual})
        evaluation = read(folder/'evaluation/evaluation.json') if (folder/'evaluation/evaluation.json').exists() else None
        jobs.append({'name':folder.name,'stage':stage,'seed':job['seed'],'condition':job['condition'],
                     'formal_safe_seed_job':safe,'supervision':supervision,'pose_files':len(actual),
                     'coordinate_file_unique_count':unique,
                     'full_ligand_geometry_gate_passed':all(r['passed'] for r in ligand_checks) if safe else None,
                     'evaluation':{k:v for k,v in evaluation.items() if k!='all_rows'} if evaluation else None})
    formal_rigid = [j for j in jobs if j['formal_safe_seed_job'] and j['stage']=='rigidbody']
    formal_refined = [j for j in jobs if j['formal_safe_seed_job'] and j['stage']=='refine']
    cd_refined = [j for j in formal_refined if j['name'].startswith('CD_site_')]
    if len(cd_refined)!=2 or any(j['evaluation'] is None for j in cd_refined):
        raise ValueError('Both formal CD site-prior refinements must be completed and evaluated')
    necessary_cd_gate = all(j['evaluation']['top4_any_passed'] for j in cd_refined)
    all_successful = all(j['supervision']['exit_code']==0 and not j['supervision']['timed_out']
                         and j['supervision'].get('input_context_gate_passed',False)
                         and j['full_ligand_geometry_gate_passed'] for j in formal_rigid+formal_refined)
    summary = {'reference':'3VI4 CD receptor + independently generated full RGDNP; resolved RGDN evaluated',
               'formal_CNS_stream_probe':read(root/'seed_probe_safe/seed_audit.json'),
               'formal_rigidbody_jobs':len(formal_rigid),'formal_rigidbody_models':sum(j['pose_files'] for j in formal_rigid),
               'formal_refinement_jobs':len(formal_refined),'formal_refined_models':sum(j['pose_files'] for j in formal_refined),
               'formal_execution_and_input_gates_passed':all_successful,
               'CD_site_prior_necessary_pose_gate_passed':necessary_cd_gate,
               'broader_matrix_stopped_for_futility':not necessary_cd_gate,
               'AB_site_and_blind_baselines_executed':any(not j['name'].startswith('CD_site_') for j in formal_rigid),
               'calibration_passed':False if not necessary_cd_gate else None,
               'diagnostic_rigidbody_models_excluded':sum(j['pose_files'] for j in jobs if not j['formal_safe_seed_job'] and j['stage']=='rigidbody'),
               'diagnostic_refined_models_excluded':sum(j['pose_files'] for j in jobs if not j['formal_safe_seed_job'] and j['stage']=='refine'),
               'jobs':jobs,'candidate_jobs_this_round':0,'binding_or_activation_validated':False,
               'counting_rule':'Count each job only at its declared stage. Copied run/1_rigidbody folders inside refinement archives are not new docking runs.'}
    (root/'calibration_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    with candidate_source.open(encoding='utf-8-sig',newline='') as handle:
        candidates = list(csv.DictReader(handle))
    for row in candidates:
        row['new_candidate_docking_runs_this_round'] = 0
        row['native_benchmark_does_not_validate_this_candidate'] = True
    (root/'candidate_status_after_native_calibration.json').write_text(json.dumps({
        'source':str(candidate_source),'source_sha256':sha(candidate_source),
        'candidate_count':len(candidates),'candidates':candidates},ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    scripts = Path(__file__).parent
    versions = {name:importlib.metadata.version(name) for name in ('haddock3','biopython','numpy','scipy','psutil')}
    installed = Path(haddock.__file__).parent
    source_paths = ['modules/topology/topoaa/__init__.py','modules/topology/topoaa/cns/generate-topology.cns',
                    'modules/sampling/rigidbody/__init__.py','modules/sampling/rigidbody/cns/rigidbody.cns',
                    'modules/refinement/emref/__init__.py','modules/refinement/emref/cns/emref.cns',
                    'cns/bin/x86_64-linux.bin']
    provenance = {'package_versions':versions,
                  'scripts_sha256':{p.name:sha(p) for p in scripts.glob('*a5b1*haddock*native*.py')},
                  'seed_probe_script_sha256':sha(scripts/'probe_a5b1_cns_seeds.py'),
                  'test_script_sha256':sha(scripts.parent/'tests/test_a5b1_haddock_native.py'),
                  'installed_runtime_sha256':{p:sha(installed/p) for p in source_paths},
                  'protocols_sha256':{p.name:sha(p) for p in root.glob('protocol*.json')},
                  'test_log_sha256':sha(root/'tests.log'),
                  'test_result':(root/'tests.log').read_text().splitlines()[-1],
                  'native_source_sha256':read(root/'inputs_CD_v2/input_manifest.json')['source_sha256']}
    (root/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k not in ('jobs','formal_CNS_stream_probe')},indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--candidate-source',type=Path,required=True)
    args = p.parse_args()
    summarize(args.root,args.candidate_source)
