"""Audit completed flexible-reference jobs without changing score selection or gates."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re

from haddock.libs.libontology import ModuleIO
from audit_a5b1_haddock_native import atoms, fit, ligand_geometry_audit, topology_audit


def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def audit_job(folder, protocol, expected_count=4, selection_kind='score_top4'):
    if expected_count not in (1,2,3,4):
        raise ValueError('Expected one to four explicitly declared reference outputs')
    job = read(folder/'job.json')
    supervision = read(folder/'supervision.json')
    if job['stage'] != 'flexref' or supervision['exit_code'] or supervision['timed_out']:
        raise ValueError('Only successfully completed flexref jobs may enter pose calibration')
    inputs, parent = Path(job['inputs']), Path(job['parent_job'])
    stage = folder/'run/3_flexref'
    key='frozen_preselection' if 'frozen_preselection' in protocol else 'score_only_preselection'
    expected = protocol[key][str(job['seed'])]
    selected_io = ModuleIO()
    selected_io.load(folder/'run/2_seletop/io.json')
    selected = selected_io.output
    selected_names = [p.file_name for p in selected]
    selection_ok = selected_names == [p['file'] for p in expected]
    runtime, geometries = [], []
    expected_settings = {'nseg1':'0','nfle':'1','fle_seg_1':'"B"','fle_sta_1':'1','fle_end_1':'5',
                         'mdsteps_rigid':'2000','mdsteps_cool1':'2000','mdsteps_cool2':'4000','mdsteps_cool3':'4000'}
    for index, model in enumerate(selected,1):
        pdb = stage/f'flexref_{index}.pdb'
        inp = stage/f'flexref_{index}.inp'
        out = stage/f'flexref_{index}.out.gz'
        text = inp.read_text()
        assigned = dict(re.findall(r'(?m)^eval\s*\(\$(\w+)\s*=\s*([^\n)]+)\)',text))
        settings_ok = all(assigned.get(k,'').strip()==v for k,v in expected_settings.items())
        seed_ok = int(assigned.get('seed','-1')) == model.seed
        log = gzip.decompress(out.read_bytes()).decode(errors='replace')
        markers = [l for l in log.splitlines() if l.startswith('FULLY FLEXIBLE SEGMENT NR ')]
        flexible_B_observed = bool(markers) and all('FROM 1 TO 5 FOR CHAIN B' in m for m in markers)
        steps = [int(x) for x in re.findall(r'(?m)^\s*-+ step=\s*(\d+) at',log)]
        blocks, last = [], 0
        for step in steps:
            if step <= last:
                blocks.append(last)
            last = step
        blocks.append(last)
        observed_steps = sum(blocks)
        completed = f'OUTPUT: flexref_{index}.pdb' in log and 'Program stopped at:' in log
        unstable = any(l.startswith('ENERGY PROBLEM, THE SYSTEM IS BLOWING UP') for l in log.splitlines())
        original = atoms(parent/'run/1_rigidbody'/model.file_name)
        final = atoms(pdb)
        keys = [k for k in original if k[0]=='B' and k[2] in ('N','CA','C','O')]
        _,_,internal_rmsd = fit([final[k].coord for k in keys],[original[k].coord for k in keys])
        runtime.append({'file':pdb.name,'starting_pose':model.file_name,'inherited_seed':model.seed,
                        'CNS_seed':int(assigned.get('seed','-1')),'actual_input_settings_match':settings_ok,
                        'full_ligand_flexibility_markers':len(markers),'full_B_flexibility_observed':flexible_B_observed,
                        'CNS_completed':completed,'CNS_instability_reported':unstable,
                        'observed_dynamics_steps_from_reset_block_maxima':observed_steps,
                        'dynamics_log_blocks':len(blocks),
                        'intrinsic_full_ligand_backbone_change_A':internal_rmsd,
                        'CNS_input_sha256':sha(inp),'CNS_output_gz_sha256':sha(out),
                        'passed':settings_ok and seed_ok and flexible_B_observed and completed
                                 and observed_steps==12000 and not unstable})
        geometries.append(ligand_geometry_audit(pdb))
    topology = topology_audit(inputs,folder/'run/0_topoaa')
    topology_unchanged = all(sha(p)==sha(parent/'run/0_topoaa'/p.name)
                             for p in (folder/'run/0_topoaa').glob('*.psf'))
    evaluation = read(folder/'evaluation/evaluation.json')
    for row in evaluation['all_rows']:
        row['Asp_Mg_contact_recovered'] = 1.6 <= row['Mg_Asp_OD_min_A'] <= 3.0
        row['structural_and_coordination_passed'] = row['passed'] and row['Asp_Mg_contact_recovered']
    artifact_ok = (selection_ok and len(runtime)==expected_count and all(r['passed'] for r in runtime)
                   and all(r['passed'] for r in geometries) and topology['passed'] and topology_unchanged)
    result = {'job':folder.name,'seed':job['seed'],'supervision':supervision,
              'selection_policy':selection_kind,'selection_matches_frozen_preselection':selection_ok,
              'selection_matches_frozen_score_top4':selection_ok if selection_kind=='score_top4' else None,
              'selected_parent_files':selected_names,'topology_PSF_unchanged':topology_unchanged,
              'topology_context_gate_passed':topology['passed'],'artifact_and_runtime_gate_passed':artifact_ok,
              'runtime':runtime,'full_ligand_geometry':geometries,'evaluation':evaluation,
              'structural_pass_count':sum(r['passed'] for r in evaluation['all_rows']),
              'coordination_contact_count':sum(r['Asp_Mg_contact_recovered'] for r in evaluation['all_rows']),
              'joint_pass_count':sum(r['structural_and_coordination_passed'] for r in evaluation['all_rows'])}
    (folder/'flexible_runtime_audit.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


def main(root):
    protocol = read(root/'protocol.json')
    jobs = [audit_job(folder,protocol) for folder in sorted(root.glob('CD_site_seed*_flexref'))]
    complete = len(jobs)==2 and {j['seed'] for j in jobs}=={917,48271}
    passed = complete and all(j['artifact_and_runtime_gate_passed'] and j['joint_pass_count']>0 for j in jobs)
    summary = {'protocol':protocol['id'],'completed_CD_repeats':len(jobs),'complete_planned_CD_pair':complete,
               'new_rigidbody_models':0,'new_flexible_models':sum(j['evaluation']['models'] for j in jobs),
               'structural_pass_count':sum(j['structural_pass_count'] for j in jobs),
               'coordination_contact_count':sum(j['coordination_contact_count'] for j in jobs),
               'joint_pass_count':sum(j['joint_pass_count'] for j in jobs),'CD_pair_passed':passed,
               'candidate_runs_this_round':0,'candidate_count_retained':9,'AB_or_blind_runs_this_round':0,
               'binding_activation_Gal3_function_validated':False,'jobs':jobs,
               'counting_rule':'Reused rigidbody files are copied inputs; only 3_flexref outputs are new simulations.'}
    (root/'flexible_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k!='jobs'},indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    main(p.parse_args().root)
