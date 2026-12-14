"""Summarize only completed RGD prototype jobs; keep original pose gates."""
import argparse
import gzip
import json
from pathlib import Path
import re
import shutil
import tempfile
import numpy as np
from Bio.PDB.vectors import calc_dihedral

from evaluate_a5b1_haddock_native import evaluate
from audit_a5b1_haddock_native import atoms
from summarize_a5b1_flexible_reference import audit_job
from prepare_a5b1_rebuilt_rules import assert_no_empty_selections
from audit_a5b1_restraint_metal import Engine, energy_header, markers, sha


def read(path):
    return json.loads(path.read_text())


def dump(path,value):
    path.write_text(json.dumps(value,indent=2)+'\n')


def audit_final_energy(folder, expected_count=4):
    """Reproduce restraint energy to verify weights even if no violation >0.3 A.

    CNS omits class detail headers when all violations are below the print
    threshold. Absence of that header is not evidence a class was not loaded.
    """
    destination=folder/'final_restraint_energy_audit'
    if (destination/'summary.json').exists():
        result=read(destination/'summary.json')
        if len(result['models'])!=expected_count:
            raise ValueError('Cached energy verification has a different expected model count')
        if any(sha(Path(r['pose']))!=r['pose_sha256'] for r in result['models']):
            raise ValueError('Coordinates changed since final energy verification')
        return result
    destination.mkdir()
    inputs=Path(read(folder/'job.json')['inputs'])
    rows=[]
    for inp in sorted((folder/'run/3_flexref').glob('*.inp')):
        scratch=Path(tempfile.mkdtemp(prefix='a5b1_final_weights_'))
        archive=destination/inp.stem
        archive.mkdir()
        engine=Engine(scratch,archive)
        text=inp.read_text()
        psfs=re.findall(r'@@(\.\./0_topoaa/[^\n]+\.psf)',text)
        start=re.search(r'(?m)^coor @@([^\n]+)',text)[1].strip()
        files={'receptor.psf':(inp.parent/psfs[0]).resolve(),'ligand.psf':(inp.parent/psfs[1]).resolve(),
               'patch_start.pdb':(inp.parent/start).resolve(),'pose.pdb':inp.with_suffix('.pdb')}
        for name in ('site_prior.tbl','receptor_internal.tbl','metal_lower_bounds.tbl'):
            files[name]=inputs/name
        for name,source in files.items():
            shutil.copyfile(source,scratch/name)
            shutil.copyfile(source,archive/name)
        code=engine.header('patch_start.pdb')
        code+=('eval ($ambig_fname="site_prior.tbl")\neval ($unambig_fname="receptor_internal.tbl")\n'
               'eval ($hbond_fname="metal_lower_bounds.tbl")\neval ($count=1)\neval ($Data.randremoval=false)\n'
               '@MODULE:read_noes.cns\n@MODULE:restrain-ions.cns\ncoor @@pose.pdb\n'
               'noe scale dist 50 scale ambi 50 scale hbon 1000\n'
               'rswitch * 0.5 mrswitch * 0.5 asymptote * 0.1 masymptote * -0.1 end\n'
               'flags exclude * include noe end\nenergy end\ndisplay AUDIT_FULL $noe\n'
               'noe scale dist 0 scale ambi 0 end\nenergy end\ndisplay AUDIT_GUARDS $noe\nprint threshold=0.0 noe\n')
        log=engine.run('verify',code)
        assert_no_empty_selections(log)
        values=markers(log)
        original=energy_header(inp.with_suffix('.pdb'))
        error=abs(values['FULL'][0]-original['air'])
        rows.append({'pose':str(inp.with_suffix('.pdb')),'pose_sha256':sha(inp.with_suffix('.pdb')),
                     'original_full_restraint_energy':original['air'],'recomputed_full_restraint_energy':values['FULL'][0],
                     'oxygen_guard_energy':values['GUARDS'][0],'absolute_error':error,'passed':error<0.1})
    result={'passed':len(rows)==expected_count and all(r['passed'] for r in rows),'models':rows,
            'no_new_sampling':True,'diagnostic_only':True}
    dump(destination/'summary.json',result)
    return result


def summarize_rigidbody(folder):
    job=read(folder/'job.json')
    supervision=read(folder/'supervision.json')
    if job['profile']!='rgd_mechanism_v1' or supervision['exit_code'] or supervision['timed_out']:
        raise ValueError('Only completed, integrity-passed RGD profile jobs may be summarized')
    evaluation=evaluate(Path(job['inputs']),folder/'run/1_rigidbody',folder/'evaluation')
    selected=read(folder/'evaluation/score_only_ranking.json')[:4]
    dump(folder/'frozen_score_top4.json',selected)
    return evaluation


def final_summary(root):
    protocol=read(root/'protocol.json')
    jobs=[]
    for seed in (917,48271):
        parent=root/f'CD_rebuilt_seed{seed}'
        flexible=root/f'CD_rebuilt_seed{seed}_flexref'
        if not flexible.exists():
            continue
        supervision=read(flexible/'supervision.json')
        if supervision['exit_code'] or supervision['timed_out']:
            raise ValueError('Flexible reference execution did not complete successfully')
        if not (flexible/'evaluation/evaluation.json').exists():
            evaluate(Path(read(flexible/'job.json')['inputs']),flexible/'run/3_flexref',flexible/'evaluation')
        selected=read(parent/'frozen_score_top4.json')
        audit=audit_job(flexible,{'score_only_preselection':{str(seed):selected}})
        energy_audit=audit_final_energy(flexible)
        lower_bound_checks=[]
        for inp in sorted((flexible/'run/3_flexref').glob('flexref_*.inp')):
            text=inp.read_text()
            values=dict(re.findall(r'(?m)^eval\s*\(\$(\w+)\s*=\s*([^\n)]+)\)',text))
            settings=all(values.get('hbond_'+phase,'').strip()=='1000' for phase in ('hot','cool1','cool2','cool3'))
            log=gzip.decompress(inp.with_suffix('.out.gz').read_bytes()).decode()
            assert_no_empty_selections(log)
            count=re.findall(r'RMS diff\. class HBON[^\n]*of\s+(\d+) NOEs',log)
            scale=bool(count) and int(count[-1])==9 and energy_audit['passed']
            a=atoms(inp.with_suffix('.pdb'))
            omega=[float(np.degrees(calc_dihedral(*[a[k].get_vector() for k in
                    [('B',i,'CA'),('B',i,'C'),('B',i+1,'N'),('B',i+1,'CA')]]))) for i in range(1,5)]
            lower_bound_checks.append({'file':inp.name,'all_four_phase_guard_weights_match':settings,
                                       'nine_HBON_guards_loaded_and_final_energy_reproduced':scale,
                                       'all_peptide_bonds_trans':all(abs(x)>150 for x in omega),'peptide_omega_degrees':omega})
        passed=audit['artifact_and_runtime_gate_passed'] and all(
            r['all_four_phase_guard_weights_match'] and r['nine_HBON_guards_loaded_and_final_energy_reproduced'] and r['all_peptide_bonds_trans']
            for r in lower_bound_checks)
        jobs.append({'seed':seed,'rigidbody_evaluation':read(parent/'evaluation/evaluation.json'),
                     'flexible_audit':audit,'lower_bound_runtime_checks':lower_bound_checks,
                     'final_energy_audit':energy_audit,
                     'artifact_and_profile_passed':passed})
    first=next((j for j in jobs if j['seed']==917),None)
    if first is None:
        raise ValueError('First flexible reference job has not been completed and audited')
    if not first['artifact_and_profile_passed']:
        raise ValueError('Runtime or chemistry failed; no biological conclusion allowed')
    first_joint=first['flexible_audit']['joint_pass_count']
    complete_pair=len(jobs)==2
    cd_pair_passed=complete_pair and all(j['artifact_and_profile_passed'] and j['flexible_audit']['joint_pass_count']>0 for j in jobs)
    result={'profile':protocol['id'],'mechanism_informed_not_blind':True,
            'native_peptide_atom_coordinates_supplied_to_docking':False,
            'static_controls_passed':read(root/'static_controls.json')['passed'],
            'independent_4WK0_geometric_control_only':True,
            'completed_CD_seed_groups':len(jobs),'full_two_group_calibration_completed':complete_pair,
            'new_rigidbody_models':sum(j['rigidbody_evaluation']['models'] for j in jobs),
            'new_flexible_models':sum(j['flexible_audit']['evaluation']['models'] for j in jobs),
            'structural_pass_count':sum(j['flexible_audit']['structural_pass_count'] for j in jobs),
            'Asp_Mg_contact_count':sum(j['flexible_audit']['coordination_contact_count'] for j in jobs),
            'joint_pass_count':sum(j['flexible_audit']['joint_pass_count'] for j in jobs),
            'first_group_allows_second_group':first_joint>0,
            'CD_pair_passed':cd_pair_passed,
            'stop_rule_triggered':first_joint==0,
            'candidate_count_retained':9,'new_candidate_runs':0,'candidate_rank_updated':False,
            'independent_redocking_or_Gal3_function_validated':False,
            'new_method_approved_for_candidates':False,'jobs':jobs}
    dump(root/'rebuilt_summary.json',result)
    print(json.dumps({k:v for k,v in result.items() if k!='jobs'},indent=2))
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rigidbody-job',type=Path)
    p.add_argument('--root',type=Path)
    args=p.parse_args()
    if args.rigidbody_job:
        summarize_rigidbody(args.rigidbody_job)
    elif args.root:
        final_summary(args.root)
    else:
        p.error('Provide --rigidbody-job or --root')
