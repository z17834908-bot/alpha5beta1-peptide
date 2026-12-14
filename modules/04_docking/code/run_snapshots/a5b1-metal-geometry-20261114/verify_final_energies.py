"""Recompute new-geometry energies on rounded final coordinates; no dynamics."""
import json,shutil,sys,tempfile
from pathlib import Path
import numpy as np

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent.parent/'Script/scripts'))
from audit_a5b1_restraint_metal import Engine,dump,sha,noe_block,markers
from prepare_a5b1_rebuilt_rules import assert_no_empty_selections

summary=json.loads((root/'geometry_refinement_summary.json').read_text())
destination=root/'final_energy_checks'
destination.mkdir(exist_ok=False)
# Each Cartesian coordinate is rounded by <=0.0005 A in PDB. A pairwise
# distance changes by <=sqrt(3)*0.001 A. Add a small floating-point allowance.
epsilon=float(np.sqrt(3)*0.001+4e-6)
rows=[]
for result in summary['all_results']:
    name=result['case']+'_'+result['branch']
    scratch=Path(tempfile.mkdtemp(prefix='a5b1_geometry_verify_'))
    archive=destination/name
    archive.mkdir()
    for filename in ('receptor.psf','ligand.psf'):
        shutil.copyfile(root/'static'/filename,scratch/filename)
    pose=Path(result['output'])
    if sha(pose)!=result['output_sha256']:
        raise ValueError('Final pose changed')
    shutil.copyfile(pose,scratch/'pose.pdb')
    engine=Engine(scratch,archive)
    code=engine.header('pose.pdb',patch=False)+noe_block((root/f'geometry_{result["branch"]}.tbl').read_text(),'GEOMETRY',1000)
    log=engine.run('verify',code)
    assert_no_empty_selections(log)
    energy=markers(log)['GEOMETRY'][0]
    bound=0.001+sum(1000*(2*p['violation_A']*epsilon+epsilon**2) for p in result['literal_geometry']['pairs'])
    error=abs(energy-result['runtime_geometry_restraint_energy'])
    rows.append({'case':name,'pose_sha256':sha(pose),'runtime_energy':result['runtime_geometry_restraint_energy'],
                 'recomputed_energy':energy,'absolute_error':error,'PDB_rounding_distance_bound_A':epsilon,
                 'conservative_energy_error_bound':bound,'passed':error<=bound})
output={'passed':all(row['passed'] for row in rows),'models':rows,'new_dynamics_steps':0,'CNS_static_calls':len(rows),
        'bound_was_analytic_not_fitted_to_observed_errors':True}
dump(destination/'summary.json',output)
print(json.dumps(output,indent=2))
if not output['passed']:
    raise SystemExit('Final geometry energies do not reproduce within coordinate-rounding bounds')
