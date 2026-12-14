"""Single zero-MD ablation; keeps the same potential, starting coordinates and minimizer."""
import gzip,json,os,re,shutil,subprocess,sys,tempfile,time
from pathlib import Path
import numpy as np
from Bio.PDB.vectors import calc_dihedral
import haddock
from haddock.core.defaults import cns_exec

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent.parent/'Script/scripts'))
from audit_a5b1_restraint_metal import dump,sha,energy_header
from audit_a5b1_haddock_native import atoms,ligand_geometry_audit
from evaluate_a5b1_haddock_native import prepare_reference,evaluate_pose
from manage_a5b1_diverse_control import physical_assignments
from prepare_a5b1_rebuilt_rules import assert_no_empty_selections
from run_a5b1_native_start_diagnostic import dynamics_steps

destination=root/'local_minimum_control'
destination.mkdir(exist_ok=False)
protocol={'purpose':'Separate high-temperature annealing from the unchanged local energy model in native-pose retention.',
    'created_after_full_annealing_native_start_failed':True,'new_controls':1,'new_MD_steps':0,
    'native_coordinates_supplied':True,'blind_validation':False,'candidate_runs':0,
    'changed_parameters_only':{'mdsteps_rigid':[2000,0],'mdsteps_cool1':[2000,0],'mdsteps_cool2':[4000,0],'mdsteps_cool3':[4000,0]},
    'other_physical_parameters_and_minimizer_unchanged':True,'original_structural_gate_unchanged':True,
    'maximum_seconds':300,'stop':'One zero-MD control only; no weight search or extra starts.',
    'decisions':{'local_retention_passes':'Prioritize replacing/tuning the annealing schedule; local retention is not pose discovery.',
                 'local_retention_fails':'Repair the energy/metal model before changing search coverage.'}}
dump(destination/'protocol.json',protocol)
prep=json.loads((root/'preparation.json').read_text())
scratch=Path(tempfile.mkdtemp(prefix='a5b1_native_local_'))
shutil.copytree(root/'prepared_run',scratch/'run')
stage=scratch/'run/3_flexref'
inp=stage/'flexref_1.inp'
original=inp.read_text()
modified=original
for key in protocol['changed_parameters_only']:
    modified,n=re.subn(r'(?m)^eval \(\$'+key+r'=\d+\)$',f'eval (${key}=0)',modified)
    if n!=1:
        raise ValueError('Expected precisely one assignment: '+key)
inp.write_text(modified)
before=physical_assignments(root/'prepared_run/3_flexref/flexref_1.inp')
after=physical_assignments(inp)
diff={k:[before.get(k),after.get(k)] for k in set(before)|set(after) if before.get(k)!=after.get(k)}
expected={k:[str(v[0]),str(v[1])] for k,v in protocol['changed_parameters_only'].items()}
if diff!=expected or sha(stage/'native_start.pdb')!=prep['native_start_sha256']:
    raise ValueError('Local ablation changes other physics or the initial pose')
dump(destination/'preparation.json',{'scratch':str(scratch),'actual_input_sha256':sha(inp),
    'same_native_start_sha256':sha(stage/'native_start.pdb'),'verified_only_parameter_changes':diff,
    'CNS_sha256':sha(Path(cns_exec)),'script_sha256':sha(Path(__file__))})
package=Path(haddock.__file__).parent
env=dict(os.environ,TOPPAR=str(package/'cns/toppar'),MODULE=str(package/'modules/refinement/flexref/cns'),MODDIR='.',OMP_NUM_THREADS='1')
start=time.monotonic()
try:
    with inp.open() as stdin,(stage/'flexref_1.out').open('w') as stdout,(stage/'flexref_1.err').open('w') as stderr:
        p=subprocess.run([str(cns_exec)],stdin=stdin,stdout=stdout,stderr=stderr,cwd=stage,env=env,timeout=300)
    dump(destination/'supervision.json',{'exit_code':p.returncode,'timed_out':False,'elapsed_seconds':time.monotonic()-start})
except subprocess.TimeoutExpired:
    dump(destination/'supervision.json',{'timed_out':True,'elapsed_seconds':time.monotonic()-start})
    shutil.copytree(scratch/'run',destination/'run')
    raise
shutil.copytree(scratch/'run',destination/'run')
if p.returncode:
    raise RuntimeError('Local control CNS failure')
stage=destination/'run/3_flexref'
log=(stage/'flexref_1.out').read_text()
assert_no_empty_selections(log)
if re.search(r'%\S+-(?:ERR|ERROR)|%CNSsolve-ERR|^ENERGY PROBLEM, THE SYSTEM IS BLOWING UP',log,re.M):
    raise ValueError('CNS diagnostic error')
if dynamics_steps(log)!=0 or 'OUTPUT: flexref_1.pdb' not in log or 'Program stopped at:' not in log:
    raise ValueError('Local control did not complete without dynamics')
(stage/'flexref_1.out.gz').write_bytes(gzip.compress(log.encode()))
pdb=stage/'flexref_1.pdb'
a=atoms(pdb)
omega=[float(np.degrees(calc_dihedral(*[a[k].get_vector() for k in
    [('B',i,'CA'),('B',i,'C'),('B',i+1,'N'),('B',i+1,'CA')]]))) for i in range(1,5)]
evaluation=evaluate_pose(pdb,prepare_reference(Path(prep['inputs'])))
geometry=ligand_geometry_audit(pdb)
result={'diagnostic_only':True,'native_coordinates_supplied':True,'blind_redocking_success':False,
    'new_MD_steps':0,'new_local_minimum_controls':1,'only_annealing_step_counts_changed':True,
    'evaluation':evaluation,'ligand_geometry':geometry,'peptide_omega_degrees':omega,
    'native_pose_retained':evaluation['passed'] and geometry['passed'] and all(abs(x)>150 for x in omega),
    'Asp_oxygen_Mg_A':{n:float(np.linalg.norm(a['B',3,n].coord-a['A',3010,'MG+2'].coord)) for n in ('OD1','OD2')},
    'score_components':energy_header(pdb),'candidate_runs':0,'candidate_count_retained':9,'candidate_rank_updated':False}
dump(destination/'summary.json',result)
print(json.dumps(result,indent=2))
