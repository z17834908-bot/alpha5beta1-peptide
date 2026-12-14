"""One explicitly answer-started refinement diagnostic, never docking validation."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import tempfile
import time

import haddock
import numpy as np
import psutil
from Bio.PDB.vectors import calc_dihedral
from haddock.core.defaults import cns_exec
from audit_a5b1_haddock_native import atoms, ligand_geometry_audit, topology_audit
from audit_a5b1_restraint_metal import energy_header, effective_distance, sha, dump
from evaluate_a5b1_haddock_native import evaluate_pose, prepare_reference
from prepare_a5b1_rebuilt_rules import assert_no_empty_selections
from manage_a5b1_diverse_control import physical_assignments


def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))


def replace_start(text):
    starts=re.findall(r'(?m)^coor @@([^\n]+)',text)
    if len(starts)!=1 or starts[0]!='../1_rigidbody/rigidbody_1.pdb':
        raise ValueError('Unexpected source input coordinate statements')
    if text.count('eval ($input_pdb_filename_1="../1_rigidbody/rigidbody_1.pdb")')!=1:
        raise ValueError('Unexpected source input label')
    return text.replace('coor @@../1_rigidbody/rigidbody_1.pdb','coor @@native_start.pdb').replace(
        'eval ($input_pdb_filename_1="../1_rigidbody/rigidbody_1.pdb")','eval ($input_pdb_filename_1="native_start.pdb")')


def dynamics_steps(log):
    steps=[int(x) for x in re.findall(r'(?m)^\s*-+ step=\s*(\d+) at',log)]
    blocks=[]
    last=0
    for step in steps:
        if step<=last:
            blocks.append(last)
        last=step
    return sum(blocks)+last


def prepare(workspace,root):
    root.mkdir(parents=True,exist_ok=False)
    old=workspace/'peptide_runs/a5b1-rule-rebuild-20261114/checked_v1'
    source=old/'CD_rebuilt_seed917_flexref'
    inp=source/'run/3_flexref/flexref_1.inp'
    native=workspace/'peptide_runs/a5b1-restraint-metal-audit-20261114-v5/native_completion_1.pdb'
    inputs=Path(read(source/'job.json')['inputs'])
    protocol={'purpose':'Can the unchanged refinement retain an experimentally observed starting core?',
        'native_peptide_coordinates_supplied':True,'blind_docking_validation':False,
        'new_docking_sampling':0,'new_flexible_diagnostics':1,'new_dynamics_steps':12000,
        'seed':918,'annealing_steps':[2000,2000,4000,4000],
        'physical_parameters_unchanged':True,'new_candidate_runs':0,'candidate_count_retained':9,
        'stop':'One answer-started control only. Do not add seeds, change weights or run candidates in this diagnostic.',
        'decisions':{
            'input_fails':'Do not run; repair diagnostic chemistry first.',
            'output_fails':'The current refinement/model cannot retain this known pose under these settings; repair this before further pose search.',
            'output_passes_but_wrong_models_score_better':'Score discrimination remains a problem; do not solve it by adding pose samples.',
            'output_passes_and_outranks_wrong_models':'Prioritize coverage of near-native placement; this single diagnostic is not independent validation.'},
        'gates':'Original 2.5A core / >=50% native contacts / no <1.6A clash / receptor and metal context plus chemistry. Asp contact is an additional diagnostic.',
        'interpretation':'This tests retention under simulated annealing, not equilibrium physical stability. One seed cannot establish all mechanisms.'}
    dump(root/'protocol.json',protocol)
    initial=evaluate_pose(native,prepare_reference(inputs),require_score=False)
    geometry=ligand_geometry_audit(native)
    if not initial['passed'] or not geometry['passed']:
        raise ValueError('Native-start diagnostic input fails original geometry gate')
    scratch=Path(tempfile.mkdtemp(prefix='a5b1_native_start_'))
    stage=scratch/'run/3_flexref'
    stage.mkdir(parents=True)
    shutil.copytree(source/'run/0_topoaa',scratch/'run/0_topoaa')
    shutil.copytree(source/'run/data/3_flexref',scratch/'run/data/3_flexref')
    shutil.copyfile(native,stage/'native_start.pdb')
    (stage/'flexref_1.inp').write_text(replace_start(inp.read_text()))
    if physical_assignments(stage/'flexref_1.inp')!=physical_assignments(inp):
        raise ValueError('Diagnostic changes physical assignments')
    topology=topology_audit(inputs,scratch/'run/0_topoaa')
    if not topology['passed']:
        raise ValueError('Diagnostic copied topology fails context audit')
    shutil.copyfile(inp,root/'source_flexref_1.inp')
    package=Path(haddock.__file__).parent
    dump(root/'preparation.json',{'scratch':str(scratch),'stage':str(stage),'source_job':str(source),
        'source_input_sha256':sha(inp),'prepared_input_sha256':sha(stage/'flexref_1.inp'),
        'native_start':str(native),'native_start_sha256':sha(native),'inputs':str(inputs),
        'initial_evaluation':initial,'initial_ligand_geometry':geometry,'topology':topology,
        'all_physical_assignments_match_source':True,'script_sha256':sha(Path(__file__)),
        'CNS_executable':str(cns_exec),'CNS_sha256':sha(Path(cns_exec)),
        'installed_sources_sha256':{str(p):sha(p) for p in [package/'cns/toppar/ion.param',package/'cns/toppar/protein-allhdg5-4.param',
           *list((package/'modules/refinement/flexref/cns').glob('*.cns'))]},
        'table_sha256':{p.name:sha(p) for p in (scratch/'run/data/3_flexref').glob('*.tbl')}})
    shutil.copytree(scratch/'run',root/'prepared_run')
    print(json.dumps({'prepared':True,'scratch':str(scratch),'initial_core_error_A':initial['native_core_backbone_rmsd_A']}))


def materialize(prep,root):
    """Archive prepared inputs on E: and create fresh scratch in this process."""
    archive=root/'prepared_run'
    if not archive.exists():
        # Recover a preparation made before durable archiving was introduced.
        # Nothing is re-sampled: hashes must equal the original frozen inputs.
        source=Path(prep['source_job'])
        stage=archive/'3_flexref'
        stage.mkdir(parents=True)
        shutil.copytree(source/'run/0_topoaa',archive/'0_topoaa')
        shutil.copytree(source/'run/data/3_flexref',archive/'data/3_flexref')
        shutil.copyfile(prep['native_start'],stage/'native_start.pdb')
        (stage/'flexref_1.inp').write_text(replace_start((root/'source_flexref_1.inp').read_text()))
    if sha(archive/'3_flexref/flexref_1.inp')!=prep['prepared_input_sha256'] or sha(archive/'3_flexref/native_start.pdb')!=prep['native_start_sha256']:
        raise ValueError('Durable prepared input does not match the frozen preparation')
    if any(sha(archive/'data/3_flexref'/n)!=h for n,h in prep['table_sha256'].items()):
        raise ValueError('Durable prepared distance tables changed')
    scratch=Path(tempfile.mkdtemp(prefix='a5b1_native_start_'))
    shutil.copytree(archive,scratch/'run')
    dump(root/'materialization.json',{'actual_scratch':str(scratch),'all_prepared_hashes_match':True,
        'durable_archive':str(archive),'new_sampling':0,
        'files':{str(p.relative_to(archive)):sha(p) for p in archive.rglob('*') if p.is_file()}})
    return scratch,scratch/'run/3_flexref'


def run(root):
    if (root/'supervision.json').exists() or (root/'execution_started.json').exists():
        raise ValueError('Refusing to repeat an already-attempted native-start diagnostic')
    prep=read(root/'preparation.json')
    scratch,stage=materialize(prep,root)
    inp=stage/'flexref_1.inp'
    if sha(inp)!=prep['prepared_input_sha256'] or sha(stage/'native_start.pdb')!=prep['native_start_sha256']:
        raise ValueError('Prepared diagnostic input changed')
    shutil.copyfile(Path(__file__),root/'launch_run_a5b1_native_start_diagnostic.py')
    dump(root/'execution_started.json',{'launch_script_sha256':sha(Path(__file__)),
         'prepared_input_sha256':sha(inp),'diagnostic_only':True,'native_coordinates_supplied':True})
    package=Path(haddock.__file__).parent
    env=dict(os.environ,TOPPAR=str(package/'cns/toppar'),MODULE=str(package/'modules/refinement/flexref/cns'),MODDIR='.',OMP_NUM_THREADS='1')
    start=time.monotonic()
    peak=0
    timed_out=False
    with inp.open() as stdin,(stage/'flexref_1.out').open('w') as stdout,(stage/'flexref_1.err').open('w') as stderr:
        p=subprocess.Popen([str(cns_exec)],stdin=stdin,stdout=stdout,stderr=stderr,cwd=stage,env=env,start_new_session=True)
        while p.poll() is None:
            try:
                parent=psutil.Process(p.pid)
                peak=max(peak,sum(q.memory_info().rss for q in [parent,*parent.children(recursive=True)] if q.is_running()))
            except (psutil.NoSuchProcess,psutil.AccessDenied):
                pass
            if time.monotonic()-start>900:
                timed_out=True
                os.killpg(p.pid,signal.SIGKILL)
                break
            time.sleep(1)
        p.wait()
    supervision={'exit_code':p.returncode,'timed_out':timed_out,'elapsed_seconds':time.monotonic()-start,
                 'sampled_process_tree_RSS_peak_bytes':peak,'new_dynamics_requested':12000,'new_candidate_runs':0}
    dump(root/'supervision.json',supervision)
    shutil.copytree(scratch/'run',root/'run')
    if p.returncode or timed_out:
        raise RuntimeError('Native-start diagnostic did not complete; no repeat authorized by this protocol')
    summarize(root)


def summarize(root):
    prep=read(root/'preparation.json')
    stage=root/'run/3_flexref'
    log=(stage/'flexref_1.out').read_text()
    (stage/'flexref_1.out.gz').write_bytes(gzip.compress(log.encode()))
    assert_no_empty_selections(log)
    if re.search(r'%\S+-(?:ERR|ERROR)|%CNSsolve-ERR|^ENERGY PROBLEM, THE SYSTEM IS BLOWING UP',log,re.M):
        raise ValueError('CNS reported an error or unstable dynamics')
    steps=dynamics_steps(log)
    if steps!=12000 or 'Program stopped at:' not in log or 'OUTPUT: flexref_1.pdb' not in log:
        raise ValueError('Incomplete diagnostic dynamics')
    p=stage/'flexref_1.pdb'
    a=atoms(p)
    omega=[float(np.degrees(calc_dihedral(*[a[k].get_vector() for k in
        [('B',i,'CA'),('B',i,'C'),('B',i+1,'N'),('B',i+1,'CA')]]))) for i in range(1,5)]
    geometry=ligand_geometry_audit(p)
    evaluation=evaluate_pose(p,prepare_reference(Path(prep['inputs'])))
    coords={k:v.coord for k,v in a.items()}
    mg=coords['A',3010,'MG+2']
    oxygen={n:float(np.linalg.norm(coords['B',3,n]-mg)) for n in ('OD1','OD2')}
    retained=evaluation['passed'] and geometry['passed'] and all(abs(v)>150 for v in omega)
    previous=read(root.parent/'a5b1-conformer-selection-20261114/diversity_control_summary.json')
    better=sum(row['score']<evaluation['score'] for row in previous['combined_evaluation']['all_rows'])
    decision=('refinement_model_retention_failure' if not retained else
              'score_discrimination_failure' if better else 'prioritize_near_native_placement_coverage')
    result={'diagnostic_only':True,'native_coordinates_supplied':True,'blind_redocking_success':False,
        'new_docking_models':0,'new_flexible_diagnostics':1,'observed_dynamics_steps':steps,
        'initial_evaluation':prep['initial_evaluation'],'final_evaluation':evaluation,
        'ligand_geometry':geometry,'peptide_omega_degrees':omega,'Asp_oxygen_Mg_A':oxygen,
        'known_pose_retained_by_original_gate':retained,'previous_wrong_models_scoring_better':better,
        'decision':decision,'score_components':energy_header(p),'new_candidate_runs':0,
        'candidate_count_retained':9,'candidate_rank_updated':False,'reference_workflow_validated':False,
        'installed_sources_unchanged':all(sha(Path(p))==h for p,h in prep['installed_sources_sha256'].items()),
        'input_physical_assignments_unchanged':physical_assignments(stage/'flexref_1.inp')==physical_assignments(root/'source_flexref_1.inp')}
    dump(root/'native_start_summary.json',result)
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workspace',type=Path,default=Path('/mnt/e/生物信息学'))
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--action',choices=['prepare','run','summarize'],required=True)
    args=parser.parse_args()
    if args.action=='prepare':
        prepare(args.workspace,args.root)
    elif args.action=='run':
        run(args.root)
    else:
        summarize(args.root)
