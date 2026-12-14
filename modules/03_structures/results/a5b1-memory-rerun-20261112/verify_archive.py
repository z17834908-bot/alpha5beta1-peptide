"""Verify frozen inputs, execution snapshots, result digests and archive copies."""
import argparse
import datetime as dt
import hashlib
import json
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--root',required=True,type=Path)
parser.add_argument('--workspace',required=True,type=Path)
parser.add_argument('--bundle',required=True,type=Path)
args=parser.parse_args()
root,workspace,bundle=args.root.resolve(),args.workspace.resolve(),args.bundle.resolve()
base_sha=sha(workspace/'Script/scripts/run_colabfold_offline.py')
jobs=0
checked_results=0
for job_path in sorted(root.glob('*/job.json')):
    job=json.loads(job_path.read_text(encoding='utf-8'))
    pilot=job_path.parent
    supervision=json.loads((pilot/'supervision.json').read_text(encoding='utf-8'))
    receipt=json.loads((pilot/'receipt.json').read_text(encoding='utf-8'))
    assert sha(Path(job['source']))==job['input_sha256'],job_path
    assert sha(pilot/'adapter_snapshot.py')==job['adapter_sha256'],job_path
    assert supervision['source_unchanged'] and supervision['adapter_unchanged'],job_path
    assert receipt['adapter_sha256']==base_sha,job_path
    assert len(receipt['weights_verified'])==5,job_path
    for model in supervision['validation'].get('models',[]):
        assert sha(Path(model['scores']))==model['scores_sha256'],job_path
        assert sha(Path(model['pdb']))==model['pdb_sha256'],job_path
        if job['kind'] in ('full','target'):
            for key in ('pdb','scores'):
                source=Path(model[key])
                assert sha(bundle/'results'/pilot.name/source.name)==sha(source),source
        checked_results+=1
    jobs+=1
script_names=['run_a5b1_memory_pilot.py','run_colabfold_offline.py','run_colabfold_compact_outputs.py',
              'summarize_a5b1_memory_pilots.py','analyze_a5b1_full_pilots.py']
for name in script_names:
    assert sha(workspace/'Script/scripts'/name)==sha(bundle/'scripts'/name),name
assert sha(root/'compare_controls.py')==sha(bundle/'scripts/compare_controls.py')
assert sha(root/'verify_archive.py')==sha(bundle/'scripts/verify_archive.py')
summary=json.loads((root/'execution_summary.json').read_text(encoding='utf-8'))
assert summary['full_three_chain_predictions_completed']==2
assert summary['target_controls_computationally_completed']==1
assert summary['generic_controls_completed']==5
assert all(row['status']!='unresolved_process_state' for row in summary['pilots'])
acceptance={'verified_utc':dt.datetime.now(dt.timezone.utc).isoformat(),'pilots_checked':jobs,
            'validated_model_files_checked':checked_results,'all_frozen_input_hashes_unchanged':True,
            'all_adapter_snapshots_match_job_hashes':True,'production_adapter_unchanged':True,
            'archive_result_and_script_copies_match':True,'full_three_chain_predictions_completed':2,
            'target_controls_computationally_completed':1,'generic_controls_completed':5,
            'scientific_gate':'not_passed_target_pose_and_seed_stability',
            'candidate_biological_rejection_allowed':False,'formal_54_prediction_batch_executed':False}
(root/'final_acceptance.json').write_text(json.dumps(acceptance,indent=2)+'\n',encoding='utf-8')
(bundle/'reports/final_acceptance.json').write_text(json.dumps(acceptance,indent=2)+'\n',encoding='utf-8')
manifest={str(path.relative_to(bundle)).replace('\\','/'):sha(path) for path in sorted(bundle.rglob('*'))
          if path.is_file() and path.name!='file_sha256.json'}
(bundle/'file_sha256.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'verified_pilots':jobs,'checked_models':checked_results,'archived_files':len(manifest)},indent=2))
