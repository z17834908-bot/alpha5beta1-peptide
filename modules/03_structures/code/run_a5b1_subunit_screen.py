"""Prepare and submit an explicit single-subunit fallback on the current workstation.

Each full ectodomain remains unchanged. Results are exploratory and require
post-mapping to experimental heterodimer coordinates; this is not a three-chain
cofold. Uses a single cached two-receptor MSA request, without peptide queries.
"""
import argparse
import copy
import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from peptide_design.runners import CommandRunner, windows_to_wsl
from peptide_design.structures.inputs import subunit_peptide_msa, validate_job_record


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest',required=True)
    parser.add_argument('--msa',required=True)
    parser.add_argument('--workspace',required=True)
    parser.add_argument('--output',required=True)
    parser.add_argument('--calibration',required=True,help='Passed controlled numerical/MSA calibration record')
    args=parser.parse_args()
    workspace=Path(args.workspace).resolve();root=Path(args.output).resolve()
    manifest=json.loads(Path(args.manifest).read_text(encoding='utf-8'))
    msa=json.loads(Path(args.msa).read_text(encoding='utf-8'))
    calibration=json.loads(Path(args.calibration).read_text(encoding='utf-8'))
    if calibration.get('status')!='passed':
        raise ValueError('The production numerical path must pass the known-input calibration first')
    settings=calibration['production_settings']
    root.mkdir(parents=True,exist_ok=False);(root/'inputs').mkdir()
    (root/'calibration.json').write_text(json.dumps(calibration,ensure_ascii=False,indent=2),encoding='utf-8')
    jobs=[]
    for original in manifest['jobs']:
        validate_job_record(original)
        if original['queue']!='primary_structure_review':continue
        index=0 if original['source_arm'].startswith('a5_') else 1
        receptor=copy.deepcopy(original['chains'][index]);receptor['chain_id']='A'
        peptide=copy.deepcopy(original['chains'][2]);peptide['chain_id']='B'
        if msa['sequence_hashes'][index]!=receptor['sequence_sha256']:
            raise ValueError('Cached MSA does not match frozen receptor')
        job=copy.deepcopy(original)
        job.update(chains=[receptor,peptide],total_residues=len(receptor['sequence'])+15,
                   prediction_scope='single_full_ectodomain_plus_peptide',
                   missing_from_cofold='opposite integrin subunit; post-map only',
                   structure_status='pending')
        text=subunit_peptide_msa(msa['unpaired_msa'][index],receptor['sequence'],peptide['sequence'])
        (root/'inputs'/f"{job['job_label']}.a3m").write_text(text,encoding='utf-8')
        jobs.append(job)
    protocol={'scope':'explicit two-chain fallback after full three-chain GPU OOM',
              'full_receptor_sequences_retained':True,'opposite_subunit_cofolded':False,
              'msa':'cached unpaired receptor MSA; single-sequence peptide; no templates',
              'max_msa':settings['max_msa'],'models':[1],'random_seeds':[20261112,20261113],
              'num_recycle':3,'execution_chunks':{'subbatch':1,'outer_product':16},
              'precision':'bfloat16' if settings['use_bfloat16'] else 'float32',
              'fused_projections':settings['use_fuse'],'fast_kernels':settings['use_fast_kernels'],
              'calibration_sha256':hashlib.sha256(Path(args.calibration).read_bytes()).hexdigest(),
              'biological_rejection_allowed':False,
              'reference_for_context':'7NWL resolved coordinates only',
              'limitation':'Cannot resolve heterodimer-induced conformations or establish affinity/activation'}
    (root/'manifest.json').write_text(json.dumps({'jobs':jobs,'protocol':protocol},ensure_ascii=False,indent=2),encoding='utf-8')
    (root/'protocol.json').write_text(json.dumps(protocol,ensure_ascii=False,indent=2),encoding='utf-8')
    conv=windows_to_wsl;py=conv(workspace/'peptide_envs/structure-py311/python/bin/python3.11')
    argv=[py,conv(workspace/'Script/scripts/run_colabfold_offline.py'),'--low-memory-chunks',
          '--data-dir',conv(workspace/'小肽设计资源包/models/AlphaFold'),
          '--cache-dir',conv(workspace/'peptide_envs/cache'),'--receipt',conv(root/'receipt.json'),'--',
          conv(root/'inputs'),conv(root/'predictions'),'--model-type','alphafold2_multimer_v3',
          '--msa-mode','mmseqs2_uniref_env','--num-models','1','--model-order','1','--num-recycle','3',
          '--num-seeds','2','--random-seed','20261112','--max-msa',settings['max_msa'],
          '--no-use-fast-kernels','--compile-mode','fast','--sort-queries-by','length']
    if not settings['use_bfloat16']:argv.insert(argv.index('--'),'--float32')
    if not settings['use_fuse']:argv.insert(argv.index('--'),'--unfused-weights')
    if settings['use_fast_kernels']:argv[argv.index('--no-use-fast-kernels')]='--use-fast-kernels'
    # A3M inputs bypass service requests. single_sequence must NOT be used here:
    # ColabFold otherwise forces max_seq/max_extra_seq=1 despite A3M input.
    runner=CommandRunner(root/'jobs',gpu_lock_dir=workspace/'peptide_envs/gpu_scheduler')
    job_id=runner.submit(argv,cwd=root,timeout_seconds=7200,backend='wsl',wsl_python=py)
    result={'job_id':job_id,'candidate_jobs':len(jobs),'predictions_planned':len(jobs)*2,
            'manifest_sha256':hashlib.sha256((root/'manifest.json').read_bytes()).hexdigest()}
    (root/'job.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result))


if __name__=='__main__':main()
