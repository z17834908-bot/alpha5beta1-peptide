"""Real offline method demo using the first upstream PepNN test receptor."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path

from peptide_design.generators.pepmlm import PepMLMGenerator
from peptide_design.state import atomic_write_json

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--resource-dir',type=Path,required=True)
    parser.add_argument('--output-dir',type=Path,required=True)
    args=parser.parse_args()
    cache=args.output_dir.parent/'cache'
    for key in ('HF_HOME','TORCH_HOME','PIP_CACHE_DIR','TMP','TEMP'):
        path=cache/key;path.mkdir(parents=True,exist_ok=True);os.environ[key]=str(path)
    source=args.resource_dir/'sources/unpacked/PepMLM/data/pepnn_test.csv'
    with source.open(encoding='utf-8') as f: row=next(csv.DictReader(f))
    args.output_dir.mkdir(parents=True,exist_ok=True)
    atomic_write_json(args.output_dir/'target_source.json',{'project_mode':'method_demo',
        'source_path':str(source),'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
        'source_revision':'3169c4920f8c','csv_data_row':1,'pdb':row['PDB'],
        'receptor_chain':row['Receptor'],'sequence':row['Receptor Sequence'],
        'scientific_claim':'Public engineering example; binding/function of generated peptides is unverified.'})
    model=PepMLMGenerator(args.resource_dir/'models/PepMLM-650M')
    kwargs=dict(target_sequence=row['Receptor Sequence'],target_version='upstream-pepnn-test-row1',
                project_mode='method_demo',input_status='reference_unconfirmed',length_aa=15,count=5,seed=42)
    report=model.generate(output_dir=args.output_dir/'first',**kwargs)
    resume=model.generate(output_dir=args.output_dir/'first',**kwargs)
    assert resume['executed_samples']==0
    repeat=model.generate(output_dir=args.output_dir/'repeat',**kwargs)
    first=[json.loads((args.output_dir/'first'/f'sample_{i:05d}.json').read_text()) for i in range(5)]
    second=[json.loads((args.output_dir/'repeat'/f'sample_{i:05d}.json').read_text()) for i in range(5)]
    assert first==second, 'Same-hardware repeat differs; retain raw results for inspection.'
    result={'project_mode':'method_demo','first':report,'resume':resume,'repeat':repeat,
            'same_hardware_repeat_identical':True,'scientific_validation':False}
    atomic_write_json(args.output_dir/'validation.json',result)
    print(json.dumps(result,ensure_ascii=False,indent=2))
