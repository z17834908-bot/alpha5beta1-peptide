"""Portable entry to the existing generator and basic filter, not the full pipeline."""
from pathlib import Path
import argparse
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'src'))

def read_config(path):
    path = Path(path).resolve()
    cfg = json.loads(path.read_text(encoding='utf-8-sig'))
    for key in ('member_id','model_dir','target_fasta','output_dir','target_version'):
        if not isinstance(cfg.get(key), str) or not cfg[key] or 'REPLACE_' in cfg[key]:
            raise ValueError(f'{key}: fill a real value before running')
    if cfg['member_id'] not in ('A','B','C'):
        raise ValueError('member_id must be A/B/C')
    if cfg.get('project_mode') not in ('method_demo','research'):
        raise ValueError('project_mode must be method_demo or research')
    def local(key):
        value = Path(cfg[key])
        return (path.parent / value).resolve() if not value.is_absolute() else value.resolve()
    if cfg['project_mode']=='research':
        if cfg.get('input_status') != 'ready':
            raise ValueError('Research inputs are unconfirmed: obtain the G1 freeze record first')
        for key in ('approved_by','approved_date','approval_record','protocol_version'):
            if not isinstance(cfg.get(key),str) or not cfg[key].strip():
                raise ValueError(f'{key}: real approval information is required')
        if not local('approval_record').is_file() or not local('approval_record').read_text(encoding='utf-8-sig').strip():
            raise ValueError('Missing approval record; a status string alone is insufficient')
    fasta=local('target_fasta')
    lines=[x.strip() for x in fasta.read_text(encoding='utf-8-sig').splitlines() if x.strip()]
    if not lines or not lines[0].startswith('>') or sum(x.startswith('>') for x in lines)!=1:
        raise ValueError('Exactly one FASTA record is required; do not concatenate receptor chains')
    seq=''.join(lines[1:])
    if not seq or set(seq)-set('ACDEFGHIKLMNPQRSTVWY'):
        raise ValueError('Use one nonempty standard uppercase amino-acid sequence')
    if hashlib.sha256(seq.encode()).hexdigest()!=cfg.get('target_sha256'):
        raise ValueError('Sequence SHA256 differs from frozen configuration')
    if cfg['project_mode']=='method_demo':
        reference=json.loads((HERE.parent/'demo/target_source.json').read_text(encoding='utf-8'))
        if seq!=reference['sequence'] or cfg['target_version']!='upstream-pepnn-test-row1':
            raise ValueError('This training entry accepts only the packaged public example in method_demo mode')
    if cfg.get('device') not in ('cuda','cpu'):
        raise ValueError('Explicit device cuda/cpu required; CPU performance is not validated here')
    return cfg,seq,local('model_dir'),local('output_dir')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',required=True)
    parser.add_argument('--check',action='store_true',help='Validate inputs/model files/hashes without inference')
    args=parser.parse_args()
    if sys.version_info[:2]!=(3,11):
        raise ValueError('Use the project Python 3.11 environment')
    cfg,seq,model,out=read_config(args.config)
    from peptide_design.generators.pepmlm import PepMLMGenerator
    generator=PepMLMGenerator(model,device=cfg['device'])
    params={k:cfg[k] for k in ('length_aa','count','top_k','seed')}
    generator.validate_inputs(seq,**params)
    expected=json.loads((HERE.parent/'demo/历史_generation_config.json').read_text(encoding='utf-8'))['file_hashes']
    hashes={}
    for name,digest in expected.items():
        p=model/name
        if not p.is_file(): raise ValueError(f'Missing shared model file: {name}')
        h=hashlib.sha256()
        with p.open('rb') as f:
            for block in iter(lambda:f.read(1024*1024),b''): h.update(block)
        hashes[name]=h.hexdigest()
        if hashes[name]!=digest: raise ValueError(f'Model snapshot mismatch: {name}; coordinate a new shared version')
    if args.check:
        print(json.dumps({'input_model_check':'passed','mode':cfg['project_mode'],'member':cfg['member_id'],
                          'target_length':len(seq),'output_dir':str(out),'model_hashes':hashes,
                          'gpu_or_inference_checked':False,'approval_authenticity':'requires_human_review'},ensure_ascii=False,indent=2))
        return
    report=generator.generate(target_sequence=seq,target_version=cfg['target_version'],output_dir=out,
                              project_mode=cfg['project_mode'],input_status=cfg['input_status'],
                              round_id=cfg['round_id'],**params)
    from peptide_design.filters import filter_candidates,FilterRules
    from peptide_design.state import atomic_write_json
    candidates=[json.loads(s) for s in (out/'candidates/candidates.jsonl').read_text(encoding='utf-8').splitlines() if s]
    filtered=filter_candidates(candidates,rules=FilterRules(min_length=cfg['length_aa'],max_length=cfg['length_aa']))
    atomic_write_json(out/'filters.json',filtered)
    atomic_write_json(out/'member_record.json',{'member_id':cfg['member_id'],'project_mode':cfg['project_mode'],
        'source_config':str(Path(args.config).resolve()),'config':cfg,'input_sha256':cfg['target_sha256'],
        'scope':'generation and basic format/chemistry filter only; scientific efficacy unverified'})
    print(json.dumps({'generation':report,'basic_filter':{k:v for k,v in filtered.items() if k not in ('records','retained_candidates')}},ensure_ascii=False,indent=2))

if __name__=='__main__':
    try: main()
    except (ValueError,KeyError,FileNotFoundError) as exc:
        print(f'Input check failed: {exc}',file=sys.stderr)
        sys.exit(2)
