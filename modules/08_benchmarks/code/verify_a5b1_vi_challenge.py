"""Read archived CNS outputs, verify the locked comparisons and export their ledger."""
import csv
import hashlib
import json
import os
from collections import Counter
from pathlib import Path
from statistics import median

REPO = Path(__file__).resolve().parents[1]
RUNS = REPO.parent/'peptide_runs'
CONFIG = REPO/'config/a5b1_vi_challenge_20261120.json'
LOSS = ('H46A','R48A')
ACTIVE = ('WT','T45A','G47A','G49A','F50A','I51A')


def read(p):
    return json.loads(p.read_text(encoding='utf-8-sig'))


def native(p):
    return Path(p.replace('/mnt/e/', 'E:/', 1) if os.name=='nt' else p)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def compare(strong, weak):
    if strong is None or weak is None:
        return 'abstain'
    if strong==weak:
        return 'tie'
    return 'correct' if strong<weak else 'reversed'


def archive(name, labels, seqs):
    root = RUNS/name
    for path, digest in read(root/'frozen.json').items():
        assert sha(native(path))==digest, path
    poses = read(root/'poses.json')
    expected = {f'{label}_s{s}_{region}_r{r}' for label in labels for s in range(1,5)
                for region in ('alpha5_glycan','beta1_glycan','head_interface') for r in range(4)}
    assert len(poses)==len(expected) and {p['job'] for p in poses}==expected
    assert {p.name for p in (root/'jobs').iterdir()}==expected
    ledger = []
    for p in poses:
        job = root/'jobs'/p['job']
        r = read(job/'metrics.json')
        assert r['job']==p['job'] and r['sequence']==p['sequence']==seqs[r['label']]
        for path, key in [('path','sha256'),('psf','psf_sha256'),('raw_output','raw_output_sha256'),('output','output_sha256')]:
            assert sha(native(r[path]))==r[key]
        status = read(job/'supervision.json')
        assert status['returncode']==0 and not status['timed_out']
        c = r['components']
        assert abs(c['vdw']+.2*c['elec']+c['desolv']-r['score']) < .002 and abs(c['air']) < .001
        geometry = r['geometry']['passed'] and r['context_max_atom_shift_A']<=.003 and r['minimum_interheavy_A']>=1.6
        assert r['contact_qualified']==(geometry and r['protein_pairs']+r['glycan_pairs']>=3)
        ledger.append({k:r[k] for k in ('job','label','sequence','shape','region','geometry_passed','contact_qualified',
                                         'protein_pairs','glycan_pairs','score','raw_output','raw_output_sha256')})
    with (root/'verified_poses.csv').open('w',encoding='utf-8-sig',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(ledger[0]))
        writer.writeheader()
        writer.writerows(ledger)
    result = {}
    for label in labels:
        rows = [r for r in ledger if r['label']==label]
        valid = [r for r in rows if r['contact_qualified']]
        winners = []
        for s in range(1,5):
            hits = [r for r in valid if r['shape']==s]
            winners.append(min(hits,key=lambda r:(r['score'],r['job'])) if hits else None)
        value = median(r['score'] for r in winners) if all(winners) else None
        result[label] = dict(sequence=seqs[label],completed=len(rows),qualified=len(valid),score=value,
                             shape_winners=[{k:r[k] for k in ('job','score','protein_pairs','glycan_pairs')} if r else None for r in winners])
    pairs = []
    for a in ACTIVE:
        if a not in labels:
            continue
        for b in LOSS:
            # Higher charge is the frozen baseline. Every sequence here lacks D/E/K.
            pairs.append(dict(active=a,loss=b,primary=a=='WT',result=compare(result[a]['score'],result[b]['score']),
                              length_baseline='tie',charge_baseline=compare(-seqs[a].count('R'),-seqs[b].count('R'))))
    return dict(directory=name,protocol_sha256=sha(root/'protocol.json'),pose_ledger_sha256=sha(root/'verified_poses.csv'),
                verified_poses=len(ledger),peptides=result,pairs=pairs,
                primary_counts=Counter(p['result'] for p in pairs if p['primary']),
                all_pair_counts=Counter(p['result'] for p in pairs))


if __name__=='__main__':
    seqs = read(CONFIG)['sequences']
    free = archive('a5b1-vi-controls-20261120',list(seqs),seqs)
    capped = archive('a5b1-vi-capped-20261120-v2',['WT',*LOSS],seqs)
    original = read(RUNS/free['directory']/'summary.json')
    assert all(original[k]['score']==r['score'] for k,r in free['peptides'].items())
    out = REPO/'docs/a5b1_vi_challenge_results_20261120.json'
    out.write_text(json.dumps(dict(free=free,capped=capped),ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    for condition in (free,capped):
        print(condition['directory'],condition['primary_counts'],condition['all_pair_counts'],
              {k:r['score'] for k,r in condition['peptides'].items()})
