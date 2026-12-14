"""New-seed sampling repeatability and paired single-oxygen positional-lock diagnostics."""
import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path
import shutil
import numpy as np

import a5b1_7nxd_joint_sampling as job
import evaluate_7nxd_joint_sampling as metrics
from a5b1_7nxd_joint_sampling import pilot,ensemble,evaluation,read,sha,dump

PRIMARY = job.ROOT
ROOT = PRIMARY/'replication'
CONFIG = pilot.ex.REPO/'config/7nxd_joint_replication.json'


def generate(seed):
    job.ROOT = ROOT
    return job.generate_group(('GRGDSP',seed))


def prepare():
    ROOT.mkdir(exist_ok=False)
    shutil.copyfile(CONFIG,ROOT/'protocol.json')
    with ProcessPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(generate,read(CONFIG)['seeds']))
    dump(ROOT/'starts.json',[r for group in rows for r in group])
    files = list((ROOT/'groups').glob('*/eligible.npz'))+[ROOT/'starts.json',CONFIG,Path(job.__file__)]
    dump(ROOT/'freeze.json',{str(p):sha(p) for p in files})


def compare():
    for path,h in read(ROOT/'freeze.json').items():
        assert sha(Path(path))==h
    ref = metrics.reference()
    rec,keys,tree = evaluation.read_receptor()
    from scipy.spatial import cKDTree
    nonmetal = cKDTree([a for k,a in rec.items() if not k[1].startswith('H') and not k[1].endswith('+2')])
    base = ensemble.ensembles()['GRGDSP']
    summary,hits,work = [],[],[]
    original = read(PRIMARY/'known_hit_choices.json')
    for p in original:
        work.append((p,True))
    for seed in read(CONFIG)['seeds']:
        folder = ROOT/'groups'/f'GRGDSP_{seed}'
        atom_ids = [tuple(k) for k in read(folder/'keys.json')]
        with np.load(folder/'eligible.npz') as pool:
            xyz,labels,coarse = pool['xyz'],pool['labels'],pool['coarse']
        m = metrics.metrics(xyz,atom_ids,ref,rec)
        heavy = [i for i,(_,name) in enumerate(atom_ids) if not name.startswith('H')]
        strict = np.flatnonzero(m['strict'])
        chosen_starts = [r['pool_index'] for r in read(ROOT/'starts.json') if r['seed']==seed]
        choices = []
        for idx in strict:
            gap = float(nonmetal.query(xyz[idx,heavy])[0].min())
            clear = gap>=2.2 and m['salt'][idx]>=2.6
            rank = int(np.flatnonzero(np.argsort(coarse,kind='stable')==idx)[0])+1
            row = dict(seed=seed,index=int(idx),rank=rank,nonmetal_min=gap,extra_clear=bool(clear),
                       label=labels[idx].tolist(),**metrics.metric_row(m,idx))
            hits.append(row)
            choices.append(row)
        if choices:
            best = min(choices,key=lambda r:(not r['extra_clear'],r['rank']))
            i = best['index']
            out = ROOT/'known_hits'
            out.mkdir(exist_ok=True)
            p = job.write_start('GRGDSP',seed,i,labels[i],xyz[i],base,out,'known')
            p.update(start_metrics=metrics.metric_row(m,i),coarse_rank=best['rank'])
            work.append((p,False))
        summary.append(dict(seed=seed,eligible=len(xyz),core_contacts=int(m['core_contacts'].sum()),strict=len(strict),
                            extra_clear=sum(c['extra_clear'] for c in choices),strict_selected=sum(bool(m['strict'][i]) for i in chosen_starts)))
    dump(ROOT/'sampling_results.json',summary)
    dump(ROOT/'all_strict_hits.json',hits)
    dump(ROOT/'diagnostic_inputs.json',[p for p,_ in work])
    print(summary,flush=True)
    template = (PRIMARY/'refine.inp').read_text()
    assert template.count('fix sele=(segid A) end')==2
    results = []
    for mode in ('free','oxygen_fixed'):
        # Put jobs with the same CNS input together so the template is constant across threads.
        batches = {}
        for p,existing in work:
            lines = [l for l in pilot.atom_lines(Path(p['path'])) if l[21]=='B' and int(l[22:26])==4 and l[12:16].strip() in ('OD1','OD2')]
            nearest = lines[np.linalg.norm(pilot.coordinates(lines)-rec[3007,'MG+2'],axis=1).argmin()][12:16].strip()
            batches.setdefault(nearest,[]).append((p,existing))
        for name,items in batches.items():
            directory = ROOT/'refinement'/mode/name
            directory.mkdir(parents=True,exist_ok=True)
            text = template if mode=='free' else template.replace('fix sele=(segid A) end',
                         f'fix sele=(segid A or (segid B and resid 4 and name {name})) end')
            (directory/'refine.inp').write_text(text)
            pilot.ROOT = directory
            def refine(item):
                p,existing = item
                if existing and mode=='free':
                    prior = read(PRIMARY/'known_hit_release.json')
                    chosen = next(r for r in prior if r['seed']==p['seed'])
                    return dict(seed=p['seed'],mode=mode,oxygen=name,metrics=chosen['end'])
                row = pilot.refine(p)
                end = metrics.endpoint(row,ref,rec,keys,tree)
                if mode=='oxygen_fixed':
                    def location(path):
                        line = next(l for l in pilot.atom_lines(Path(path)) if l[21]=='B' and int(l[22:26])==4 and l[12:16].strip()==name)
                        return pilot.coordinates([line])[0]
                    assert np.linalg.norm(location(row['output'])-location(p['path']))<=0.003
                return dict(seed=p['seed'],mode=mode,oxygen=name,metrics=end)
            with ThreadPoolExecutor(max_workers=3) as threads:
                results.extend(threads.map(refine,items))
    dump(ROOT/'paired_refinement.json',results)
    print([(r['seed'],r['mode'],r['metrics']['strict_qualified']) for r in results],flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=['prepare','compare'])
    globals()[parser.parse_args().action]()
