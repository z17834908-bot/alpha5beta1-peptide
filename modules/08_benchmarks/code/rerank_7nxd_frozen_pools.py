"""Select from archived poses using 7NWL or receptor contacts; evaluate on 4WK2 separately."""
import argparse
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser
from scipy.spatial import cKDTree

from a5b1_7nxd_joint_sampling import ensemble, write_start
from audit_a5b1_haddock_native import fit
from check_7nxd_metal_pair import PRIMARY, REPEAT, ROOT, SPEC, dump, evaluation, freeze, metric, pilot, read, sha

SOURCE = PRIMARY.parent/'a5b1-receptor-coverage-audit-20261118/sources/7NWL.cif'
ACID = [(4,'CB'),(4,'OD1'),(4,'OD2')]
METHODS = ('original','two_contacts','fibronectin')


def fibronectin(rec):
    model = MMCIFParser(QUIET=True).get_structure('7NWL', SOURCE)[0]
    residues = [r for r in model['C'] if r.id[0]==' ']
    motifs = [residues[i:i+3] for i in range(len(residues)-2)
              if [r.resname for r in residues[i:i+3]]==['ARG','GLY','ASP']
              and residues[i+2].id[1]-residues[i].id[1]==2]
    if len(motifs)!=1:
        raise ValueError('Expected one resolved contiguous fibronectin RGD in 7NWL chain C')
    motif = motifs[0]
    site = cKDTree([a.coord for r in motif for a in r if a.element not in ('H','D')])
    mapping = {(r['source_chain'],r['source_author_number']):r
               for r in read(pilot.BUNDLE/'residue_mapping.json') if r['polymer']}
    source, target, ids = [], [], []
    for chain in ['A','B']:
        for r in model[chain]:
            if r.id[0]!=' ' or 'CA' not in r or site.query(r['CA'].coord)[0]>12:
                continue
            entry = mapping.get((chain,r.id[1]))
            if entry is None or entry['name']!=r.resname:
                continue
            source.append(r['CA'].coord)
            target.append(rec[entry['cns_number'],'CA'])
            ids.append([chain,r.id[1],entry['cns_number']])
    assert min(sum(k[0]==ch for k in ids) for ch in ['A','B'])>=5
    rot, shift, rms = fit(source, target)
    reference = {k:motif[k[0]-2][k[1]].coord @ rot + shift for k in metric.CORE+metric.ARG+ACID}
    audit = dict(structure=str(SOURCE), source_sha256=sha(SOURCE), fit_count=len(ids), fit_rmsd_A=rms,
                 fit_residues=ids, motif_author_resids=[r.id[1] for r in motif], rotation=rot.tolist(), translation=shift.tolist())
    return reference, audit


def score(xyz, keys, seq, ref, rec):
    def atoms(atom_keys):
        return xyz[:,[keys.index(k) for k in atom_keys]]
    def target(atom_keys):
        return np.stack([ref[k] for k in atom_keys])
    acid = ACID if seq=='GRGDSP' else [(4,'CB'),(4,'OE1'),(4,'OE2')]
    core = np.sqrt(np.square(atoms(metric.CORE)-target(metric.CORE)).sum(axis=2).mean(axis=1))
    arg = metric.side_rms(atoms(metric.ARG),target(metric.ARG))
    acid_rms = metric.side_rms(atoms(acid),target(ACID))
    mg = np.linalg.norm(atoms(acid[-2:])-rec[3007,'MG+2'],axis=2).min(axis=1)
    acceptors = np.stack([rec[268,k] for k in ['OD1','OD2']])
    salt = (np.linalg.norm(atoms(metric.ARG[-2:])[:,:,None,:]-acceptors,axis=3)-2.9)**2
    bidentate = np.minimum(salt[:,0,0]+salt[:,1,1],salt[:,0,1]+salt[:,1,0])
    return {'two_contacts': (mg-2.08)**2+bidentate, 'fibronectin':np.maximum.reduce([core,arg,acid_rms])}


def diverse_selection(order, backbone):
    chosen = []
    for index in order:
        if all(np.sqrt(np.square(backbone[index]-backbone[j]).sum(axis=1).mean())>=2 for j in chosen):
            chosen.append(int(index))
        if len(chosen)==4:
            return chosen
    raise ValueError('Fewer than four diverse poses')


def select():
    ROOT.mkdir(exist_ok=True)
    freeze(ROOT/'protocol.json', SPEC.read_text())
    rec, _, _ = evaluation.read_receptor()
    ref, audit = fibronectin(rec)
    dump(ROOT/'7nwl_alignment.json',audit)
    shapes = ensemble.ensembles()
    groups, starts, inputs = {}, [], {}
    for folder, manifest in [(PRIMARY,'sampling_freeze.json'),(REPEAT,'freeze.json')]:
        for name, expected in read(folder/manifest).items():
            if sha(Path(name))!=expected:
                raise ValueError(f'Archived input differs: {name}')
            inputs[name]=expected
        old = read(folder/'starts.json')
        for group in sorted((folder/'groups').iterdir()):
            seq, seed_s = group.name.split('_')
            seed = int(seed_s)
            keys = [tuple(k) for k in read(group/'keys.json')]
            with np.load(group/'eligible.npz') as pool:
                xyz, coarse, labels = pool['xyz'], pool['coarse'], pool['labels']
            scores = dict(original=coarse, **score(xyz,keys,seq,ref,rec))
            backbone = xyz[:,shapes[seq][0]['backbone']]
            new = {}
            for method, values in scores.items():
                order = np.lexsort((np.arange(len(xyz)),coarse,values))
                new[method] = dict(selected=diverse_selection(order,backbone), order=order.tolist(), score=values.tolist())
            old_top = [r['pool_index'] for r in old if r['seed']==seed and r['seq']==seq]
            assert new['original']['selected']==old_top
            groups[group.name]=new
            if folder==PRIMARY:
                i = new['fibronectin']['selected'][0]
                out = ROOT/'paired_starts'
                out.mkdir(exist_ok=True)
                starts.append(write_start(seq,seed,i,labels[i],xyz[i],shapes[seq],out,'7nwl'))
            inputs[str(group/'keys.json')] = sha(group/'keys.json')
    assert len(groups)==12 and len(starts)==6
    dump(ROOT/'orders.json',groups)
    dump(ROOT/'paired_starts.json',starts)
    files = [ROOT/name for name in ('orders.json','paired_starts.json','7nwl_alignment.json','protocol.json')]
    files += [Path(__file__), SOURCE, pilot.RECEPTOR, pilot.BUNDLE/'residue_mapping.json']
    dump(ROOT/'ranking_freeze.json',dict(inputs=inputs, ranking={str(p):sha(p) for p in files}))


def assess():
    for checks in read(ROOT/'ranking_freeze.json').values():
        for name, expected in checks.items():
            assert sha(Path(name))==expected
    labels = metric.reference()
    rec, _, _ = evaluation.read_receptor()
    old = {x['seed']:x['n_strict'] for x in read(PRIMARY/'joint_pool_by_seed.json')}
    old.update({x['seed']:x['strict'] for x in read(REPEAT/'sampling_results.json')})
    table = []
    for name, rules in read(ROOT/'orders.json').items():
        seq, seed_s = name.split('_')
        if seq!='GRGDSP':
            continue
        seed = int(seed_s)
        group = PRIMARY/'groups'/name
        if not group.is_dir():
            group = REPEAT/'groups'/name
        keys = [tuple(k) for k in read(group/'keys.json')]
        with np.load(group/'eligible.npz') as pool:
            xyz = pool['xyz']
        geom = metric.metrics(xyz,keys,labels,rec)
        hits = np.flatnonzero(geom['strict'])
        assert len(hits)==old[seed]
        for method, rule in rules.items():
            ranks = np.argsort(rule['order'])+1
            selected = rule['selected']
            table.append(dict(seed=seed,method=method,pool=len(xyz),n_strict=len(hits),
                         strict_ranks=sorted(ranks[hits].tolist()),
                         hit_indices_in_selected=[i for i in selected if geom['strict'][i]],
                         selected_strict=int(geom['strict'][selected].sum()),
                         selected_core_contacts=int(geom['core_contacts'][selected].sum()),
                         rank1=metric.metric_row(geom,selected[0])))
    dump(ROOT/'ranking_evaluation.json',table)
    for method in METHODS:
        rows = [r for r in table if r['method']==method]
        print(method, 'selected hits',sum(r['selected_strict'] for r in rows),
              'ranks', [r['strict_ranks'] for r in rows if r['n_strict']], flush=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('action', choices=['select','assess'])
    if parser.parse_args().action=='select':
        select()
    else:
        assess()
