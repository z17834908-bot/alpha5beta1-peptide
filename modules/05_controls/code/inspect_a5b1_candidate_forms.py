"""Audit and interpret paired candidate probes, or inspect the archived poses alone."""
import argparse
from collections import Counter
from io import StringIO
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from scipy.spatial.distance import cdist

from probe_a5b1_candidate_forms import ROOT, SEQS, FORMS, base, ex, old, sha, dump

MOTIF_POS = {1:[3,4,7,8],2:[3,4,5],3:[2,3],4:[2,3,14,15],5:[9,10,11],
             6:[3,4],7:[3,7,9,11,12],8:[7,8],9:[7,8,9,10]}
BACKBONE = {'N','CA','C','O','OXT'}
POSITIVE = {'ARG':{'NE','NH1','NH2'},'LYS':{'NZ'}}
NEGATIVE = {'ASP':{'OD1','OD2'},'GLU':{'OE1','OE2'}}
SUGARS = {'MAN','NAG','BMA'}


def coordinates(lines):
    return np.array([[float(l[i:i+8]) for i in (30,38,46)] for l in lines]).reshape(-1,3)


def line_records(blob, chain):
    return [l for l in blob.splitlines() if l.startswith(('ATOM','HETATM')) and l[21]==chain
            and l[76:78].strip() not in ('H','D')]


def resnum(line):
    return int(line[22:26])


def atomname(line):
    return line[12:16].strip()


def resname(line):
    return line[17:20].strip()


def distance(a,b):
    return float(cdist(coordinates(a),coordinates(b)).min())


def hydrophobic_patch(pep, receptor):
    """Side-chain SASA of leucines 9–11 in the same pose before/after receptor removal."""
    patch = [l for l in pep if resnum(l) in (9,10,11) and atomname(l) not in BACKBONE]
    assert len(patch)==12 and all(resname(l)=='LEU' for l in patch)
    if receptor:
        near = cdist(coordinates(receptor),coordinates(patch)).min(axis=1)<12
        receptor = [l for l,k in zip(receptor,near) if k]
    sasa = ShrakeRupley(probe_radius=1.4, n_points=480)
    def area(rec):
        struct = PDBParser(QUIET=True).get_structure('local',StringIO('\n'.join(rec+pep+['END',''])))
        sasa.compute(struct)
        return sum(a.sasa for a in struct[0]['B'].get_atoms()
                   if a.parent.id[1] in (9,10,11) and a.name not in BACKBONE)
    free, complexed = area([]),area(receptor)
    return dict(free_A2=round(free,2),complex_A2=round(complexed,2),buried_fraction=round(1-complexed/free,4))


def local_features(idx, row, mapping, shift):
    pdb = Path(row['output']).read_text()
    pep,rec = line_records(pdb,'B'),line_records(pdb,'A')
    def at(l):
        return resnum(l)-shift
    motif = [l for l in pep if at(l) in MOTIF_POS[idx] and atomname(l) not in BACKBONE]
    protein = [l for l in rec if mapping[resnum(l)]['polymer']]
    acids = [l for l in protein if atomname(l) in NEGATIVE.get(resname(l),set())]
    basic = [l for l in motif if atomname(l) in POSITIVE.get(resname(l),set())]
    salt = []
    if basic:
        for i,j in np.argwhere(cdist(coordinates(basic),coordinates(acids))<=4):
            a,b = basic[i],acids[j]
            r = mapping[resnum(b)]
            salt.append((at(a),r['native_chain'],r['native_number']))
    contacts = cdist(coordinates(motif),coordinates(protein)).min(axis=1)<=5
    result = dict(motif_protein_positions=sorted({at(l) for l,q in zip(motif,contacts) if q}),
                  motif_salt_pairs=sorted(set(salt)))
    if idx in (1,2):
        sg = [l for l in pep if atomname(l)=='SG']
        result['SS_A'] = round(distance(sg[:1],sg[1:]),3)
    if idx==2:
        oxy = [l for l in motif if resname(l)=='ASP' and atomname(l) in NEGATIVE['ASP']]
        result['RDD_oxygen_Mg_A'] = round(distance(oxy,[l for l in rec if resname(l)=='MG2']),3)
    if idx==6:
        d = [l for l in pep if at(l) in (1,2) and atomname(l) in NEGATIVE['ASP']]
        result['DD_to_RK_A'] = round(distance(d,basic),3)
        d5 = [l for l in pep if at(l)==5 and atomname(l) in NEGATIVE['ASP']]
        result['D5_to_RK_A'] = round(distance(d5,basic),3)
    if idx==5 and not shift:
        result['LLL_SASA'] = hydrophobic_patch(pep,rec)
    return result


def winners(rows,flag):
    choices = []
    for s in range(1,5):
        valid = [r for r in rows if r['shape']==s and r[flag]]
        choices.append(min(valid,key=lambda r:(r['score'],r['job'])) if valid else None)
    return choices


def median(rows):
    return round(float(np.median([r['score'] for r in rows])),4) if all(rows) else None


def examine(form, idx, rows, mapping, coords):
    shift = int(form=='capped')
    byshape = winners(rows,'contact_qualified')
    protein = winners(rows,'protein_qualified')
    for r in rows:
        pairs = [c for c in r['contacts'] if 1<=c['peptide_residue']-shift<=15 and
                 (c['protein'] or c['receptor_name'] in SUGARS)]
        r['peptide_only_qualified'] = r['geometry_passed'] and len(pairs)>=3
    uncapped_contacts = winners(rows,'peptide_only_qualified')
    selected = []
    for r in byshape:
        if r is None:
            selected.append(None)
            continue
        entry = {k:r[k] for k in ('job','shape','score','region','protein_pairs','glycan_pairs')}
        if form!='shuffle':
            entry.update(local_features(idx,r,mapping,shift))
        selected.append(entry)
    clusters = [c for reg in old.REGIONS for c in old.cluster_region([r for r in rows if r['region']==reg],coords)]
    return dict(index=idx,sequence=rows[0]['sequence'],completed=len(rows),shape_winners=selected,
                geometry=sum(r['geometry_passed'] for r in rows),eligible=sum(r['contact_qualified'] for r in rows),
                protein_eligible=sum(r['protein_qualified'] for r in rows),median=median(byshape),protein_median=median(protein),
                median_without_cap_contacts=median(uncapped_contacts),
                protein_eligible_winners=sum(r is not None and r['protein_qualified'] for r in byshape),
                max_cluster_shapes=max((c['shape_count'] for c in clusters),default=0))


def verified_backbones(rows, form, coords):
    for r in rows:
        p = Path(r['output'])
        assert sha(p)==r['output_sha256'] and sha(Path(r['raw_output']))==r['raw_output_sha256']
        score = r['components']
        assert abs(r['score']-score['vdw']-.2*score['elec']-score['desolv'])<.02
        good = (r['geometry']['passed'] and r['context_max_atom_shift_A']<=.003 and r['minimum_interheavy_A']>=1.6)
        assert good==r['geometry_passed']
        assert sum(c['protein'] for c in r['contacts'])==r['protein_pairs']
        assert sum(c['receptor_name'] in SUGARS for c in r['contacts'])==r['glycan_pairs']
        assert all(r[k]==v for k,v in old.contact_flags(good,r['protein_pairs'],r['glycan_pairs']).items())
        lines = line_records(p.read_text(),'B')
        atoms = {(resnum(l),atomname(l)):l for l in lines}
        shift = int(form=='capped')
        coords[r['job']] = coordinates([atoms[i+shift,n] for i in range(1,16) for n in ('N','CA','C','O')])


def cross_run(oldrows,newrows,coords):
    """Compare four best new poses with all archived poses eligible for regional clustering."""
    allowed = []
    for reg in old.REGIONS:
        pool = [r for r in oldrows if r['region']==reg and r['contact_qualified']]
        if pool:
            best = min(r['score'] for r in pool)
            for s in range(1,5):
                allowed.extend(sorted([r for r in pool if r['shape']==s and r['score']<=best+10],
                                      key=lambda r:(r['score'],r['job']))[:3])
    result = []
    for n in winners(newrows,'contact_qualified'):
        if n is None:
            result.append(None)
            continue
        pairs = [(a,old.pair_metrics(a,n,coords)) for a in allowed if a['region']==n['region']]
        matches = [a['job'] for a,(r,j) in pairs if r<=4 and j>=.30]
        result.append(dict(new_job=n['job'],matches=matches,compared=len(pairs),
                           minimum_backbone_RMSD_A=round(min((v[0] for a,v in pairs),default=float('inf')),2) if pairs else None))
    return result


def main(archive_only):
    mapping = {r['new_number']:r for r in ex.read(ex.REF/'inputs/input_manifest.json')['receptor_residues']}
    coords,summary,original,new = {},{},ex.read(old.ROOT/'all_metrics.json'),[]
    forms = ('archive',) if archive_only else ('archive',*FORMS)
    for form in forms:
        if form=='archive':
            rows = original
        else:
            folder = ROOT/form
            poses = ex.read(folder/'poses.json')
            rows = [ex.read(folder/'jobs'/p['job']/'metrics.json') for p in poses]
            for p,r in zip(poses,rows):
                assert p['job']==r['job'] and sha(Path(p['psf']))==p['psf_sha256'] and sha(Path(p['path']))==p['sha256']
                r['index'] = int(r['label'][-2:])
                if form=='shuffle':
                    seq = SEQS[r['index']]
                    assert Counter(r['sequence'])==Counter(seq)
                    assert all(a==b for i,(a,b) in enumerate(zip(seq,r['sequence'])) if i in (0,14) or a=='C')
        expected = 48 if form=='archive' else 24
        nlabels = 2 if form in ('ring','openring') else 9
        assert len(rows)==len({r['job'] for r in rows})==nlabels*expected
        verified_backbones(rows,form,coords)
        if form=='native':
            new = rows
        summary[form] = []
        for i in range(1,nlabels+1):
            subset = [r for r in rows if r['index']==i]
            assert len(subset)==expected and len({(r['shape'],r['region'],r['job'].split('_')[-1]) for r in subset})==expected
            summary[form].append(examine(form,i,subset,mapping,coords))
        print(form,'audited',flush=True)
    if not archive_only:
        for i in (1,2):
            seeds = [ROOT/f/'shapes'/f'{f}{i:02}'/'ensemble.pdb' for f in ('ring','openring')]
            assert sha(seeds[0])==sha(seeds[1])
        summary['archive_to_new'] = {i:cross_run([r for r in original if r['index']==i],
                                     [r for r in new if r['index']==i],coords) for i in (7,8)}
    out = ROOT/'archived_candidate_features.json' if archive_only else ex.REPO/'docs/a5b1_candidate_diagnostics_20261121.json'
    dump(out,summary)


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--archive-only',action='store_true')
    main(p.parse_args().archive_only)
