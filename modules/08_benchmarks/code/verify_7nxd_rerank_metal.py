"""Check archived rankings, raw coordinates, pair calibration and paired refinement receipts."""
from collections import Counter
import csv
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser

from check_7nxd_metal_pair import PRIMARY, REPEAT, ROOT, dump, evaluation, pilot, read, sha


def shell_context():
    rec,_,_ = evaluation.read_receptor()
    mg = rec[3007,'MG+2']
    oxygens = [(float(np.linalg.norm(p-mg)),n,a) for (n,a),p in rec.items() if a.startswith('O')]
    ligands = [dict(distance_A=d,cns_resid=n,atom=a) for d,n,a in sorted(oxygens) if d<=3.5]
    ref_path = Path(read(PRIMARY/'summary.json')['alignment']['file'])
    model = MMCIFParser(QUIET=True).get_structure('4WK2',ref_path)[0]
    acid = list(model['C'].get_residues())[3]
    assert acid.resname=='ASP'
    metal = min((a for a in model.get_atoms() if a.element=='MG'),
                key=lambda a:min(a-acid[o] for o in ('OD1','OD2')))
    neighbors = [dict(chain=a.parent.parent.id,residue=a.parent.resname,num=a.parent.id[1],
                      atom=a.name,distance_A=float(a-metal)) for a in model.get_atoms()
                 if a.element=='O' and a-metal<=2.6]
    return dict(fixed_7nxd_receptor_O_within_2p6=sum(d<=2.6 for d,_,_ in oxygens),
                fixed_7nxd_receptor_oxygen_neighbors=ligands,
                reference_4wk2_sha256=sha(ref_path),
                reference_4wk2_deposited_oxygen_neighbors=sorted(neighbors,key=lambda r:r['distance_A']))


def check_coordinates(r):
    e = r['endpoint']
    path = Path(e['pose'])
    assert sha(path)==r['output_sha256']
    coords = {(l[21],int(l[22:26]),l[12:16].strip()):np.array([float(l[i:i+8]) for i in (30,38,46)])
              for l in pilot.atom_lines(path)}
    mg = coords['A',3007,'MG+2']
    donors = sorted((np.linalg.norm(p-mg),n,a) for (chain,n,a),p in coords.items()
                    if chain=='B' and a.startswith('O'))
    d,n,a = donors[0]
    assert [n,a]==e['nearest_peptide_O'] and abs(d-e['closest_O_A'])<0.003
    assert sum(v[0]<2.6 for v in donors)==e['n_peptide_O_under_2p6']
    names = ['OD1','OD2'] if r['sequence']=='GRGDSP' else ['OE1','OE2']
    assert abs(min(np.linalg.norm(coords['B',4,k]-mg) for k in names)-e['acid_to_Mg_A'])<0.003
    salt = min(np.linalg.norm(coords['B',2,k]-coords['A',268,j]) for k in ['NH1','NH2'] for j in ['OD1','OD2'])
    assert abs(salt-e['Arg_to_Asp268_A'])<0.003


def main():
    checks = read(ROOT/'ranking_freeze.json')
    for check in checks.values():
        assert all(sha(Path(p))==h for p,h in check.items())
    for folder in ['pair_scan','carbonyl_scan']:
        profile = read(ROOT/folder/'profile.json')
        assert all(sha(Path(p))==h for p,h in profile['sources'].items())
    orders = read(ROOT/'orders.json')
    ranked = read(ROOT/'ranking_evaluation.json')
    rank_summary = {}
    for method in ('original','two_contacts','fibronectin'):
        rows = [r for r in ranked if r['method']==method]
        assert len(rows)==9 and sum(r['pool'] for r in rows)==6000 and sum(r['n_strict'] for r in rows)==6
        for r in rows:
            group = orders['GRGDSP_'+str(r['seed'])][method]
            assert sorted(group['order'])==list(range(r['pool'])) and len(set(group['selected']))==4
        rank_summary[method] = dict(top1=sum(r['rank1']['strict'] for r in rows),
            top4_diverse=sum(r['selected_strict'] for r in rows),
            raw_top20=sum(k<=20 for r in rows for k in r['strict_ranks']),
            core_contacts_top4=sum(r['selected_core_contacts'] for r in rows))
    for start in read(REPEAT/'diagnostic_inputs.json'):
        grp = orders['GRGDSP_'+str(start['seed'])]['fibronectin']
        assert grp['selected'][0]==start['pool_index']
    modes = ['default','corrected','both_oxygens']
    audit, table = {}, []
    for kind in ['diagnostic','paired']:
        rows = read(ROOT/(kind+'_refinement.json')) + read(ROOT/('carbonyl_'+kind+'_refinement.json'))
        hash_sets = {}
        audit[kind] = {}
        for mode in modes:
            batch = [r for r in rows if r['mode']==mode]
            assert len(batch)==(3 if kind=='diagnostic' else 6)
            hash_sets[mode] = sorted(r['start_sha256'] for r in batch)
            tally = Counter()
            for r in batch:
                check_coordinates(r)
                e = r['endpoint']
                tally['positive_strict']+=int(e.get('strict_qualified',False))
                for key in ['qualified','metal_window','contact_window']:
                    tally[key]+=int(e[key])
                table.append(dict(set=kind,mode=mode,seed=r['seed'],sequence=r['sequence'],score=e['score'],
                    core=e.get('core'),arg=e.get('arg'),asp=e.get('asp'),acid_to_Mg=e['acid_to_Mg_A'],
                    near_O=':'.join(map(str,e['nearest_peptide_O'])),min_Mg_O=e['closest_O_A'],
                    n_O_under_2p6=e['n_peptide_O_under_2p6'],salt=e['Arg_to_Asp268_A'],qualified=e['qualified'],
                    strict=e.get('strict_qualified'),metal_window=e['metal_window'],contact_window=e['contact_window'],
                    path=e['pose']))
            if kind=='paired':
                for seed in sorted({r['seed'] for r in batch}):
                    pair = {r['sequence']:r['endpoint'] for r in batch if r['seed']==seed}
                    p, n = pair['GRGDSP'],pair['GRGESP']
                    tally['positive_lower']+=int(p['score']<n['score'])
                    tally['both_qualified_positive_lower']+=int(p['score']<n['score'] and p['qualified'] and n['qualified'])
                    tally['both_contact_window_positive_lower']+=int(p['score']<n['score'] and p['contact_window'] and n['contact_window'])
            audit[kind][mode]=dict(tally)
        assert hash_sets['default']==hash_sets['corrected']==hash_sets['both_oxygens']
    with (ROOT/'refinement_summary.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(table[0]))
        writer.writeheader()
        writer.writerows(table)
    data = dict(ranking=rank_summary,refinement=audit,shell=shell_context(),
                matched_start_rows_verified=len(table),all_three_diagnostic_indices_equal_template_rank1=True)
    dump(ROOT/'verification.json',data)
    print(rank_summary,audit,flush=True)


if __name__=='__main__':
    main()
