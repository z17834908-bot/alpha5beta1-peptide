"""Matched two-water intervention on frozen receptor and peptide starting coordinates."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from Bio.PDB import MMCIFParser
from scipy.spatial import cKDTree

from check_7nxd_metal_pair import ROOT as PREVIOUS, PRIMARY, REPEAT, evaluation, metric, pilot, read, sha, dump, freeze, oxygen_geometry

ROOT = PRIMARY.parent/'a5b1-7nxd-hydration-validation-20261119'
SPEC = pilot.ex.REPO/'config/7nxd_hydration_validation.json'
DRY_PSF = pilot.PSF
DRY_TEMPLATE = PREVIOUS/'both_oxygens/refine.inp'


def hydrated_psf(path, n):
    blocks = DRY_PSF.read_text().split('loop_')
    additions = {'atom': [],'bond': [],'angle': [],'explicit_nonbonded_exclusion.iblo': [],
                 'group_linked_list.first_atom_id': []}
    for i in range(2):
        o = n+3*i+1
        for j,(name,kind,q,mass) in enumerate([('O','OT',-0.834,15.9994),('H1','HT',0.417,1.008),('H2','HT',0.417,1.008)]):
            additions['atom'].append(f"{o+j} 'A' '{3901+i}' 'HOH' '{name}' '{kind}' {q} {mass}")
        additions['bond'].extend([f'{o} {o+1}',f'{o} {o+2}'])
        additions['angle'].append(f'{o+1} {o} {o+2}')
        additions['group_linked_list.first_atom_id'].append(str(o-1))
    for key, extra in additions.items():
        idx, = [i for i,block in enumerate(blocks) if block.lstrip().splitlines()[0].startswith('_cns_mtf_'+key+'.')
                or block.lstrip().splitlines()[0]=='_cns_mtf_'+key]
        rows = blocks[idx].splitlines(keepends=True)
        end, = [j for j,line in enumerate(rows) if line.startswith('-1')]
        if key.endswith('iblo'):
            extra = [rows[end-1].strip()]*6
        rows[end:end] = [line+'\n' for line in extra]
        blocks[idx] = ''.join(rows)
    freeze(path,'loop_'.join(blocks))


def prepare():
    ROOT.mkdir(exist_ok=True)
    freeze(ROOT/'protocol.json',SPEC.read_text())
    pilot.verify_bundle()
    rec,_,_ = evaluation.read_receptor()
    mg = rec[3007,'MG+2']
    audit = read(PRIMARY/'summary.json')['alignment']
    ref = MMCIFParser(QUIET=True).get_structure('source',audit['file'])[0]
    waters = [ref['B'][('W',i,' ')]['O'].coord for i in [605,606]]
    metal = min((a for a in ref.get_atoms() if a.element=='MG'),key=lambda a:np.linalg.norm(a.coord-waters[0]))
    rot = np.array(audit['rotation'])
    oxy = (np.array(waters)-metal.coord)@rot+mg
    tree = cKDTree([v for k,v in rec.items() if not k[1].startswith('H') and k!=(3007,'MG+2')])
    lines = []
    n = len(pilot.atom_lines(pilot.RECEPTOR))
    for j,o in enumerate(oxy):
        normal = (o-mg)/np.linalg.norm(o-mg)
        tang = np.cross(normal,np.eye(3)[np.argmin(abs(normal))])
        tang /= np.linalg.norm(tang)
        angle = np.deg2rad(104.52/2)
        best = None
        for phase in np.linspace(0,np.pi,72,endpoint=False):
            v = tang*np.cos(phase)+np.cross(normal,tang)*np.sin(phase)
            hs = np.array([o+.9572*(normal*np.cos(angle)+sign*v*np.sin(angle)) for sign in [-1,1]])
            clearance = tree.query(hs)[0].min()
            if best is None or clearance>best[0]:
                best = (clearance,hs)
        assert tree.query(o)[0]>2.0
        for k,(atom,xyz) in enumerate(zip(['O','H1','H2'],[o,*best[1]])):
            line = f'ATOM  {n+3*j+k+1:5d} {atom:>4s} HOH A{3901+j:4d}    '+''.join(f'{v:8.3f}' for v in xyz)
            lines.append((line+'  1.00  0.00').ljust(72)+'A   '+atom[0].rjust(2))
    hydrated_psf(ROOT/'wet_receptor.psf',n)
    freeze(ROOT/'waters.pdb','\n'.join(lines)+'\n')
    dump(ROOT/'water_sources.json',dict(source=audit['file'],sha256=sha(Path(audit['file'])),
         water_author_ids=[605,606],distance_Mg=np.linalg.norm(oxy-mg,axis=1).tolist(),
         water_to_protein_heavy=tree.query(oxy)[0].tolist(),water_to_water=float(np.linalg.norm(oxy[0]-oxy[1])),
         receptor_sha256=sha(pilot.RECEPTOR), dry_psf_sha256=sha(DRY_PSF),
         wet_psf_sha256=sha(ROOT/'wet_receptor.psf'),water_pdb_sha256=sha(ROOT/'waters.pdb')))


def wet_start(p,folder):
    lines = pilot.atom_lines(Path(p['path']))
    first = next(i for i,l in enumerate(lines) if l[21]=='B')
    out = folder/(p['job']+'.pdb')
    folder.mkdir(exist_ok=True,parents=True)
    freeze(out,'\n'.join(lines[:first]+pilot.atom_lines(ROOT/'waters.pdb')+lines[first:])+'\nEND\n')
    return dict(p,path=str(out),sha256=sha(out),dry_sha256=p['sha256'])


def development():
    prepare()
    saved = read(PREVIOUS/'carbonyl_paired_refinement.json')+read(PREVIOUS/'carbonyl_diagnostic_refinement.json')
    starts = read(PREVIOUS/'paired_starts.json')+read(REPEAT/'diagnostic_inputs.json')
    unique = {p['sha256']:p for p in starts}
    assert len(unique)==8
    pilot.ROOT = ROOT/'wet_free'
    pilot.ROOT.mkdir(exist_ok=True)
    freeze(pilot.ROOT/'refine.inp',DRY_TEMPLATE.read_text())
    pilot.PSF = ROOT/'wet_receptor.psf'
    prepared = [wet_start(p,ROOT/'wet_starts') for p in unique.values()]
    with ThreadPoolExecutor(max_workers=3) as workers:
        jobs = list(workers.map(pilot.refine,prepared))
    rec,keys,tree=evaluation.read_receptor()
    ref=metric.reference()
    out=[]
    for p,row in zip(prepared,jobs):
        old = next(x['endpoint'] for x in saved if x['start_sha256']==p['dry_sha256'])
        pos = p['seq']=='GRGDSP'
        end = metric.endpoint(row,ref,rec,keys,tree) if pos else evaluation.measure(row,np.array([ref[k] for k in metric.CORE]),rec,keys,tree)
        oxygen = oxygen_geometry(Path(row['output']),rec,('OD1','OD2') if pos else ('OE1','OE2'))
        mol = pilot.atom_lines(Path(row['output']))
        peptide = pilot.coordinates([l for l in mol if l[21]=='B' and not l[12:16].strip().startswith('H')])
        wat = pilot.coordinates([l for l in mol if l[21]=='A' and l[17:20]=='HOH' and l[12:16].strip()=='O'])
        assert len(wat)==2
        clearance = float(cKDTree(peptide).query(wat)[0].min())
        end.update(oxygen,water_gap=clearance)
        end['contact_window'] = bool(end['qualified'] and clearance>=1.6 and oxygen['n_peptide_O_under_2p6']==1
             and oxygen['acid_is_nearest'] and 1.9<=end['acid_to_Mg_A']<=2.3 and 2.6<=end['Arg_to_Asp268_A']<=4)
        out.append(dict(seq=p['seq'],seed=p['seed'],dry_sha256=p['dry_sha256'],wet_start=p['path'],dry=old,wet=end))
    dump(ROOT/'development.json',out)
    print([(x['seq'],x['seed'],x['wet'].get('strict_qualified'),x['wet']['contact_window']) for x in out],flush=True)


if __name__=='__main__':
    development()
