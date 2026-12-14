"""Measure the default CNS Mg/oxygen pair, then test one radial correction."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import shutil
import tempfile

import numpy as np

import evaluate_7nxd_joint_sampling as metric
from a5b1_7nxd_joint_sampling import ROOT as PRIMARY, pilot, dump, evaluation, read, sha
from audit_a5b1_restraint_metal import Engine, interaction, markers

ROOT = PRIMARY.parent / 'a5b1-7nxd-rerank-metal-check-20261119'
SPEC = pilot.ex.REPO / 'config/7nxd_rerank_metal_check.json'
CARBONYL_SPEC = pilot.ex.REPO / 'config/7nxd_metal_carbonyl_followup.json'
REPEAT = PRIMARY / 'replication'
DISTANCES = [1.35, 1.40, 1.45, 1.50, 1.55, 1.60, 1.80, 1.95, 2.0,
             2.06, 2.08, 2.10, 2.15, 2.20, 2.30, 2.50, 2.80]


def freeze(path, content):
    if path.exists():
        if path.read_text() != content:
            raise ValueError(f'Frozen file differs: {path}')
    else:
        path.write_text(content)


def pair_scan(engine, mode, mg, override, blocks):
    program = engine.header('start.pdb', patch=False) + override
    for atom, distances in blocks:
        sel = f'segid B and resid 4 and name {atom}'
        for i, r in enumerate(distances):
            for axis, value in zip('xyz', mg + [r, 0., 0.]):
                program += f'do ({axis}={value:.8f}) ({sel})\n'
            program += interaction('segid A and resid 3007', sel, f'{atom}_{i}')
    data = markers(engine.run(mode, program))
    return {atom: [dict(r=r, vdw=data[f'{atom}_{i}'][0], elec=data[f'{atom}_{i}'][1],
                        total=sum(data[f'{atom}_{i}'])) for i, r in enumerate(distances)]
            for atom, distances in blocks}


def coefficients(rows, target=2.08):
    radius = np.array([x['r'] for x in rows])
    design = np.column_stack([radius**-12, -radius**-6])
    vdw = [x['vdw'] for x in rows]
    (initial_a, b), *_ = np.linalg.lstsq(design, vdw, rcond=None)
    assert max(abs(design @ [initial_a, b] - vdw)) < 0.01
    electro = {v['r']: v['elec'] for v in rows}
    slope = (electro[2.10] - electro[2.06]) / 0.04
    a = (slope + 6*b/target**7)*target**13/12
    return initial_a, a, b, design


def calibrate(carbonyl=False):
    ROOT.mkdir(exist_ok=True)
    freeze(ROOT/'protocol.json', SPEC.read_text())
    folder = ROOT/('carbonyl_scan' if carbonyl else 'pair_scan')
    folder.mkdir(exist_ok=True)
    if carbonyl:
        freeze(folder/'protocol.json', CARBONYL_SPEC.read_text())
    atom, atom_type, control = ('O','O','OD1') if carbonyl else ('OD1','OC','O')
    prior = read(ROOT/'pair_scan/profile.json')['override'] if carbonyl else ''
    blocks = [(atom, DISTANCES), (control, [2.08])]
    p = read(REPEAT/'diagnostic_inputs.json')[0]
    rec, _, _ = evaluation.read_receptor()
    sources = [pilot.PSF, Path(p['psf']), Path(p['path']), PRIMARY/'refine.inp', SPEC]
    with tempfile.TemporaryDirectory(dir=pilot.SCRATCH) as work:
        engine = Engine(Path(work), folder)
        for source, name in zip(sources[:3], ['receptor.psf', 'ligand.psf', 'start.pdb']):
            shutil.copyfile(source, Path(work)/name)
        sources.extend(engine.package/'cns/toppar'/name for name in ['ion.param', 'protein-allhdg5-4.param'])
        sources.extend([Path(pilot.ex.cns_exec), Path(__file__)])
        if carbonyl:
            sources.extend([CARBONYL_SPEC, ROOT/'pair_scan/profile.json'])
        default = pair_scan(engine, 'default', rec[3007, 'MG+2'], prior, blocks)
        rows = default[atom]
        initial_a, a, b, design = coefficients(rows)
        override = prior + f'parameter nbfix MG+2 {atom_type} {a:.7f} {b:.7f} {a:.7f} {b:.7f} end\n'
        corrected = pair_scan(engine, 'corrected', rec[3007, 'MG+2'], override, blocks)
    assert default[control] == corrected[control]
    assert [x['elec'] for x in rows] == [x['elec'] for x in corrected[atom]]
    assert np.allclose(design @ [a, b], [x['vdw'] for x in corrected[atom]], atol=0.03, rtol=1e-4)
    minima = {k: min(v[atom], key=lambda x: x['total'])['r']
              for k,v in [('default', default), ('corrected', corrected)]}
    assert abs(minima['corrected']-2.08) <= 0.05
    variants = [('both_oxygens', override)] if carbonyl else [('default', ''), ('corrected', override)]
    for mode, extra in variants:
        directory = ROOT/mode
        directory.mkdir(exist_ok=True)
        template = (PRIMARY/'refine.inp').read_text()
        anchor = '@MODULE:read_param.cns\n'
        assert template.count(anchor)==1
        freeze(directory/'refine.inp', template.replace(anchor, anchor+extra))
    dump(folder/'profile.json', dict(default=default, corrected=corrected, minima_A=minima,
         A_default=initial_a, A_corrected=a, B=b, override=override, sources={str(p):sha(p) for p in sources}))
    print('CNS pair potential minima:', minima, flush=True)


def oxygen_geometry(path, rec, acidic_names):
    lines = [l for l in pilot.atom_lines(path) if l[21]=='B' and l[12:16].strip().startswith('O')]
    names = [(int(l[22:26]), l[12:16].strip()) for l in lines]
    distances = np.linalg.norm(pilot.coordinates(lines)-rec[3007,'MG+2'], axis=1)
    i = int(np.argmin(distances))
    return dict(nearest_peptide_O=list(names[i]), acid_is_nearest=names[i][0]==4 and names[i][1] in acidic_names,
                n_peptide_O_under_2p6=int((distances<2.6).sum()), closest_O_A=float(distances[i]))


def refine_set(kind, carbonyl=False):
    starts = read(REPEAT/'diagnostic_inputs.json' if kind=='diagnostic' else ROOT/'paired_starts.json')
    rec, keys, tree = evaluation.read_receptor()
    ref = metric.reference()
    core = np.stack([ref[k] for k in metric.CORE])
    results = []
    for mode in (['both_oxygens'] if carbonyl else ['default','corrected']):
        pilot.ROOT = ROOT/mode
        def run(p):
            if kind=='diagnostic' and mode=='default':
                prior = next(r for r in read(REPEAT/'paired_refinement.json')
                             if r['seed']==p['seed'] and r['mode']=='free')
                old = Path(prior['metrics']['pose']).parent/'result.json'
                row = read(old)
                assert row['sha256']==p['sha256'] and sha(Path(row['output']))==row['output_sha256']
            else:
                row = pilot.refine(p)
            positive = p['seq']=='GRGDSP'
            end = (metric.endpoint(row,ref,rec,keys,tree) if positive else evaluation.measure(row, core, rec, keys, tree))
            # The negative has no corresponding experimental RGE complex for RMSD evaluation.
            if not positive:
                for key in ('core_backbone_RMSD_A','initial_core_RMSD_A','joint_geometry'):
                    end.pop(key)
            oxygen = oxygen_geometry(Path(row['output']), rec, ('OD1','OD2') if positive else ('OE1','OE2'))
            metal_ok = oxygen['acid_is_nearest'] and oxygen['n_peptide_O_under_2p6']==1 and 1.9<=end['acid_to_Mg_A']<=2.3
            end.update(oxygen, metal_window=metal_ok, contact_window=metal_ok and 2.6<=end['Arg_to_Asp268_A']<=4)
            return dict(mode=mode, seed=p['seed'], sequence=p['seq'], start_sha256=p['sha256'],
                        output_sha256=row['output_sha256'], endpoint=end)
        with ThreadPoolExecutor(max_workers=3) as pool:
            results.extend(pool.map(run, starts))
    prefix = 'carbonyl_' if carbonyl else ''
    dump(ROOT/(prefix+kind+'_refinement.json'), results)
    print([(x['mode'],x['seed'],x['sequence'],round(x['endpoint']['acid_to_Mg_A'],2),
            x['endpoint'].get('strict_qualified')) for x in results], flush=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('action', choices=['calibrate','diagnostic','paired'])
    parser.add_argument('--carbonyl', action='store_true', help='Run the separately specified carbonyl follow-up')
    args = parser.parse_args()
    if args.action=='calibrate':
        calibrate(args.carbonyl)
    else:
        refine_set(args.action, args.carbonyl)
