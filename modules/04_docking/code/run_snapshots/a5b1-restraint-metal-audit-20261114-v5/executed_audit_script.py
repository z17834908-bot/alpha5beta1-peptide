"""Static CNS diagnostics, never a docking validation or candidate ranking.

Reuse archived PSFs/parameters. Native RGDN heavy atoms are pinned while only
unobserved ligand atoms are completed. Static energies are decomposed on frozen
coordinates; no existing docking/annealing job is restarted.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time

import numpy as np
import haddock
from haddock.core.defaults import cns_exec
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from audit_a5b1_haddock_native import atoms, fit, ligand_geometry_audit


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def dump(p, value):
    p.write_text(json.dumps(value, indent=2, ensure_ascii=False)+'\n', encoding='utf-8')


def effective_distance(a, b):
    distances = np.linalg.norm(np.asarray(a)[:, None]-np.asarray(b)[None, :], axis=2)
    if not np.isfinite(distances).all() or distances.min() <= 0:
        raise ValueError('Nonfinite or coincident AIR atom coordinates')
    return float(np.sum(distances**-6)**(-1/6))


def psf_atoms(path):
    d = MMCIF2Dict(path)
    cols = ['id', 'segment_id', 'residue_id', 'atom_name', 'residue_name', 'charge', 'chemical_type']
    rows = [dict(zip(cols, row)) for row in zip(*(d['_cns_mtf_atom.'+c] for c in cols))]
    return [r for r in rows if r['residue_id'].strip()]


def pdb_lines(path):
    return [line for line in path.read_text().splitlines() if line.startswith(('ATOM  ', 'HETATM'))]


def moved_line(line, xyz):
    return line[:30]+''.join(f'{v:8.3f}' for v in xyz)+line[54:]


def complete_seed(template, native, receptor, output):
    """Per-residue hydrogen placement; Pro follows the preceding ASN frame.

    This is only an initial guess. CNS fixes every resolved atom and optimizes
    the unknown atoms, without AIRs or inter-chain forces in completion.
    """
    t, n = atoms(template), atoms(native)
    transforms = {}
    for resid in range(1, 5):
        keys = [k for k in n if k[1] == resid]
        transforms[resid] = fit([t[k].coord for k in keys], [n[k].coord for k in keys])[:2]
    transforms[5] = fit([t['B', 4, name].coord for name in ('N', 'CA', 'C')],
                        [n['B', 4, name].coord for name in ('N', 'CA', 'C')])[:2]
    lines = pdb_lines(receptor)
    for line in pdb_lines(template):
        key = ('B', int(line[22:26]), line[12:16].strip())
        rotation, translation = transforms[key[1]]
        xyz = n[key].coord if key in n else t[key].coord @ rotation+translation
        lines.append(moved_line(line, xyz))
    output.write_text('\n'.join(lines)+'\nEND\n')


class Engine:
    def __init__(self, scratch, archive):
        self.scratch, self.archive = scratch, archive
        package = Path(haddock.__file__).parent
        self.env = dict(os.environ, TOPPAR=str(package/'cns/toppar'),
                        MODULE=str(package/'modules/refinement/flexref/cns'), MODDIR='.', OMP_NUM_THREADS='1')
        self.package = package
        self.calls = []

    def run(self, name, code):
        (self.scratch/(name+'.inp')).write_text(code+'\nstop\n')
        begin = time.monotonic()
        p = subprocess.run([str(cns_exec)], input=code+'\nstop\n', text=True, capture_output=True,
                           cwd=self.scratch, env=self.env, timeout=90)
        (self.archive/(name+'.inp')).write_text(code+'\nstop\n')
        (self.archive/(name+'.out.gz')).write_bytes(gzip.compress(p.stdout.encode()))
        (self.archive/(name+'.err')).write_text(p.stderr)
        self.calls.append({'name':name, 'seconds':time.monotonic()-begin, 'returncode':p.returncode})
        if p.returncode or re.search(r'%\S+-(?:ERR|ERROR)|%CNSsolve-ERR', p.stdout) or 'Program stopped at:' not in p.stdout:
            raise RuntimeError('CNS diagnostic failed: '+name+'; inspect archived output')
        return p.stdout

    def header(self, pose, patch=True):
        return ('structure @@receptor.psf end\nstructure @@ligand.psf end\n'
                'evaluate ($ligand_param_fname="")\n@MODULE:read_param.cns\n'
                'parameter nbonds eps=1.0 rdie shift switch end end\n'
                + ('coor @@patch_start.pdb\n@MODULE:covalions.cns\n' if patch else '')
                + f'coor @@{pose}\n')


def interaction(left, right, label):
    return ('igroup interaction (not all) (not all) end\n'
            f'igroup interaction ({left}) ({right}) weight * 1 end\nend\n'
            'flags exclude * include vdw elec end\nenergy end\n'
            f'display AUDIT_{label} $vdw $elec\n')


def noe_block(table, label, scale=50):
    return (f'noe reset nrestraints=12000000 ceiling=1000 class ambi\n{table}\n'
            'averaging * sum potential * soft scale * '+str(scale)+'\n'
            'sqconstant * 1.0 sqexponent * 2 soexponent * 1 rswitch * 0.5\n'
            'sqoffset * 0.0 asymptote * 0.1 msoexponent * 1 masymptote * -0.1 mrswitch * 0.5 end\n'
            'flags exclude * include noe end\nenergy end\n'
            f'display AUDIT_{label} $noe\nprint threshold=0.0 noe\n')


def markers(log):
    return {m[1]:[float(x) for x in m[2].split()] for m in
            re.finditer(r'^AUDIT_(\w+)\s+([^\n]+)$', log, re.M)}


def energy_header(path):
    text = path.read_text()
    e = re.search(r'^REMARK energies:\s*(.+)$', text, re.M)
    values = [float(x) for x in e[1].split(',')]
    return {'score':float(re.search(r'REMARK HADDOCK score:\s*(\S+)', text)[1]),
            'vdw':values[5], 'elec':values[6], 'air':values[7],
            'desolv':float(re.search(r'REMARK Desolvation energy:\s*(\S+)', text)[1]),
            'bsa':float(re.search(r'REMARK buried surface area:\s*(\S+)', text)[1])}


def main(args):
    args.output.mkdir(parents=True, exist_ok=False)
    archive = args.output/'cns'
    archive.mkdir()
    scratch = Path(tempfile.mkdtemp(prefix='a5b1_static_audit_'))
    begin = time.monotonic()
    engine = Engine(scratch, archive)
    job = args.flexible/'CD_site_seed917_flexref'
    topo = job/'run/0_topoaa'
    inputs = args.native/'inputs_CD_v2'
    source_map = {'receptor.psf':topo/'receptor_haddock.psf',
                  'ligand.psf':topo/'peptide_ensemble_1_haddock.psf',
                  'receptor.pdb':topo/'receptor_haddock.pdb',
                  'patch_start.pdb':job/'run/1_rigidbody/rigidbody_37.pdb',
                  'site_prior.tbl':inputs/'site_prior.tbl',
                  'receptor_internal.tbl':inputs/'receptor_internal.tbl',
                  'native_core.pdb':inputs/'native_peptide_EVALUATION_ONLY.pdb'}
    for name, path in source_map.items():
        shutil.copyfile(path, scratch/name)
        shutil.copyfile(path, archive/name)
    provenance = {name:{'source':str(path), 'sha256':sha(path)} for name,path in source_map.items()}
    site = (scratch/'site_prior.tbl').read_text().strip().splitlines()
    residue_ids = [int(re.search(r'resid (\d+)', line)[1]) for line in site]
    ligand_topology = psf_atoms(scratch/'ligand.psf')
    dump(args.output/'protocol.json', {'diagnostic_only':True, 'native_answer_used':True,
         'new_docking_or_annealing_runs':0, 'new_candidate_runs':0, 'candidate_rank_updated':False,
         'native_completion_templates':[1,2,3], 'completion_fixed':'all receptor atoms and 31 resolved ligand heavy atoms',
         'completion_forces':'ligand internal bonded and nonbonded only; no AIR or receptor-ligand energy',
         'score_coordinates':'frozen after completion or archived outputs',
         'same_archived_PSF_and_package_parameters':True, 'scale_ambi':50, 'w_air':0.1,
         'reference_completions_do_not_exhaust_missing_Pro_uncertainty':True, 'scratch':str(scratch)})
    poses = []
    native_atoms = atoms(scratch/'native_core.pdb')
    fixed = 'segid A or (\n'+' or\n'.join(f'(segid B and resid {k[1]} and name {k[2]})' for k in native_atoms)+')'
    for i in (1,2,3):
        template = topo/f'peptide_ensemble_{i}_haddock.pdb'
        complete_seed(template,scratch/'native_core.pdb',scratch/'receptor.pdb',scratch/'completion_seed.pdb')
        shutil.copyfile(scratch/'completion_seed.pdb',archive/f'completion_seed_{i}.pdb')
        name = f'native_completion_{i}'
        code = engine.header('completion_seed.pdb',patch=False)
        code += ('igroup interaction (not all) (not all) end\n'
                 'igroup interaction (segid B) (segid B) weight * 1 end\nend\n'
                 'flags exclude * include bond angle dihe impr vdw elec end\n'
                 f'fix select=({fixed}) end\nminimize powell nstep=1000 drop=0.001 nprint=100 end\n'
                 'fix select=(not all) end\n'+f'write coordinates format=pdbo output={name}.pdb end\n')
        p = scratch/(name+'.pdb')
        if args.completion_from:
            shutil.copyfile(args.completion_from/p.name,p)
            for old in (args.completion_from/'cns').glob(name+'.*'):
                shutil.copyfile(old,archive/old.name)
        else:
            engine.run(name,code)
        shutil.copyfile(p,args.output/p.name)
        geometry = ligand_geometry_audit(p)
        actual = atoms(p)
        fixed_error = max(float(np.linalg.norm(actual[k].coord-a.coord)) for k,a in native_atoms.items())
        if not geometry['passed'] or fixed_error>0.001:
            dump(args.output/(name+'_geometry.json'),{'geometry':geometry,'core_max_error_A':fixed_error})
            raise ValueError('Native completion geometry failed: '+name)
        poses.append({'name':name,'file':p,'reference_completion':True,'geometry':geometry,'core_max_error_A':fixed_error})
    for folder in sorted(args.flexible.glob('CD_site_seed*_flexref')):
        for p in sorted((folder/'run/3_flexref').glob('flexref_*.pdb')):
            name = folder.name+'_'+p.stem
            shutil.copyfile(p,scratch/(name+'.pdb'))
            poses.append({'name':name,'file':scratch/(name+'.pdb'),'reference_completion':False,
                          'source':str(p), 'source_sha256':sha(p), 'original':energy_header(p)})
    results = []
    groups = {'INTER':('segid A','segid B'), 'MG_ALL':('segid A and resid 3010','segid B'),
              'MG_ASP':('segid A and resid 3010','segid B and resid 3'),
              'MG_ASN':('segid A and resid 3010','segid B and resid 4'),
              'MG_CTERM':('segid A and resid 3010','segid B and resid 5 and (name O or name OXT)'),
              'OTHER_METALS':('segid A and resname CA2','segid B'),
              'NO_METALS':('segid A and not (resname CA2 or resname MG2)','segid B')}
    for pose in poses:
        code = engine.header(pose['file'].name)
        # Match the original runtime ion patches and automatic receptor restraints
        # on each archived start, before loading its final coordinates.
        patch_start = 'patch_start.pdb'
        if not pose['reference_completion']:
            original_file = Path(pose['source'])
            input_text = original_file.with_suffix('.inp').read_text()
            start_rel = re.search(r'(?m)^coor @@([^\n]+)',input_text)[1].strip()
            patch_start = pose['name']+'_start.pdb'
            shutil.copyfile((original_file.parent/start_rel).resolve(),scratch/patch_start)
            shutil.copyfile(scratch/patch_start,archive/patch_start)
        code = code.replace('coor @@patch_start.pdb',f'coor @@{patch_start}')
        code += (f'coor @@{patch_start}\n'
                 'eval ($ambig_fname="site_prior.tbl")\neval ($unambig_fname="receptor_internal.tbl")\n'
                 'eval ($hbond_fname="")\neval ($count=1)\neval ($Data.randremoval=false)\n'
                 '@MODULE:read_noes.cns\n@MODULE:restrain-ions.cns\n'
                 f'coor @@{pose["file"].name}\nnoe scale * 50 rswitch * 0.5 mrswitch * 0.5 asymptote * 0.1 masymptote * -0.1 end\n'
                 'flags exclude * include noe end\nenergy end\ndisplay AUDIT_FULL_AIR $noe\n')
        for label,(left,right) in groups.items():
            code += interaction(left,right,label)
        code += noe_block('\n'.join(site),'SITE')
        for rid,table in zip(residue_ids,site):
            code += noe_block(table,'SITE_'+str(rid))
        log = engine.run(pose['name']+'_static',code)
        values = markers(log)
        a = atoms(pose['file'])
        ligand = [x.coord for k,x in a.items() if k[0]=='B']
        rows = []
        for rid in residue_ids:
            xyz = [x.coord for k,x in a.items() if k[0]=='A' and k[1]==rid]
            d = effective_distance(xyz,ligand)
            rows.append({'receptor_resid':rid,'receptor_atom_count':len(xyz),'ligand_atom_count':len(ligand),
                         'SUM_rminus6_A':d,'upper_violation_A':max(0,d-2),'CNS_energy_scale50':values['SITE_'+str(rid)][0]})
        oxygens = sorted([{'resid':k[1],'atom':k[2], 'distance_A':float(np.linalg.norm(x.coord-a['A',3010,'MG+2'].coord))}
                          for k,x in a.items() if k[0]=='B' and x.element=='O'], key=lambda r:r['distance_A'])
        original = pose.get('original')
        checks = {'site_energy_equals_sum_of_individual_AIRs':abs(values['SITE'][0]-sum(r['CNS_energy_scale50'] for r in rows))<0.02,
                  'inter_equals_metal_and_nonmetal_sum':bool(np.max(np.abs(np.array(values['INTER'])-
                         np.sum([values[g] for g in ('MG_ALL','OTHER_METALS','NO_METALS')],axis=0)))<0.03)}
        if original:
            # PDB coordinates are rounded to 0.001 A; allow small static energy differences.
            checks['static_inter_matches_archived_vdw_elec_within_2kcal'] = all(abs(values['INTER'][i]-original[k])<2 for i,k in enumerate(('vdw','elec')))
            original['score_reconstructed'] = original['vdw']+original['elec']+original['desolv']+0.1*original['air']-0.01*original['bsa']
            checks['archived_score_formula_matches'] = abs(original['score_reconstructed']-original['score'])<0.02
            checks['static_full_AIR_matches_archived_within_1kcal'] = abs(values['FULL_AIR'][0]-original['air'])<1
        row = {k:v for k,v in pose.items() if k!='file'}
        row.update({'energies':values,'AIRs':rows,'AIR_violations_above_zero':sum(r['upper_violation_A']>1e-5 for r in rows),
                    'Mg_oxygen_distances':oxygens,'checks':checks})
        results.append(row)
        print(json.dumps({'name':pose['name'],'violations':row['AIR_violations_above_zero'],
                          'site_energy':values['SITE'][0], 'checks':checks}),flush=True)
    dump(args.output/'static_results.json',results)
    # Isolated pair potentials: vary distance only, retaining actual PSF types
    # and charges. These are force-field diagnostics, not binding energies.
    code = engine.header(poses[0]['file'].name)
    distances = [1.3,1.4,1.5,1.55,1.6,1.7,1.8,1.91,2.0,2.1,2.2,2.4,2.8,3.0,4.0]
    mg = atoms(poses[0]['file'])['A',3010,'MG+2'].coord
    pairs = [(3,'OD1'),(4,'OD1'),(5,'O'),(5,'OXT')]
    for rid, atom in pairs:
        sel = f'segid B and resid {rid} and name {atom}'
        for i,d in enumerate(distances):
            code += f'do (x={float(mg[0])+d:.8f}) ({sel})\ndo (y={float(mg[1]):.8f}) ({sel})\ndo (z={float(mg[2]):.8f}) ({sel})\n'
            code += interaction('segid A and resid 3010',sel,f'PAIR_{rid}_{atom}_{i}')
    pair_values = markers(engine.run('isolated_Mg_oxygen_profile',code))
    profile = [{'resid':rid,'atom':atom,'distance_A':d,'vdw':pair_values[f'PAIR_{rid}_{atom}_{i}'][0],
                'elec':pair_values[f'PAIR_{rid}_{atom}_{i}'][1],
                'sum':sum(pair_values[f'PAIR_{rid}_{atom}_{i}'])}
               for rid,atom in pairs for i,d in enumerate(distances)]
    dump(args.output/'isolated_Mg_oxygen_profile.json',profile)
    # Freeze original run-time ion patch identity; saved PSFs omit these runtime patches.
    runtime = []
    for p in sorted(args.flexible.glob('*/run/3_flexref/*.out.gz')):
        text = gzip.decompress(p.read_bytes()).decode()
        runtime.append({'source':str(p),'sha256':sha(p),
                        'ion_bonds':[s for s in text.splitlines() if s.startswith('COVALION:')]})
    dump(args.output/'runtime_ion_patches.json',runtime)
    dump(args.output/'ligand_charge_table.json',ligand_topology)
    source_files = [engine.package/'modules/refinement/flexref/cns'/n for n in
                    ('read_noes.cns','read_param.cns','restrain-ions.cns','covalions.cns','scale_inter_final.cns')]
    source_files += [engine.package/'cns/toppar'/n for n in ('ion.param','protein-allhdg5-4.param')]
    for p in source_files:
        shutil.copyfile(p,archive/p.name)
    dump(args.output/'provenance.json',{'inputs':provenance,'package_sources':{str(p):sha(p) for p in source_files},
         'script_sha256':sha(Path(__file__)),'CNS_executable':str(cns_exec),'CNS_sha256':sha(Path(cns_exec)),
         'calls':engine.calls,'elapsed_seconds':time.monotonic()-begin})
    with (args.output/'AIR_table.csv').open('w',newline='') as handle:
        writer = csv.DictWriter(handle,fieldnames=['pose',*results[0]['AIRs'][0]])
        writer.writeheader()
        for r in results:
            writer.writerows({'pose':r['name'],**s} for s in r['AIRs'])
    dump(args.output/'audit_summary.json',{'all_numeric_checks_passed':all(all(r['checks'].values()) for r in results),
         'reference_completions':3,'archived_flexible_poses':8,'new_docking_or_annealing_runs':0,
         'new_candidate_runs':0,'retained_candidates':9,'candidate_rank_updated':False,
         'diagnostic_native_completion_not_a_docking_success':True})


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--native',type=Path,required=True)
    p.add_argument('--flexible',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--completion-from',type=Path,help='Reuse previously completed, geometry-audited native diagnostic models')
    main(p.parse_args())
