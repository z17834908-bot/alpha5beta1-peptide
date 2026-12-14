"""Freeze and audit an explicitly RGD-mechanism-guided reference prototype.

This is not a universal peptide score or Gal-3 binding-site model. No candidate
is processed. The installed force field is left untouched; named restraints
make the prior information explicit and reproducible.
"""
import argparse
import json
from pathlib import Path
import re
import shutil

import numpy as np
from Bio.PDB import MMCIFParser
from Bio.SeqUtils import seq1
from audit_a5b1_haddock_native import atoms
from audit_a5b1_restraint_metal import Engine, effective_distance, markers, noe_block, sha, dump


PROFILE = 'rgd_mechanism_v1'


def quote_ion_names(text):
    return re.sub(r'\bname\s+(CA\+2|MG\+2)\b',r'name "\1"',text)


def assert_no_empty_selections(log):
    if 'One of the two selections has no atoms' in log:
        raise ValueError('CNS silently skipped a distance restraint with an empty atom selection')


def regional_air(residue_ids):
    # One regional relation; individual patch residues are alternatives rather
    # than eighteen simultaneous compulsory interface partners.
    selection = ' or\n '.join(f'resid {r}' for r in residue_ids)
    return f'assign (segid A and (\n {selection})) (segid B and resid 1:5) 2.0 2.0 0.0\n'


def mechanisms():
    # SUM upper bounds are effective distances, not literal nearest distances.
    return ('assign (segid A and resid 227 and (name OD1 or name OD2))\n'
            ' (segid B and resid 1 and (name NE or name NH1 or name NH2)) 3.5 3.5 0.0\n'
            'assign (segid A and resid 3010 and name "MG+2")\n'
            ' (segid B and resid 3 and (name OD1 or name OD2)) 2.4 2.4 0.0\n')


def metal_lower_bounds(ligand_atoms):
    # Large upper bound has no practical effect here; the lower margin encodes
    # a 1.8 A lower bound on EACH oxygen, without a SUM/multiplicity loophole.
    oxygen_keys = [k for k,a in ligand_atoms.items() if k[0]=='B' and a.element=='O']
    if len(oxygen_keys)!=9:
        raise ValueError('Expected the nine oxygens in the declared full RGDNP chemistry')
    return ''.join('assign (segid A and resid 3010 and name "MG+2")\n'
                   f' (segid B and resid {k[1]} and name {k[2]}) 1000.0 998.2 0.0\n' for k in oxygen_keys)


def geometry_metrics(a):
    mg = a['A',3010,'MG+2'].coord
    asp = [a['B',3,n].coord for n in ('OD1','OD2')]
    all_o = [(k,float(np.linalg.norm(v.coord-mg))) for k,v in a.items() if k[0]=='B' and v.element=='O']
    salt = min(float(np.linalg.norm(a['A',227,n].coord-a['B',1,m].coord))
               for n in ('OD1','OD2') for m in ('NE','NH1','NH2'))
    return {'Asp_Mg_nearest_A':min(float(np.linalg.norm(x-mg)) for x in asp),
            'nearest_oxygen_key':min(all_o,key=lambda t:t[1])[0],
            'nearest_oxygen_A':min(t[1] for t in all_o),'Arg_alpha5Asp_nearest_A':salt,
            'original_broad_Asp_contact_window_recovered':1.6<=min(float(np.linalg.norm(x-mg)) for x in asp)<=3.0,
            'no_metal_oxygen_severe_overlap':min(t[1] for t in all_o)>=1.6}


def independent_reference(path, residue_ids):
    model = MMCIFParser(QUIET=True).get_structure('independent',path)[0]
    ligand_chain = next(c for c in model if ''.join(seq1(r.resname) for r in c if r.id[0]==' ')=='RGD')
    residues = [r for r in ligand_chain if r.id[0]==' ']
    arg,gly,asp = residues
    metals = [a for a in model.get_atoms() if a.element=='MG']
    magnesium = min(metals,key=lambda a:min(float(np.linalg.norm(a.coord-asp[n].coord)) for n in ('OD1','OD2')))
    oxygen_distances = [float(np.linalg.norm(a.coord-magnesium.coord)) for r in residues for a in r if a.element=='O']
    patch = [a.coord for chain,offset in [('A',0),('B',1000)] for r in model[chain] if r.id[0]==' ' and r.id[1]+offset in residue_ids for a in r if a.element!='H']
    ligand = [a.coord for r in residues for a in r if a.element!='H']
    receptor_d = model['A'][227]
    if receptor_d.resname!='ASP':
        raise ValueError('Independent alpha5 receptor residue mapping failed')
    arg_eff = effective_distance([receptor_d[n].coord for n in ('OD1','OD2')],
                                 [arg[n].coord for n in ('NE','NH1','NH2')])
    asp_eff = effective_distance([magnesium.coord],[asp[n].coord for n in ('OD1','OD2')])
    patch_eff = effective_distance(patch,ligand)
    return {'PDB':'4WK0','source_sha256':sha(path),'ligand_auth_chain':ligand_chain.id,
            'resolved_sequence':'RGD','resolved_residue_ids':[r.id[1] for r in residues],
            'magnesium_auth_key':[magnesium.parent.parent.id,magnesium.parent.id[1],magnesium.name],
            'regional_heavy_core_effective_A':patch_eff,'Arg_anchor_effective_A':arg_eff,
            'Asp_Mg_effective_A':asp_eff,'Asp_Mg_nearest_A':min(float(np.linalg.norm(asp[n].coord-magnesium.coord)) for n in ('OD1','OD2')),
            'minimum_resolved_ligand_oxygen_Mg_A':min(oxygen_distances),
            'heavy_core_geometric_control_passed':patch_eff<=2 and arg_eff<=3.5 and asp_eff<=2.4 and min(oxygen_distances)>=1.8,
            'full_atom_CNS_energy_test_or_redocking_performed':False,
            'limitations':['Only resolved RGD checked; not complete deposited GRGDSP.',
                           'Different four-domain construct and recorded mutation; not the full target receptor.',
                           'This is an additional geometric control, not independent docking validation.']}


def main(workspace, root):
    source = workspace/'peptide_runs/a5b1-haddock-native-20261114/inputs_CD_v2'
    old_audit = workspace/'peptide_runs/a5b1-restraint-metal-audit-20261114-v5'
    if (root/'protocol.json').exists():
        raise ValueError('Refusing to overwrite a frozen rebuild protocol')
    root.mkdir(parents=True,exist_ok=True)
    protocol = {'id':PROFILE,'purpose':'RGD-specific mechanism-guided prototype; no candidate ranking',
                'created_after_prior_failed_calibrations':True,'parameter_search':False,
                'regional_AIRs':1,'regional_SUM_upper_A':2.0,'Arg_anchor_SUM_upper_A':3.5,
                'Asp_Mg_SUM_upper_A':2.4,'individual_oxygen_Mg_lower_guidance_A':1.8,
                'oxygen_lower_bound_force_constant':1000,'force_constant_is_exploratory':True,
                'installed_force_field_modified':False,'literal_Mg_distance_gate_A':[1.6,3.0],
                'structural_gate':'Unchanged 2.5A core RMSD, contact recall>=0.5, no <1.6A overlap, context and full chemistry intact',
                'prior_information':['Known RGD site region from earlier native contact list; grouped as alternatives.',
                                     'Arg side chain toward alpha5 Asp227; Asp side chain toward MIDAS Mg.',
                                     'Broad analyst-chosen tolerances and lower-distance guard; not fitted force-field parameters.'],
                'native_peptide_atom_coordinates_supplied_to_docking':False,
                'static_controls':['3VI4 CD full diagnostic reference','eight frozen failed flexref poses','translated reference','artificial isolated oxygen overlap'],
                'additional_geometric_control':'4WK0 resolved RGD, downloaded before parameter freeze but no distances inspected',
                'new_sampling_if_static_controls_pass':{'seed917':64,'top_score_selected_flexref':4,
                   'seed48271_only_if_first_joint_gate_passes':64,'maximum_new_rigidbody_models':128,'maximum_new_flexible_models':8,
                   'ncores':4,'minutes_per_job':30,'reuse_original_topology':True},
                'stop_rule':'Stop if static controls fail; after first CD pair of stages, stop if joint pose+coordination gate has zero pass.',
                'input_syntax_correction':'Quote charged ion atom names; reject any empty NOE selection. Initial static attempt caught empty ion selections before any sampling.',
                'far_translation_control_A':80,
                'candidate_count_retained':9,'new_candidate_runs':0,'Gal3_function_validated':False,
                'sources':['https://pmc.ncbi.nlm.nih.gov/articles/PMC3317794/',
                           'https://www.rcsb.org/structure/4WK0',
                           'https://www.bonvinlab.org/software/bpg/restraints/',
                           'https://www.nature.com/articles/s41467-025-62320-w']}
    dump(root/'protocol.json',protocol)
    inputs = root/'inputs_CD_rgd_mechanism_v1'
    inputs.mkdir()
    for p in source.iterdir():
        if p.is_file():
            shutil.copyfile(p,inputs/p.name)
    internal = (inputs/'receptor_internal.tbl').read_text()
    (inputs/'receptor_internal.tbl').write_text(quote_ion_names(internal))
    residue_ids = [int(re.search(r'resid (\d+)',line)[1]) for line in (source/'site_prior.tbl').read_text().splitlines()]
    regional = regional_air(residue_ids)
    mech = mechanisms()
    guards = metal_lower_bounds(atoms(old_audit/'native_completion_1.pdb'))
    (inputs/'site_prior.tbl').write_text(regional+mech)
    (inputs/'regional_only.tbl').write_text(regional)
    (inputs/'metal_lower_bounds.tbl').write_text(guards)
    (inputs/'rules_profile.json').write_text(json.dumps(protocol,indent=2)+'\n')
    # CNS must see ASCII paths. Mirror only required static diagnostic inputs.
    import tempfile
    scratch = Path(tempfile.mkdtemp(prefix='a5b1_rebuilt_static_'))
    archive = root/'static_cns'
    archive.mkdir()
    engine = Engine(scratch,archive)
    for name in ('receptor.psf','ligand.psf','patch_start.pdb'):
        shutil.copyfile(old_audit/'cns'/name,scratch/name)
        shutil.copyfile(scratch/name,archive/name)
    models = [('native_reference',old_audit/'native_completion_1.pdb')]
    frozen = json.loads((old_audit/'static_results.json').read_text())
    models += [(r['name'],Path(r['source'])) for r in frozen if not r['reference_completion']]
    reference_lines = (old_audit/'native_completion_1.pdb').read_text().splitlines(True)
    for name,kind in [('translated_reference','translate'),('synthetic_oxygen_overlap','overlap')]:
        target = scratch/(name+'.pdb')
        native = atoms(old_audit/'native_completion_1.pdb')
        mg = native['A',3010,'MG+2'].coord
        lines=[]
        for line in reference_lines:
            if line.startswith(('ATOM','HETATM')) and line[21]=='B':
                if kind=='translate':
                    xyz = [float(line[s:s+8])+(80 if s==30 else 0) for s in (30,38,46)]
                    line = line[:30]+''.join(f'{v:8.3f}' for v in xyz)+line[54:]
                elif int(line[22:26])==4 and line[12:16].strip()=='OD1':
                    xyz = mg+np.array([1.4,0,0])
                    line = line[:30]+''.join(f'{v:8.3f}' for v in xyz)+line[54:]
            lines.append(line)
        target.write_text(''.join(lines))
        models.append((name,target))
    rows=[]
    for name,path in models:
        pose = name+'.pdb'
        if path!=scratch/pose:
            shutil.copyfile(path,scratch/pose)
        shutil.copyfile(scratch/pose,archive/pose)
        code = engine.header(pose)+noe_block(regional,'REGION')+noe_block(mech,'ANCHORS')+noe_block(guards,'GUARDS',1000)
        log = engine.run(name,code)
        assert_no_empty_selections(log)
        v = markers(log)
        rows.append({'name':name,'source':str(path),'source_sha256':sha(path),
                     'region_energy':v['REGION'][0],'RGD_anchor_energy':v['ANCHORS'][0],
                     'oxygen_lower_bound_energy':v['GUARDS'][0],
                     'geometry':geometry_metrics(atoms(scratch/pose))})
    heldout = independent_reference(root/'4WK0.cif',residue_ids)
    dump(root/'independent_4WK0_geometry.json',heldout)
    checks = {'reference_region_unpenalized':rows[0]['region_energy']==0,
              'reference_mechanism_anchors_unpenalized':rows[0]['RGD_anchor_energy']==0,
              'reference_oxygen_guard_unpenalized':rows[0]['oxygen_lower_bound_energy']==0,
              'all_eight_failed_poses_violate_RGD_anchor':all(r['RGD_anchor_energy']>0 for r in rows[1:9]),
              'translated_pose_is_not_a_false_positive':rows[-2]['RGD_anchor_energy']>0 and rows[-2]['region_energy']>0,
              'artificial_oxygen_overlap_detected':rows[-1]['oxygen_lower_bound_energy']>0,
              'independent_resolved_geometry_compatible':heldout['heavy_core_geometric_control_passed']}
    dump(root/'static_controls.json',{'checks':checks,'passed':all(checks.values()),'models':rows,
                                     'native_coordinate_diagnostics_are_not_redocking_success':True})
    dump(root/'preparation_provenance.json',{'script_sha256':sha(Path(__file__)),'source_inputs':str(source),
         'input_hashes':{p.name:sha(p) for p in inputs.iterdir() if p.is_file()},
         'heldout_download_url':'https://files.rcsb.org/download/4WK0.cif','heldout_sha256':sha(root/'4WK0.cif'),
         'static_calls':engine.calls})
    print(json.dumps({'checks':checks,'static_passed':all(checks.values()),'independent_geometry':heldout},indent=2))
    if not all(checks.values()):
        raise ValueError('Frozen static control failed; no new sampling permitted')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workspace',type=Path,required=True)
    p.add_argument('--root',type=Path,required=True)
    args=p.parse_args()
    main(args.workspace,args.root)
