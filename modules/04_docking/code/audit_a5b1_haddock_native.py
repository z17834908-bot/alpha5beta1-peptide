"""Audit native context independently of HADDOCK exit status or docking score."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
from Bio.PDB import PDBIO, PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict


def atoms(path):
    structure = PDBParser(QUIET=True).get_structure('x', path)
    return {(a.parent.parent.id, a.parent.id[1], a.name): a for a in structure.get_atoms()}


def fit(moving, target):
    moving, target = np.asarray(moving), np.asarray(target)
    mc, tc = moving.mean(0), target.mean(0)
    u, _, vt = np.linalg.svd((moving-mc).T @ (target-tc))
    correction = np.eye(3)
    correction[-1, -1] = np.linalg.det(u @ vt)
    rotation = u @ correction @ vt
    translation = tc-mc @ rotation
    rmsd = float(np.sqrt(np.mean(np.sum((moving @ rotation+translation-target)**2, axis=1))))
    return rotation, translation, rmsd


def bond(a, b):
    return tuple(sorted((a, b)))


def ligand_geometry_audit(path):
    structure = PDBParser(QUIET=True).get_structure('pose',path)
    residues = list(structure[0]['B'])
    expected = ['ARG','GLY','ASP','ASN','PRO']
    names = ['N CA C O CB CG CD NE CZ NH1 NH2','N CA C O',
             'N CA C O CB CG OD1 OD2','N CA C O CB CG OD1 ND2','N CA C O OXT CB CG CD']
    checks = {'full_sequence_and_numbering':[(r.id[1],r.resname) for r in residues]==list(enumerate(expected,1))}
    checks['all_full_ligand_heavy_atoms'] = checks['full_sequence_and_numbering'] and all(
        all(name in r for name in required.split()) for r,required in zip(residues,names))
    if checks['all_full_ligand_heavy_atoms']:
        heavy = np.asarray([a.coord for r in residues for a in r if a.element not in ('H','D')])
        distance = np.linalg.norm(heavy[:,None]-heavy[None,:],axis=2)
        np.fill_diagonal(distance,np.inf)
        cn = [float(np.linalg.norm(a['C'].coord-b['N'].coord)) for a,b in zip(residues,residues[1:])]
        ring = float(np.linalg.norm(residues[-1]['CD'].coord-residues[-1]['N'].coord))
        volumes = [float(np.linalg.det(np.stack([r['N'].coord-r['CA'].coord,r['C'].coord-r['CA'].coord,
                                                r['CB'].coord-r['CA'].coord]))) for r in residues if 'CB' in r]
        checks.update({'finite_coordinates':bool(np.isfinite(heavy).all()),
                       'peptide_CN_geometry':all(1.2<d<1.5 for d in cn),
                       'proline_ring_closed':1.25<ring<1.65,
                       'L_amino_acid_chirality':all(v>0 for v in volumes),
                       'no_heavy_atom_overlap_below_0_95A':bool(distance.min()>.95)})
    return {'file':path.name,'checks':checks,'passed':all(checks.values())}


def restore_observed_receptor(inputs, topology):
    """Restore observed RECEPTOR atoms; never read native peptide coordinates.

    Newly generated atoms follow a per-residue least-squares transform before
    observed atoms are restored exactly. No force-field or topology is edited.
    """
    manifest = json.loads((inputs/'input_manifest.json').read_text())
    path = topology/'receptor_haddock.pdb'
    backup = topology/'receptor_before_context_restore.pdb.original'
    if backup.exists():
        raise ValueError('Refusing a second context restoration')
    backup.write_bytes(path.read_bytes())
    structure = PDBParser(QUIET=True).get_structure('x', path)
    residues = {r.id[1]: r for r in structure.get_residues()}
    changed, generated = 0, 0
    for row in manifest['receptor_residues']:
        residue = residues[row['new_number']]
        common = [name for name in row['atoms'] if name in residue]
        if len(common) != len(row['atoms']):
            raise ValueError('Cannot restore a deleted observed atom')
        moving = np.asarray([residue[name].coord for name in common])
        target = np.asarray([row['atoms'][name] for name in common])
        if len(common) >= 3:
            rotation, translation, _ = fit(moving, target)
        else:
            rotation, translation = np.eye(3), target.mean(0)-moving.mean(0)
        for atom in residue:
            if atom.name in row['atoms']:
                atom.coord = np.asarray(row['atoms'][atom.name])
                changed += 1
            else:
                atom.coord = atom.coord @ rotation+translation
                generated += 1
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(path))
    return {'observed_receptor_atoms_restored': changed, 'generated_atoms_transformed': generated,
            'native_ligand_coordinates_used': False, 'topology_or_parameters_modified': False,
            'generated_atoms_are_modeled_not_experimental': True}


def topology_audit(inputs, topology):
    manifest = json.loads((inputs/'input_manifest.json').read_text())
    observed = {( 'A', r['new_number'], name): np.asarray(xyz)
                for r in manifest['receptor_residues'] for name, xyz in r['atoms'].items()}
    output = atoms(topology/'receptor_haddock.pdb')
    missing = [k for k in observed if k not in output]
    psf = MMCIF2Dict(topology/'receptor_haddock.psf')
    columns = ['id', 'segment_id', 'residue_id', 'atom_name', 'residue_name', 'charge']
    entries = [dict(zip(columns, row)) for row in zip(*(psf['_cns_mtf_atom.'+c] for c in columns))]
    # CNS terminates each mmCIF loop with a -1 sentinel row.
    id_map = {r['id']: (r['segment_id'], int(r['residue_id']), r['atom_name'])
              for r in entries if r['residue_id'].strip()}
    edge_ids = [(a,b) for a,b in zip(psf['_cns_mtf_bond.id[1]'], psf['_cns_mtf_bond.id[2]'])
                if (a,b) != ('-1','-1')]
    if any(a not in id_map or b not in id_map for a,b in edge_ids):
        raise ValueError('Bond to an unmapped CNS dummy atom')
    edges = {bond(id_map[a], id_map[b]) for a, b in edge_ids}
    expected_glyco = {bond(*[('A', e['residue'], e['atom']) for e in ends]) for ends in manifest['glycosidic_bonds']}
    sugar_ids = {r['new_number'] for r in manifest['receptor_residues'] if r['new_name'] in ('NAG','BMA','MAN')}
    glyco_edges = {e for e in edges if e[0][1] != e[1][1] and (e[0][1] in sugar_ids or e[1][1] in sugar_ids)}
    expected_peptide = set()
    proteins = [r for r in manifest['receptor_residues'] if r['polymer']]
    for a, b in zip(proteins, proteins[1:]):
        if a['native_chain'] == b['native_chain'] and 'C' in a['atoms'] and 'N' in b['atoms']:
            if np.linalg.norm(np.asarray(a['atoms']['C'])-b['atoms']['N']) < 1.8:
                expected_peptide.add(bond(('A',a['new_number'],'C'), ('A',b['new_number'],'N')))
    actual_peptide = {e for e in edges if e[0][1] != e[1][1] and {e[0][2],e[1][2]} == {'C','N'}}
    cysteines = [r for r in proteins if 'SG' in r['atoms']]
    expected_ss = {bond(('A',a['new_number'],'SG'),('A',b['new_number'],'SG'))
                   for i,a in enumerate(cysteines) for b in cysteines[i+1:]
                   if np.linalg.norm(np.asarray(a['atoms']['SG'])-b['atoms']['SG']) < 2.2}
    actual_ss = {e for e in edges if e[0][2] == e[1][2] == 'SG' and e[0][1] != e[1][1]}
    ions = [r for r in entries if r['residue_name'] in ('CA2','MG2')]
    ligand = np.asarray([a.coord for a in atoms(inputs/'native_peptide_EVALUATION_ONLY.pdb').values()])
    local_keys = [k for k in observed if k[2] == 'CA' and k in output
                  and np.linalg.norm(observed[k]-ligand, axis=1).min() <= 12]
    rotation, translation, local_rmsd = fit([output[k].coord for k in local_keys], [observed[k] for k in local_keys])
    metal_shift = [float(np.linalg.norm(output[k].coord @ rotation+translation-observed[k]))
                   for k in observed if k[2] in ('CA+2','MG+2') and k in output]
    extra = [k for k,a in output.items() if k not in observed and a.element not in ('H','D')]
    peptide_reports = []
    for peptide_path in sorted(topology.glob('peptide*_haddock.pdb')):
        model = PDBParser(QUIET=True).get_structure('peptide',peptide_path)
        residues = list(model.get_residues())
        ppsf = MMCIF2Dict(peptide_path.with_suffix('.psf'))
        pcharge = sum(float(charge) for rid,charge in zip(ppsf['_cns_mtf_atom.residue_id'],ppsf['_cns_mtf_atom.charge']) if rid.strip())
        cn = [float(np.linalg.norm(a['C'].coord-b['N'].coord)) for a,b in zip(residues,residues[1:])]
        pchecks = {'sequence': [r.resname for r in residues]==['ARG','GLY','ASP','ASN','PRO'],
                   'charged_N_terminus': all(name in residues[0] for name in ('N','HT1','HT2','HT3')),
                   'charged_C_terminus': all(name in residues[-1] for name in ('C','O','OXT')),
                   'peptide_CN_geometry': len(cn)==4 and all(1.2<d<1.5 for d in cn),
                   'finite_coordinates': all(np.isfinite(a.coord).all() for a in model.get_atoms())}
        peptide_reports.append({'file':peptide_path.name,'checks':pchecks,'total_force_field_partial_charge':pcharge,
                                'peptide_CN_A':cn,'passed':all(pchecks.values())})
    checks = {'all_native_heavy_atoms_present': not missing,
              'ion_count_and_charge': Counter(r['residue_name'] for r in ions) == {'CA2':5,'MG2':1}
                                      and all(float(r['charge']) == 2 for r in ions),
              'glycosidic_edges_exact': expected_glyco == glyco_edges,
              'polymer_edges_exact': expected_peptide == actual_peptide,
              'disulfide_edges_match_observed_geometry': expected_ss == actual_ss,
              'local_receptor_CA_rmsd_le_1A': local_rmsd <= 1,
              'metal_displacement_le_0_5A': len(metal_shift)==6 and max(metal_shift) <= .5,
              'independent_full_ligands_present_and_valid': bool(peptide_reports) and all(r['passed'] for r in peptide_reports),
              'coordinates_finite': all(np.isfinite(a.coord).all() for a in output.values())}
    return {'checks': checks, 'passed': all(checks.values()), 'missing_atoms': missing,
            'added_heavy_atoms': extra, 'expected_glycosidic_edges': len(expected_glyco),
            'missing_glycosidic_edges': sorted(expected_glyco-glyco_edges),
            'extra_glycosidic_edges': sorted(glyco_edges-expected_glyco),
            'missing_peptide_edges': sorted(expected_peptide-actual_peptide),
            'extra_peptide_edges': sorted(actual_peptide-expected_peptide),
            'expected_disulfides': len(expected_ss), 'actual_disulfides': len(actual_ss),
            'local_CA_count': len(local_keys), 'local_CA_rmsd_A': local_rmsd,
            'metal_displacements_A': metal_shift,
            'peptide_topology_reports':peptide_reports,
            'largest_native_atom_displacement_A': max(float(np.linalg.norm(output[k].coord-observed[k])) for k in observed if k in output)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs', type=Path, required=True)
    p.add_argument('--topology', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    result = topology_audit(args.inputs, args.topology)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('added_heavy_atoms',)},indent=2))


if __name__ == '__main__':
    main()
