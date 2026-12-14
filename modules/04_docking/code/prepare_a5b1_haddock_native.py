"""Prepare an explicitly mapped, context-preserving bound-receptor benchmark.

Native peptide coordinates are written only as evaluation answers. Independent
RGDNP conformers are built from sequence and generic torsions, far from receptor.
No missing receptor residues are reconstructed or silently removed.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, PDBIO
from Bio.PDB.PICIO import read_PIC_seq
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model
from Bio.PDB.Chain import Chain
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def write_pdb(model, path):
    io = PDBIO()
    io.set_structure(model)
    io.save(str(path))


def residue_key(chain, residue):
    return f'{chain}:{residue.id[0].strip()}:{residue.id[1]}:{residue.id[2].strip()}'


def conformers(count, seed, shift):
    rng = np.random.default_rng(seed)
    accepted, rejected, attempts = [], [], 0
    templates = [(-60, -40), (-120, 130), (-75, 145)]
    while len(accepted) < count and attempts < 500:
        attempt = attempts
        attempts += 1
        structure = read_PIC_seq(SeqRecord(Seq('RGDNP'), id='generated_reference'), chain='B')
        chain = structure[0]['B']
        torsions = []
        for index, residue in enumerate(chain):
            phi, psi = templates[attempt % 3] if attempt < 3 else templates[int(rng.integers(3))]
            if attempt >= 3:
                phi, psi = phi+rng.normal(0, 15), psi+rng.normal(0, 15)
                if residue.resname == 'GLY' and rng.random() < .35:
                    phi, psi = 80+rng.normal(0, 15), rng.normal(0, 40)
            if residue.resname == 'PRO':
                phi = -60.0  # preserve generic proline ring closure
            if index:
                residue.internal_coord.set_angle('phi', float(phi))
                residue.internal_coord.set_angle('omg', 180.0)
            if index < 4:
                residue.internal_coord.set_angle('psi', float(psi))
            torsions.append({'residue': index+1, 'phi': float(phi) if index else None,
                             'psi': float(psi) if index < 4 else None, 'omega': 180.0 if index else None})
        chain.internal_to_atom_coordinates()
        atoms = list(chain.get_atoms())
        xyz = np.asarray([atom.coord for atom in atoms])
        distances = np.linalg.norm(xyz[:, None]-xyz[None, :], axis=2)
        np.fill_diagonal(distances, np.inf)
        residues = list(chain)
        links = [float(np.linalg.norm(a['C'].coord-b['N'].coord)) for a, b in zip(residues, residues[1:])]
        ring = float(np.linalg.norm(residues[-1]['CD'].coord-residues[-1]['N'].coord))
        volumes = [float(np.linalg.det(np.stack([r['N'].coord-r['CA'].coord, r['C'].coord-r['CA'].coord,
                                                r['CB'].coord-r['CA'].coord]))) for r in residues if 'CB' in r]
        valid = (np.isfinite(xyz).all() and distances.min() > .95 and all(1.2 < value < 1.5 for value in links)
                 and 1.25 < ring < 1.65 and (all(v > 0 for v in volumes) or all(v < 0 for v in volumes)))
        if not valid:
            rejected.append({'attempt': attempt, 'minimum_distance_A': float(distances.min()), 'proline_ring_A': ring})
            continue
        center = xyz.mean(0)
        for atom in atoms:
            atom.coord = atom.coord-center+shift
        model = Model(len(accepted))
        chain.detach_parent()
        model.add(chain)
        accepted.append((model, {'attempt': attempt, 'torsions': torsions, 'peptide_CN_A': links,
                                 'proline_ring_A': ring, 'chirality_volumes': volumes}))
    if len(accepted) != count:
        raise ValueError(f'Only {len(accepted)} valid independent conformers out of {attempts} attempts')
    return accepted, rejected


def prepare(reference, previous_manifest, output, copy_id, count=16, seed=20261114):
    output.mkdir(parents=True, exist_ok=False)
    context = json.loads(previous_manifest.read_text(encoding='utf-8'))
    if hashlib.sha256(reference.read_bytes()).hexdigest() != context['source_sha256']:
        raise ValueError('Native reference differs from the previously verified coordinates')
    source = MMCIFParser(QUIET=True).get_structure('native', reference)[0]
    chosen = next(row for row in context['copies'] if ''.join(row['receptor_chains']) == copy_id)
    receptor = Model(0)
    merged = Chain('A')
    receptor.add(merged)
    mapping, records, serial = {}, [], 0
    # Preserve polymer residue numbering within each subunit; non-proteins get
    # separate identifiers. Explicit mapping prevents homogenization collisions.
    next_hetero = 3000
    for cid in chosen['receptor_chains']+chosen['attached_context_chains']:
        for residue in source[cid]:
            if residue.resname in ('HOH', 'WAT'):
                continue
            native_key = residue_key(cid, residue)
            if residue.id[0] == ' ':
                offset = 0 if cid == chosen['receptor_chains'][0] else 1000
                number = residue.id[1]+offset
            else:
                next_hetero += 1
                number = next_hetero
            if any(r.id[1] == number for r in merged):
                raise ValueError('Residue numbering collision')
            # Bio.PDB.copy() deliberately detaches parents. deepcopy would
            # recursively duplicate the entire crystal structure per residue.
            new = residue.copy()
            new.detach_parent()
            new.id = (' ' if residue.id[0] == ' ' else residue.id[0], number, ' ')
            if new.resname in ('MG', 'CA'):
                element = new.resname
                new.resname = element+'2'
                atom = next(new.get_atoms())
                new.detach_child(atom.id)
                atom.id = atom.name = element+'+2'
                atom.fullname = f'{atom.name:<4}'
                new.add(atom)
            # Choose one observed alternative, retaining its original coordinate.
            for atom in list(new):
                if atom.is_disordered():
                    choices = list(atom.child_dict.values())
                    selected = max(choices, key=lambda a: ((a.occupancy or 0), a.altloc == 'A'))
                    new.detach_child(atom.id)
                    selected = selected.copy()
                    selected.set_altloc(' ')
                    new.add(selected)
            new.segid = 'A'
            merged.add(new)
            mapping[native_key] = number
            records.append({'native_key': native_key, 'native_chain': cid, 'native_number': residue.id[1],
                            'native_icode': residue.id[2], 'native_name': residue.resname, 'new_number': number,
                            'new_name': new.resname, 'polymer': residue.id[0] == ' ',
                            'atoms': {a.name: [float(v) for v in a.coord] for a in new}})
    write_pdb(receptor, output/'receptor.pdb')
    bonds = []
    for row in chosen['covalent_connections']:
        ends = []
        for p in [1, 2]:
            cid, number = row[f'ptnr{p}_auth_asym_id'], int(row[f'ptnr{p}_auth_seq_id'])
            matches = [r for r in records if r['native_chain'] == cid and r['native_number'] == number
                       and r['native_name'] == row[f'ptnr{p}_label_comp_id']]
            if len(matches) != 1:
                raise ValueError('Native glycosidic mapping is ambiguous')
            ends.append({'residue': matches[0]['new_number'], 'atom': row[f'ptnr{p}_label_atom_id']})
        bonds.append(ends)
    # Native peptide is kept in a distinct evaluation-only artifact.
    native_ligand = Model(0)
    chain = Chain('B')
    native_ligand.add(chain)
    for i, residue in enumerate(source[chosen['ligand_chain']], 1):
        if residue.id[0] != ' ':
            continue
        new = residue.copy()
        new.detach_parent()
        new.id = (' ', i, ' ')
        new.segid = 'B'
        chain.add(new)
    write_pdb(native_ligand, output/'native_peptide_EVALUATION_ONLY.pdb')
    protein_atoms = [a.coord for r in merged if r.id[0] == ' ' for a in r]
    xyz = np.asarray(protein_atoms)
    shift = np.array([xyz[:, 0].max()+80, xyz[:, 1].mean(), xyz[:, 2].mean()])
    models, rejected = conformers(count, seed, shift)
    ensemble = Structure('independent_conformers')
    for model, metadata in models:
        ensemble.add(model)
    write_pdb(ensemble, output/'peptide_ensemble.pdb')
    # Site-only prior derived from resolved protein contacts; no peptide atom
    # positions or atom-pair distances are supplied as docking restraints.
    native_xyz = np.asarray([a.coord for a in chain.get_atoms()])
    active = []
    native_contacts = []
    for row in records:
        if not row['polymer']:
            continue
        rxyz = np.asarray(list(row['atoms'].values()))
        if np.linalg.norm(rxyz[:, None]-native_xyz[None, :], axis=2).min() <= 5:
            active.append(row['new_number'])
            native_contacts.append(row['native_key'])
    with (output/'site_prior.tbl').open('w', encoding='ascii') as handle:
        for number in active:
            handle.write(f'assign (segid A and resid {number}) (segid B and resid 1:5) 2.0 2.0 0.0\n')
    # Keep experimentally observed receptor components together if refinement is
    # later enabled. These restraints contain receptor atoms only.
    constraints = []
    ca_records = [(r, np.asarray(r['atoms']['CA'])) for r in records if r['polymer'] and 'CA' in r['atoms']]
    for index, (row, coord) in enumerate(ca_records):
        for offset in [1, 20, 100]:
            if index+offset < len(ca_records):
                other, other_coord = ca_records[index+offset]
                constraints.append((row['new_number'], 'CA', other['new_number'], 'CA', float(np.linalg.norm(coord-other_coord)), .1))
    for row in records:
        if row['new_name'] not in ('CA2', 'MG2'):
            continue
        atom, coord = next(iter(row['atoms'].items()))
        nearest = sorted((float(np.linalg.norm(np.asarray(x)-coord)), p['new_number'], name)
                         for p in records if p['polymer'] for name, x in p['atoms'].items() if name.startswith(('O', 'N')))
        for distance, number, name in nearest[:4]:
            constraints.append((row['new_number'], atom, number, name, distance, .1))
    with (output/'receptor_internal.tbl').open('w', encoding='ascii') as handle:
        for a, aname, b, bname, distance, tolerance in constraints:
            handle.write(f'assign (segid A and resid {a} and name "{aname}") (segid A and resid {b} and name "{bname}") {distance:.4f} {tolerance:.3f} {tolerance:.3f}\n')
    report = {'source_sha256': context['source_sha256'], 'native_copy': chosen,
              'receptor_residues': records, 'glycosidic_bonds': bonds,
              'ligand_sequence': 'RGDNP', 'native_resolved_ligand_sequence': chosen['resolved_ligand_sequence'],
              'generated_conformers': [m for _, m in models], 'rejected_conformers': rejected,
              'generator_seed': seed, 'native_ligand_coordinates_used_to_generate_conformers': False,
              'initial_shift': shift.tolist(), 'site_prior_receptor_residues': active,
              'native_contact_keys': native_contacts, 'internal_restraints': len(constraints),
              'chemistry_assumptions': ['Ligand full RGDNP, standard L residues, trans peptide bonds, charged N/C termini.',
                                        'Unresolved ligand atoms are generated coordinates, not experimental atoms.',
                                        'Receptor neutral termini/breaks per HADDOCK default; missing receptor residues not built.',
                                        'Native Fab omitted; bound receptor conformation retained; this is not an activation-state model.']}
    (output/'input_manifest.json').write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'copy': copy_id, 'residues': len(records), 'conformers': len(models),
                      'glycosidic_links': len(bonds), 'site_residues': len(active)}))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reference', type=Path, required=True)
    p.add_argument('--previous-manifest', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--copy', choices=['CD', 'AB'], required=True)
    args = p.parse_args()
    prepare(args.reference, args.previous_manifest, args.output, args.copy)
