"""Export resolved native coordinate references, preserving source connectivity.

These are NOT parameterized docking/MD inputs. Missing residues, hydrogens,
charges, terminal chemistry and missing glycans are deliberately not invented.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil

import numpy as np
from Bio.PDB import MMCIFParser, PDBIO, PDBParser, Select
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1


def export_reference(source, root):
    root.mkdir(parents=True, exist_ok=False)
    raw = MMCIF2Dict(str(source))
    model = MMCIFParser(QUIET=True).get_structure('native', source)[0]
    rows = []
    fields = [key for key in raw if key.startswith('_struct_conn.')]
    for index, connection in enumerate(raw['_struct_conn.conn_type_id']):
        if connection == 'covale':
            rows.append({key.split('.', 1)[1]: raw[key][index] for key in fields})
    graph = {}
    for row in rows:
        if row['ptnr1_symmetry'] != '1_555' or row['ptnr2_symmetry'] != '1_555':
            continue
        a, b = row['ptnr1_auth_asym_id'], row['ptnr2_auth_asym_id']
        graph.setdefault(a, set()).add(b)
        graph.setdefault(b, set()).add(a)
    shutil.copyfile(source, root/'3VI4_original.cif')
    copies = []
    for ligand, receptors in [('G', ['C', 'D']), ('I', ['A', 'B'])]:
        selected = set(receptors)
        while True:
            attached = set().union(*(graph.get(chain, set()) for chain in selected))
            expanded = selected | attached
            if selected == expanded:
                break
            selected = expanded
        if ligand in selected or selected.intersection({'E', 'F', 'H', 'L'}):
            raise ValueError('Unexpected peptide/Fab in receptor glycan connectivity component')
        stem = f'3VI4_{"".join(receptors)}_ligand{ligand}'
        io = PDBIO()
        io.set_structure(model)

        class Selection(Select):
            def __init__(self, chain_ids):
                self.chain_ids = chain_ids

            def accept_chain(self, chain):
                return chain.id in self.chain_ids

            def accept_residue(self, residue):
                return residue.resname not in ('HOH', 'WAT')

        receptor_path = root/f'{stem}_receptor_resolved_context.pdb'
        ligand_path = root/f'{stem}_resolved_peptide_core.pdb'
        io.save(str(receptor_path), Selection(selected))
        io.save(str(ligand_path), Selection({ligand}))
        maximum_shift = 0.0
        for path in [receptor_path, ligand_path]:
            saved = PDBParser(QUIET=True).get_structure('saved', path)[0]
            for chain in saved:
                for residue in chain:
                    for atom in residue:
                        original = model[chain.id][residue.id][atom.id]
                        maximum_shift = max(maximum_shift, float(np.linalg.norm(atom.coord-original.coord)))
        if maximum_shift > 0.002:
            raise ValueError('Export changed source coordinates')
        sequence = ''.join(seq1(res.resname) for res in model[ligand] if res.id[0] == ' ')
        metals = [{'chain': chain.id, 'number': res.id[1], 'name': res.resname}
                  for chain in model if chain.id in selected for res in chain if res.resname in ('MG', 'CA')]
        if {metal['name'] for metal in metals} != {'MG', 'CA'}:
            raise ValueError('Native resolved magnesium or calcium is missing from a receptor copy')
        copies.append({'receptor_chains': receptors, 'attached_context_chains': sorted(selected-set(receptors)),
                       'ligand_chain': ligand, 'resolved_ligand_sequence': sequence,
                       'deposited_ligand_sequence': 'RGDNP', 'metals_preserved': metals,
                       'maximum_coordinate_shift_A': maximum_shift,
                       'receptor_file': receptor_path.name, 'ligand_file': ligand_path.name,
                       'covalent_connections': [row for row in rows if row['ptnr1_auth_asym_id'] in selected and row['ptnr2_auth_asym_id'] in selected]})
    report = {'source_sha256': hashlib.sha256(source.read_bytes()).hexdigest(), 'copies': copies,
              'purpose': 'Native coordinate references for assessing a future context-preserving method.',
              'limitations': ['Not parameterized for docking or molecular dynamics.',
                             'PDB exports omit connectivity records; use the original CIF and this manifest for bonds.',
                             'No missing residues, peptide termini, hydrogens, charges or glycans have been reconstructed.',
                             'Fab is excluded from the receptor export but the bound receptor conformation is retained.',
                             'Only the resolved RGD/RGDN core exists; do not claim complete RGDNP coordinates.',
                             'Native pose coordinates are reference answers, not independent docking predictions.',
                             'No affinity, activation or Gal-3 mimicry is established.']}
    (root/'reference_context_manifest.json').write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf-8')
    print(json.dumps({'copies_exported': len(copies), 'metals_preserved_per_copy': [len(row['metals_preserved']) for row in copies],
                      'resolved_sequences': [row['resolved_ligand_sequence'] for row in copies]}, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    export_reference(args.reference, args.output)


if __name__ == '__main__':
    main()
