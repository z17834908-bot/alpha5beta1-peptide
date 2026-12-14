"""Submit only public controls to the upstream PeptiVerse Space."""

import json
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import perf_counter
from urllib.request import Request, urlopen

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors


OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
TARGETS = ROOT / 'α5β1_PepMLM_重要代码_20261112/shared/inputs_20261106/sequences'
SPACE = 'https://chatterjeelab-peptiverse.hf.space'
METADATA = 'https://huggingface.co/api/spaces/ChatterjeeLab/PeptiVerse'
PEPTIDES = [
    ('P2_capped', 'IRTPKISKPIKFELSG', True, True),
    ('P5_capped', 'GVCTDGR', True, True),
    ('P2_free', 'IRTPKISKPIKFELSG', False, False),
    ('P5_free', 'GVCTDGR', False, False),
    ('AV3', 'RYYRITY', True, False),
    ('AV3.3', 'RYYRATY', True, False),
    ('nAV2', 'YYRITYGETGGN', False, False),
    ('array_L01', 'GDSPASSKPISI', False, False),
    ('array_L02', 'ITANSFTVHWIA', False, False),
    ('array_L03', 'SIELTNLLVRYS', False, False),
    ('array_L04', 'TNLLVRYSPVKN', False, False),
    ('array_L05', 'TTVRYYRITYGE', False, False),
    ('array_L06', 'VALNGREESPLL', False, False),
    ('array_L07', 'YYRITYGETGGN', False, False),
]


def peptide_input(spec):
    label, sequence, acetyl, amide = spec
    molecule = Chem.RWMol(Chem.MolFromSequence(sequence))
    atoms = {(atom.GetPDBResidueInfo().GetResidueNumber(),
              atom.GetPDBResidueInfo().GetName().strip()): atom.GetIdx()
             for atom in molecule.GetAtoms()}
    if acetyl:
        carbonyl = molecule.AddAtom(Chem.Atom('C'))
        oxygen = molecule.AddAtom(Chem.Atom('O'))
        methyl = molecule.AddAtom(Chem.Atom('C'))
        molecule.AddBond(atoms[1, 'N'], carbonyl, Chem.BondType.SINGLE)
        molecule.AddBond(carbonyl, oxygen, Chem.BondType.DOUBLE)
        molecule.AddBond(carbonyl, methyl, Chem.BondType.SINGLE)
    if amide:
        molecule.ReplaceAtom(atoms[len(sequence), 'OXT'], Chem.Atom('N'))
    Chem.SanitizeMol(molecule)
    smiles = Chem.MolToSmiles(molecule, isomericSmiles=True)
    assert Chem.MolFromSmiles(smiles) is not None
    assert len(Chem.FindMolChiralCenters(molecule, includeUnassigned=True)) >= len(sequence) - sequence.count('G')
    return {'id': label, 'sequence': sequence, 'n_acetyl': acetyl, 'c_amide': amide,
            'smiles': smiles, 'formula': rdMolDescriptors.CalcMolFormula(molecule)}


def get_response(url, payload=None, timeout=20):
    request = Request(url, headers={'User-Agent': 'a5b1-public-control-calibration/1.0'})
    if payload is not None:
        request.data = json.dumps(payload).encode()
        request.add_header('Content-Type', 'application/json')
    with urlopen(request, timeout=timeout) as response:
        return response.read().decode()


def run_batch(key, target, unique_smiles):
    start = perf_counter()
    data = ['\n'.join(unique_smiles), 'SMILES', target, False, 7.0, *([False] * 8), True]
    job = json.loads(get_response(f'{SPACE}/gradio_api/call/lambda', {'data': data}))
    events = get_response(f'{SPACE}/gradio_api/call/lambda/{job["event_id"]}', timeout=150)
    (OUT / f'{key}_raw_events.txt').write_text(events, encoding='utf-8')
    match = re.search(r'^event: complete\ndata: (.+)$', events, re.MULTILINE)
    if not match:
        raise RuntimeError(f'{key} returned no completed result')
    table, message = json.loads(match[1])
    return {'elapsed_seconds': round(perf_counter() - start, 2), 'table': table, 'message': message}


def main():
    records = [peptide_input(spec) for spec in PEPTIDES]
    unique_smiles = list(dict.fromkeys(record['smiles'] for record in records))
    targets = {key: ''.join((TARGETS / f'{key}.fasta').read_text().splitlines()[1:])
               for key in ('a5_ecto', 'b1_ecto')}
    assert [len(sequence) for sequence in targets.values()] == [954, 708]
    space = json.loads(get_response(METADATA))
    inputs = {'space_revision': space['sha'], 'targets': targets, 'records': records,
              'unique_smiles': unique_smiles}
    (OUT / 'inputs.json').write_text(json.dumps(inputs, indent=2), encoding='utf-8')
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = {key: pool.submit(run_batch, key, seq, unique_smiles) for key, seq in targets.items()}
        results = {}
        for key, future in jobs.items():
            try:
                results[key] = future.result()
                print(key, results[key]['elapsed_seconds'], results[key]['table']['headers'], flush=True)
            except Exception as error:
                results[key] = {'error': str(error)}
                print(key, repr(error), flush=True)
    (OUT / 'results.json').write_text(json.dumps(results, indent=2, ensure_ascii=False), encoding='utf-8')


if __name__ == '__main__':
    main()
