"""Verify the archived score rows and reproduce the descriptive results."""

import csv
import json
from pathlib import Path

from scipy.stats import spearmanr


HERE = Path(__file__).resolve().parent
inputs = json.loads((HERE / 'inputs.json').read_text(encoding='utf-8'))
results = json.loads((HERE / 'results.json').read_text(encoding='utf-8'))
unique_smiles = inputs['unique_smiles']
assert set(results) == {'a5_ecto', 'b1_ecto'}
scores = {}
for target, result in results.items():
    table = result['table']
    assert table['headers'] == ['Input', 'Property', 'Prediction', 'Value', 'Unit']
    assert len(table['data']) == len(unique_smiles)
    scores[target] = {}
    for smiles, (label, property_name, _, value, unit) in zip(unique_smiles, table['data'], strict=True):
        # The pinned app iterates input order and shows only 30 characters per SMILES.
        assert label == (smiles[:30] + '...' if len(smiles) > 30 else smiles)
        assert property_name.endswith('Binding Affinity') and unit == 'pKd/pKi'
        scores[target][smiles] = float(value)

array_labels = {
    'array_L01': 3, 'array_L02': 2, 'array_L03': 3, 'array_L04': 3,
    'array_L05': 4, 'array_L06': 1, 'array_L07': 5,
}
with (HERE / '逐肽分数.tsv').open('w', encoding='utf-8', newline='') as handle:
    writer = csv.writer(handle, delimiter='\t')
    writer.writerow(['id', 'sequence', 'length', 'n_acetyl', 'c_amide', 'alpha5', 'beta1', 'array_grade'])
    for record in inputs['records']:
        writer.writerow([record['id'], record['sequence'], len(record['sequence']),
                         record['n_acetyl'], record['c_amide'],
                         f"{scores['a5_ecto'][record['smiles']]:.3f}",
                         f"{scores['b1_ecto'][record['smiles']]:.3f}",
                         array_labels.get(record['id'], '')])

array_records = [record for record in inputs['records'] if record['id'] in array_labels]
for target, target_scores in scores.items():
    rank = spearmanr([target_scores[record['smiles']] for record in array_records],
                     [array_labels[record['id']] for record in array_records]).statistic
    print(f'{target} array rho = {rank:.6f}')
