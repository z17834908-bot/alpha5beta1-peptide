import hashlib
import argparse
import json
from pathlib import Path
import numpy as np

parser = argparse.ArgumentParser(description='Compare generic controls to the frozen historical reference')
parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parent)
ROOT = parser.parse_args().root.resolve()
BASE = ROOT.parent/'a5b1-stage3-20261112/quality_control/bf16_msa64/output'

def ca(path):
    return np.array([[float(line[a:b]) for a,b in ((30,38),(38,46),(46,54))]
                     for line in path.read_text().splitlines() if line.startswith('ATOM  ') and line[12:16].strip()=='CA'])

def compare(current, reference):
    x, y = current-current.mean(0), reference-reference.mean(0)
    u, _, vt = np.linalg.svd(x.T@y)
    rot = u@np.diag([1,1,np.linalg.det(u@vt)])@vt
    delta = np.linalg.norm(x@rot-y, axis=1)
    return {'CA_rmsd_A': float(np.sqrt(np.mean(delta**2))), 'CA_max_displacement_A':float(delta.max()),
            'CA_max_displacement_residue_1based':int(np.argmax(delta)+1)}

old_scores = next(BASE.glob('*_scores_rank_*.json'))
old_pdb = next(BASE.glob('*_unrelaxed_rank_*.pdb'))
old = json.loads(old_scores.read_text())
old_ca = ca(old_pdb)
report = {'historical_reference_scores_sha256':hashlib.sha256(old_scores.read_bytes()).hexdigest(), 'controls':{}}
for allocator in ('cuda_async','platform','compact-platform-v2','compact-platform-v3','compact-cuda_async-v3'):
    output = ROOT/(allocator+'-control')/'output'
    if not list(output.glob('*.done.txt')):
        continue
    scores_path = next(output.glob('*_scores_rank_*.json'))
    pdb_path = next(output.glob('*_unrelaxed_rank_*.pdb'))
    scores = json.loads(scores_path.read_text())
    new_ca = ca(pdb_path)
    plddt_delta = np.array(scores['plddt'])-np.array(old['plddt'])
    pae_delta = np.array(scores['pae'])-np.array(old['pae'])
    result = {'score_bytes_identical':scores_path.read_bytes()==old_scores.read_bytes(),
              'pdb_bytes_identical':pdb_path.read_bytes()==old_pdb.read_bytes(),
              'plddt_mean_delta':float(plddt_delta.mean()), 'plddt_abs_delta_max':float(abs(plddt_delta).max()),
              'PAE_abs_delta_mean_A':float(abs(pae_delta).mean()), 'PAE_abs_delta_max_A':float(abs(pae_delta).max()),
              'global_alignment':compare(new_ca,old_ca),
              'per_chain_alignment':{'A':compare(new_ca[:93],old_ca[:93]),'B':compare(new_ca[93:],old_ca[93:])}}
    report['controls'][allocator] = result
(ROOT/'control_comparison.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
