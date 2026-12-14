"""Compare the existing score-first pose with the observed core; no sampling."""
import hashlib
import json
from pathlib import Path
import sys
import numpy as np

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent.parent/'Script/scripts'))
from evaluate_a5b1_haddock_native import prepare_reference
from audit_a5b1_haddock_native import atoms,fit

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

s=json.loads((root/'diversity_control_summary.json').read_text())
j=json.loads((root/'diverse_flexref/job.json').read_text())
inputs=Path(j['inputs'])
manifest,receptor,ligand,local,backbone,contacts=prepare_reference(inputs)
first=s['combined_evaluation']['top1']
pose=root/'combined_poses'/first['file']
a=atoms(pose)
r,t,receptor_error=fit([a[k].coord for k in local],[receptor[k] for k in local])
aligned={k:v.coord@r+t for k,v in a.items()}
rows=[]
for i,name in enumerate(['Arg','Gly','Asp','Asn'],1):
    keys=[k for k in backbone if k[1]==i]
    errors={k[2]:float(np.linalg.norm(aligned[k]-ligand[k])) for k in keys}
    rows.append({'residue':i,'name':name,'backbone_RMSD_A':float(np.sqrt(np.mean([v*v for v in errors.values()]))),
                 'atom_errors_A':errors,'CA_reference':ligand[('B',i,'CA')].tolist(),
                 'CA_predicted_aligned':aligned[('B',i,'CA')].tolist()})
overall=float(np.sqrt(np.mean([row['backbone_RMSD_A']**2 for row in rows])))
assert abs(overall-first['native_core_backbone_rmsd_A'])<1e-10
mg=next(k for k in receptor if k[2]=='MG+2')
ox=[('B',3,'OD1'),('B',3,'OD2')]
metal={'reference_Asp_oxygen_to_Mg_A':{k[2]:float(np.linalg.norm(ligand[k]-receptor[mg])) for k in ox},
       'predicted_Asp_oxygen_to_Mg_A':{k[2]:float(np.linalg.norm(a[k].coord-a[mg].coord)) for k in ox}}
anchors=[]
for x in manifest['receptor_residues']:
    if x.get('polymer') and all(n in x['atoms'] for n in ('OD1','OD2')):
        d=min(float(np.linalg.norm(np.array(x['atoms'][n])-ligand[('B',1,nn)]))
              for n in ('OD1','OD2') for nn in ('NE','NH1','NH2'))
        if d<4:
            anchors.append({'receptor_identity':{k:v for k,v in x.items() if k!='atoms'},
                'reference_Arg_Asp_min_distance_A':d,
                'predicted_Arg_Asp_min_distance_A':min(float(np.linalg.norm(a[('A',x['new_number'],n)].coord-a[('B',1,nn)].coord))
                    for n in ('OD1','OD2') for nn in ('NE','NH1','NH2'))})
result={'diagnostic_only':True,'no_new_docking_or_dynamics':True,'used_for_selection':False,
        'source_pose':str(pose),'source_pose_sha256':sha(pose),'script_sha256':sha(Path(__file__)),
        'reference_sha256':sha(inputs/'native_peptide_EVALUATION_ONLY.pdb'),
        'selection':'latest combined HADDOCK score first; no native reselection',
        'alignment':'same 69 local receptor CA atoms as frozen evaluation; peptide not independently fitted',
        'overall_core_RMSD_A':overall,'per_residue':rows,'metal_contact':metal,'Arg_anchor':anchors,
        'contact_recall':first['native_protein_residue_pair_contact_recall'],
        'recovered_native_contact_count':first['recovered_contact_pairs'],
        'native_contact_count':first['native_contact_pairs'],
        'local_receptor_CA_RMSD_A':receptor_error,
        'Pro_not_resolved_in_experimental_reference':not any(k[1]==5 for k in ligand)}
(root/'latest_top1_position_diagnostic.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
