"""Read-only separation of intrinsic shape, anchor geometry and placement errors."""
from pathlib import Path
import json
import numpy as np
from Bio.PDB.vectors import calc_dihedral
from audit_a5b1_haddock_native import atoms,fit
from audit_a5b1_restraint_metal import dump
from a5b1_reference_ranking_check import CORE,geometry_pairs,read


def torsions(a):
    out={}
    for i in range(1,7):
        for name,keys in [('phi',[(i-1,'C'),(i,'N'),(i,'CA'),(i,'C')]),
                          ('psi',[(i,'N'),(i,'CA'),(i,'C'),(i+1,'N')])]:
            if all(('B',r,n) in a for r,n in keys):
                out[f'{i}_{name}']=float(np.degrees(calc_dihedral(*[a['B',r,n].get_vector() for r,n in keys])))
    for i,chains in [(2,['N','CA','CB','CG','CD','NE','CZ']),(4,['N','CA','CB','CG','OD1'])]:
        for j in range(len(chains)-3):
            out[f'{i}_chi{j+1}']=float(np.degrees(calc_dihedral(*[a['B',i,n].get_vector() for n in chains[j:j+4]])))
    return out


def main():
    root=Path('/mnt/e/生物信息学/peptide_runs/a5b1-4WK2-ranking-20261115')
    native=atoms(root/'evaluation_only/native_full.pdb')
    rec=atoms(root/'topology_job/run/0_topoaa/receptor_haddock.pdb')
    spec=read(root/'preparation.json'); merged=dict(rec,**{})|native
    native_geometry={}
    for branch in ('OD1','OD2'):
        rows=[]
        for l,r,lo,hi in geometry_pairs(spec,branch):
            if tuple(r) not in merged: continue
            d=float(np.linalg.norm(merged[tuple(l)].coord-merged[tuple(r)].coord))
            rows.append({'left':l,'right':r,'distance':d,'violation':max(lo-d,d-hi,0.)})
        native_geometry[branch]=rows
    rows=[]
    for i in range(1,17):
        a=atoms(root/f'topology_job/run/0_topoaa/peptide_ensemble_{i}_haddock.pdb')
        rot,tr,err=fit([a[k].coord for k in CORE],[native[k].coord for k in CORE])
        anchor_error={}
        for residue,names in [(2,['NH1','NH2']),(4,['OD1','OD2'])]:
            anchor_error[str(residue)]=min(float(np.linalg.norm(a['B',residue,n].coord@rot+tr-native['B',residue,m].coord)) for n in names for m in names)
        rows.append({'conformer':i,'intrinsic_core_RMSD_A':err,'anchor_errors_after_core_fit_A':anchor_error,'torsions':torsions(a)})
    output=Path('/mnt/e/生物信息学/peptide_runs/a5b1-coverage-repair-20261115')
    output.mkdir(exist_ok=False)
    result={'diagnosis_reads_known_answer':True,'new_simulations':0,'native_torsions':torsions(native),'native_soft_geometry':native_geometry,
            'conformers':rows,'best_shape':min(rows,key=lambda x:x['intrinsic_core_RMSD_A'])}
    dump(output/'coverage_diagnosis.json',result)
    print(json.dumps({'native_torsions':result['native_torsions'],'best_shape':result['best_shape'],
        'shape_errors':[(r['conformer'],round(r['intrinsic_core_RMSD_A'],3),r['anchor_errors_after_core_fit_A']) for r in rows],
        'native_soft_violations':{b:[r for r in rr if r['violation']>0] for b,rr in native_geometry.items()}},indent=2))


if __name__=='__main__':main()
