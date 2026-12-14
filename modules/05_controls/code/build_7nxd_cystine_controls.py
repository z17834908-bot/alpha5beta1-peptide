"""Prepare experimental oxidized peptide conformers; run with the workspace RDKit Python."""
import argparse
import json
from pathlib import Path
import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolTransforms


def build(seq,out,num_confs=12,seed=19283):
    out.mkdir(parents=True,exist_ok=True)
    mol=Chem.RWMol(Chem.MolFromSequence(seq))
    ids={(a.GetPDBResidueInfo().GetResidueNumber(),a.GetPDBResidueInfo().GetName().strip()):a.GetIdx() for a in mol.GetAtoms()}
    sulfur=[ids[(i,'SG')] for i,s in enumerate(seq,1) if s=='C']
    assert len(sulfur)==2
    mol.AddBond(*sulfur,Chem.BondType.SINGLE)
    # Protonation consistent with the charged CNS topology used downstream.
    mol.GetAtomWithIdx(ids[1,'N']).SetFormalCharge(1)
    mol.GetAtomWithIdx(ids[len(seq),'OXT']).SetFormalCharge(-1)
    for i,s in enumerate(seq,1):
        if s=='K':
            mol.GetAtomWithIdx(ids[i,'NZ']).SetFormalCharge(1)
        if s=='R':
            c=mol.GetAtomWithIdx(ids[i,'CZ'])
            n=next(b.GetOtherAtom(c) for b in c.GetBonds() if b.GetBondType()==Chem.BondType.DOUBLE)
            n.SetFormalCharge(1)
        if s in 'DE':
            mol.GetAtomWithIdx(ids[i,'OD2' if s=='D' else 'OE2']).SetFormalCharge(-1)
    mol=mol.GetMol()
    Chem.SanitizeMol(mol)
    mol=Chem.AddHs(mol)
    prm=AllChem.ETKDGv3()
    prm.randomSeed=seed
    prm.numThreads=3
    prm.useRandomCoords=True
    prm.forceTransAmides=True
    confs=list(AllChem.EmbedMultipleConfs(mol,numConfs=num_confs,params=prm))
    if len(confs)<4:
        raise RuntimeError(f'Only {len(confs)} embeddings for {seq}')
    energies=AllChem.MMFFOptimizeMoleculeConfs(mol,mmffVariant='MMFF94s',numThreads=3,maxIters=600)
    no_h=Chem.RemoveHs(mol)
    record=[]
    for num in np.argsort([v[1] for v in energies]):
        cid=confs[num]
        conf=no_h.GetConformer(cid)
        om=[rdMolTransforms.GetDihedralDeg(conf,ids[i,'CA'],ids[i,'C'],ids[i+1,'N'],ids[i+1,'CA']) for i in range(1,len(seq))]
        ss=rdMolTransforms.GetBondLength(conf,*sulfur)
        if min(abs(x) for x in om)<145 or not 1.85<=ss<=2.25:
            continue
        pdb=Chem.MolToPDBBlock(no_h,confId=cid)
        atoms=[l[:21]+'B'+l[22:] for l in pdb.splitlines() if l.startswith('ATOM')]
        assert len(atoms)==len(ids)
        fname='shape'+str(len(record)+1)+'.pdb'
        (out/fname).write_text('\n'.join(atoms)+'\nEND\n')
        record.append(dict(file=fname,embedding=cid,MMFF_status=energies[num][0],MMFF_energy=energies[num][1],
                           min_abs_omega=min(abs(x) for x in om),SS=ss))
        if len(record)==4:
            break
    assert len(record)==4,(seq,len(record))
    (out/'conformers.json').write_text(json.dumps(dict(sequence=seq,rdkit=rdBase.rdkitVersion,embedded=len(confs),seed=seed,shapes=record),indent=2))
    print(seq,len(record),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('out',type=Path)
    a=p.parse_args()
    cfg=json.loads((Path(__file__).resolve().parents[1]/'config/7nxd_cyclic_challenge.json').read_text())
    for seq in [cfg['positive'],cfg['negative']]:
        build(seq,a.out/seq)
