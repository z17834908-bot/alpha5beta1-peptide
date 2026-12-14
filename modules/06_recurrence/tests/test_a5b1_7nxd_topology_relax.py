"""Checks for errors that could falsely promote a repaired receptor."""
import sys
from pathlib import Path
import unittest
import numpy as np
from Bio.PDB.Atom import Atom
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import verify_a5b1_7nxd_topology_relax as verify


def atom(name, xyz, element='C'):
    return Atom(name,np.asarray(xyz,dtype=float),1.,1.,' ',name,1,element=element)


class ReceptorRepairTests(unittest.TestCase):
    def test_clash_excludes_bonded_atoms_but_detects_interresidue_overlap(self):
        a,b,c=(1,'C'),(1,'N'),(2,'C')
        atoms={a:atom('C',[0,0,0]),b:atom('N',[1.3,0,0],'N'),c:atom('C',[0,2.,0])}
        pairs=verify.overlaps(atoms,{tuple(sorted((a,b)))})
        self.assertFalse(any(set([tuple(x['atom1']),tuple(x['atom2'])])=={a,b} for x in pairs))
        self.assertTrue(any(set([tuple(x['atom1']),tuple(x['atom2'])])=={a,c} for x in pairs))

    def test_chirality_detects_reflection(self):
        atoms={0:atom('C',[0,0,0]),1:atom('N',[1,0,0]),2:atom('O',[0,1,0]),3:atom('S',[0,0,1])}
        initial=verify.signed_volume(atoms,0,[1,2,3])
        atoms[3].coord=np.array([0.,0,-1])
        self.assertLess(initial*verify.signed_volume(atoms,0,[1,2,3]),0)

    def test_13_exclusion_does_not_hide_nonlocal_contact(self):
        excluded,_=verify.excluded_pairs({(0,1),(1,2),(2,3)})
        self.assertIn((0,2),excluded)
        self.assertNotIn((0,3),excluded)


if __name__=='__main__':
    unittest.main()
