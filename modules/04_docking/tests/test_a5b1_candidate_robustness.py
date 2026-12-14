"""Guard against mirrored poses, glycan-only exclusion and false cluster chaining."""
import sys
from pathlib import Path
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import a5b1_candidate_robustness as r


class RobustnessControls(unittest.TestCase):
    def row(self,job,shape,score):
        return dict(job=job,shape=shape,score=score,contact_qualified=True,
            contacts=[dict(receptor_residue=1,peptide_residue=i,protein=True,receptor_name='ALA') for i in range(1,4)])

    def test_rotations_preserve_chirality(self):
        for i in range(4):
            m=r.orientation_matrix(i)
            np.testing.assert_allclose(m@m.T,np.eye(3),atol=1e-12)
            self.assertAlmostEqual(np.linalg.det(m),1.)

    def test_sugar_only_is_not_discarded(self):
        flags=r.contact_flags(True,0,4)
        self.assertTrue(flags['contact_qualified']);self.assertTrue(flags['glycan_qualified']);self.assertFalse(flags['protein_qualified'])

    def test_bad_geometry_still_rejected(self):
        self.assertFalse(any(r.contact_flags(False,20,20).values()))

    def test_complete_link_does_not_chain_distant_poses(self):
        rows=[self.row('a',1,-20),self.row('b',2,-19),self.row('c',3,-18)]
        coords={key:np.tile([x,0.,0.],(60,1)) for key,x in [('a',0.),('b',3.),('c',6.)]}
        groups=r.cluster_region(rows,coords)
        self.assertEqual(sorted(g['size'] for g in groups),[1,2])
        self.assertFalse(any(g['robustness_flag'] for g in groups))

    def test_matching_geometry_without_contacts_does_not_cluster(self):
        rows=[self.row('a',1,-20),self.row('b',3,-19)]
        rows[1]['contacts']=[dict(receptor_residue=2,peptide_residue=i,protein=True,receptor_name='ALA') for i in range(1,4)]
        groups=r.cluster_region(rows,{'a':np.zeros((60,3)),'b':np.zeros((60,3))})
        self.assertEqual(len(groups),2)

    def test_three_shapes_required_for_heuristic_flag(self):
        rows=[self.row('a',1,-20),self.row('b',2,-19),self.row('c',3,-18)]
        coords={x:np.zeros((60,3)) for x in ('a','b','c')}
        self.assertFalse(r.cluster_region(rows[:2],coords)[0]['robustness_flag'])
        self.assertTrue(r.cluster_region(rows,coords)[0]['robustness_flag'])


if __name__=='__main__':unittest.main()
