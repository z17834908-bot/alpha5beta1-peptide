import sys
from pathlib import Path
import unittest
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from a5b1_coverage_repair import set_torsion,angle,downstream,placement_select


class CoverageRepairTests(unittest.TestCase):
    def test_rotation_preserves_bonds_and_sets_signed_torsion(self):
        x=np.array([[0.,1.,0.],[0.,0.,0.],[1.,0.,0.],[1.,1.,1.],[2.,1.,1.]])
        for target in [-179.,-60.,0.,60.,179.]:
            y=set_torsion(x,[0,1,2,3],[2,3,4],target)
            self.assertLess(abs((angle(y[[0,1,2,3]])-target+180)%360-180),1e-7)
            np.testing.assert_array_equal(y[:2],x[:2])
            for a,b in [(0,1),(1,2),(2,3),(3,4)]:
                self.assertAlmostEqual(np.linalg.norm(x[a]-x[b]),np.linalg.norm(y[a]-y[b]))

    def test_ring_rotation_rejected(self):
        with self.assertRaisesRegex(ValueError,'ring'):
            downstream({0:{1,2},1:{0,2},2:{0,1}},0,1)

    def test_downstream_contains_bonded_branch_hydrogens(self):
        self.assertEqual(downstream({0:{1},1:{0,2,3},2:{1},3:{1}},0,1),[1,2,3])

    def test_selection_keeps_distinct_placements_of_same_shape(self):
        rows=[{'file':str(i),'score':i,'conformer_id':1} for i in range(6)]
        coords={str(i):np.zeros((12,3))+[2*i,0,0] for i in range(6)}
        chosen=placement_select(rows,coords,count=4)
        self.assertEqual([x['file'] for x in chosen],['0','1','2','3'])

    def test_duplicate_placement_does_not_fill_selection(self):
        rows=[{'file':str(i),'score':i} for i in range(6)]
        coords={str(i):np.zeros((12,3))+[0 if i<2 else 2*i,0,0] for i in range(6)}
        self.assertEqual([r['file'] for r in placement_select(rows,coords,count=4)],['0','2','3','4'])


if __name__=='__main__':unittest.main()
