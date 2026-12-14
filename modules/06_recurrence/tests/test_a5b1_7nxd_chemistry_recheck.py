"""Guard against angle-wrap mistakes and restoring pre-existing outliers."""
import sys
from pathlib import Path
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import a5b1_7nxd_chemistry_recheck as task


class ChemistryReviewTests(unittest.TestCase):
    def test_trans_wrap_does_not_report_a_full_turn(self):
        self.assertAlmostEqual(task.angular_difference(-179.,179.),2.)
        self.assertAlmostEqual(task.angular_difference(0.,180.),180.)

    def test_planarity_is_rigid_transform_invariant(self):
        xyz=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[1.,1.,0.]])
        rotation=np.array([[0.,0.,1.],[1.,0.,0.],[0.,1.,0.]])
        self.assertLess(task.planarity(xyz@rotation+[17.,-4.,9.]),1e-12)
        xyz[-1,2]=1.
        self.assertGreater(task.planarity(xyz),.1)

    def test_only_introduced_outliers_are_selected(self):
        before={1:{'outlier':False},2:{'outlier':True},3:{'outlier':True},4:{'outlier':False}}
        after={1:{'outlier':True},2:{'outlier':True},3:{'outlier':False},4:{'outlier':False}}
        self.assertEqual(task.newly_outlying(before,after),[1])
        with self.assertRaises(AssertionError):task.newly_outlying(before,{1:after[1]})


if __name__=='__main__':unittest.main()
