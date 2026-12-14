"""Coverage audits must not invent missing coordinates or accept bad frames."""
import sys
from pathlib import Path
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import a5b1_receptor_coverage_audit as a


class CoverageAuditTests(unittest.TestCase):
    def test_deleted_segment_keeps_canonical_numbering(self):
        seq='MAVDQLWERTYIPASDFGHKLCVNM'
        observed=seq[3:9]+seq[14:21]
        mapping,mismatch=a.align_map(seq,observed)
        self.assertEqual(list(mapping.values()),list(range(4,10))+list(range(15,22)))
        self.assertEqual(mismatch,[])

    def test_ranges_do_not_fill_missing_residues(self):
        self.assertEqual(a.ranges([42,43,46,50,51]),'42-43,46,50-51')
        self.assertEqual(a.ranges([]),'')

    def test_rigid_fit_preserves_handedness(self):
        x=np.array([[0.,0,0],[1,0,0],[0,2,0],[0,0,3]])
        rotation=np.array([[0.,1,0],[-1,0,0],[0,0,1]])
        y=x@rotation+[3,4,5];r,t,rms=a.fit(x,y)
        self.assertLess(rms,1e-10);self.assertAlmostEqual(np.linalg.det(r),1.)
        np.testing.assert_allclose(x@r+t,y,atol=1e-12)

    def test_absent_site_is_not_accessible(self):
        result=a.transfer({},[],[100,101],'a5',dict(id='missing',chains={'a5':{}}),{100,101})
        self.assertEqual(result['status'],'contact_site_missing')
        self.assertNotIn('additional_protein_minimum_A',result)


if __name__=='__main__':unittest.main()
