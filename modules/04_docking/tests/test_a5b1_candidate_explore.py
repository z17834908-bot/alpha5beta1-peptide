"""Negative controls for the candidate chemistry and reference-isolation gates."""
import sys
from pathlib import Path
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import a5b1_candidate_explore as ex


class CandidateInputs(unittest.TestCase):
    def model(self):
        item=ex.read(ex.ROOT/'topology/candidate_01/audit.json')[0]
        return ex.residues(item['pdb'])

    def test_complete_repaired_candidate(self):
        self.assertTrue(ex.geometry(self.model(),'RCRRDLKRGLQAACT',True)['passed'])

    def test_missing_cysteine_sulfur_rejected(self):
        rs=self.model();rs[1].detach_child('SG')
        self.assertFalse(ex.geometry(rs,'RCRRDLKRGLQAACT',True)['passed'])

    def test_mirrored_backbone_rejected(self):
        rs=self.model()
        for r in rs:
            for a in r:a.coord[0]*=-1
        self.assertFalse(ex.geometry(rs,'RCRRDLKRGLQAACT',True)['checks']['L'])

    def test_broken_peptide_bond_rejected(self):
        rs=self.model()
        for r in rs[7:]:
            for a in r:a.coord[0]+=10
        self.assertFalse(ex.geometry(rs,'RCRRDLKRGLQAACT',True)['checks']['peptide_bonds'])

    def test_no_reference_specific_restraints(self):
        text=ex.make_input()
        for bad in ('site_prior.tbl','metal_lower_bounds.tbl','receptor_internal.tbl','@MODULE:restrain-ions.cns','@MODULE:covalions.cns','peptide_ensemble_1_haddock.psf'):
            self.assertNotIn(bad,text)
        self.assertIn('eval ($seg_end_2_1=15)',text)
        self.assertEqual(text.count('fix sele=(segid A) end'),2)

    def test_all_candidates_have_equal_sampling(self):
        poses=ex.read(ex.ROOT/'poses.json')
        self.assertEqual(len(poses),108)
        expected={(s,g,a) for s in (1,2) for g in ('alpha5_glycan','beta1_glycan','head_interface') for a in (0,90)}
        for i in range(1,10):
            subset=[p for p in poses if p['index']==i]
            self.assertEqual(len(subset),12)
            self.assertEqual({(p['shape'],p['region'],p['rotation']) for p in subset},expected)


if __name__=='__main__':unittest.main()
