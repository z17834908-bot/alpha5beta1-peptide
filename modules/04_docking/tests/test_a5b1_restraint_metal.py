"""Numerical invariants and opt-in CNS artifact checks for the static audit."""
import json
import os
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from audit_a5b1_restraint_metal import effective_distance, psf_atoms
from evaluate_a5b1_haddock_native import evaluate_pose, prepare_reference


class EffectiveDistanceTests(unittest.TestCase):
    def test_single_pair_and_atom_multiplicity(self):
        a = [[0.,0.,0.]]
        self.assertAlmostEqual(effective_distance(a,[[3.,0.,0.]]),3)
        self.assertAlmostEqual(effective_distance(a,[[3.,0.,0.],[0.,3.,0.]]),3*2**(-1/6))

    def test_adding_unobserved_atoms_cannot_increase_SUM_distance(self):
        a = [[0.,0.,0.],[0.,1.,0.]]
        self.assertLess(effective_distance(a,[[3.,0.,0.],[0.,4.,0.]]),effective_distance(a,[[3.,0.,0.]]))

    def test_coordinate_frame_cannot_change_distance(self):
        a = np.array([[0.,0.,0.],[0.,1.,0.]])
        b = np.array([[3.,0.,1.],[0.,4.,0.]])
        rot = np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
        shift = np.array([60.,-30.,14.])
        self.assertAlmostEqual(effective_distance(a,b),effective_distance(a@rot+shift,b@rot+shift))

    def test_coincident_atoms_are_not_silently_accepted(self):
        with self.assertRaises(ValueError):
            effective_distance([[0,0,0]],[[0,0,0]])


@unittest.skipUnless(os.environ.get('A5B1_RESTRAINT_AUDIT_ROOT'),'Set A5B1_RESTRAINT_AUDIT_ROOT for CNS artifact checks')
class CNSArtifactTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(os.environ['A5B1_RESTRAINT_AUDIT_ROOT'])
        self.verification = json.loads((self.root/'verification.json').read_text())

    def test_real_CNS_distances_agree_for_every_pose_and_AIR(self):
        rows = self.verification['effective_distance_comparisons']
        self.assertEqual(len(rows),11*18)
        self.assertTrue(all(r['python_SUM_matches_CNS_printed_distance'] for r in rows))

    def test_reference_diagnostic_preserves_observed_structure(self):
        for r in self.verification['native_completions']:
            self.assertTrue(r['pose_gate']['passed'])
            self.assertLess(r['all_receptor_atoms_max_change_A'],1e-5)
            self.assertLess(r['pose_gate']['native_core_backbone_rmsd_A'],0.001)

    def test_actual_run_settings_and_energies_are_reproduced(self):
        self.assertTrue(self.verification['passed'],self.verification['checks'])
        rows = json.loads((self.root/'static_results.json').read_text())
        for r in rows:
            if 'original' in r:
                self.assertLess(abs(r['energies']['FULL_AIR'][0]-r['original']['air']),0.05)
                self.assertLess(abs(r['energies']['INTER'][1]-r['original']['elec']),0.25)

    def test_Mg_potential_does_not_distinguish_Asp_and_terminal_OC(self):
        atoms = psf_atoms(self.root/'cns/ligand.psf')
        selected = [r for r in atoms if (r['residue_id'],r['atom_name']) in [('3','OD1'),('3','OD2'),('5','O'),('5','OXT')]]
        self.assertEqual(len(atoms),56)  # Excludes the mmCIF loop sentinel.
        self.assertEqual(len(selected),4)
        self.assertEqual({(r['chemical_type'],float(r['charge'])) for r in selected},{('OC',-0.8)})
        p = json.loads((self.root/'isolated_Mg_oxygen_profile.json').read_text())
        groups = [[r for r in p if r['resid']==rid and r['atom']==atom] for rid,atom in ((3,'OD1'),(5,'O'),(5,'OXT'))]
        self.assertEqual([[r['sum'] for r in g] for g in groups],[ [r['sum'] for r in groups[0]] ]*3)

    def test_audit_does_not_claim_calibration_or_candidate_validation(self):
        s = json.loads((self.root/'audit_summary.json').read_text())
        self.assertEqual(s['calibration_status'],'still_not_passed')
        self.assertEqual(s['new_candidate_runs'],0)
        self.assertEqual(s['candidate_count_retained'],9)
        self.assertFalse(s['candidate_rank_updated'])

    def test_scoreless_reference_cannot_enter_default_docking_evaluation(self):
        inputs = Path(json.loads((self.root/'provenance.json').read_text())['inputs']['site_prior.tbl']['source']).parent
        ref = prepare_reference(inputs)
        p = self.root/'native_completion_1.pdb'
        with self.assertRaisesRegex(ValueError,'No HADDOCK score'):
            evaluate_pose(p,ref)
        diagnostic = evaluate_pose(p,ref,require_score=False)
        self.assertIsNone(diagnostic['score'])
        self.assertTrue(diagnostic['passed'])


if __name__ == '__main__':
    unittest.main()
