"""Protection against losing or silently changing the retained peptide chains."""
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from check_a5b1_project_health import candidate_identity, export_peptide, pdb_chains, sha


class PreservationTests(unittest.TestCase):
    def rows(self):
        return [{'candidate_id':str(i),'sequence':'A'*14+aa} for i,aa in enumerate('ACDEFGHIK')]

    def test_silent_candidate_loss_and_duplicate_identity_are_rejected(self):
        rows=self.rows()
        self.assertEqual(len(candidate_identity(rows)),9)
        with self.assertRaises(ValueError):
            candidate_identity(rows[:-1])
        with self.assertRaises(ValueError):
            candidate_identity(rows+[rows[0]])

    def test_non_amino_acid_or_changed_length_is_rejected(self):
        rows=self.rows()
        rows[0]['sequence']='A'*14+'*'
        with self.assertRaises(ValueError):
            candidate_identity(rows)
        rows[0]['sequence']='A'*14
        with self.assertRaises(ValueError):
            candidate_identity(rows)

    def test_wrong_chain_is_not_exported_under_a_candidate_name(self):
        with tempfile.TemporaryDirectory() as directory:
            source=Path(directory)/'source.pdb'
            source.write_text('ATOM      1  CA  ALA B   1       1.000   2.000   3.000  1.00 50.00           C\nEND\n')
            target=Path(directory)/'candidate.pdb'
            with self.assertRaises(ValueError):
                export_peptide(source,'G',target)
            self.assertFalse(target.exists())
            export_peptide(source,'A',target)
            self.assertEqual(pdb_chains(target)[0],{'B':'A'})
            self.assertEqual([s for s in source.read_text().splitlines() if s.startswith('ATOM')],
                             [s for s in target.read_text().splitlines() if s.startswith('ATOM')])


@unittest.skipUnless(os.environ.get('A5B1_HEALTH_ROOT'),'Set A5B1_HEALTH_ROOT for preservation checks')
class PreservedArtifactTests(unittest.TestCase):
    def test_nine_sequences_and_all_eighteen_exported_chains_match(self):
        root=Path(os.environ['A5B1_HEALTH_ROOT'])/'preserved_candidates'
        identities=candidate_identity(json.loads((root/'nine_candidates.json').read_text()))
        models=json.loads((root/'model_chain_manifest.json').read_text())
        self.assertEqual(len(models),18)
        for r in models:
            p=Path(r['exported_peptide'])
            self.assertEqual(sha(p),r['export_sha256'])
            self.assertEqual(pdb_chains(p)[0][r['original_chain_id']],identities[r['candidate_id']])
        self.assertEqual({i:sum(r['candidate_id']==i for r in models) for i in identities},dict.fromkeys(identities,2))

    def test_integrity_success_cannot_be_presented_as_calibration_success(self):
        root=Path(os.environ['A5B1_HEALTH_ROOT'])
        s=json.loads((root/'health_summary.json').read_text())
        self.assertTrue(s['file_integrity_passed'])
        self.assertFalse(s['scientific_calibration_passed'])
        self.assertFalse(s['old_configuration_approved_for_candidate_ranking'])
        self.assertFalse(s['new_method_validated'])
        self.assertEqual(s['new_simulations'],0)


if __name__=='__main__':
    unittest.main()
