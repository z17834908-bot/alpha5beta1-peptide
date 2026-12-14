import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from a5b1_relax_before_rank import complete_order, reuse_check, completed_case
from audit_a5b1_restraint_metal import sha


class RelaxBeforeRankTests(unittest.TestCase):
    def setUp(self):
        self.poses = [{'file': 'a.pdb'}, {'file': 'b.pdb'}]
        self.rows = [dict(file=f, branch=b, score=s) for f, b, s in
                     [('a.pdb', 'OD1', -1), ('a.pdb', 'OD2', -3),
                      ('b.pdb', 'OD1', -5), ('b.pdb', 'OD2', -2)]]

    def test_every_start_reaches_final_score_comparison(self):
        selected = complete_order(self.rows, self.poses)
        self.assertEqual([(r['file'], r['branch']) for r in selected],
                         [('b.pdb', 'OD1'), ('a.pdb', 'OD2')])

    def test_incomplete_population_cannot_be_ranked(self):
        with self.assertRaisesRegex(ValueError, 'Missing or duplicate'):
            complete_order(self.rows[:-1], self.poses)

    def test_duplicate_cannot_replace_missing_branch(self):
        with self.assertRaisesRegex(ValueError, 'Missing or duplicate'):
            complete_order(self.rows[:-1] + [self.rows[0]], self.poses)

    def test_ties_are_deterministic_independent_of_completion_order(self):
        rows = [dict(r, score=0) for r in reversed(self.rows)]
        self.assertEqual([(r['file'], r['branch']) for r in complete_order(rows, self.poses)],
                         [('a.pdb', 'OD1'), ('b.pdb', 'OD1')])

    def test_reuse_rejects_changed_input_and_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            case = root / 'refine_jobs/a_OD1'
            stage = case / 'run/3_flexref'
            stage.mkdir(parents=True)
            (stage / 'start.pdb').write_text('original pose\n')
            inp = stage / 'flexref_1.inp'
            inp.write_text('fixed local input\n')
            output = stage / 'flexref_1.pdb'
            output.write_text('calculated output\n')
            pose = dict(file='a.pdb', sha256=sha(stage / 'start.pdb'))
            row = dict(file='a.pdb', branch='OD1', output=str(output), sha256=sha(output))
            (case / 'execution_started.json').write_text(json.dumps(dict(
                phase='refine', pose='a.pdb', branch='OD1', native_peptide_coordinates_supplied=False,
                input_sha256=sha(inp))))
            (case / 'supervision.json').write_text(json.dumps(dict(returncode=0, timed_out=False)))
            self.assertEqual(reuse_check(root, pose, row, inp.read_text())['branch'], 'OD1')
            with self.assertRaisesRegex(ValueError, 'exact reuse'):
                reuse_check(root, pose, row, 'different settings\n')
            output.write_text('changed output\n')
            with self.assertRaisesRegex(ValueError, 'exact reuse'):
                reuse_check(root, pose, row, inp.read_text())

    def test_failed_case_is_never_silently_restarted(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            case = root / 'refine_jobs/a_OD1'
            case.mkdir(parents=True)
            (case / 'supervision.json').write_text(json.dumps(dict(returncode=1, timed_out=False)))
            with self.assertRaisesRegex(ValueError, 'no automatic rerun'):
                completed_case(root, {'file': 'a.pdb'}, 'OD1')


if __name__ == '__main__':
    unittest.main()
