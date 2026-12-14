"""Guard answer-started diagnostics and prevent accidental duplicate execution."""
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from run_a5b1_native_start_diagnostic import replace_start, dynamics_steps, materialize, run
from manage_a5b1_diverse_control import physical_assignments
from audit_a5b1_restraint_metal import sha


SOURCE=('eval ($seed=918)\neval ($hbond_cool3=1000)\n'
        'coor @@../1_rigidbody/rigidbody_1.pdb\n'
        'eval ($input_pdb_filename_1="../1_rigidbody/rigidbody_1.pdb")\n'
        'fix sele=(attr store5 = 0) end\n')


class InputSafetyTests(unittest.TestCase):
    def test_only_input_coordinate_path_and_label_are_replaced(self):
        result=replace_start(SOURCE)
        self.assertEqual(result.replace('native_start.pdb','../1_rigidbody/rigidbody_1.pdb'),SOURCE)
        self.assertEqual(result.count('native_start.pdb'),2)

    def test_additional_coordinate_read_is_rejected(self):
        with self.assertRaisesRegex(ValueError,'coordinate statements'):
            replace_start(SOURCE+'coor @@hidden_answer.pdb\n')

    def test_missing_input_identity_label_is_rejected(self):
        with self.assertRaisesRegex(ValueError,'input label'):
            replace_start(SOURCE.replace('input_pdb_filename_1','wrong_label'))

    def test_log_resets_are_counted_without_confusing_print_intervals_with_steps(self):
        log='\n'.join(f' ----- step= {n} at time=0' for n in [100,1000,2000,100,2000,100,4000,100,4000])
        self.assertEqual(dynamics_steps(log),12000)
        self.assertEqual(dynamics_steps('no dynamics executed'),0)

    def test_existing_launch_record_blocks_duplicate_execution(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            (root/'execution_started.json').write_text('{}')
            with self.assertRaisesRegex(ValueError,'Refusing to repeat'):
                run(root)

    def test_coordinate_replacement_does_not_change_physical_assignments(self):
        with tempfile.TemporaryDirectory() as directory:
            a,b=Path(directory)/'before.inp',Path(directory)/'after.inp'
            a.write_text(SOURCE)
            b.write_text(replace_start(SOURCE))
            self.assertEqual(physical_assignments(a),physical_assignments(b))

    def durable_inputs(self,root):
        archive=root/'prepared_run'
        (archive/'3_flexref').mkdir(parents=True)
        (archive/'data/3_flexref').mkdir(parents=True)
        (archive/'3_flexref/flexref_1.inp').write_text(replace_start(SOURCE))
        (archive/'3_flexref/native_start.pdb').write_text('frozen atoms')
        (archive/'data/3_flexref/guard.tbl').write_text('frozen restraints')
        return {'stage':'/tmp/missing_previous_session/3_flexref',
            'prepared_input_sha256':sha(archive/'3_flexref/flexref_1.inp'),
            'native_start_sha256':sha(archive/'3_flexref/native_start.pdb'),
            'table_sha256':{'guard.tbl':sha(archive/'data/3_flexref/guard.tbl')}}

    def test_fresh_scratch_uses_durable_inputs_without_old_tmp_directory(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            prep=self.durable_inputs(root)
            scratch=root/'fresh_ascii_scratch'
            scratch.mkdir()
            with patch('run_a5b1_native_start_diagnostic.tempfile.mkdtemp',return_value=str(scratch)):
                actual,stage=materialize(prep,root)
            self.assertEqual(actual,scratch)
            self.assertEqual(sha(stage/'flexref_1.inp'),prep['prepared_input_sha256'])

    def test_changed_durable_restraint_is_rejected_before_materialization(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            prep=self.durable_inputs(root)
            (root/'prepared_run/data/3_flexref/guard.tbl').write_text('changed restraints')
            with self.assertRaisesRegex(ValueError,'distance tables changed'):
                materialize(prep,root)


@unittest.skipUnless(os.environ.get('A5B1_NATIVE_START_ROOT'),'Set A5B1_NATIVE_START_ROOT after completion')
class CompletedDiagnosticTests(unittest.TestCase):
    def test_completed_diagnostic_preserves_truth_and_exact_physical_input(self):
        root=Path(os.environ['A5B1_NATIVE_START_ROOT'])
        result=json.loads((root/'native_start_summary.json').read_text())
        prep=json.loads((root/'preparation.json').read_text())
        started=json.loads((root/'execution_started.json').read_text())
        self.assertTrue(result['native_coordinates_supplied'])
        self.assertFalse(result['blind_redocking_success'])
        self.assertFalse(result['reference_workflow_validated'])
        self.assertFalse(result['candidate_rank_updated'])
        self.assertEqual(result['new_candidate_runs'],0)
        self.assertEqual(result['new_docking_models'],0)
        self.assertEqual(result['new_flexible_diagnostics'],1)
        self.assertEqual(result['observed_dynamics_steps'],12000)
        self.assertTrue(result['installed_sources_unchanged'])
        self.assertTrue(result['input_physical_assignments_unchanged'])
        source=(root/'source_flexref_1.inp').read_text()
        actual=(root/'run/3_flexref/flexref_1.inp').read_text()
        self.assertEqual(actual,replace_start(source))
        self.assertEqual(sha(root/'run/3_flexref/native_start.pdb'),prep['native_start_sha256'])
        self.assertEqual(sha(root/'launch_run_a5b1_native_start_diagnostic.py'),started['launch_script_sha256'])

    def test_local_structure_pass_does_not_hide_failed_metal_contact(self):
        root=Path(os.environ['A5B1_NATIVE_START_ROOT'])
        comparison=json.loads((root/'diagnostic_comparison.json').read_text())
        local=next(row for row in comparison['results'] if row['condition']=='local_minimum_only')
        self.assertTrue(local['original_structure_gate_passed'])
        self.assertGreater(local['Asp_Mg_A'],3.0)
        self.assertFalse(local['original_Asp_contact_window_passed'])
        self.assertFalse(local['joint_passed'])
        self.assertFalse(comparison['blind_redocking_success'])
        before=physical_assignments(root/'prepared_run/3_flexref/flexref_1.inp')
        after=physical_assignments(root/'local_minimum_control/run/3_flexref/flexref_1.inp')
        differences={k:(before.get(k),after.get(k)) for k in set(before)|set(after) if before.get(k)!=after.get(k)}
        self.assertEqual(differences,{'mdsteps_rigid':('2000','0'),'mdsteps_cool1':('2000','0'),
                                     'mdsteps_cool2':('4000','0'),'mdsteps_cool3':('4000','0')})


if __name__=='__main__':
    unittest.main()
