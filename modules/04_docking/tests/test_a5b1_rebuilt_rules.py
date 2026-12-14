"""Guard mechanism specificity, valid CNS selections, and control boundaries."""
import json
import gzip
import os
from pathlib import Path
import sys
import subprocess
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from prepare_a5b1_rebuilt_rules import assert_no_empty_selections, mechanisms, quote_ion_names, regional_air
from run_a5b1_haddock_native import profile_config, empty_distance_selection_logs


class RulesTests(unittest.TestCase):
    def test_charged_ion_names_are_quoted_without_changing_protein_atoms(self):
        source='name MG+2) name CA+2) name CA) name "MG+2")'
        self.assertEqual(quote_ion_names(source),'name "MG+2") name "CA+2") name CA) name "MG+2")')
        self.assertEqual(quote_ion_names(quote_ion_names(source)),quote_ion_names(source))

    def test_normal_completion_cannot_hide_an_empty_restraint_selection(self):
        with self.assertRaisesRegex(ValueError,'silently skipped'):
            assert_no_empty_selections('%NOESET-INFO: One of the two selections has no atoms.\nProgram stopped at:')
        assert_no_empty_selections('SELRPN: 0 atoms selected for a non-restraint scan.\nProgram stopped at:')

    def test_plain_and_compressed_empty_selection_logs_are_detected(self):
        with tempfile.TemporaryDirectory() as directory:
            run=Path(directory)/'run'
            for name in ('0_topoaa','1_rigidbody','3_flexref'):
                (run/name).mkdir(parents=True)
            warning='One of the two selections has no atoms\nProgram stopped at:'
            (run/'0_topoaa/donor.out').write_text(warning)
            (run/'1_rigidbody/a.out').write_text(warning)
            (run/'3_flexref/b.out.gz').write_bytes(gzip.compress(warning.encode()))
            self.assertEqual(empty_distance_selection_logs(run),['run/1_rigidbody/a.out','run/3_flexref/b.out.gz'])

    def test_patch_residues_are_alternatives_in_one_restraint(self):
        text=regional_air([159,186,227])
        self.assertEqual(text.count('assign'),1)
        self.assertIn('resid 159 or',text)
        self.assertIn('resid 227',text)

    def test_mechanism_is_explicit_and_not_only_any_oxygen_to_Mg(self):
        text=mechanisms()
        self.assertIn('resid 3 and (name OD1 or name OD2)',text)
        self.assertIn('resid 1 and (name NE or name NH1 or name NH2)',text)
        self.assertIn('name "MG+2"',text)

    def test_legacy_config_is_unchanged_and_lower_bounds_have_separate_weight(self):
        self.assertEqual(profile_config('legacy','rigidbody'),'')
        self.assertIn('hbond_scale = 1000',profile_config('rgd_mechanism_v1','rigidbody'))
        self.assertIn('hbond_cool3 = 1000',profile_config('rgd_mechanism_v1','flexref'))

    def test_mechanism_profile_cannot_be_used_as_a_blind_control(self):
        runner=Path(__file__).resolve().parents[1]/'scripts/run_a5b1_haddock_native.py'
        with tempfile.TemporaryDirectory() as directory:
            target=Path(directory)/'must_not_exist'
            result=subprocess.run([sys.executable,str(runner),'--inputs','unused','--root',str(target),
                '--scratch',str(target),'--executable','unused','--stage','rigidbody','--condition','blind',
                '--profile','rgd_mechanism_v1'],capture_output=True,text=True)
            self.assertEqual(result.returncode,2)
            self.assertIn('site rigidbody/flexref',result.stderr)
            self.assertFalse(target.exists())

    def test_non_RGD_candidate_cannot_enter_RGD_reference_profile(self):
        runner=Path(__file__).resolve().parents[1]/'scripts/run_a5b1_haddock_native.py'
        with tempfile.TemporaryDirectory() as directory:
            directory=Path(directory)
            inputs=directory/'inputs'
            inputs.mkdir()
            (inputs/'rules_profile.json').write_text(json.dumps({'id':'rgd_mechanism_v1'}))
            (inputs/'input_manifest.json').write_text(json.dumps({'ligand_sequence':'GRRVSKLRERLAGDK'}))
            target=directory/'must_not_exist'
            result=subprocess.run([sys.executable,str(runner),'--inputs',str(inputs),'--root',str(target),
                '--scratch',str(target),'--executable','unused','--stage','rigidbody','--profile','rgd_mechanism_v1'],
                capture_output=True,text=True)
            self.assertEqual(result.returncode,2)
            self.assertIn('restricted to the declared RGDNP reference',result.stderr)
            self.assertFalse(target.exists())


@unittest.skipUnless(os.environ.get('A5B1_REBUILT_ROOT'),'Set A5B1_REBUILT_ROOT for archived controls')
class ArtifactTests(unittest.TestCase):
    def test_static_controls_include_wrong_poses_and_independent_geometry(self):
        root=Path(os.environ['A5B1_REBUILT_ROOT'])
        data=json.loads((root/'static_controls.json').read_text())
        self.assertTrue(data['passed'],data['checks'])
        self.assertEqual(len(data['models']),11)
        self.assertTrue(all(r['RGD_anchor_energy']>0 for r in data['models'][1:9]))
        heldout=json.loads((root/'independent_4WK0_geometry.json').read_text())
        self.assertTrue(heldout['heavy_core_geometric_control_passed'])
        self.assertFalse(heldout['full_atom_CNS_energy_test_or_redocking_performed'])

    def test_completed_runtime_loads_guards_and_reproduces_energy(self):
        root=Path(os.environ['A5B1_REBUILT_ROOT'])
        summary=json.loads((root/'rebuilt_summary.json').read_text())
        job=summary['jobs'][0]
        self.assertTrue(job['artifact_and_profile_passed'])
        self.assertTrue(job['final_energy_audit']['passed'])
        self.assertTrue(all(r['nine_HBON_guards_loaded_and_final_energy_reproduced'] for r in job['lower_bound_runtime_checks']))
        self.assertEqual(sum(r['observed_dynamics_steps_from_reset_block_maxima'] for r in job['flexible_audit']['runtime']),48000)

    def test_restored_Mg_contact_does_not_turn_failed_poses_into_success(self):
        root=Path(os.environ['A5B1_REBUILT_ROOT'])
        s=json.loads((root/'rebuilt_summary.json').read_text())
        self.assertEqual(s['new_rigidbody_models'],64)
        self.assertEqual(s['new_flexible_models'],4)
        self.assertEqual(s['Asp_Mg_contact_count'],4)
        self.assertEqual(s['joint_pass_count'],0)
        self.assertTrue(s['stop_rule_triggered'])
        self.assertFalse((root/'CD_rebuilt_seed48271').exists())
        self.assertFalse(s['candidate_rank_updated'])
        self.assertFalse(s['new_method_approved_for_candidates'])


if __name__=='__main__':
    unittest.main()
