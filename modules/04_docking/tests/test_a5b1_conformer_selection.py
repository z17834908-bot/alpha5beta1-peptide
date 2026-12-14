"""Prevent native-answer selection, fake diversity and duplicate computation."""
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest

import numpy as np
from haddock.libs.libontology import ModuleIO

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from audit_a5b1_conformer_selection import diversity_select, shape_distance
from run_a5b1_haddock_native import inject_frozen_selection
from summarize_a5b1_flexible_reference import audit_job
from summarize_a5b1_rebuilt_reference import audit_final_energy
from manage_a5b1_diverse_control import physical_assignments


class DiversityTests(unittest.TestCase):
    def shapes(self):
        a=np.random.default_rng(11).normal(size=(16,3))
        rot=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
        b=a@rot+[8,-7,5]
        c=a.copy()
        c[8:]+=np.array([4.,-3.,2.])
        return {1:a,2:b,3:c}

    def rows(self):
        return [{'file':'a','score':-10.,'conformer_id':1,'native_error':99},
                {'file':'b','score':-9.,'conformer_id':2,'native_error':0},
                {'file':'c','score':-8.,'conformer_id':3,'native_error':20}]

    def test_rigid_rotation_and_translation_do_not_create_fake_diversity(self):
        shapes=self.shapes()
        self.assertLess(shape_distance(shapes[1],shapes[2]),1e-10)
        chosen=diversity_select(self.rows(),shapes,count=2)
        self.assertEqual([r['file'] for r in chosen],['a','c'])

    def test_native_metrics_cannot_change_the_selection(self):
        rows=self.rows()
        before=[r['file'] for r in diversity_select(rows,self.shapes(),count=2)]
        for i,row in enumerate(rows):
            row['native_error']=-1e10*i
        self.assertEqual(before,[r['file'] for r in diversity_select(rows,self.shapes(),count=2)])

    def test_insufficient_distinct_shapes_stop_instead_of_filling_with_copies(self):
        with self.assertRaisesRegex(ValueError,'Only 2 distinct'):
            diversity_select(self.rows(),self.shapes(),count=3)

    def test_new_model_count_cannot_be_confused_with_reused_controls(self):
        with tempfile.TemporaryDirectory() as directory:
            p=Path(directory)
            (p/'final_restraint_energy_audit').mkdir()
            (p/'final_restraint_energy_audit/summary.json').write_text(json.dumps({'models':[{}, {}, {}],'passed':True}))
            with self.assertRaisesRegex(ValueError,'different expected model count'):
                audit_final_energy(p,expected_count=4)
        with self.assertRaisesRegex(ValueError,'one to four'):
            audit_job(Path('unused'),{},expected_count=5)

    def test_parameter_comparison_ignores_seed_but_not_force_weights(self):
        with tempfile.TemporaryDirectory() as directory:
            a,b=Path(directory)/'a.inp',Path(directory)/'b.inp'
            a.write_text('eval ($seed=918)\neval ($count=1)\neval ($hbond_cool3=1000)\n')
            b.write_text('eval ($seed=965)\neval ($count=2)\neval ($hbond_cool3=1000)\n')
            self.assertEqual(physical_assignments(a),physical_assignments(b))
            b.write_text('eval ($seed=965)\neval ($count=2)\neval ($hbond_cool3=2000)\n')
            self.assertNotEqual(physical_assignments(a),physical_assignments(b))

    def test_unused_false_component_defaults_do_not_hide_active_changes(self):
        with tempfile.TemporaryDirectory() as directory:
            a,b=Path(directory)/'a.inp',Path(directory)/'b.inp'
            base='eval ($ncomponents=2)\neval ($mol_shape_2=false)\n'
            a.write_text(base+'eval ($mol_shape_4=false)\n')
            b.write_text(base)
            self.assertEqual(physical_assignments(a),physical_assignments(b))
            b.write_text(base.replace('shape_2=false','shape_2=true'))
            self.assertNotEqual(physical_assignments(a),physical_assignments(b))
            b.write_text(base+'eval ($mol_shape_4=true)\n')
            self.assertNotEqual(physical_assignments(a),physical_assignments(b))


@unittest.skipUnless(os.environ.get('A5B1_DIVERSITY_ROOT'),'Set A5B1_DIVERSITY_ROOT for frozen-selection checks')
class FrozenSelectionTests(unittest.TestCase):
    def setUp(self):
        self.root=Path(os.environ['A5B1_DIVERSITY_ROOT'])
        self.plan=json.loads((self.root/'execution_plan.json').read_text())
        self.parent=Path(self.plan['parent'])

    def test_injected_IO_preserves_parent_seeds_and_uses_new_workspace_paths(self):
        with tempfile.TemporaryDirectory() as directory:
            work=Path(directory)
            (work/'run/1_rigidbody').mkdir(parents=True)
            (work/'run/0_topoaa').mkdir()
            for name in self.plan['new_starting_models']:
                shutil.copyfile(self.parent/'run/1_rigidbody'/name,work/'run/1_rigidbody'/name)
            for p in (self.parent/'run/0_topoaa').glob('*.psf'):
                shutil.copyfile(p,work/'run/0_topoaa'/p.name)
            record=inject_frozen_selection(work,self.parent,self.root/'execution_plan.json')
            io=ModuleIO()
            io.load(work/'run/2_seletop/io.json')
            self.assertEqual([m.file_name for m in io.output],self.plan['new_starting_models'])
            self.assertEqual([m.seed for m in io.output],self.plan['new_inherited_seeds'])
            self.assertTrue(all(Path(m.full_name).exists() for m in io.output))
            self.assertTrue(all(Path(t.full_name).exists() for m in io.output for t in m.topology))
            self.assertEqual(record['reused_not_recomputed'],['rigidbody_1.pdb'])

    def test_reused_control_cannot_be_silently_added_to_the_new_jobs(self):
        with tempfile.TemporaryDirectory() as directory:
            work=Path(directory)
            plan=dict(self.plan)
            plan['new_starting_models']=[*plan['new_starting_models'][:-1],plan['reused_starting_models'][0]]
            path=work/'bad_plan.json'
            path.write_text(json.dumps(plan))
            with self.assertRaisesRegex(ValueError,'exactly one reused'):
                inject_frozen_selection(work,self.parent,path)
            self.assertFalse((work/'run/2_seletop').exists())


@unittest.skipUnless(os.environ.get('A5B1_DIVERSITY_RESULT_ROOT'),'Set A5B1_DIVERSITY_RESULT_ROOT after the run')
class CompletedContrastTests(unittest.TestCase):
    def test_only_three_new_results_and_one_unchanged_reused_result_are_counted(self):
        root=Path(os.environ['A5B1_DIVERSITY_RESULT_ROOT'])
        s=json.loads((root/'diversity_control_summary.json').read_text())
        self.assertTrue(s['artifact_and_runtime_passed'])
        self.assertEqual((s['new_rigidbody_models'],s['new_flexible_models'],s['reused_flexible_models']),(0,3,1))
        self.assertEqual(s['new_dynamics_steps'],36000)
        self.assertEqual(sum(r['status']=='new_refinement' for r in s['comparison_provenance']),3)
        self.assertEqual(sum(r['status']=='previously_completed_not_rerun' for r in s['comparison_provenance']),1)
        self.assertFalse(s['selection_uses_native_answer'])
        self.assertFalse(s['candidate_rank_updated'])
        self.assertFalse(s['candidate_ranking_approved'])


if __name__=='__main__':
    unittest.main()
