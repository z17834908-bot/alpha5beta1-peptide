"""Protect answer-free input assembly, frozen selection and unchanged score poses."""
import json
import os
from pathlib import Path
from types import SimpleNamespace
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from a5b1_unknown_start_reference import input_for_phase,relative_ligand_change
from audit_a5b1_conformer_selection import diversity_select
from manage_a5b1_diverse_control import physical_assignments


SOURCE=('eval ($nemsteps=200)\neval ($mdsteps_rigid=0)\neval ($hbond_cool3=1000)\n'
        'coor @@native_start.pdb\neval ($input_pdb_filename_1="native_start.pdb")\nstop\n')


class PhaseInputTests(unittest.TestCase):
    def assignments(self,text):
        with tempfile.TemporaryDirectory() as directory:
            p=Path(directory)/'input.inp'
            p.write_text(text)
            return physical_assignments(p)

    def test_scoring_only_disables_complex_minimization(self):
        before=self.assignments(SOURCE)
        after=self.assignments(input_for_phase(SOURCE,'score'))
        self.assertEqual({k:(before.get(k),after.get(k)) for k in set(before)|set(after) if before.get(k)!=after.get(k)},
                         {'nemsteps':('200','0')})
        self.assertNotIn('native_start.pdb',input_for_phase(SOURCE,'score'))

    def test_local_refinement_retains_all_original_assignments(self):
        self.assertEqual(self.assignments(SOURCE),self.assignments(input_for_phase(SOURCE,'refine')))
        self.assertNotIn('native_start.pdb',input_for_phase(SOURCE,'refine'))

    def test_unknown_phase_rejected(self):
        with self.assertRaisesRegex(ValueError,'Unknown phase'):
            input_for_phase(SOURCE,'native_guided')


class CoordinateRetentionTests(unittest.TestCase):
    def coordinates(self,move_ligand=False):
        values={('A',1,'CA'):[0.,0.,0.],('A',2,'CA'):[1.,0.,0.],('A',3,'CA'):[0.,1.,0.],('B',1,'CA'):[0.,0.,2.]}
        a={k:SimpleNamespace(coord=np.asarray(v),element='C') for k,v in values.items()}
        rotation=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
        b={k:SimpleNamespace(coord=atom.coord@rotation+np.array([20.,-7.,3.]),element='C') for k,atom in a.items()}
        if move_ligand:
            b['B',1,'CA'].coord+=np.array([0.,0.,2.])
        return a,b

    def test_global_rotation_is_not_mistaken_for_pose_movement(self):
        with patch('a5b1_unknown_start_reference.atoms',side_effect=self.coordinates()):
            self.assertLess(relative_ligand_change(Path('before'),Path('after'))['ligand_heavy_max_change_A'],1e-10)

    def test_ligand_movement_relative_to_receptor_is_detected(self):
        with patch('a5b1_unknown_start_reference.atoms',side_effect=self.coordinates(True)):
            self.assertAlmostEqual(relative_ligand_change(Path('before'),Path('after'))['ligand_heavy_max_change_A'],2.)


@unittest.skipUnless(os.environ.get('A5B1_UNKNOWN_START_ROOT'),'Set A5B1_UNKNOWN_START_ROOT after completion')
class ArchivedRunTests(unittest.TestCase):
    def root(self):
        return Path(os.environ['A5B1_UNKNOWN_START_ROOT'])

    def test_all_128_scores_retain_coordinates_and_receive_no_native_coordinate_file(self):
        root=self.root()
        results=json.loads((root/'score_results.json').read_text())
        self.assertEqual(len(results),128)
        for r in results:
            self.assertFalse(r['experimental_peptide_coordinates_supplied'])
            self.assertEqual(r['new_MD_steps'],0)
            self.assertLessEqual(r['coordinate_change_relative_to_its_own_start']['ligand_heavy_max_change_A'],0.003)
        self.assertFalse(any('native' in p.name.lower() for p in root.rglob('*.pdb')))

    def test_selection_can_be_rebuilt_using_scores_and_mutual_shapes_alone(self):
        root=self.root()
        scores=json.loads((root/'score_results.json').read_text())
        frozen=json.loads((root/'frozen_preselection.json').read_text())
        shapes={int(k):np.asarray(v) for k,v in json.loads((root/'starting_shapes.json').read_text()).items()}
        by_pose=[]
        for name in sorted({r['file'] for r in scores}):
            group=[r for r in scores if r['file']==name]
            first=min(group,key=lambda r:(r['score'],r['branch']))
            by_pose.append({'file':name,'score':first['score'],'conformer_id':first['conformer_id']})
        selected=diversity_select(by_pose,shapes,count=4,minimum_rmsd=0.5)
        self.assertEqual([r['file'] for r in selected],[r['file'] for r in frozen['selected']])
        self.assertFalse(frozen['native_answer_used'])

    def test_eight_refinements_and_final_branch_choices_do_not_overstate_validation(self):
        root=self.root()
        rows=json.loads((root/'refine_results.json').read_text())
        final=json.loads((root/'frozen_final_selection.json').read_text())
        summary=json.loads((root/'unknown_start_summary.json').read_text())
        self.assertEqual(len(rows),8)
        self.assertEqual(len(final['selected']),4)
        for selected in final['selected']:
            best=min([r for r in rows if r['file']==selected['file']],key=lambda r:(r['score'],r['branch']))
            self.assertEqual(selected['branch'],best['branch'])
        self.assertFalse(summary['experimental_peptide_coordinates_supplied_to_calculation'])
        self.assertFalse(summary['native_answer_used_for_selection'])
        self.assertFalse(summary['full_reference_method_validated'])
        self.assertFalse(summary['candidate_ranking_approved'])
        self.assertEqual(summary['new_candidate_runs'],0)
        self.assertEqual(summary['top4_joint_pass_count'],sum(r['joint_passed'] for r in summary['selected_top4']))


if __name__=='__main__':
    unittest.main()
