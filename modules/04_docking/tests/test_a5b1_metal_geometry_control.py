"""Chemical identity, equivalent oxygen symmetry and frozen-selection safeguards."""
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from types import SimpleNamespace

import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from a5b1_metal_geometry_control import (OXYGENS, geometry_pairs, geometry_table, geometry_measurements,
    refinement_input, select_by_score, verify_sequence)
from manage_a5b1_diverse_control import physical_assignments


class GeometryTests(unittest.TestCase):
    def coordinates(self):
        c={('A',3010,'MG+2'):np.array([0.,0.,0.]),('A',1132,'OG'):np.array([0.,2.1,0.]),
           ('A',1134,'OG'):np.array([0.,0.,2.1]),('A',1229,'OE1'):np.array([0.,-2.1,0.])}
        for i,(resid,name) in enumerate(OXYGENS):
            c['B',resid,name]=np.array([6.+i,5.,5.])
        c['B',3,'OD1']=np.array([2.1,0.,0.])
        c['B',3,'OD2']=np.array([4.,0.,0.])
        return c

    def test_complete_declared_oxygen_chemistry_has_twelve_literal_pairs(self):
        for branch in ('OD1','OD2'):
            pairs=geometry_pairs(branch)
            self.assertEqual(len(pairs),12)
            self.assertEqual(len({r[1] for r in pairs[:9]}),9)
            self.assertIn('name "MG+2"',geometry_table(branch))
            self.assertEqual(geometry_table(branch).count('assign '),12)

    def test_oxygen_label_exchange_preserves_best_branch_geometry(self):
        c=self.coordinates()
        a=min(geometry_measurements(c,b)['squared_violation_sum_A2'] for b in ('OD1','OD2'))
        c['B',3,'OD1'],c['B',3,'OD2']=c['B',3,'OD2'],c['B',3,'OD1']
        b=min(geometry_measurements(c,b)['squared_violation_sum_A2'] for b in ('OD1','OD2'))
        self.assertEqual(a,0.)
        self.assertEqual(a,b)

    def test_two_close_Asp_oxygens_cannot_evade_both_branches(self):
        c=self.coordinates()
        c['B',3,'OD2']=np.array([0.,0.,-2.1])
        self.assertTrue(all(geometry_measurements(c,b)['squared_violation_sum_A2']>0 for b in ('OD1','OD2')))

    def test_other_oxygen_contact_is_checked_even_when_Asp_is_correct(self):
        c=self.coordinates()
        c['B',4,'OD1']=np.array([-2.1,0.,0.])
        self.assertTrue(all(geometry_measurements(c,b)['squared_violation_sum_A2']>0 for b in ('OD1','OD2')))

    def test_occupied_receptor_direction_is_checked(self):
        c=self.coordinates()
        c['B',3,'OD1']=np.array([0.,2.1,0.])
        self.assertGreater(geometry_measurements(c,'OD1')['squared_violation_sum_A2'],0)

    def test_branch_selection_ignores_native_error(self):
        rows=[{'branch':'OD1','evaluation':{'score':-100.,'native_core_backbone_rmsd_A':99}},
              {'branch':'OD2','evaluation':{'score':-90.,'native_core_backbone_rmsd_A':0}}]
        self.assertEqual(select_by_score(rows)['branch'],'OD1')
        rows[0]['evaluation']['native_core_backbone_rmsd_A']=0
        rows[1]['evaluation']['native_core_backbone_rmsd_A']=999
        self.assertEqual(select_by_score(rows)['branch'],'OD1')

    def test_non_RGD_candidate_is_rejected_before_simulation(self):
        fake={('B',i,'CA'):SimpleNamespace(parent=SimpleNamespace(resname='ALA')) for i in range(1,6)}
        with patch('a5b1_metal_geometry_control.atoms',return_value=fake):
            with self.assertRaisesRegex(ValueError,'only accepts complete RGDNP'):
                verify_sequence(Path('unused'))

    def test_refinement_input_keeps_physics_and_does_not_fix_peptide_to_answer(self):
        source=('eval ($hbond_cool3=1000)\neval ($mdsteps_rigid=0)\ncoor @@native_start.pdb\n'
                'eval ($input_pdb_filename_1="native_start.pdb")\nwrite coordinates output=$output_pdb_filename end\nstop\n')
        result=refinement_input(source)
        self.assertNotIn('fix sele',result)
        self.assertEqual(result.count('coor @@'),1)
        self.assertIn('coor @@start.pdb',result)
        with tempfile.TemporaryDirectory() as directory:
            a,b=Path(directory)/'a.inp',Path(directory)/'b.inp'
            a.write_text(source)
            b.write_text(result)
            self.assertEqual(physical_assignments(a),physical_assignments(b))


@unittest.skipUnless(os.environ.get('A5B1_METAL_GEOMETRY_ROOT'),'Set A5B1_METAL_GEOMETRY_ROOT for archived controls')
class ArchivedControls(unittest.TestCase):
    def root(self):
        return Path(os.environ['A5B1_METAL_GEOMETRY_ROOT'])

    def test_static_controls_reject_actual_Mg_errors_without_native_penalty(self):
        s=json.loads((self.root()/'static_summary.json').read_text())
        self.assertTrue(s['passed'])
        self.assertEqual(len(s['CNS_static_calls']),16)
        index={r['pose']:r for r in s['rows']}
        self.assertEqual(index['native_reference']['minimum_CNS_geometry_energy'],0)
        self.assertEqual(index['native_swapped']['minimum_CNS_geometry_energy'],0)
        self.assertGreater(index['wrong_dual_oxygen_score_first']['minimum_CNS_geometry_energy'],0)

    def test_local_batch_is_bounded_and_selected_without_answer_metrics(self):
        s=json.loads((self.root()/'geometry_refinement_summary.json').read_text())
        self.assertEqual(s['new_local_minimum_results'],6)
        self.assertEqual(s['new_MD_steps'],0)
        self.assertEqual(s['new_rigidbody_sampling'],0)
        self.assertFalse(s['blind_redocking_success'])
        self.assertFalse(s['selection_uses_native_RMSD'])
        self.assertFalse(s['candidate_rank_updated'])
        self.assertFalse(s['candidate_ranking_approved'])
        self.assertTrue(all(r['physical_assignments_match_zero_MD_source'] for r in s['all_results']))
        for selected in s['selected_by_score']:
            group=[r for r in s['all_results'] if r['case']==selected['case']]
            self.assertEqual(selected['branch'],select_by_score(group)['branch'])

    def test_six_final_energies_reproduce_with_a_prior_coordinate_rounding_bound(self):
        e=json.loads((self.root()/'final_energy_checks/summary.json').read_text())
        self.assertTrue(e['passed'])
        self.assertEqual(len(e['models']),6)
        self.assertTrue(e['bound_was_analytic_not_fitted_to_observed_errors'])
        self.assertTrue(all(r['absolute_error']<=r['conservative_energy_error_bound'] for r in e['models']))


if __name__=='__main__':
    unittest.main()
