"""Check receptor-only placement mathematics and exported rigid peptide integrity."""
import json
import os
from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from a5b1_anchor_placement import circle_intersection,row_transform,fibonacci_directions
from audit_a5b1_haddock_native import atoms,fit
from audit_a5b1_restraint_metal import sha


class PlacementMathTests(unittest.TestCase):
    def test_intersection_points_satisfy_both_anchor_distances(self):
        a,b=np.array([0.,0.,0.]),np.array([5.,1.,2.])
        points=circle_intersection(a,b,6.,3.2,24,np.array([0.,1.,0.]))
        self.assertEqual(len(points),24)
        np.testing.assert_allclose(np.linalg.norm(points-a,axis=1),6.,atol=1e-12)
        np.testing.assert_allclose(np.linalg.norm(points-b,axis=1),3.2,atol=1e-12)

    def test_impossible_anchor_distance_is_not_faked(self):
        points=circle_intersection(np.zeros(3),np.array([20.,0.,0.]),2.,3.2,24,np.array([0.,1.,0.]))
        self.assertEqual(points.shape,(0,3))

    def test_two_anchor_transform_is_a_proper_rigid_rotation(self):
        a,b=np.array([1.,2.,3.]),np.array([1.,2.,7.])
        x,y=np.array([-3.,5.,2.]),np.array([1.,5.,2.])
        matrix,translation=row_transform(a,b,x,y,1.37)
        np.testing.assert_allclose(a@matrix+translation,x,atol=1e-12)
        np.testing.assert_allclose(b@matrix+translation,y,atol=1e-12)
        np.testing.assert_allclose(matrix@matrix.T,np.eye(3),atol=1e-12)
        self.assertAlmostEqual(np.linalg.det(matrix),1.)

    def test_sphere_grid_is_transformed_in_the_receptor_frame(self):
        basis=np.array([[0.,1.,0.],[-1.,0.,0.],[0.,0.,1.]])
        original=fibonacci_directions(42,np.eye(3))
        rotated=fibonacci_directions(42,basis)
        np.testing.assert_allclose(rotated,original@basis,atol=1e-12)
        np.testing.assert_allclose(np.linalg.norm(rotated,axis=1),1.,atol=1e-12)


@unittest.skipUnless(os.environ.get('A5B1_ANCHOR_ROOT'),'Set A5B1_ANCHOR_ROOT after generation and evaluation')
class ArchivedPlacementTests(unittest.TestCase):
    def root(self):
        return Path(os.environ['A5B1_ANCHOR_ROOT'])

    def test_exported_poses_keep_template_shape_and_chemical_identity(self):
        prep=json.loads((self.root()/'preparation.json').read_text())
        self.assertLessEqual(len(prep['poses']),64)
        self.assertGreaterEqual(len({r['conformer_id'] for r in prep['poses']}),4)
        for row in prep['poses']:
            template=atoms(Path(row['source']))
            pose=atoms(Path(row['path']))
            keys=[k for k,v in template.items() if k[0]=='B' and v.element not in ('H','D')]
            self.assertEqual(set(k for k in template if k[0]=='B'),set(k for k in pose if k[0]=='B'))
            self.assertLess(fit([template[k].coord for k in keys],[pose[k].coord for k in keys])[2],0.002)
            g=row['generation']
            near=pose['B',3,g['near_oxygen']].coord
            arg=pose['B',1,g['Arg_atom']].coord
            mg=pose['A',3010,'MG+2'].coord
            target=pose['A',227,g['receptor_Asp_O']].coord
            self.assertAlmostEqual(float(np.linalg.norm(near-mg)),2.1,delta=0.002)
            self.assertAlmostEqual(float(np.linalg.norm(arg-target)),3.2,delta=0.002)

    def test_new_generated_starts_are_not_reported_as_old_poses_or_blind_validation(self):
        root=self.root()
        prep=json.loads((root/'preparation.json').read_text())
        summary=json.loads((root/'unknown_start_summary.json').read_text())
        self.assertEqual(summary['existing_starting_poses'],0)
        self.assertEqual(summary['new_geometric_starting_poses'],len(prep['poses']))
        self.assertEqual(summary['new_score_jobs'],2*len(prep['poses']))
        self.assertFalse(summary['experimental_peptide_coordinates_supplied_to_calculation'])
        self.assertFalse(summary['independent_blind_benchmark'])
        self.assertFalse(summary['full_reference_method_validated'])
        self.assertFalse(summary['candidate_ranking_approved'])

    def test_official_preset_comparison_is_post_hoc_and_uses_all_eight_outputs(self):
        root=self.root()
        protocol=json.loads((root/'official_EM_preset_comparison_protocol.json').read_text())
        frozen=json.loads((root/'official_EM_preset_frozen_order.json').read_text())
        rows=json.loads((root/'refine_results.json').read_text())
        self.assertTrue(protocol['created_after_native_metrics_seen'])
        self.assertFalse(protocol['prospective_validation'])
        self.assertFalse(frozen['native_error_used'])
        self.assertEqual(len(frozen['all_eight']),8)
        weights=protocol['all_five_weights']['emref']
        scores=[]
        for r in rows:
            e=r['score_components']
            score=sum(weights['w_'+k]*e[k] for k in ('vdw','elec','desolv','air','bsa'))
            recorded=next(x for x in frozen['all_eight'] if x['file']==r['file'] and x['branch']==r['branch'])
            self.assertEqual(score,recorded['official_EM_preset_score'])
            self.assertEqual(sha(Path(r['output'])),r['output_sha256'])
            scores.append((score,r['file'],r['branch']))
        best=[]
        for filename in sorted({r['file'] for r in rows}):
            best.append(min(s for s in scores if s[1]==filename))
        best.sort(key=lambda r:(r[0],r[1]))
        self.assertEqual([(r[1],r[2]) for r in best],[(r['file'],r['branch']) for r in frozen['selected']])


if __name__=='__main__':
    unittest.main()
