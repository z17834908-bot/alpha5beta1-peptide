"""Protect prospective scoring and the new six-residue chemistry mapping."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from a5b1_reference_ranking_check import (geometry_pairs, geometry_table, OXYGENS, CORE,
                                         protocol, weighted_score, WEIGHTS, save_model, heavy_manifest, score_reproduction)
from a5b1_unknown_start_reference import input_for_phase
from manage_a5b1_diverse_control import physical_assignments


class ReferenceRankingTests(unittest.TestCase):
    def test_large_CNS_score_rounding_is_checked_at_its_printed_precision(self):
        text=('REMARK HADDOCK score: 108787\n'
              'REMARK energies: 108673, 368.064, 4147.44, 4023.13, 4616.38, 108813, -139.539, 4.923211E-07\n'
              'REMARK Desolvation energy: 2.32766\nREMARK buried surface area: 763.572\n')
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'printed.pdb'; path.write_text(text)
            self.assertTrue(score_reproduction(path)['passed'])
            path.write_text(text.replace('score: 108787','score: 108790'))
            self.assertFalse(score_reproduction(path)['passed'])

    def test_hydrogen_nomenclature_normalization_keeps_all_heavy_coordinates(self):
        original={'receptor_residues':[{'atoms':{'N':[1,2,3],'CA':[4,5,6],'H':[0,0,0],'HB2':[7,8,9],'O':[9,8,7]}}]}
        normalized=heavy_manifest(original)
        self.assertEqual(normalized['source_H_D_atoms_excluded_from_coordinate_matching'],2)
        self.assertEqual(normalized['receptor_residues'][0]['atoms'],{'N':[1,2,3],'CA':[4,5,6],'O':[9,8,7]})
        self.assertIn('H',original['receptor_residues'][0]['atoms'])

    def test_observed_alternative_is_exported_once_with_its_coordinates(self):
        import numpy as np
        from Bio.PDB.Atom import Atom, DisorderedAtom
        from Bio.PDB.Chain import Chain
        from Bio.PDB.Model import Model
        from Bio.PDB.Residue import Residue
        from audit_a5b1_haddock_native import atoms
        model=Model(0); chain=Chain('A'); model.add(chain)
        residue=Residue((' ',1,' '),'GLY','A'); chain.add(residue)
        alternate=DisorderedAtom('CA')
        for label,occupancy,x in [('A',.4,1.),('B',.6,2.)]:
            alternate.disordered_add(Atom('CA',np.array([x,0.,0.]),1.,occupancy,label,' CA ',1,element='C'))
        residue.add(alternate)
        with tempfile.TemporaryDirectory() as directory:
            path=Path(directory)/'chosen.pdb'; save_model(model,path)
            saved=atoms(path)
            self.assertEqual(len(saved),1)
            self.assertEqual(float(saved['A',1,'CA'].coord[0]),2.)
            self.assertEqual(saved['A',1,'CA'].altloc,' ')

    def test_geometry_maps_to_GRGDSP_Asp4_and_dynamic_receptor_magnesium(self):
        pairs=geometry_pairs({'Mg':['A',3050,'MG+2']},'OD2')
        self.assertEqual(len(pairs),13)
        self.assertEqual({tuple(b[1:]) for a,b,lo,hi in pairs[:10]},set(OXYGENS))
        self.assertTrue(all(a==['A',3050,'MG+2'] for a,b,lo,hi in pairs[:10]))
        near=[(a,b,lo,hi) for a,b,lo,hi in pairs if hi<1000]
        self.assertEqual(near,[(['A',3050,'MG+2'],['B',4,'OD2'],1.8,2.4)])
        self.assertIn((['A',3050,'MG+2'],['B',4,'OD1'],3.,1000.),pairs)

    def test_serine_and_both_terminal_oxygens_are_included(self):
        self.assertIn((5,'OG'),OXYGENS)
        self.assertIn((6,'OXT'),OXYGENS)
        table=geometry_table({'Mg':['A',3008,'MG+2']},'OD1')
        self.assertIn('name "MG+2"',table)
        self.assertEqual(table.count('assign '),13)

    def test_experimental_core_is_RGD_at_2_3_4(self):
        self.assertEqual({k[1] for k in CORE},{2,3,4})
        self.assertEqual(len(CORE),12)

    def test_all_five_official_EM_terms_are_used_without_BSA(self):
        values={'vdw':13.,'elec':-100.,'desolv':7.,'air':4.,'bsa':1000.}
        self.assertAlmostEqual(weighted_score(values),.4)
        self.assertEqual(WEIGHTS,{'w_vdw':1.,'w_elec':.2,'w_desolv':1.,'w_air':.1,'w_bsa':0.})

    def test_protocol_mutation_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory); (root/'protocol.json').write_text(json.dumps({'scores':'tuned'}))
            with self.assertRaisesRegex(ValueError,'changed'):
                protocol(root)

    def test_score_phase_keeps_EM_weights_and_turns_off_complex_minimization(self):
        text=('eval ($nemsteps=200)\neval ($w_elec=0.2)\neval ($w_bsa=0.0)\n'
              'eval ($seg_end_2_1=6)\ncoor @@native_start.pdb\n'
              'eval ($input_pdb_filename_1="native_start.pdb")\nstop\n')
        with tempfile.TemporaryDirectory() as directory:
            p=Path(directory)/'score.inp'; p.write_text(input_for_phase(text,'score'))
            values=physical_assignments(p)
        self.assertEqual(values['nemsteps'],'0')
        self.assertEqual(values['w_elec'],'0.2')
        self.assertEqual(values['w_bsa'],'0.0')
        self.assertEqual(values['seg_end_2_1'],'6')


if __name__=='__main__':
    unittest.main()
