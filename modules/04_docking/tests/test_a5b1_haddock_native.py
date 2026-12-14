"""Calibration safeguards; artifact regressions opt in through an environment path."""
import contextlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from Bio.PDB import MMCIFIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from prepare_a5b1_haddock_native import conformers
from audit_a5b1_haddock_native import atoms, fit, ligand_geometry_audit, restore_observed_receptor, topology_audit
from evaluate_a5b1_haddock_native import evaluate, evaluate_pose, prepare_reference
from probe_a5b1_cns_seeds import probe


class GeometryTests(unittest.TestCase):
    def test_date_sized_CNS_seed_is_rejected_before_work(self):
        runner = Path(__file__).resolve().parents[1]/'scripts/run_a5b1_haddock_native.py'
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)/'must_not_exist'
            result = subprocess.run([sys.executable,str(runner),'--inputs','unused','--root',str(root),
                                     '--scratch',str(root),'--executable','unused','--stage','rigidbody',
                                     '--seed','20261114'],capture_output=True,text=True)
            self.assertEqual(result.returncode,2)
            self.assertIn('alias',result.stderr)
            self.assertFalse(root.exists())

    def test_overlapping_model_seed_ranges_are_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            with self.assertRaisesRegex(ValueError,'Overlapping'):
                probe(Path('unused'),[917,918],64,Path(temp)/'probe')

    def test_fit_removes_only_rigid_motion(self):
        xyz = np.random.default_rng(7).normal(size=(20,3))
        rotation = np.array([[0,-1,0],[1,0,0],[0,0,1]])
        transformed = xyz @ rotation+[4,-8,3]
        r,t,rmsd = fit(transformed,xyz)
        self.assertLess(rmsd,1e-10)
        np.testing.assert_allclose(transformed @ r+t,xyz,atol=1e-10)

    def test_conformers_are_sequence_generated_diverse_and_distant(self):
        models,rejected = conformers(16,20261114,np.array([100.,0,0]))
        self.assertEqual(len(models),16)
        xyz = [np.asarray([a.coord for a in m.get_atoms()]) for m,_ in models]
        self.assertTrue(all(np.isfinite(x).all() for x in xyz))
        self.assertTrue(all(np.allclose(x.mean(0),[100,0,0]) for x in xyz))
        self.assertGreater(np.linalg.norm((xyz[0]-xyz[0].mean(0))-(xyz[1]-xyz[1].mean(0))),1)
        self.assertTrue(all(all(v>0 for v in data['chirality_volumes']) for _,data in models))
        self.assertTrue(all(1.25<data['proline_ring_A']<1.65 for _,data in models))


@unittest.skipUnless(os.environ.get('A5B1_NATIVE_BENCHMARK_ROOT'),'Set A5B1_NATIVE_BENCHMARK_ROOT for artifact regression tests')
class ArtifactTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        bench = Path(os.environ['A5B1_NATIVE_BENCHMARK_ROOT'])
        self.inputs = bench/'inputs_CD_v2'
        self.topology = self.root/'topology'
        self.topology.mkdir()
        source = bench/'CD_site_seed20261114/run/0_topoaa'
        for f in source.iterdir():
            if f.suffix in ('.pdb','.psf'):
                shutil.copyfile(f,self.topology/f.name)

    def test_restored_context_passes(self):
        result = topology_audit(self.inputs,self.topology)
        self.assertTrue(result['passed'],result['checks'])
        self.assertEqual(result['expected_glycosidic_edges'],13)
        self.assertEqual(result['actual_disulfides'],13)
        self.assertEqual(len(result['peptide_topology_reports']),16)

    def test_lost_metal_is_rejected(self):
        p = self.topology/'receptor_haddock.pdb'
        p.write_text(''.join(line for line in p.read_text().splitlines(True) if line[17:20]!='MG2'))
        result = topology_audit(self.inputs,self.topology)
        self.assertFalse(result['passed'])
        self.assertFalse(result['checks']['all_native_heavy_atoms_present'])

    def test_refinement_rejects_a_different_parent_seed(self):
        bench = Path(os.environ['A5B1_NATIVE_BENCHMARK_ROOT'])
        runner = Path(__file__).resolve().parents[1]/'scripts/run_a5b1_haddock_native.py'
        for stage in ('refine','flexref'):
            with self.subTest(stage=stage):
                root = self.root/('incompatible_'+stage)
                scratch = self.root/('scratch_'+stage)
                result = subprocess.run([sys.executable,str(runner),'--inputs',str(self.inputs),'--root',str(root),
                                         '--scratch',str(scratch),'--executable','unused','--stage',stage,
                                         '--seed','917','--from-job',str(bench/'CD_site_seed20261114')],
                                        capture_output=True,text=True)
                self.assertNotEqual(result.returncode,0)
                self.assertIn('Refinement parent is incomplete or differs',result.stderr)
                self.assertFalse((scratch/'run').exists())

    def _edit_psf(self,edit):
        path = self.topology/'receptor_haddock.psf'
        data = MMCIF2Dict(path)
        edit(data)
        # Audit-only corrupted fixtures need atom/bond loops. CNS exclusion
        # lists use separate loops with unequal lengths in the same category,
        # which Bio.PDB's generic writer cannot round-trip.
        data = {k:v for k,v in data.items() if k=='data_' or k.startswith(('_cns_mtf_atom.','_cns_mtf_bond.'))}
        out = MMCIFIO()
        out.set_dict(data)
        with path.open('w') as handle:
            out.save(handle)

    def test_wrong_ion_charge_is_rejected(self):
        def edit(d):
            i = d['_cns_mtf_atom.residue_name'].index('MG2')
            d['_cns_mtf_atom.charge'][i] = '0.0'
        self._edit_psf(edit)
        result = topology_audit(self.inputs,self.topology)
        self.assertFalse(result['checks']['ion_count_and_charge'])
        self.assertFalse(result['passed'])

    def test_missing_glycosidic_edge_is_rejected(self):
        manifest = json.loads((self.inputs/'input_manifest.json').read_text())
        ends = manifest['glycosidic_bonds'][0]
        def edit(d):
            ids = { (int(rid),name):atom_id for rid,name,atom_id in
                    zip(d['_cns_mtf_atom.residue_id'],d['_cns_mtf_atom.atom_name'],d['_cns_mtf_atom.id']) if rid.strip()}
            target = {ids[e['residue'],e['atom']] for e in ends}
            row = next(i for i,(a,b) in enumerate(zip(d['_cns_mtf_bond.id[1]'],d['_cns_mtf_bond.id[2]'])) if {a,b}==target)
            for k in ('_cns_mtf_bond.id[1]','_cns_mtf_bond.id[2]'):
                d[k].pop(row)
        self._edit_psf(edit)
        result = topology_audit(self.inputs,self.topology)
        self.assertFalse(result['checks']['glycosidic_edges_exact'])
        self.assertFalse(result['passed'])

    def test_restoration_does_not_need_native_peptide_file(self):
        only_manifest = self.root/'manifest_only'
        only_manifest.mkdir()
        shutil.copyfile(self.inputs/'input_manifest.json',only_manifest/'input_manifest.json')
        result = restore_observed_receptor(only_manifest,self.topology)
        self.assertFalse(result['native_ligand_coordinates_used'])
        observed = json.loads((only_manifest/'input_manifest.json').read_text())['receptor_residues']
        actual = atoms(self.topology/'receptor_haddock.pdb')
        for residue in observed:
            for name,coord in residue['atoms'].items():
                np.testing.assert_allclose(actual['A',residue['new_number'],name].coord,coord,atol=1e-4)
        with self.assertRaises(ValueError):
            restore_observed_receptor(only_manifest,self.topology)

    def _native_pose(self,path,ligand_shift=0,score=0):
        lines = ['REMARK HADDOCK score: '+str(score)+'\n']
        for source,shift in ((self.inputs/'receptor.pdb',0),(self.inputs/'native_peptide_EVALUATION_ONLY.pdb',ligand_shift)):
            for line in source.read_text().splitlines(True):
                if line.startswith(('ATOM','HETATM')):
                    if shift:
                        line = line[:30]+f'{float(line[30:38])+shift:8.3f}'+line[38:]
                    lines.append(line)
        path.write_text(''.join(lines)+'END\n')

    def test_native_answer_is_a_positive_evaluation_control(self):
        pose = self.root/'native_evaluation_control.pdb'
        self._native_pose(pose)
        result = evaluate_pose(pose,prepare_reference(self.inputs))
        self.assertTrue(result['passed'],result)
        self.assertLess(result['native_core_backbone_rmsd_A'],1e-3)
        self.assertEqual(result['native_protein_residue_pair_contact_recall'],1)
        self.assertTrue(1.7<result['Mg_Asp_OD_min_A']<2.2)

    def test_native_core_does_not_masquerade_as_full_ligand(self):
        result = ligand_geometry_audit(self.inputs/'native_peptide_EVALUATION_ONLY.pdb')
        self.assertFalse(result['passed'])
        self.assertFalse(result['checks']['full_sequence_and_numbering'])

    def test_docking_ligand_has_ring_chirality_and_all_atoms(self):
        bench = Path(os.environ['A5B1_NATIVE_BENCHMARK_ROOT'])
        result = ligand_geometry_audit(bench/'CD_site_seed20261114/run/1_rigidbody/rigidbody_1.pdb')
        self.assertTrue(result['passed'],result)

    def test_native_answer_cannot_choose_top_four(self):
        poses = self.root/'poses'
        poses.mkdir()
        for i in range(4):
            self._native_pose(poses/f'wrong_{i}.pdb',ligand_shift=30+i,score=-100+i)
        self._native_pose(poses/'native_answer.pdb',score=0)
        with contextlib.redirect_stdout(io.StringIO()):
            result = evaluate(self.inputs,poses,self.root/'evaluation')
        self.assertFalse(result['top4_any_passed'])
        self.assertEqual(result['oracle_best_RMSD_sampling_diagnostic_only']['rank'],5)
        self.assertTrue(result['oracle_best_RMSD_sampling_diagnostic_only']['passed'])


if __name__ == '__main__':
    unittest.main()
