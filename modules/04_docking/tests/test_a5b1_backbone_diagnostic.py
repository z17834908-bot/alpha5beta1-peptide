"""Scientific guardrails for paired, sequence-preserving torsion probes."""
import sys
from pathlib import Path
import unittest
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import a5b1_backbone_diagnostic as d
from audit_a5b1_restraint_metal import psf_atoms


class BackboneDiagnosticTests(unittest.TestCase):
    def test_all_original_sequences_keep_covalent_lengths_and_chirality(self):
        rows=d.read(d.PARENT/'all_metrics.json')
        # Include every candidate and every shape, including all Pro/Cys forms.
        for idx in range(1,10):
            for shape in range(1,5):
                row=min((r for r in rows if r['index']==idx and r['shape']==shape and r['contact_qualified']),key=lambda r:(r['score'],r['job']))
                _,keys,xyz=d.pdb_arrays(row['output']);lookup={k:i for i,k in enumerate(keys)}
                psf=psf_atoms(Path(row['psf']));atom_ids={a['id']:lookup[('B',int(a['residue_id']),a['atom_name'])] for a in psf}
                table=MMCIF2Dict(row['psf'])
                raw=list(zip(table['_cns_mtf_bond.id[1]'],table['_cns_mtf_bond.id[2]']))
                self.assertTrue(all((a,b)==('-1','-1') or (a in atom_ids and b in atom_ids) for a,b in raw))
                bonds=np.array([(atom_ids[a],atom_ids[b]) for a,b in raw if (a,b)!=('-1','-1')])
                distances=lambda a:np.linalg.norm(a[bonds[:,0]]-a[bonds[:,1]],axis=1)
                rec=[i for i,k in enumerate(keys) if k[0]=='A']
                for pivot,angle in ((5,60),(5,-60),(10,60),(10,-60)):
                    new=d.perturb(keys,xyz,pivot,angle)
                    np.testing.assert_allclose(distances(new),distances(xyz),atol=1e-10)
                    np.testing.assert_array_equal(new[rec],xyz[rec])
                    for resid in range(1,16):
                        if ('B',resid,'CB') not in lookup:continue
                        def volume(a):
                            center=a[lookup['B',resid,'CA']]
                            return np.linalg.det([a[lookup['B',resid,n]]-center for n in ('N','C','CB')])
                        self.assertAlmostEqual(volume(xyz),volume(new),places=9)

    def test_angle_change_is_real_and_reversible(self):
        row=d.read(d.PARENT/'all_metrics.json')[0]
        _,keys,xyz=d.pdb_arrays(row['output'])
        new=d.perturb(keys,xyz,5,60)
        lookup={k:i for i,k in enumerate(keys)};bb=[lookup[k] for k in d.KEYS]
        self.assertGreater(d.fit(new[bb],xyz[bb])[2],.1)
        restored=d.perturb(keys,new,5,-60)
        self.assertLess(d.fit(restored[bb],xyz[bb])[2],1e-10)

    def test_invalid_or_unqualified_controls_cannot_make_positive_flags(self):
        for valid,control in ((False,True),(True,False),(False,False)):
            self.assertFalse(any(d.diagnostic_flags(valid,control,0,1,3,-10).values()))

    def test_local_return_is_not_distinct_backbone(self):
        flags=d.diagnostic_flags(True,True,.5,.8,.4,-5)
        self.assertTrue(flags['local_return']);self.assertFalse(flags['distinct_lower_score'])

    def test_extra_perturbations_do_not_inflate_shape_support(self):
        rows=[dict(job=str(i),shape=1,score=-20,contact_qualified=True,contacts=[dict(receptor_residue=1,peptide_residue=j,protein=True,receptor_name='ALA') for j in (1,2,3)]) for i in range(5)]
        groups=d.rb.cluster_region(rows,{r['job']:np.zeros((60,3)) for r in rows})
        self.assertTrue(all(g['shape_count']==1 and not g['robustness_flag'] for g in groups))


if __name__=='__main__':unittest.main()
