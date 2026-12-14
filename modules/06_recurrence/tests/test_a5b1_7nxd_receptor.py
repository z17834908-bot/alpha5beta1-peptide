"""Guard against inventing connectivity while exporting incomplete receptors."""
import sys
from pathlib import Path
import unittest
from collections import defaultdict
import numpy as np
from Bio.PDB.Atom import Atom
from Bio.PDB.Residue import Residue
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
import prepare_a5b1_7nxd_receptor as prep


def residue(number, c, n):
    r = Residue((' ', number, ' '), 'ALA', ' ')
    for name, coord in [('C', c), ('N', n)]:
        r.add(Atom(name, np.array(coord, dtype=float), 10., 1., ' ', name, number, element=name))
    return r


class ReceptorPreparationTests(unittest.TestCase):
    def test_missing_sequence_is_never_bridged_even_if_atoms_close(self):
        self.assertFalse(prep.connected(residue(5, [0,0,0], [0,1,0]), residue(9, [2,0,0], [1.33,0,0])))

    def test_coordinate_break_splits_consecutive_residues(self):
        self.assertFalse(prep.connected(residue(5, [0,0,0], [0,1,0]), residue(6, [5,0,0], [4,0,0])))
        self.assertTrue(prep.connected(residue(5, [0,0,0], [0,1,0]), residue(6, [2,0,0], [1.33,0,0])))

    def test_bond_graph_excludes_13_but_not_distant_contacts(self):
        graph = defaultdict(set, {0:{1}, 1:{0,2}, 2:{1,3}, 3:{2}})
        excluded = prep.exclusion_pairs(graph)
        self.assertIn((0, 1), excluded)
        self.assertIn((0, 2), excluded)
        self.assertNotIn((0, 3), excluded)


if __name__ == '__main__':
    unittest.main()
