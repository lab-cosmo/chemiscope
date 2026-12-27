import unittest

import MDAnalysis as mda
import numpy as np
from MDAnalysis.coordinates.memory import MemoryReader

import chemiscope


POSITIONS = np.array(
    [[[0, 0, 0], [1, 1, 1], [2, 2, 5]], [[0.1, 0, 0], [1, 1.1, 1], [2, 2, 5.1]]]
)
VELOCITIES = np.array(
    [[[0, 0, 1], [1, 1, 1], [2, 2, 5]], [[0.1, 0, 2], [1, 1.1, 1], [2, 2, 5.1]]]
)
FORCES = np.array(
    [[[0, 0, 3], [1, 1, 1], [2, 2, 5]], [[0.1, 0, 4], [1, 1.1, 1], [2, 2, 5.1]]]
)


def create_test_universe(has_velocities=True, has_forces=True):
    u = mda.Universe.empty(
        n_atoms=3, trajectory=True, velocities=has_velocities, forces=has_forces
    )
    u.add_TopologyAttr("type", ["C", "O", "O"])
    properties = {
        "velocities": VELOCITIES,
        "forces": FORCES,
    }
    if not has_forces:
        del properties["forces"]

    if not has_velocities:
        del properties["velocities"]

    u.trajectory = MemoryReader(
        coordinate_array=POSITIONS,
        order="fac",
        n_atoms=3,
        n_frames=2,
        **properties,
    )

    return u


class TestStructures(unittest.TestCase):
    """Conversion of structure data to chemiscope JSON"""

    def test_structures(self):
        u = create_test_universe()
        data = chemiscope.create_input(u.atoms)
        self.assertTrue(np.allclose(len(data["structures"]), 2))
        self.assertTrue(np.allclose(data["structures"][0]["size"], 3))
        self.assertEqual(data["structures"][0]["names"], ["C", "O", "O"])
        self.assertTrue(np.allclose(data["structures"][0]["x"], [0, 1, 2]))
        self.assertTrue(np.allclose(data["structures"][0]["y"], [0, 1, 2]))
        self.assertTrue(np.allclose(data["structures"][0]["z"], [0, 1, 5]))
        self.assertTrue(np.allclose(data["structures"][1]["x"], [0.1, 1, 2]))
        self.assertTrue(np.allclose(data["structures"][1]["y"], [0, 1.1, 2]))
        self.assertTrue(np.allclose(data["structures"][1]["z"], [0, 1, 5.1]))
        self.assertEqual(data["structures"][0].get("cell"), None)
        structure = u.copy()
        structure.dimensions = [23, 22, 11, 90, 90, 90]
        data = chemiscope.create_input(structure.atoms)
        self.assertEqual(len(data["structures"]), 2)
        self.assertEqual(data["structures"][0]["cell"], [23, 0, 0, 0, 22, 0, 0, 0, 11])

        structure = u.copy()
        structure.dimensions = [23, 22, 11, 120, 90, 70]
        data = chemiscope.create_input(structure.atoms)
        self.assertEqual(len(data["structures"]), 2)

        cell = [
            23.0,
            0.0,
            0.0,
            7.5244431531647145,
            20.673237657289985,
            0.0,
            0.0,
            -5.852977748617515,
            9.313573507209156,
        ]
        self.assertTrue(np.allclose(data["structures"][0]["cell"], cell))


class TestExtractProperties(unittest.TestCase):
    """Properties extraction"""

    def test_properties(self):
        u = create_test_universe()
        properties = chemiscope.extract_properties(u.atoms)
        self.assertTrue(
            np.allclose(properties["velocities"]["values"], VELOCITIES.reshape(-1, 3))
        )
        self.assertTrue(
            np.allclose(properties["forces"]["values"], FORCES.reshape(-1, 3))
        )

    def test_missing_properties(self):
        u = create_test_universe(has_forces=False)
        properties = chemiscope.extract_properties(u.atoms)
        self.assertFalse("forces" in properties)

    def test_properties_in_input(self):
        # the extracted properties can be used directly in `create_input`
        u = create_test_universe()
        data = chemiscope.create_input(
            u.atoms,
            properties=chemiscope.extract_properties(u.atoms),
            environments=chemiscope.all_atomic_environments(u.atoms),
        )
        self.assertEqual(len(data["environments"]), 6)
        values = data["properties"]["velocities[3]"]["values"]
        self.assertTrue(np.allclose(values, VELOCITIES[:, :, 2].flatten()))

    def test_current_frame(self):
        # the position in the trajectory does not matter
        u = create_test_universe()
        u.trajectory[1]
        properties = chemiscope.extract_properties(u.atoms)
        self.assertTrue(
            np.allclose(properties["forces"]["values"], FORCES.reshape(-1, 3))
        )

    def test_environments(self):
        u = create_test_universe()
        environments = [(0, 2, 3.5), (1, 0, 3.5)]
        properties = chemiscope.extract_properties(u.atoms, environments=environments)
        expected = [VELOCITIES[0, 2], VELOCITIES[1, 0]]
        self.assertTrue(np.allclose(properties["velocities"]["values"], expected))

    def test_atom_selection(self):
        # environments are numbered inside the group, not in the universe
        ag = create_test_universe().atoms[1:]
        environments = chemiscope.all_atomic_environments(ag, cutoff=2.0)
        self.assertEqual(
            environments, [(0, 0, 2.0), (0, 1, 2.0), (1, 0, 2.0), (1, 1, 2.0)]
        )

        properties = chemiscope.extract_properties(ag, environments=environments)
        expected = VELOCITIES[:, 1:].reshape(-1, 3)
        self.assertTrue(np.allclose(properties["velocities"]["values"], expected))

        data = chemiscope.create_input(
            ag, properties=properties, environments=environments
        )
        self.assertEqual(len(data["environments"]), 4)


if __name__ == "__main__":
    unittest.main()
