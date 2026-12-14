import os
import sys
import tempfile
import unittest
from typing import Dict, List, Optional
from unittest import mock

import ase.build
import numpy as np
import torch
from metatensor.torch import Labels, TensorBlock, TensorMap
from metatomic.torch import AtomisticModel, ModelMetadata, ModelOutput, System

import chemiscope


try:
    import metatomic

    HAS_METATOMIC_CORE = hasattr(metatomic, "NumpyModel")
except ImportError:
    HAS_METATOMIC_CORE = False

if HAS_METATOMIC_CORE:
    # metatomic-torch from metatomic-core renames the capabilities of TorchScript models
    from metatomic.torch import LegacyModelCapabilities as ModelCapabilities
else:
    from metatomic.torch import ModelCapabilities


STRUCTURES = [ase.build.molecule(name) for name in ["H2O", "NH3", "CH4", "CH3CH2OH"]]
for i, atoms in enumerate(STRUCTURES):
    atoms.positions += i


class SumOfPositions(torch.nn.Module):
    def forward(
        self,
        systems: List[System],
        outputs: Dict[str, ModelOutput],
        selected_atoms: Optional[Labels] = None,
    ) -> Dict[str, TensorMap]:
        values = torch.stack([system.positions.sum(dim=0) for system in systems])

        block = TensorBlock(
            values=values,
            samples=Labels(["system"], torch.arange(len(systems)).reshape(-1, 1)),
            components=[],
            properties=Labels(["xyz"], torch.tensor([[0], [1], [2]])),
        )

        return {"feature": TensorMap(Labels(["_"], torch.tensor([[0]])), [block])}


def sum_of_positions_model():
    capabilities = ModelCapabilities(
        outputs={"feature": ModelOutput(sample_kind="system")},
        atomic_types=[1, 6, 7, 8],
        length_unit="angstrom",
        interaction_range=0.0,
        supported_devices=["cpu"],
        dtype="float64",
    )

    return AtomisticModel(SumOfPositions().eval(), ModelMetadata(), capabilities)


@unittest.skipUnless(HAS_METATOMIC_CORE, "metatomic-core is not installed")
class TestExplore(unittest.TestCase):
    def test_batches(self):
        expected = np.array([atoms.positions.sum(axis=0) for atoms in STRUCTURES])

        for batch_size in [None, 1, 3]:
            featurizer = chemiscope.metatomic_featurizer(
                metatomic.torch.LegacyModel(sum_of_positions_model()),
                batch_size=batch_size,
            )
            features = featurizer(STRUCTURES, None)

            np.testing.assert_allclose(features, expected)

    def test_ecumetric(self):
        try:
            featurizer = chemiscope.get_featurizer("ecumetric-1.0")
        except OSError as e:
            self.skipTest(f"could not download the ecumetric model: {e}")

        features = featurizer(STRUCTURES, None)

        self.assertEqual(features.shape, (len(STRUCTURES), 8))

    def test_legacy_model_must_be_wrapped(self):
        with self.assertRaises(TypeError) as cm:
            chemiscope.metatomic_featurizer(sum_of_positions_model())
        self.assertEqual(
            str(cm.exception),
            "`model` must be a path or a metatomic.BaseModel, got AtomisticModel; "
            "wrap a metatomic.torch.AtomisticModel in metatomic.torch.LegacyModel "
            "to use it",
        )


def neighbors_model(sample_kinds=("system", "atom")):
    """
    metatomic-core model in nanometers, with features the positions and the number of
    neighbors of each atom, summed over the system for per-system features.
    """
    from metatensor import Labels, TensorBlock, TensorMap

    pairs = metatomic.PairListOptions(cutoff=0.15, full_list=True, strict=True)

    class Neighbors(metatomic.NumpyModel):
        def capabilities(self):
            return metatomic.ModelCapabilities(
                atomic_types=[1, 6, 7, 8],
                interaction_range=0.15,
                length_unit="nm",
                supported_devices=["cpu"],
                dtype="float64",
                outputs=[
                    metatomic.Quantity(name="feature", unit="", sample_kind=kind)
                    for kind in sample_kinds
                ],
            )

        def metadata(self):
            return metatomic.ModelMetadata()

        def requested_pair_lists(self, requested_outputs):
            return [pairs]

        def execute_inner(self, systems, selected_atoms, requested_outputs):
            per_atom = [
                np.column_stack(
                    [
                        system.positions,
                        np.bincount(
                            system.pairs(pairs).samples.column("first_atom"),
                            minlength=len(system),
                        ),
                    ]
                )
                for system in systems
            ]
            if requested_outputs[0].sample_kind == "system":
                values = np.array([features.sum(axis=0) for features in per_atom])
                samples = Labels.range("system", len(systems))
            else:
                values = np.concatenate(per_atom)
                samples = Labels(
                    ["system", "atom"],
                    np.array(
                        [(s, a) for s, f in enumerate(per_atom) for a in range(len(f))],
                        dtype=np.int32,
                    ),
                )
                if selected_atoms is not None:
                    keep = [samples.position(entry) for entry in selected_atoms]
                    values = values[keep]
                    samples = Labels(samples.names, samples.values[keep])

            block = TensorBlock(values, samples, [], Labels.range("feature", 4))
            return [TensorMap(Labels.single(), [block])]

    return Neighbors()


SCALED_MODEL = """
import numpy as np
from metatensor import Labels, TensorBlock, TensorMap

import metatomic


class Scaled(metatomic.NumpyModel):
    \"\"\"Sum of the positions of each system, multiplied by the `scale` option\"\"\"

    def __init__(self):
        self.scale = 1.0

    def set_options(self, options):
        self.scale = float(options.pop("scale", "1"))
        if len(options) != 0:
            raise ValueError(f"unknown options: {', '.join(options)}")

    def capabilities(self):
        return metatomic.ModelCapabilities(
            atomic_types=[1, 6, 7, 8],
            interaction_range=0.0,
            length_unit="angstrom",
            supported_devices=["cpu"],
            dtype="float64",
            outputs=[metatomic.Quantity(name="feature", unit="", sample_kind="system")],
        )

    def metadata(self):
        return metatomic.ModelMetadata()

    def requested_pair_lists(self, requested_outputs):
        return []

    def execute_inner(self, systems, selected_atoms, requested_outputs):
        values = np.array([self.scale * s.positions.sum(axis=0) for s in systems])
        samples = Labels.range("system", len(systems))
        block = TensorBlock(values, samples, [], Labels.range("xyz", 3))
        return [TensorMap(Labels.single(), [block])]


model = Scaled()
"""


def neighbors(atoms):
    distances = np.linalg.norm(atoms.positions[:, None] - atoms.positions, axis=-1)
    return ((distances < 1.5).sum(axis=1) - 1)[:, None]


@unittest.skipUnless(HAS_METATOMIC_CORE, "metatomic-core is not installed")
class TestExploreCore(unittest.TestCase):
    def test_batches(self):
        expected = np.array(
            [
                np.hstack([atoms.positions / 10, neighbors(atoms)]).sum(axis=0)
                for atoms in STRUCTURES
            ]
        )
        for batch_size in [None, 1, 3]:
            featurizer = chemiscope.metatomic_featurizer(
                neighbors_model(), batch_size=batch_size
            )
            np.testing.assert_allclose(featurizer(STRUCTURES, None), expected)

    def test_environments(self):
        environments = [(3, 2, 3.5), (0, 1, 3.5), (3, 0, 3.5)]
        expected = [
            np.hstack([STRUCTURES[s].positions / 10, neighbors(STRUCTURES[s])])[a]
            for s, a, _ in environments
        ]
        featurizer = chemiscope.metatomic_featurizer(neighbors_model())
        np.testing.assert_allclose(featurizer(STRUCTURES, environments), expected)

    def test_errors(self):
        with self.assertRaises(ValueError) as cm:
            chemiscope.metatomic_featurizer(neighbors_model(), variant="foo")
        self.assertEqual(
            str(cm.exception),
            "this model does not have a 'feature/foo' output, available feature "
            "outputs are: feature",
        )

        featurizer = chemiscope.metatomic_featurizer(neighbors_model(["system"]))
        with self.assertRaises(ValueError) as cm:
            featurizer(STRUCTURES, [(0, 0, 3.5)])
        self.assertEqual(
            str(cm.exception),
            "this model does not support per-atom features calculation for "
            "'feature' output",
        )

        featurizer = chemiscope.metatomic_featurizer(neighbors_model(["atom"]))
        with self.assertRaises(ValueError) as cm:
            featurizer(STRUCTURES, None)
        self.assertEqual(
            str(cm.exception),
            "this model does not support per-structure features calculation for "
            "'feature' output",
        )

    def test_options_with_path(self):
        expected = np.array([atoms.positions.sum(axis=0) for atoms in STRUCTURES])
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "scaled.py")
            with open(path, "w") as fd:
                fd.write(SCALED_MODEL)

            featurizer = chemiscope.metatomic_featurizer(path)
            np.testing.assert_allclose(featurizer(STRUCTURES, None), expected)

            featurizer = chemiscope.metatomic_featurizer(path, options={"scale": "2"})
            np.testing.assert_allclose(featurizer(STRUCTURES, None), 2 * expected)

    def test_options_with_model(self):
        expected = np.array([atoms.positions.sum(axis=0) for atoms in STRUCTURES])
        namespace = {}
        exec(SCALED_MODEL, namespace)

        featurizer = chemiscope.metatomic_featurizer(
            namespace["model"], options={"scale": "3"}
        )
        np.testing.assert_allclose(featurizer(STRUCTURES, None), 3 * expected)


class TestGetFeaturizer(unittest.TestCase):
    def test_missing_package_is_named(self):
        missing = {
            "ecumetric-1.0": ["huggingface_hub"],
            "pet-mad-1.0": ["upet", "upet.explore"],
        }
        for name, modules in missing.items():
            with self.subTest(featurizer=name):
                with (
                    mock.patch.dict(sys.modules, dict.fromkeys(modules)),
                    self.assertRaises(ImportError) as cm,
                ):
                    chemiscope.get_featurizer(name)

                self.assertIn(modules[0], str(cm.exception))


if __name__ == "__main__":
    unittest.main()
