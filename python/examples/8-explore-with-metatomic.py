"""
.. _chemiscope-explore-metatomic:

Using metatomic models for dataset exploration
==============================================

In this example, we demonstrate how to create and use a `metatomic`_ model with
:py:func:`chemiscope.metatomic_featurizer` to extract features from the model, which are
then displayed using a chemiscope widget. To use this function, some additional
dependencies are required. You can install them with the following command:

.. code:: bash

    pip install chemiscope[explore]

.. _metatomic: https://docs.metatensor.org/metatomic/
"""

# %%
#
# Firstly, we import necessary packages and read structures from the dataset.

import ase.io
import metatomic
import metatomic.torch

import chemiscope


structures = ase.io.read("data/explore_c-gap-20u.xyz", ":")

# %%
#
# Using pre-trained models
# ------------------------
#
# Most commonly, you will have an already existing model in metatensor format that
# you'll want to use for dataset exploration. In this case, you'll have to create a
# ``featurizer`` function using :py:func:`chemiscope.metatomic_featurizer`.
#
# ``metatomic_featurizer`` takes an existing model as input. It can be either a
# ``metatomic.BaseModel`` instance or a path to a model file. Models exported with
# ``metatomic.torch.AtomisticModel`` (here ``"model.pt"``) are used through
# ``metatomic.torch.LegacyModel``.

featurizer = chemiscope.metatomic_featurizer(metatomic.torch.LegacyModel("model.pt"))

# %%
#
# From here, you can use :py:func:`chemiscope.explore` to visualize the features
# computed from the structures. For this, we are passing the structures, the
# ``featurizer`` function, and — as the model computes per-atom properties — the list of
# environments.

chemiscope.explore(
    structures=structures,
    featurizer=featurizer,
    environments=chemiscope.all_atomic_environments(structures),
)

# %%
#
# Defining a custom model
# -----------------------
#
# Let's now move on and see how one can define a fully custom model to use through the
# metatomic interface.
#
# Here we will use an atom-centered representation, where each atomic environment is
# represented with the moments of the positions of the neighbors up to a maximal order.
#
# The model computes moments up to a specified maximum order :math:`k_{\text{max}}`,
# computing a representation :math:`F_i^k`
#
# .. math::
#
#     F_i^k = \sum_{j} \frac{r_{ij}}{r_c}^k
#
# where :math:`r_{ij}` is the distance between atom :math:`i` and its neighbor
# :math:`j`, :math:`k` is the moment order and :math:`r_c` is the cutoff radius.
#
# Having computed these moments, the model will take a PCA of their values to
# extract the three most relevant dimensions.
#
# The model is a ``metatomic.TorchModel``: a ``torch.nn.Module`` which also defines its
# capabilities, its metadata and the pair lists it needs.

import torch  # noqa: E402
from metatensor import Labels, TensorBlock, TensorMap  # noqa: E402


def _range(name, n):
    return Labels(name, torch.arange(n, dtype=torch.int32).reshape(-1, 1))


class FeatureModel(metatomic.TorchModel):
    def __init__(self, cutoff: float, max_k: int):
        super().__init__()
        self.cutoff = cutoff
        self.max_k = max_k

        self._pairs = metatomic.PairListOptions(
            cutoff=cutoff, full_list=True, strict=True
        )

    def capabilities(self):
        return metatomic.ModelCapabilities(
            outputs=[
                metatomic.Quantity(
                    name="feature",
                    unit="",
                    sample_kind="atom",
                    description="PCA of neighbor distance moments",
                ),
                metatomic.Quantity(
                    name="feature/cos_sin",
                    unit="",
                    sample_kind="atom",
                    description="Cosine and sin of atomic position norms",
                ),
            ],
            atomic_types=[6],
            length_unit="angstrom",
            interaction_range=0.0,
            supported_devices=["cpu"],
            dtype="float64",
        )

    def metadata(self):
        return metatomic.ModelMetadata(
            name="Example moment model",
            description=(
                "A model that computes atom-centered features based on the distances "
                "of neighboring atoms"
            ),
        )

    def requested_pair_lists(self, requested_outputs):
        # our model requires a pair list, that will be computed and provided to it
        # automatically.
        return [self._pairs]

    def forward(self, systems, selected_atoms, outputs):
        samples = Labels(
            ["system", "atom"],
            torch.tensor(
                [
                    [s, a]
                    for s, system in enumerate(systems)
                    for a in range(len(system))
                ],
                dtype=torch.int32,
            ),
        )

        results = []
        for output in outputs:
            # feature variant 1: moments + PCA
            if output.name == "feature":
                values = self._moment_features(systems)
                properties = _range("feature", 3)

            # feature variant 2: cos/sin features of positions
            elif output.name == "feature/cos_sin":
                values = self._cos_sin_features(systems)
                properties = _range("cos_sin", 2)

            else:
                raise ValueError(f"Unknown output '{output.name}' requested")

            # only keep the atoms we have been asked for
            if selected_atoms is None:
                selected = samples
            else:
                keep = torch.as_tensor(
                    samples.select(selected_atoms), dtype=torch.int64
                )
                values = values[keep]
                selected = Labels(samples.names, samples.values[keep])

            block = TensorBlock(values, selected, [], properties)
            results.append(TensorMap(_range("_", 1), [block]))

        return results

    def _moment_features(self, systems):
        all_features = []
        for system in systems:
            positions = system.positions
            # Initialize a tensor to store features for each atom
            features = torch.zeros(
                (len(system), self.max_k),
                dtype=positions.dtype,
                device=positions.device,
            )

            # get the pair list for this system
            pairs = system.pairs(self._pairs)
            i = pairs.samples.column("first_atom").to(torch.int64)

            r_ij = torch.linalg.vector_norm(pairs.values.reshape(-1, 3), dim=1)
            r_ij /= self.cutoff

            for k in range(self.max_k):
                features[:, k].index_add_(0, i, torch.pow(r_ij, k))

            all_features.append(features)

        # Concatenate features across all systems, and take their PCA
        features = torch.cat(all_features, dim=0)
        _, _, V = torch.linalg.svd(features - features.mean())
        return features @ V[:3].T

    def _cos_sin_features(self, systems):
        all_features = []
        for system in systems:
            # Compute the norm of each atomic position
            norms = system.positions.norm(p=2, dim=1)
            all_features.append(
                torch.stack([torch.cos(norms), torch.sin(norms)], dim=1)
            )

        return torch.cat(all_features, dim=0)


# %%
#
# With the class defined, we can now create an instance of the model, giving ``cutoff``
# and ``max_k`` as a maximal moment to compute. We don’t need to train this model since
# there are no trainable parameters inside.

model = FeatureModel(cutoff=4.5, max_k=6)


# %%
#
# The model's capabilities and metadata are part of the class, so the model can be
# used directly with :py:func:`chemiscope.metatomic_featurizer`:

featurizer = chemiscope.metatomic_featurizer(model, check_consistency=True)
chemiscope.explore(
    structures=structures,
    featurizer=featurizer,
    environments=chemiscope.all_atomic_environments(structures),
)

# %%
#
# To share the model with collaborators for use in their visualization workflows, put
# its definition in a Python file that creates a ``model`` variable. A path to such a
# file can be given to :py:func:`chemiscope.metatomic_featurizer` directly.

# %%
#
# Using variants of features
# --------------------------
#
# The model we defined provides several feature outputs (variants). By default,
# ``metatomic_featurizer`` uses the main ``"feature"`` output. To use a different
# variant, simply pass the desired variant name with the ``variant`` argument when
# creating the featurizer.
#
# For example, to use the ``"feature/cos_sin"`` variant:

cos_sin_featurizer = chemiscope.metatomic_featurizer(
    model, variant="cos_sin", check_consistency=True
)

chemiscope.explore(
    structures=structures,
    featurizer=cos_sin_featurizer,
    environments=chemiscope.all_atomic_environments(structures),
)
