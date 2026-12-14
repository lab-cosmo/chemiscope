from pathlib import Path

import numpy as np


class metatomic_featurizer:
    """
    Create a featurizer function using a `metatomic`_ model to obtain the features from
    structures. The model must be able to create a ``"feature"`` output.

    :param model: model to use for the calculation. It can be a path to a model file,
        loaded with ``metatomic.load_model()``, or a ``metatomic.BaseModel``. Models
        exported with :py:class:`metatomic.torch.AtomisticModel` can be used by wrapping
        them in a ``metatomic.torch.LegacyModel``.
    :param options: options to configure the model, as a dictionary of strings. They
        are given to ``metatomic.load_model()`` for a path, and to the model's
        ``set_options()`` otherwise. Which options exist depends on the model, for
        example ``metatomic.torch.LegacyModel`` takes a ``"device"`` option.
    :param check_consistency: should we check the model for consistency when running,
        defaults to False.
    :param length_unit: Unit of length used in the structures.
    :param variant: selects which feature output variant to use. By default, the main
        ``"feature"`` output is used. To choose another variant, provide its name
        (e.g., ``"cos_sin"``), which will select the corresponding
        ``"feature/<variant>"`` output.
    :param batch_size: number of structures evaluated together when computing
        per-structure features. If ``None``, all the structures are evaluated at once.

    :returns: a function that takes a list of structures and returns the features.

    To use this function, additional dependencies are required. They can be installed
    with the following command:

    .. code:: bash

        pip install chemiscope[explore]

    Here is an example using a pre-trained model exported with `metatomic`_'s
    ``AtomisticModel``, stored as a ``model.pt`` file with the compiled extensions
    stored in the ``extensions/`` directory. The structures are obtained by reading
    structures from a file that `ase <ase-io_>`_ can read.

    .. code-block:: python

        import chemiscope
        import ase.io
        import metatomic.torch

        # Read the structures from the dataset
        structures = ase.io.read("data/explore_c-gap-20u.xyz", ":")

        # Wrap the exported model ("model.pt"), and run it on a GPU
        model = metatomic.torch.LegacyModel(
            "model.pt", extensions_directory="extensions"
        )
        featurizer = chemiscope.metatomic_featurizer(model, options={"device": "cuda"})

        chemiscope.explore(structures, featurizer=featurizer)

    For more examples, see the related :ref:`documentation
    <chemiscope-explore-metatomic>`.

    .. _metatomic: https://docs.metatensor.org/metatomic/
    """

    def __init__(
        self,
        model,
        *,
        options=None,
        check_consistency=False,
        length_unit="Angstrom",
        variant=None,
        batch_size=None,
    ):
        try:
            import metatomic
        except ImportError as e:
            raise ImportError(
                f"Required package not found: {e}. Please install the "
                "dependencies with `pip install chemiscope[explore]`."
            ) from e

        # metatomic-torch alone provides `metatomic.torch` without `metatomic.BaseModel`
        if not hasattr(metatomic, "BaseModel"):
            raise ImportError(
                "metatomic_featurizer requires metatomic-core, which provides "
                "`metatomic.BaseModel`"
            )

        if isinstance(model, (str, Path)):
            model = metatomic.load_model(str(model), options)
        elif isinstance(model, metatomic.BaseModel):
            if options is not None:
                model.set_options(dict(options))
        else:
            raise TypeError(
                "`model` must be a path or a metatomic.BaseModel, got "
                f"{type(model).__name__}; wrap a metatomic.torch.AtomisticModel in "
                "metatomic.torch.LegacyModel to use it"
            )

        self.model = model
        self.output = _pick_output(model.capabilities(), variant)
        self.length_unit = length_unit
        self.check_consistency = check_consistency
        self.batch_size = batch_size

    def __call__(self, structures, environments):
        if environments is not None or self.batch_size is None:
            return self._compute(structures, environments)

        features = []
        for start in range(0, len(structures), self.batch_size):
            batch = structures[start : start + self.batch_size]
            features.append(self._compute(batch, None))

        return np.concatenate(features)

    def _compute(self, structures, environments):
        import metatomic
        from metatensor import Labels

        name, unit, sample_kinds = self.output
        sample_kind = "system" if environments is None else "atom"
        if sample_kind not in sample_kinds:
            per_sample = "per-structure" if environments is None else "per-atom"
            raise ValueError(
                f"this model does not support {per_sample} features calculation for "
                f"'{name}' output"
            )
        output = metatomic.Quantity(name=name, unit=unit, sample_kind=sample_kind)

        extra_inputs = self.model.requested_inputs([output])
        if len(extra_inputs) > 0:
            raise ValueError(
                "this model requires additional inputs that can not be provided by "
                f"chemiscope: {', '.join(i.name for i in extra_inputs)}"
            )

        capabilities = self.model.capabilities()
        pair_lists = self.model.requested_pair_lists([output])
        factor = metatomic.unit_conversion_factor(
            self.length_unit, capabilities.length_unit
        )
        systems = [
            _system(structure, factor, capabilities, pair_lists)
            for structure in structures
        ]

        if environments is None:
            selected_atoms = None
        else:
            atoms = np.array([(s, a) for s, a, _ in environments], dtype=np.int32)
            selected_atoms = Labels(
                ["system", "atom"],
                np.unique(atoms.reshape(-1, 2), axis=0),
                assume_unique=True,
            )

        (features,) = metatomic.execute_model(
            self.model,
            systems,
            [output],
            selected_atoms=selected_atoms,
            check_consistency=self.check_consistency,
        )
        block = features.block()
        values = np.asarray(block.values)
        if environments is None:
            return values

        return values[[block.samples.position((s, a)) for s, a, _ in environments]]


def _pick_output(capabilities, variant):
    """Get the name, unit and sample kinds of the model's feature output"""
    name = "feature" if variant is None else f"feature/{variant}"
    outputs = [output for output in capabilities.outputs if output.name == name]
    if len(outputs) == 0:
        available = dict.fromkeys(
            o.name for o in capabilities.outputs if o.name.split("/")[0] == "feature"
        )
        raise ValueError(
            f"this model does not have a '{name}' output, available feature outputs "
            f"are: {', '.join(available) or 'none'}"
        )

    return name, outputs[0].unit, {output.sample_kind for output in outputs}


def _system(structure, factor, capabilities, pair_lists):
    """
    Create a ``metatomic.System`` in the model's length unit from an ``ase.Atoms``,
    with the pair lists the model requests.
    """
    import metatomic
    from metatensor import Labels, TensorBlock
    from vesin import NeighborList

    pbc = np.array(structure.pbc, dtype=bool)
    positions = structure.positions * factor
    # metatomic expects zero cell vectors along non-periodic directions
    cell = np.where(pbc[:, None], structure.cell.array * factor, 0.0)
    dtype = np.float32 if capabilities.dtype == "float32" else np.float64

    system = metatomic.System(
        np.array(structure.numbers, dtype=np.int32),
        positions.astype(dtype),
        cell.astype(dtype),
        pbc,
        length_unit=capabilities.length_unit,
    )

    for options in pair_lists:
        i, j, shifts, vectors = NeighborList(
            cutoff=options.cutoff, full_list=options.full_list
        ).compute(positions, cell, pbc, quantities="ijSD")
        samples = Labels(
            [
                "first_atom",
                "second_atom",
                "cell_shift_a",
                "cell_shift_b",
                "cell_shift_c",
            ],
            np.column_stack([i, j, shifts]).astype(np.int32),
            assume_unique=True,
        )
        pairs = TensorBlock(
            values=vectors.reshape(-1, 3, 1).astype(dtype),
            samples=samples,
            components=[Labels.range("xyz", 3)],
            properties=Labels.range("distance", 1),
        )
        system.add_pairs(options, pairs)

    return system
