import warnings
from pathlib import Path

import numpy as np


mta = None
mts = None
torch = None
vesin_metatomic = None


class metatomic_featurizer:
    """
    Create a featurizer function using a `metatomic`_ model to obtain the features from
    structures. The model must be able to create a ``"feature"`` output.

    :param model: model to use for the calculation. It can be a file path, a Python
        instance of :py:class:`metatomic.torch.AtomisticModel`, the output of
        :py:func:`torch.jit.script` on :py:class:`metatomic.torch.AtomisticModel`, or a
        metatomic-core ``metatomic.BaseModel``, for example the result of
        ``metatomic.load_model()``.
    :param extensions_directory: a directory where model extensions are located
    :param check_consistency: should we check the model for consistency when running,
        defaults to False.
    :param device: a torch device to use for the calculation. If ``None``, the function
        will use the options in model's ``supported_device`` attribute. A
        ``metatomic.BaseModel`` gets its device when it is loaded instead.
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

    Here is an example using a pre-trained `metatomic`_ model, stored as a ``model.pt``
    file with the compiled extensions stored in the ``extensions/`` directory. The
    structures are obtained by reading structures from a file that `ase <ase-io_>`_ can
    read.

    .. code-block:: python

        import chemiscope
        import ase.io

        # Read the structures from the dataset
        structures = ase.io.read("data/explore_c-gap-20u.xyz", ":")

        # Provide model file ("model.pt") to `metatomic_featurizer`
        featurizer = chemiscope.metatomic_featurizer(
            "model.pt", extensions_directory="extensions"
        )

        chemiscope.explore(structures, featurizer=featurizer)

    For more examples, see the related :ref:`documentation
    <chemiscope-explore-metatomic>`.

    .. _metatomic: https://docs.metatensor.org/metatomic/
    """

    def __init__(
        self,
        model,
        *,
        extensions_directory=None,
        check_consistency=None,
        device=None,
        length_unit="Angstrom",
        variant=None,
        batch_size=None,
    ):
        self.length_unit = length_unit
        self.check_consistency = check_consistency
        self.batch_size = batch_size

        self.core_output = None
        if _is_core_model(model):
            if device is not None:
                raise ValueError(
                    "`device` can not be used with a metatomic.BaseModel, give it to "
                    "`metatomic.load_model()` instead"
                )
            self.model = model
            self.core_output = _pick_core_output(model.capabilities(), variant)
            return

        # Check if dependencies were installed
        global mta, mts, torch, vesin_metatomic
        if mta is None or mts is None or torch is None or vesin_metatomic is None:
            try:
                import metatensor.torch as mts
                import metatomic.torch as mta
                import torch
                import vesin.metatomic as vesin_metatomic
            except ImportError as e:
                raise ImportError(
                    f"Required package not found: {e}. Please install the "
                    "dependencies with `pip install chemiscope[explore]`."
                )

        if isinstance(model, (str, Path)):
            self.model = mta.load_atomistic_model(
                model, extensions_directory=extensions_directory
            )
        else:
            self.model = model

        capabilities = self.model.capabilities()

        self.feature_output_name = mta.pick_output(
            "feature", capabilities.outputs, variant
        )

        if capabilities.dtype == "float32":
            self.dtype = torch.float32
        else:
            assert capabilities.dtype == "float64"
            self.dtype = torch.float64

        self.device = _find_best_device(capabilities.supported_devices, device)
        self.model = self.model.to(self.device)

        extra_inputs = self.model.requested_inputs(use_new_names=True)
        if len(extra_inputs) > 0:
            raise ValueError(
                (
                    "this model requires additional inputs that can not be provided by"
                    f"chemiscope: {', '.join(extra_inputs)}"
                )
            )

    def __call__(self, structures, environments):
        if environments is not None or self.batch_size is None:
            return self._compute(structures, environments)

        features = []
        for start in range(0, len(structures), self.batch_size):
            batch = structures[start : start + self.batch_size]
            features.append(self._compute(batch, None))

        return np.concatenate(features)

    def _compute(self, structures, environments):
        if self.core_output is not None:
            return self._compute_core(structures, environments)

        systems = mta.systems_to_torch(structures)
        calculators = vesin_metatomic.neighbor_lists_for_model(
            self.length_unit,
            self.model,
        )
        for calculator in calculators:
            calculator.add_neighbor_list(systems)

        systems = [s.to(self.dtype, self.device) for s in systems]

        if environments is not None:
            capabilities = self.model.capabilities()
            if capabilities.outputs[self.feature_output_name].sample_kind != "atom":
                raise ValueError(
                    (
                        "this model does not support per-atom features calculation for "
                        f"'{self.feature_output_name}' output"
                    )
                )

            selected_atoms = mts.Labels(
                names=["system", "atom"],
                values=torch.tensor(
                    [(system, atom) for system, atom, _ in environments]
                ),
            )
        else:
            selected_atoms = None

        options = mta.ModelEvaluationOptions(
            length_unit=self.length_unit,
            outputs={
                self.feature_output_name: mta.ModelOutput(
                    sample_kind="atom" if environments is not None else "system"
                )
            },
            selected_atoms=selected_atoms,
        )

        outputs = self.model(
            systems,
            options,
            check_consistency=self.check_consistency,
        )

        # outputs should already be in the correct order because we passed
        # `selected_atoms` to the model
        return outputs[self.feature_output_name].block().values.detach().cpu().numpy()

    def _compute_core(self, structures, environments):
        import metatomic
        from metatensor import Labels

        name, unit, sample_kinds = self.core_output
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
            _core_system(structure, factor, capabilities, pair_lists)
            for structure in structures
        ]

        if environments is None:
            selected_atoms = None
        else:
            atoms = np.array([(s, a) for s, a, _ in environments], dtype=np.int32)
            selected_atoms = Labels(
                ["system", "atom"], np.unique(atoms.reshape(-1, 2), axis=0)
            )

        (features,) = metatomic.execute_model(
            self.model,
            systems,
            [output],
            selected_atoms=selected_atoms,
            check_consistency=bool(self.check_consistency),
        )
        block = features.block()
        values = np.asarray(block.values)
        if environments is None:
            return values

        return values[[block.samples.position((s, a)) for s, a, _ in environments]]


def _is_core_model(model):
    try:
        import metatomic
    except ImportError:
        return False

    # metatomic-torch alone provides `metatomic.torch` without `metatomic.BaseModel`
    return isinstance(model, getattr(metatomic, "BaseModel", ()))


def _pick_core_output(capabilities, variant):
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


def _core_system(structure, factor, capabilities, pair_lists):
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
        )
        pairs = TensorBlock(
            values=vectors.reshape(-1, 3, 1).astype(dtype),
            samples=samples,
            components=[Labels.range("xyz", 3)],
            properties=Labels.range("distance", 1),
        )
        system.add_pairs(options, pairs)

    return system


def _find_best_device(supported_devices, requested_device):
    """
    Find the best device from the list of ``devices`` that is available to the current
    PyTorch installation.
    """

    available = []
    for device in supported_devices:
        if device == "cpu":
            available.append("cpu")
        elif device == "cuda":
            if torch.cuda.is_available():
                available.append("cuda")
        elif device == "mps":
            if (
                hasattr(torch.backends, "mps")
                and torch.backends.mps.is_built()
                and torch.backends.mps.is_available()
            ):
                available.append("mps")
        else:
            warnings.warn(
                f"unknown device in the model's `supported_devices`: '{device}'",
                stacklevel=3,
            )

    if requested_device is None:
        if len(available) == 0:
            warnings.warn(
                "could not find a valid device in the model's `supported_devices`, "
                "falling back to CPU",
                stacklevel=3,
            )
            return "cpu"

        return available[0]

    if requested_device in available:
        return requested_device

    warnings.warn(
        f"the requested device '{requested_device}' is not available on this machine "
        "or not supported by this model, falling back to CPU",
        stacklevel=3,
    )
    return "cpu"
