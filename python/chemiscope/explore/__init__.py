import warnings

from ..structures import extract_properties
from ..widget import show
from ._metatomic import metatomic_featurizer


__all__ = ["explore", "metatomic_featurizer", "get_featurizer"]

KNOWN_FEATURIZERS = ["ecumetric-1.0", "pet-mad-1.0"]


def get_featurizer(name):
    """
    Get a featurizer by name for feature extraction. Currently available versions are:

    - "ecumetric-1.0", which returns a featurizer computing the `ecumetric
      <https://arxiv.org/abs/2610.21771>`_ SPACE descriptors and their 8-dimensional
      sketch-map projection trained on MAD-CORE, one feature vector per structure
    - "pet-mad-1.0", which returns an instance of `PETMADFeaturizer
      <https://arxiv.org/abs/2506.19674>`_.

    :param str name: name of the featurizer. Must match one of the known versions:
        "ecumetric-1.0" or "pet-mad-1.0"

    .. warning::

        This function requires additional dependencies. Install them using:

        .. code:: bash

            pip install chemiscope[explore]
    """
    if not isinstance(name, str):
        raise TypeError(f"featurizer name must be a string, not {type(name)}")

    if name == "ecumetric-1.0":
        try:
            from huggingface_hub import hf_hub_download
            from metatomic.torch import LegacyModel, load_atomistic_model, pick_device
        except ImportError as e:
            raise ImportError(
                "Required package not found. Please install the dependencies with "
                "`pip install chemiscope[explore]`."
            ) from e

        path = hf_hub_download(
            repo_id="lab-cosmo/ecumetric",
            filename="ecumetric_explorer.pt",
            revision="v1.0.0",
        )

        model = load_atomistic_model(path)
        device = pick_device(model.capabilities().supported_devices, None)
        model = LegacyModel(model)
        model.set_options({"device": device})
        return metatomic_featurizer(model, batch_size=16)
    elif name == "pet-mad-1.0":
        try:
            import torch
            from upet.explore import PETMADFeaturizer
        except ImportError as e:
            raise ImportError(
                "Required package not found. Please install the dependencies with "
                "`pip install chemiscope[explore]`."
            ) from e

        device = "cuda" if torch.cuda.is_available() else "cpu"
        model = PETMADFeaturizer(version="1.0.0", device=device, batch_size=1)
        return model
    else:
        raise ValueError(
            f"unknown featurizer: {name}. Available options "
            f"are: {', '.join(KNOWN_FEATURIZERS)}"
        )


def explore(
    structures=None,
    featurizer=None,
    properties=None,
    environments=None,
    settings=None,
    mode="default",
    write_input=None,
    *,
    frames=None,
):
    """
    Automatically generate an interactive Chemiscope visualization of atomic structures.

    This function creates a low-dimensional representation of the input ``structures``
    and displays them using a Chemiscope widget. It supports automatic featurization
    with the `ecumetric featurizer <https://arxiv.org/abs/2610.21771>`_,
    `PETMADFeaturizer <https://arxiv.org/abs/2506.19674>`_, or a custom featurization
    function.

    The default ecumetric featurizer (``"ecumetric-1.0"``) computes the SPACE descriptor
    of each structure, the representation used to build MAD-CORE, and projects it to 8
    dimensions with sketch-map. The ``"pet-mad-1.0"`` featurizer computes `PET-MAD
    <https://arxiv.org/abs/2503.14118>`_ features from the structures
    and projects them into the 3D MAD latent space.

    If available, all properties are extracted automatically from the structures.

    If one does not specify a ``featurizer`` (or sets it as a ``None``), only properties
    will be displayed on the map visualizer panel, as long as there are at least two of
    them.

    Overall, the visualization can include: properties extracted from the structures,
    additional user-provided properties, features from either the built-in ecumetric or
    PET-MAD featurizers, with dimensionality reduction, or a custom user-provided
    featurization functions.

    :param list structures: list of structures

    :param featurizer: either string specifying a featurizer version ('ecumetric-1.0' or
        'pet-mad-1.0'), a custom callable function, or None. Used to compute features
        and perform dimensionality reduction on the ``structures``. For automatic
        default option, use ``ecumetric-1.0``. Both built-in featurizers compute one
        feature vector per structure, so atom-centered ``environments`` need a custom
        featurizer, for example :py:func:`metatomic_featurizer` with a model computing
        per-atom features. The callable should take ``structures`` as the first argument
        and ``environments`` as the second argument. The return value must be a features
        array of shape ``(n_structures, n_features)`` if ``environments`` is ``None``,
        or ``(n_environments, n_features)`` otherwise.

    :param dict properties: optional. Additional properties to be included in the
        visualization. This dictionary can contain any other relevant data associated
        with the atomic structures. Properties can be extracted from structures with
        :py:func:`extract_properties` or manually defined by the user.

    :param environments: optional. List of environments (described as ``(structure id,
        center id, cutoff)``) to include when extracting the atomic properties. Can be
        extracted from structures with :py:func:`all_atomic_environments` or manually
        defined.

    :param dict settings: optional dictionary of settings to use when displaying the
        data. Possible entries for the ``settings`` dictionary are documented in the
        chemiscope input file reference.

    :param str mode: optional. Visualization mode for the chemiscope widget. Can be one
        of "default", "structure", or "map". The default mode is "default".

    :param string write_input: optional. A path to save the chemiscope input file
        created by this function. Afterwards, the file can be loaded using
        :py:func:`chemiscope.show_input`

    :return: a chemiscope widget for interactive visualization

    To use this function, additional dependencies are required, specifically,
    `metatomic`_ and `huggingface_hub`_ for the default ecumetric featurizer, and
    `upet`_ for the PET-MAD featurizer. They can be installed with the following
    command:

    .. code:: bash

        pip install chemiscope[explore]

    Here is an example using this function with and without a featurizer function. The
    structures are obtained by reading the structures from a file that `ase <ase-io_>`_
    can read, and performing Kernel PCA using `sklearn`_ on a descriptor computed with
    SOAP using the `dscribe`_ library.

    .. code-block:: python

        import chemiscope
        import ase.io
        import dscribe.descriptors
        import sklearn.decomposition

        # Read the structures from the dataset
        structures = ase.io.read("trajectory.xyz", ":")

        # 1) Basic usage with default featurizer (ecumetric descriptor + Sketch-Map)
        chemiscope.explore(structures, featurizer="ecumetric-1.0")

        # or
        featurizer = chemiscope.get_featurizer("pet-mad-1.0")
        chemiscope.explore(structures, featurizer=featurizer)


        # Define a function for dimensionality reduction
        def soap_kpca_featurize(structures, environments):
            if environments is not None:
                raise ValueError("'environments' are not supported by this featurizer")
            # Compute descriptors
            soap = dscribe.descriptors.SOAP(
                species=["C"],
                r_cut=4.5,
                n_max=8,
                l_max=6,
                periodic=True,
            )
            descriptors = soap.create(structures)

            # Apply KPCA
            kpca = sklearn.decomposition.KernelPCA(n_components=2, gamma=0.05)

            # Return a 2D array of reduced features
            return kpca.fit_transform(descriptors)


        # 2) Example with a custom featurizer function
        chemiscope.explore(structures, featurizer=soap_kpca_featurize)

    For more examples, see the related `documentation <chemiscope-explore_>`_.

    .. _ase-io: https://ase-lib.org/ase/ase/io/io.html
    .. _metatomic: https://docs.metatensor.org/metatomic/
    .. _huggingface_hub: https://huggingface.co/docs/huggingface_hub/
    .. _upet: https://github.com/lab-cosmo/upet
    .. _sklearn: https://scikit-learn.org/
    .. _dscribe: https://singroup.github.io/dscribe/latest/
    .. _chemiscope-explore: https://chemiscope.org/docs/examples/6-explore.html
    """

    if frames is not None:
        warnings.warn(
            "`frames` argument is deprecated, use `structures` instead",
            stacklevel=2,
        )
        if structures is not None:
            raise ValueError("cannot use both `structures` and `frames` arguments")

        structures = frames

    merged_properties = {}

    if isinstance(featurizer, str):
        featurizer_instance = get_featurizer(featurizer)
        merged_properties["features"] = featurizer_instance(structures, environments)
    elif callable(featurizer):
        merged_properties["features"] = featurizer(structures, environments)

    merged_properties.update(extract_properties(structures, environments))

    if properties is not None:
        merged_properties.update(properties)

    if mode != "structure":
        if _count_effective_properties(merged_properties) < 2:
            raise ValueError(
                "To display the widget, you need to provide at least two properties to "
                "plot: either pass explicit properties using the 'properties' argument,"
                " where each dimension counts as a separate property, or use a "
                "featurizer (e.g. 'pet-mad-1.0') that generates properties (features)"
            )

    widget = show(
        structures=structures,
        properties=merged_properties,
        shapes=None,
        environments=environments,
        settings=settings,
        mode=mode,
    )

    if write_input is not None:
        widget.save(write_input)

    return widget


def _count_effective_properties(properties):
    """
    Count the total number of properties that can we displayed in the widget,
    where each dimension counts as a separate property
    """
    count = 0
    for value in properties.values():
        if hasattr(value, "shape") and len(value.shape) > 1:
            # for multi-dimentional props, each will be displayed as a separate property
            # in the widget
            count += value.shape[1]
        else:
            count += 1
    return count
