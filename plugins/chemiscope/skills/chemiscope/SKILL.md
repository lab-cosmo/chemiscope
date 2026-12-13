---
name: chemiscope
description: >-
  Builds interactive chemiscope explorers that link a property map to a 3D atomistic
  structure viewer, delivered as one shareable page or a notebook widget. Use when the
  user wants to explore or show a set of molecules, crystals or atomic environments
  (xyz/extxyz, CIF, POSCAR, PDB, ASE, MDAnalysis, chemfiles, OpenMM, stk), an MD
  trajectory with energies or forces, a protein or biomolecule MD run with RMSD or
  collective variables (cartoon view), a dataset for an ML potential (MLIP), descriptor
  or latent-space maps (PCA, t-SNE, sketch-map, PET-MAD, metatomic features), per-atom
  properties, vectors as arrows or tensors as ellipsoids, or asks for a plot where
  clicking a point should show its structure.
---

# Chemiscope

[Chemiscope](https://chemiscope.org) is an interactive explorer for collections of
molecules and materials. A dataset pairs **structures** (atomic geometries) with
**properties** (scalars/vectors per structure or per atom). Three linked panels stay in
sync: a 2D/3D **property map** (Plotly), a 3D **structure viewer** (3Dmol), and an
**info** panel. Clicking a point on the map shows its structure or atomic environment.

> Requires `pip install chemiscope` plus a reader such as `ase` (or `chemfiles`,
> `MDAnalysis`, `stk`, `openmm`). Install with
> `pip install --break-system-packages chemiscope ase` where pip asks for it.

## When chemiscope is the right tool, and when not

- **Use it** when the point is to relate structures to numbers: a map of properties or
  descriptors where each point is a structure or an atom, trajectories, per-atom
  properties, forces, tensors, protein MD frames against RMSD or a collective variable.
- **Prefer something else** for a single publication-style protein rendering with
  surfaces or density maps (Mol*/PyMOL), for one fixed chart with no structures (a normal
  plotting library), or for small molecules shown only as 2D formulas (TMAP/Faerun):
  chemiscope draws structures in 3D only.
- **Size**: maps hold millions of points. Above 50 000 points chemiscope draws a
  level-of-detail sample of the current view and adds points when zooming in. The
  structures are what make a dataset heavy (about 2 KB of JSON for a 30-atom molecule),
  so for millions of points use `map` mode, or write the structures as external files
  that a web server delivers on demand (see "Large datasets: external structures").

### Which mode

| Mode | Shows | Use it when | Needs |
|---|---|---|---|
| `default` | map, structure viewer, info panel | structures and numbers belong together: click a point, see its structure or atom | structures and at least 2 properties |
| `structure` | structure viewer with a slider and play button, info panel | one or a few structures, or a trajectory to step through, with no pair of properties worth a map; a protein or binding pocket; arrows or ellipsoids on a structure. Properties still show in the info panel | structures; properties optional |
| `map` | map, info panel | no structures, or too many to ship, but the reader should switch axes and colours among many properties | at least 2 properties; without structures, all `target="structure"` |

With fewer than two properties, `default` and `map` pages do not load (`show` raises an
error; `to_html.py` does not check, and `check_page.py` reports `NOT LOADED`). Without
structures, only `map` loads. When one fixed chart is all that is needed, a plotting
library is simpler than `map` mode.

## Working inside Claude (read first)

Claude usually has no live notebook, so `chemiscope.show(...)` displays nothing. Build
the dataset in Python, turn it into a single self-contained page with the bundled
script, check the page yourself, then hand it over.

1. **Build the dataset** with `chemiscope.write_input("dataset.json.gz", ...)` (same
   arguments as `show`). Always pass `metadata={"name": ...}`, or the page title reads
   `<unknown>`. Add `description`, units and property descriptions so the page explains
   itself.
2. **Make the page** (script paths are relative to the folder of this `SKILL.md`):
   ```bash
   python scripts/to_html.py dataset.json.gz page.html \
       --mode default        # default | structure | map: see "Which mode" above
   ```
   The script inlines the chemiscope JavaScript shipped in the installed Python package
   (no network needed), embeds structure files written by `write_external_structures`,
   and gzip-compresses data over 1 MB (the browser unpacks it). Expect ~3.3 MB for the
   viewer itself plus the compressed data.
3. **Check it before handing it over**:
   ```bash
   python scripts/check_page.py page.html shot.png
   python scripts/check_page.py page.html shot.png --select 0 --select 5   # specific frames
   python scripts/check_page.py page.html shot.png --select 0 --atom 12    # atom-target data
   ```
   Besides the screenshot it prints a text report: map axes, colour property, number of
   points, how many are hidden by NaN and, on large maps, how many are drawn in the
   current view, how much of each panel is drawn and where, and
   the info panel values; then `VERDICT: OK` or `VERDICT: CHECK` with one `CHECK:` line
   per likely problem (empty viewer, points not drawn, constant axis or colour, shapes
   filling the viewer, a structure drawn tiny, a selection that failed). Confirm from the
   report that the axes and colour are the intended properties and fix every `CHECK:`.
   If you can read images, also open the PNG: the report does not judge whether the
   structure looks chemically right. Fix the dataset and rebuild until it is clean. If
   Chromium is missing and cannot be installed, skip this step and say that the page was
   not checked.
4. **Deliver** the page as a published artifact page when the session can publish one
   (the person can open it anywhere and share it), otherwise send `page.html` as a file.
   Also offer the `dataset.json.gz`, which opens at chemiscope.org and in Jupyter with
   `chemiscope.show_input(...)`. A few small structures for a quick look can instead be
   shown inline in the chat (see "Inline in the chat" below).

Limits of pages in Claude:
- A published page can be at most 16 MB. Past that, reduce the data: drop solvent or
  membrane atoms with an atom selection, keep every n-th frame, or round coordinates. A
  map of many points can leave the structures out and use `map` mode.
- The PNG/SVG export buttons inside the viewer do nothing in Claude's page sandbox. For
  static images, use `check_page.py` screenshots or `chemiscope.headless` (below).
- Treat a request for "a figure for the paper" as a static image job: use headless
  screenshots and compose them with matplotlib, rather than a page.

Network: Claude's sandbox often blocks huggingface.co. `chemiscope.explore` with the
built-in featurizers (`"ecumetric-1.0"`, `"pet-mad-1.0"`) downloads weights from there
and then fails with a proxy/403 error. Do not try other hosts. Instead tell the person
that the default featurizer needs huggingface.co (they can allow it in their Claude
settings) and fall back to: a local metatomic model via
`chemiscope.metatomic_featurizer(model="model.pt")`, a custom featurize function
(composition vectors, SOAP via `featomic`, any descriptor + PCA/t-SNE), or descriptors
the person already has.

### Inline in the chat

When the session has a tool that renders HTML widgets inside the chat and lets them load
scripts from `cdn.jsdelivr.net`, a small explorer can sit in the conversation instead of
a page. Use it for a quick look during a discussion: up to a few dozen small structures,
about 20 KB of JSON, since you write every byte of it (roughly 8k tokens for 20 KB).
Data already public on GitHub can be fetched at any size from
`https://cdn.jsdelivr.net/gh/<owner>/<repo>@<ref>/<path>` (`.json.gz` through
`DecompressionStream("gzip")`). Anything larger, computed from the person's files, to be
shared, or to be checked with `check_page.py`, goes through the page workflow above.

```html
<div id="cs-status">Loading chemiscope…</div>
<div id="cs-meta"></div>
<div style="display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1fr);gap:12px">
  <div id="cs-map" style="height:360px;position:relative"></div>
  <div><div id="cs-structure" style="height:300px;position:relative"></div><div id="cs-info"></div></div>
</div>
<script src="https://cdn.jsdelivr.net/npm/chemiscope@1/dist/chemiscope.min.js"></script>
<script>
const dataset = DATASET_JSON;
const statusEl = document.getElementById("cs-status");
Chemiscope.DefaultVisualizer.load(
  { map: "cs-map", info: "cs-info", meta: "cs-meta", structure: "cs-structure" },
  dataset, new Chemiscope.Warnings(),
).then(() => { statusEl.textContent = "Click a point to show its structure."; },
       (e) => { statusEl.textContent = "Failed: " + e.message; });
</script>
```

- Replace `DATASET_JSON` with `json.dumps(chemiscope.create_input(...), separators=(",", ":"))`;
  round coordinates to 3 decimals to shorten it.
- Give every panel an explicit height: chemiscope fills its containers, and the widget is
  only about 680 px wide.
- For `mode="structure"`, call `Chemiscope.StructureVisualizer.load({meta, structure, info}, ...)`
  and drop the map container; the rules of "Which mode" apply unchanged.
- Neither you nor `check_page.py` can see the widget: keep the status line, and ask the
  person whether the map and the structure show.

## Choosing the right output elsewhere

| Goal | Use |
|---|---|
| Interactive view in a Jupyter / marimo / Colab notebook | `chemiscope.show(...)` (or `show_input(file)`) |
| Shareable file, open online | `chemiscope.write_input("data.json.gz", ...)` → load at chemiscope.org |
| Single offline HTML file | `scripts/to_html.py` (above) |
| Embed in Sphinx documentation | `chemiscope.sphinx` extension + `.. chemiscope::` directive |
| Embed in a Streamlit app | `chemiscope.streamlit.viewer(dataset, ...)` |
| Scripted PNG images / fully headless | `chemiscope.headless(...)` |
| Build a map from learned ML features automatically | `chemiscope.explore(...)` |

`show` / `show_input` / `streamlit.viewer` / `to_html.py` all take the same `mode`
(`"default"`, `"structure"` or `"map"`; see "Which mode" above).

## Reference files (load on demand)

- **`settings-reference.md`**: full `settings` dict schema (every `map` / `structure`
  field, defaults, accepted values, palettes). Read it when hand-authoring settings
  beyond `quick_settings`.
- **`shapes-reference.md`**: full shapes spec (all kinds, parameters, helper
  signatures). Read it when building custom shapes beyond the recipes below.

## Minimal recipe

```python
import ase.io
import chemiscope

structures = ase.io.read("trajectory.xyz", ":")  # ":" reads ALL frames

chemiscope.write_input(
    "dataset.json.gz",
    structures=structures,
    properties=chemiscope.extract_properties(structures),  # pull props from the files
    metadata={"name": "My dataset"},
    settings=chemiscope.quick_settings(x="energy", y="volume", map_color="energy"),
)
```

`create_input(...)` returns the dataset `dict` without writing, useful for inspection.

## Input structures

`structures` is a list of any supported object (don't mix types):

| Object | Backend | Notes |
|---|---|---|
| `ase.Atoms` | `ase` | Most common. `ase.io.read(path, ":")` reads extxyz, CIF, PDB, POSCAR, LAMMPS dumps, … |
| `MDAnalysis.AtomGroup` | `MDAnalysis` | Each trajectory frame → one structure; carries residues for cartoon. |
| chemfiles `Frame` / `Trajectory` | `chemfiles` (>=0.10,<0.11) | PDB, trajectories, biomolecule metadata. |
| `stk.Molecule` | `stk` | Bonds from the stk/RDKit topology; **no cell, no stored properties**. |
| `openmm.app.Modeller` / `PDBFile` / `PDBxFile` | `openmm` | Anything with `.topology` + `.positions`; bonds and residues included; **no stored properties**. |
| chemiscope structure `dict` | — | Hand-built (schema below). |

ASE emits a `cell` only for periodic systems (non-zero lattice). Bonds are guessed from
distances when the input has none, which goes wrong for strained or far-from-equilibrium
geometries: use stk/OpenMM input, or draw the bonds you mean with `cylinders` shapes.

### Hand-built structure dict

```python
{
    "size": 3,                       # required: number of atoms
    "names": ["O", "H", "H"],        # required: per-atom symbol/name (len == size)
    "x": [0.0, 0.76, -0.76],         # required: Cartesian coords (len == size)
    "y": [0.0, 0.59, 0.59],          # required
    "z": [0.0, 0.0, 0.0],            # required
    "cell": [a1,a2,a3, b1,b2,b3, c1,c2,c3],  # optional: flattened 3x3, row-major
    # optional: "bonds": [[i,j,order],...], "elements", "chains", "resnames",
    #           "resids", "hetatom"  (the last four enable cartoon)
}
```

### Large datasets: external structures

```python
external = chemiscope.write_external_structures(structures, prefix="structure")
chemiscope.write_input("dataset.json.gz", structures=external, properties=...)
# to_html.py embeds the structure-*.json.gz files (run it from the same folder layout).
# Such a dataset cannot be opened on chemiscope.org, which needs everything inline.
```

## Properties

A dict keyed by name. Full form (preferred: units and description matter) or shorthand
(target deduced from the length):

```python
properties = {
    "energy": {                      # full form
        "target": "structure",       # "structure" (one per frame) or "atom" (one per atom)
        "values": [1.2, 0.9, 1.5],   # list, 1D np.ndarray, or 2D np.ndarray
        "units": "eV", "description": "DFT energy",
    },
    "volume": [12.0, 12.1, 11.9],    # shorthand
}
```

- A **2D numpy array** (N×M, M>1) becomes M properties `name[1] … name[M]` (PCA
  components, eigenvalues, tensor entries…). Reference them as `x="pca[1]"`.
- `target="atom"` values length = **total atoms across all structures** (or number of
  selected environments). `NaN` hides that point on the map.
- Strings become categorical properties (color/symbol by class).

### Extract from the structures

```python
props = chemiscope.extract_properties(structures)                  # everything
props = chemiscope.extract_properties(structures, only=["energy", "forces"])
props = chemiscope.extract_properties(structures, environments=envs)  # atom props for a subset
```

For ASE: structure props come from `atoms.info`, atom props from `atoms.arrays`;
attached-calculator `energy`/`forces` are injected automatically. Only props present in
*every* frame are kept.

### Parameterized (multidimensional) properties

One curve per structure (RDF, spectrum, DOS), shown in the info panel ("Show" button):

```python
properties = {"spectrum": {"target": "structure", "values": spectra_2d,
                           "parameters": ["freq"]}}
parameters = {"freq": {"values": freq_grid_1d, "units": "cm^-1", "name": "frequency"}}
chemiscope.write_input("out.json.gz", structures=s, properties=properties,
                       parameters=parameters, metadata={"name": "Spectra"})
```

## Environments (atom-centered properties)

To color/select per atom, declare which atoms carry data and their display cutoff, as
`(structure_id, center_id, cutoff)` tuples:

```python
environments = chemiscope.all_atomic_environments(structures, cutoff=3.5)  # all atoms
environments = [(0, 4, 3.5), (0, 7, 3.5), (2, 0, 4.0)]                     # manual subset
```

Pass `environments=...` **and** set `target="atom"` in the settings. This matters most in
`mode="structure"`: there is no map toggle there, so with the default
`target="structure"` the environments (and a `byResidue` binding pocket) never show.

## Settings (common case)

```python
settings = chemiscope.quick_settings(
    x="energy", y="volume", z=None,        # map axes (property names; name[i] for components)
    map_color="energy", size=None, symbol=None,
    structure_color=None,                  # color atoms by a property
    target="structure",                    # "atom" for per-environment view
    trajectory=False,                      # True: join map points + keep 3D orientation
    periodic=False,                        # True: show unit cell + 3x3x3 supercell
    structure_settings=None,               # extra structure keys, e.g. {"cartoon": True}
)
```

For full control (every `map`/`structure` field, palettes, etc.), read
**`settings-reference.md`** and pass a settings dict directly.

## Shapes (common case)

Pass `shapes={name: definition}`, then activate with the structure setting
`"shape": "name"` (comma-separate several: `"alpha,dipole"`). Helpers:

```python
chemiscope.ase_vectors_to_arrows(structures, "forces", scale=1, radius=0.15)
chemiscope.ase_tensors_to_ellipsoids(structures, "alpha", force_positive=True, scale=0.2)
```

Kinds: `arrow`, `ellipsoid`, `sphere`, `custom` (triangle mesh), batched `spheres` and
`cylinders` (wireframes, custom bonds), and `combined`. Parameters can be set at
`global`, `structure` and `atom` level. Read **`shapes-reference.md`** for the details.
Check the screenshot: shapes with the wrong `scale` swamp the structure or vanish.

## Cookbook

### Forces / vectors as arrows along a trajectory

```python
chemiscope.write_input(
    "trajectory.json.gz",
    structures=structures,
    properties=chemiscope.extract_properties(structures),
    metadata={"name": "MD trajectory"},
    shapes={"forces": chemiscope.ase_vectors_to_arrows(structures, "forces", scale=1, radius=0.15)},
    settings={
        "structure": [{"keepOrientation": True, "playbackDelay": 100, "shape": "forces"}],
        "map": {"joinPoints": True},
    },
)
```

### Atom-centered property: color atoms + labels

```python
chemiscope.write_input(
    "charges.json.gz",
    structures=structures,
    properties={"charge": {"target": "atom", "values": charges_flat, "units": "e"}},
    environments=chemiscope.all_atomic_environments(structures, cutoff=3.5),
    metadata={"name": "Partial charges"},
    settings={
        "target": "atom",
        "structure": [{"color": {"property": "charge", "palette": "bwr"},
                       "atomLabels": True, "labelsProperty": "charge"}],
    },
)
# one property, so no map: to_html.py charges.json.gz charges.html --mode structure
```

### Tensors as ellipsoids (e.g. polarizability)

```python
chemiscope.write_input(
    "tensors.json.gz", structures=structures,
    properties=chemiscope.extract_properties(structures, only=["alpha"]),
    shapes={"alpha": chemiscope.ase_tensors_to_ellipsoids(structures, "alpha",
                                                          force_positive=True, scale=0.2)},
    settings={"structure": [{"atoms": False, "shape": "alpha"}]},
    environments=chemiscope.all_atomic_environments(structures),
    metadata={"name": "Atomic polarizabilities"},
)
```

### Protein / biomolecule MD: cartoon + map of RMSD or a collective variable

```python
import MDAnalysis as mda
from MDAnalysis.analysis.rms import RMSD

u = mda.Universe("system.gro", "traj.xtc")
sel = u.select_atoms("protein")                 # drop water/lipids to keep pages small
rmsd = RMSD(sel, sel, select="backbone").run().results.rmsd[:, 2]
cv = ...                                        # one value per frame
external = chemiscope.write_external_structures(sel, prefix="frame")   # one per frame
chemiscope.write_input(
    "protein.json.gz", structures=external,
    properties={"RMSD": {"target": "structure", "values": rmsd, "units": "Å"},
                "CV": {"target": "structure", "values": cv}},
    metadata={"name": "Protein MD"},
    settings=chemiscope.quick_settings(x="CV", y="RMSD", trajectory=True,
                                       structure_settings={"cartoon": True}),
)
```

Ligands, cofactors and other hetero atoms stay ball-and-stick under the cartoon.

### Binding pocket as whole residues

```python
lig = [a.index for a in modeller.topology.atoms() if a.residue.name == "SAH"]
chemiscope.write_input(
    "pocket.json.gz", structures=modeller,
    properties={"d": {"target": "atom", "values": per_ligand_atom_values}},
    environments=[(0, i, 5.0) for i in lig],
    metadata={"name": "Binding pocket"},
    settings=chemiscope.quick_settings(target="atom", structure_settings={
        "cartoon": True,
        "environments": {"cutoff": 5.0, "byResidue": True, "bgStyle": "cartoon"}}),
)
# to_html.py pocket.json.gz pocket.html --mode structure
```

### Periodic structures

```python
settings = chemiscope.quick_settings(periodic=True)                 # cell + supercell
settings = chemiscope.quick_settings(periodic=True, target="atom")  # per-atom, periodic
```

## Metadata

```python
metadata = {"name": "Dataset title",          # always set this
            "description": "...", "authors": ["Ada Lovelace"],
            "references": ["doi:10.xxxx/yyyy"]}
```

## Automatic dimensionality reduction

```python
chemiscope.explore(structures, featurizer="ecumetric-1.0",      # needs huggingface.co
                   properties=chemiscope.extract_properties(structures),
                   write_input="out.json.gz")
# "pet-mad-1.0": PET-MAD features into the 3D MAD latent space (needs huggingface.co)
# local model:   featurizer=chemiscope.metatomic_featurizer(model="model.pt", variant=None)
# your own:      featurizer=lambda structures, environments: features_2d_array
# per-atom maps: a model with per-atom features + environments=...
```

`pip install chemiscope[explore]` brings torch, metatomic, upet and vesin. In Claude,
install torch from the CPU index first if the default wheel is too large:
`pip install torch --index-url https://download.pytorch.org/whl/cpu`.

## Static images (headless)

```python
from chemiscope import headless
w = headless(structures=structures, properties=props, settings=settings,
             environments=envs, shapes=shapes, width=400)
w.selected_ids = {"structure": 3}            # or {"structure": s, "atom": a}
png_bytes = w.get_structure_image()          # also get_map_image(), save_structure_image(path)
w.settings = {...}                           # reassign a complete dict to change the view
w.close()
```

Playwright-based; works in Claude's sandbox when Chromium is installed. Compose the
images with matplotlib for paper figures (structure snapshots placed on a property map).

## Gotchas & validation cheat-sheet

- `settings` must be a JSON-serializable **dict**.
- `target="atom"` / atom-coloring / pockets require `environments` **and** `target="atom"`.
- `mode="default"`/`"map"` needs **≥2 properties**, or the page does not load; with
  fewer, use `mode="structure"`.
- Properties-only dataset (no structures): `mode="map"` only, and every property
  `target="structure"`.
- Atom-property length = total atoms; structure-property length = number of structures.
- Change a widget's view by reassigning `.settings` with a **complete** dict.
- `frames=` / `meta=` are deprecated aliases for `structures=` / `metadata=`.
- `extract_properties` drops properties not present in *every* structure (with a warning).
- Pages over 16 MB cannot be published: subsample or select atoms.

## Citing

If the visualization goes into a manuscript or supplement, suggest citing:
S. Chorna, J. Lála, Q. Xu, R. K. Cersonsky, G. Fraux, M. Ceriotti, "Chemiscope 1.0:
interactive exploration of atomistic data from analysis to dissemination", Journal of
Open Source Software 11 (122), 10380 (2026), DOI 10.21105/joss.10380.
