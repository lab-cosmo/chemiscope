# DeepSeek Harness (DSH) in-chat viewer

DSH renders assistant Markdown without an HTML parser: raw HTML stays literal text, and the
right-hand HTML preview is static (DOMPurify, `script-src 'none'`), so a chemiscope page
cannot simply be pasted or previewed there. A live viewer inside the chat needs a
**Markdown fence layer**: a DSH client plugin that claims one fence language and replaces
the code block with a rendered element.

## What the layer must do

- Register into `conversation.chat.markdown.fence` with `key: "chemiscope"`, through the
  client module loader and `ctx.slots.inject` / `ctx.slots.register`.
- Receive each fence as `{lang, code, streaming}`; render `children` while `streaming`,
  parse `code` as JSON once settled, and never throw on a bad fence — fall back to
  `children` so the plain code block stays readable.
- Render an iframe with `sandbox="allow-scripts"` whose `srcdoc` embeds the dataset and
  loads the viewer, for example
  `<script src="https://cdn.jsdelivr.net/npm/chemiscope@1/dist/chemiscope.min.js"></script>`
  followed by `Chemiscope.DefaultVisualizer.load(...)`; use `StructureVisualizer` or
  `MapVisualizer` for the other modes.

A working layer is about 120 lines of plain JavaScript and needs no build step. Install it
into a DSH profile as a local bundle with the plugin manager, then reload the page once
(client HMR usually applies it live). Confirm that the client Slot tree lists a layer with
`key: chemiscope` under `conversation.chat.markdown.fence`.

## Fence format

````text
```chemiscope
{"dataset": {...}, "mode": "default", "height": 520}
```
````

- `dataset`: the object returned by `chemiscope.create_input(...)`. A fence whose JSON
  exposes `structures` or `properties` is treated as the dataset itself.
- `mode`: `default` (map + structure + info), `structure` (3D viewer with the slider) or
  `map` (property map only). Match the dataset settings, as in "Which mode" above.
- `height`: iframe height in pixels; 520 for `default`, 560 for the other modes.

## Build the fence body

```python
import ase.io, chemiscope, json

structures = ase.io.read("molecules.xyz", ":")
dataset = chemiscope.create_input(
    structures=structures,
    properties=chemiscope.extract_properties(structures, only=["energy"]),
    metadata={"name": "Energies"},
    settings=chemiscope.quick_settings(x="energy", y="volume", map_color="energy"),
)
print(json.dumps(dataset, separators=(",", ":")).replace("<", "\\u003c"))
```

`create_input` takes the same arguments as `show` and returns the dataset dict without
writing; the printed line is the fence body.

## Size budget

The dataset travels inside the chat message: roughly 1–2 KB of JSON per structure. Keep a
fence under about 50 KB, a few tens of structures; past that the message gets heavy and the
viewer slower. For a trajectory or a large database, use the page from
`scripts/to_html.py` and hand over the file, or embed a small representative sample.

## Python

Build the dataset with a Python that can load native wheels. The Python bundled with DSH is
code-signed and refuses pip-installed extensions (`mapping process and mapped file ...
different Team IDs`), so numpy — and therefore chemiscope and ase — fails to import from
it. Use a venv from a system or conda Python:

```bash
/usr/bin/python3 -m venv .venv/cs
.venv/cs/bin/python -m pip install chemiscope ase
```

## Verify and fall back

There is no page to check for a fence, so verify what you can: the JSON parses, the slot
lists the layer, and the same payload renders in headless Chromium (build the equivalent
page with `scripts/to_html.py` or the inline snippet above). Then confirm the chat shows the
viewer. If the frame stays blank, check the jsDelivr request and WebGL first; a surface that
blocks third-party frames or scripts cannot show it, so fall back to a static PNG from
`chemiscope.headless(...)` or the `to_html.py` page.
