#!/usr/bin/env python3
"""Turn a chemiscope dataset (.json or .json.gz) into ONE self-contained HTML page.

Uses the chemiscope.min.js bundled in the installed `chemiscope` Python wheel, so no
network access (and no chemiscope.org download) is needed.

    python to_html.py dataset.json.gz out.html [--mode default|structure|map] [--title T]
"""
import argparse
import base64
import gzip
import html
import json
import os
import sys

import chemiscope

STATIC = os.path.join(os.path.dirname(chemiscope.__file__), "sphinx", "static")

PAGE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<meta name="claude:search" content="Interactive chemiscope explorer of atomistic structures. A scatter map of structure properties is linked to a 3D molecular viewer: click a point to see its molecule or crystal, rotate it, and inspect its properties. Also known as a structure-property map or molecule browser.">
<style>
html, body {{ margin: 0; padding: 0; background: #fff; font-family: system-ui, sans-serif; }}
#cs-wrap {{ padding: 8px; box-sizing: border-box; }}
#cs-error {{ display: none; color: #a94442; background: #f2dede; padding: 12px; border-radius: 4px; }}
{css}
</style>
<script>{js}</script>
</head>
<body>
<div id="cs-wrap">
  <div id="cs-error"></div>
  <div id="cs"></div>
</div>
<script id="cs-data" type="application/json">{data}</script>
<script id="cs-ext" type="application/json">{ext}</script>
<script id="cs-gz" type="application/octet-stream">{gz}</script>
<script>
(function () {{
  const MODE = {mode};
  const LAYOUT = {{
    default: (c) => `<div class="chemiscope-sphinx"><div class="visualizer-container">
        <div class="visualizer-column-right"><div id="${{c.meta}}"></div><div id="${{c.map}}"></div></div>
        <div class="visualizer-column"><div id="${{c.structure}}" class="visualizer-item"></div>
        <div id="${{c.info}}" class="visualizer-info"></div></div></div></div>`,
    structure: (c) => `<div class="chemiscope-sphinx"><div class="visualizer-container visualizer-structure-mode">
        <div class="visualizer-column"><div id="${{c.meta}}"></div>
        <div id="${{c.structure}}" class="visualizer-item"></div>
        <div id="${{c.info}}" class="visualizer-info"></div></div></div></div>`,
    map: (c) => `<div class="chemiscope-sphinx"><div class="visualizer-container visualizer-map-mode">
        <div class="visualizer-column"><div id="${{c.meta}}"></div>
        <div id="${{c.map}}" class="visualizer-item"></div>
        <div id="${{c.info}}" class="visualizer-info"></div></div></div></div>`,
  }};
  const VIS = {{ default: 'DefaultVisualizer', structure: 'StructureVisualizer', map: 'MapVisualizer' }};
  function parse(text) {{
    return JSON.parse(text.replace(/\\bNaN\\b/g, '"***NaN***"'),
      (_k, v) => (v === '***NaN***' ? NaN : v));
  }}
  function fail(e) {{
    console.error(e);
    const el = document.getElementById('cs-error');
    el.textContent = String(e && e.message ? e.message : e);
    el.style.display = 'block';
  }}
  async function payload() {{
    const gz = document.getElementById('cs-gz').textContent.trim();
    if (gz) {{
      const bytes = Uint8Array.from(atob(gz), (c) => c.charCodeAt(0));
      const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
      return parse(await new Response(stream).text());
    }}
    return {{
      dataset: parse(document.getElementById('cs-data').textContent),
      ext: parse(document.getElementById('cs-ext').textContent),
    }};
  }}
  (async () => {{
    const {{ dataset, ext }} = await payload();
    const config = {{ map: 'cs-map', info: 'cs-info', meta: 'cs-meta', structure: 'cs-structure' }};
    if (ext && Object.keys(ext).length > 0) {{
      config.loadStructure = async (_, s) => {{
        const key = String(s.data);
        if (!(key in ext)) throw new Error('missing external structure ' + key);
        return ext[key];
      }};
    }}
    document.getElementById('cs').innerHTML = LAYOUT[MODE](config);
    const warnings = new Chemiscope.Warnings();
    warnings.addHandler((m) => console.warn(m));
    const v = await Chemiscope[VIS[MODE]].load(config, dataset, warnings);
    window.chemiscopeViewer = v;
    document.body.dataset.csReady = '1';
  }})().catch(fail);
}})();
</script>
</body>
</html>
"""


def read_dataset_text(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as fd:
        return fd.read()


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("dataset")
    p.add_argument("output")
    p.add_argument("--mode", default="default", choices=["default", "structure", "map"])
    p.add_argument("--title", default=None)
    p.add_argument("--compress", default="auto", choices=["auto", "always", "never"],
                   help="gzip+base64 the data (auto: when it is over 1 MB)")
    a = p.parse_args()

    text = read_dataset_text(a.dataset)
    dataset = json.loads(text)  # Python's json accepts the NaN chemiscope writes

    # structures written with chemiscope.write_external_structures live in separate
    # files next to the dataset: embed them so the page stays a single file
    base = os.path.dirname(os.path.abspath(a.dataset))
    ext = {}
    for s in dataset.get("structures", []):
        if isinstance(s, dict) and s.get("data"):
            key = str(s["data"])
            if key not in ext:
                path = os.path.join(base, key.lstrip("/"))
                if not os.path.exists(path):
                    sys.exit(f"external structure file not found: {path}")
                ext[key] = json.loads(read_dataset_text(path))

    title = a.title
    if title is None:
        meta = dataset.get("meta") or dataset.get("metadata") or {}
        title = meta.get("name", "chemiscope")

    with open(os.path.join(STATIC, "chemiscope.min.js"), encoding="utf-8") as fd:
        js = fd.read().replace("</script", "<\\/script")
    # literal U+FFFD inside string/regex literals of bundled libs: write as an escape
    js = js.replace("\ufffd", "\\ufffd")
    with open(os.path.join(STATIC, "chemiscope-sphinx.css"), encoding="utf-8") as fd:
        css = fd.read()

    ext_text = json.dumps(ext, allow_nan=True)
    data_text, gz = text, ""
    if a.compress == "always" or (a.compress == "auto" and len(text) + len(ext_text) > 1_000_000):
        packed = '{"dataset": ' + text + ', "ext": ' + ext_text + "}"
        gz = base64.b64encode(gzip.compress(packed.encode("utf-8"), 9)).decode("ascii")
        data_text, ext_text = "null", "null"

    page = PAGE.format(
        title=html.escape(title),
        css=css,
        js=js,
        data=data_text.replace("</", "<\\/"),
        ext=ext_text.replace("</", "<\\/"),
        gz=gz,
        mode=json.dumps(a.mode),
    )
    with open(a.output, "w", encoding="utf-8") as fd:
        fd.write(page)
    print(f"wrote {a.output} ({os.path.getsize(a.output) / 1e6:.1f} MB, mode={a.mode})")


if __name__ == "__main__":
    main()
