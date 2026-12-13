# chemiscope plugin

Lets an AI agent build [chemiscope](https://chemiscope.org) explorers: a property map
linked to a 3D structure viewer, for molecules, crystals, atomic environments, MD
trajectories and biomolecules.

## Install

The plugin lives in `plugins/chemiscope/` of the chemiscope repository.

### Claude Code

In Claude Code (2.1.275 or later):

```
/plugin install chemiscope --marketplace lab-cosmo/chemiscope
```

or from a shell:

```bash
claude plugin marketplace add lab-cosmo/chemiscope
claude plugin install chemiscope@chemiscope
```

The marketplace is `.claude-plugin/marketplace.json` at the repository root.

### Codex (CLI and the ChatGPT desktop app)

```bash
codex plugin marketplace add lab-cosmo/chemiscope
codex plugin add chemiscope@chemiscope
```

Codex reads the same `.claude-plugin/marketplace.json`, and installs the plugin from its
portable `plugin.json`.

For a local checkout, pass its absolute path to `codex plugin marketplace add`.
Check `codex plugin marketplace list` first for a conflicting marketplace name.
Run `codex plugin list` to verify installation. Python dependencies are separate.

### Antigravity

Copy this folder to `~/.gemini/config/plugins/chemiscope/`. Antigravity reads
`.antigravity-plugin/plugin.json`. In Antigravity's side pane and `<agent-embed>`
inline frames, external CDNs and `'unsafe-eval'` are blocked by CSP while WebGL works:
`mode="structure"` renders natively with inlined `chemiscope.min.js`, whereas
`mode="default"` / `mode="map"` (Plotly `scattergl` / `regl`) should be opened as a
standalone `to_html.py` HTML file in a regular browser.

### Other agents that read Agent Skills

Agents that load skills from `~/.agents/skills/`, such as DeepSeek Harness, need only the
skill: copy `skills/chemiscope/` to `~/.agents/skills/chemiscope/`. In DeepSeek Harness,
skills load in the Standard, PTC and Cordis agent presets, not in Chat or Minimal.

## What it contains

Manifests (keep their `version` fields in step):

- `.claude-plugin/plugin.json`: read first by Claude Code; needed for the Claude plugin
  directory checks (icon).
- `plugin.json`: the portable [Agent Plugins](https://agent-plugins.org) manifest, read
  first by Codex, with the ChatGPT and Codex listing under `extensions.com.openai`.
- `.antigravity-plugin/plugin.json`: Antigravity. It reads the icon only from a
  top-level `logo`, which the portable format does not allow, so this short manifest
  carries it.
- `assets/chemiscope-icon.png`: the icon of all three manifests, 512 px, rendered from
  `docs/_static/chemiscope-icon-no-name.svg`.

The skill:

- `skills/chemiscope/SKILL.md`: how to build chemiscope datasets in Python, adapted
  from the skill in the chemiscope repository (`docs/skills/`), plus a section on
  working in Claude, Codex and Antigravity. It covers offline pages, inline previews,
  browser checks, network permissions and local alternatives to model downloads.
- `skills/chemiscope/settings-reference.md`, `shapes-reference.md`: the full settings
  and shapes references, unchanged from the repository.
- `skills/chemiscope/scripts/to_html.py`: turns a dataset (`.json` / `.json.gz`) into
  one self-contained HTML page, using the JavaScript bundled in the `chemiscope` Python
  package. Embeds external structure files and gzip-compresses data over 1 MB.
- `skills/chemiscope/scripts/check_page.py`: opens such a page in headless Chromium
  (Playwright), optionally selects frames or atoms, saves screenshots, and prints a text
  report with a `VERDICT: OK|CHECK` line (empty viewer, undrawn points, constant axes,
  oversized shapes), so the result can be checked before handing it over, also by a
  model that cannot read images.
- `skills/chemiscope/dsh-inline.md`: DeepSeek Harness in-chat viewer — the `chemiscope`
  fence format, the fence-layer contract, the Python setup and the size limits.

## Requirements

`pip install chemiscope ase` (or another structure reader). For the page check:
`pip install playwright && playwright install chromium`.

In DeepSeek Harness, build datasets with a normal Python venv: the Python bundled with the
runtime cannot load pip-installed native wheels.

Tested with chemiscope 1.1.1 against the examples in `python/examples` of the
repository: all datasets render.
The self-contained HTML works offline. Built-in `explore` featurizers may need
huggingface.co to download weights. Inline viewers require a compatible host,
WebGL and access to the viewer script. See the [agent workflow](skills/chemiscope/SKILL.md#working-inside-ai-agents-read-first).

## License

BSD-3-Clause, as chemiscope (see `LICENSE`).
