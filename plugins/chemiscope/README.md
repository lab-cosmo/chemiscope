# chemiscope plugin

Lets Claude build [chemiscope](https://chemiscope.org) explorers: a property map linked
to a 3D structure viewer, for molecules, crystals, atomic environments, MD trajectories
and biomolecules.

## Install

In Claude Code (2.1.275 or later):

```
/plugin install chemiscope --marketplace lab-cosmo/chemiscope
```

or from a shell:

```bash
claude plugin marketplace add lab-cosmo/chemiscope
claude plugin install chemiscope@chemiscope
```

The plugin lives in `plugins/chemiscope/` of the chemiscope repository, listed by
`.claude-plugin/marketplace.json` at the repository root.

## What it contains

- `skills/chemiscope/SKILL.md`: how to build chemiscope datasets in Python, adapted
  from the skill in the chemiscope repository (`docs/skills/`), plus a section on
  working inside Claude: making a page, checking it, network limits and fallbacks.
- `skills/chemiscope/settings-reference.md`, `shapes-reference.md`: the full settings
  and shapes references, unchanged from the repository.
- `skills/chemiscope/scripts/to_html.py`: turns a dataset (`.json` / `.json.gz`) into
  one self-contained HTML page, using the JavaScript bundled in the `chemiscope` Python
  package. Embeds external structure files and gzip-compresses data over 1 MB.
- `skills/chemiscope/scripts/check_page.py`: opens such a page in headless Chromium
  (Playwright), optionally selects frames or atoms, and saves screenshots so Claude can
  look at the result before handing it over.

## Requirements

`pip install chemiscope ase` (or another structure reader). For the page check:
`pip install playwright && playwright install chromium`.

Tested with chemiscope 1.1.1 against the examples in `python/examples` of the
repository: all datasets render; `explore` with the built-in featurizers needs access to
huggingface.co.

## License

BSD-3-Clause, as chemiscope (see `LICENSE`).
