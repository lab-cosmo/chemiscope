#!/usr/bin/env python3
"""Open a page made by to_html.py in a headless browser, screenshot it and describe it.

Use it to look at a visualization before handing it over: wrong axes, a blank viewer,
shapes that are far too big, or a load error all show up here. Besides the screenshot it
prints a text report, so an agent that cannot read images can still check the page:

    map: axes, number of points (how many are hidden by NaN, and, above 50 000 points,
         how many of them chemiscope draws in the current view), constant axes or
         colours, and whether the points were actually drawn
    structure: how much of each 3D viewer is drawn, where (the span includes the colour
               bar when atoms are coloured by a property), and with how many colours
    info: the property values shown for the selected structure or atom

and ends with `VERDICT: OK` or `VERDICT: CHECK` followed by one `CHECK:` line per issue.

    python check_page.py page.html shot.png [--select 3] [--atom 12] [--width 1300]

  --select N   select structure N before the screenshot (repeatable: one shot each)
  --atom A     with --select, also select atom A of that structure (atom-target datasets;
               without it, the first atom with data is selected)

Exits 1 if the page failed to load, 0 otherwise (read the VERDICT line).
Needs `pip install playwright` and a Chromium for it (`playwright install chromium`).
"""
import argparse
import asyncio
import base64
import os
import sys
import time

try:
    from playwright.async_api import Page, async_playwright
except ImportError:
    sys.exit("playwright is not installed: pip install playwright && playwright install chromium")

# Everything chemiscope draws lives in open shadow roots; walk them all.
DEEP = r"""
const deepAll = (root = document, out = []) => {
  for (const el of root.querySelectorAll('*')) { out.push(el); if (el.shadowRoot) deepAll(el.shadowRoot, out); }
  return out;
};
const box = (el) => { const r = el.getBoundingClientRect(); return [r.x, r.y, r.width, r.height]; };
"""

# What the page shows, read from the DOM and from Plotly's public `data` / `layout`.
DESCRIBE_JS = "() => {" + DEEP + r"""
  const all = deepAll();
  const report = { title: null, map: null, viewers: [], info: [] };
  const meta = all.find((el) => el.shadowRoot && /\S/.test(el.shadowRoot.textContent) &&
                                el.shadowRoot.querySelector('h1, h2, h3, h4, h5'));
  if (meta) report.title = meta.shadowRoot.querySelector('h1, h2, h3, h4, h5').textContent.trim();

  const gd = all.find((el) => el.classList && el.classList.contains('js-plotly-plot'));
  if (gd && gd.data) {
    const main = gd.data.find((t) => t.name !== 'selected' && t.name !== 'colorbar-dummy') || gd.data[0];
    const is3d = main.type === 'scatter3d';
    const L = gd.layout || {};
    const title = (ax) => (ax && ax.title && (ax.title.text ?? ax.title)) || null;
    const axes = is3d ? [L.scene?.xaxis, L.scene?.yaxis, L.scene?.zaxis] : [L.xaxis, L.yaxis];
    const cols = is3d ? [main.x, main.y, main.z] : [main.x, main.y];
    // the trace holds only the points drawn: above 50 000 points chemiscope draws a
    // level-of-detail sample of the current view
    const drawn = (main.x || []).length;
    const isFinite = (c, i) => Number.isFinite(Number(c[i]));
    let drawnFinite = 0;
    for (let i = 0; i < drawn; i++) if (cols.every((c) => isFinite(c, i))) drawnFinite++;
    // count the full data from the map's private fields, falling back to the trace
    let n = drawn, finite = drawnFinite;
    const map = window.chemiscopeViewer && window.chemiscopeViewer.map;
    const props = map && map._data && map._target ? map._data[map._target] : null;
    const axisNames = map && map._options
      ? (is3d ? ['x', 'y', 'z'] : ['x', 'y']).map((k) => map._options[k].property.value) : [];
    if (props && axisNames.length && axisNames.every((name) => props[name])) {
      const full = axisNames.map((name) => props[name].values);
      n = full[0].length;
      finite = 0;
      for (let i = 0; i < n; i++) if (full.every((c) => isFinite(c, i))) finite++;
    }
    const distinct = (c) => new Set((c || []).filter((v) => Number.isFinite(Number(v)))).size;
    const color = main.marker && main.marker.color;
    const colorbar = gd.querySelector('.cbtitle');  // Plotly's drawn colour-bar title
    const area = is3d ? gd.querySelector('[id^="scene"]') : gd.querySelector('.nsewdrag');
    report.map = {
      is3d, n, finite, drawn,
      axes: axes.map(title),
      distinct: cols.map(distinct),
      colorCount: Array.isArray(color) ? new Set(color.map(String)).size : (color === undefined ? 0 : 1),
      colorTitle: colorbar ? colorbar.textContent.trim() || '?' : null,
      area: area ? box(area) : box(gd),
    };
  }
  // 3Dmol draws each structure viewer into a canvas of its own, outside the Plotly map
  report.viewers = all.filter((el) => el.tagName === 'CANVAS' && !el.closest('.js-plotly-plot') && el.width > 0)
                      .map(box).filter((b) => b[2] > 20 && b[3] > 20);
  const info = all.find((el) => el.shadowRoot && /Properties for/.test(el.shadowRoot.textContent));
  if (info) {
    for (const tr of info.shadowRoot.querySelectorAll('tr')) {
      const cells = [...tr.querySelectorAll('td, th')].map((c) => c.textContent.trim()).filter(Boolean);
      if (cells.length >= 2) report.info.push(cells.slice(0, 2).join(' = '));
    }
  }
  return report;
}"""

# Hide the selection pins and viewer buttons, which sit above the panels and are drawn
# even when WebGL fails.
OVERLAYS_JS = "(show) => {" + DEEP + r"""
  for (const el of deepAll())
    if (el.matches && el.matches('.chsp-pin-marker, .chsp-viewer-button')) el.style.visibility = show ? '' : 'hidden';
}"""

# Pixels in each box that differ from the box's corner (background) colour.
INK_JS = r"""async ({ png, boxes }) => {
  const bytes = Uint8Array.from(atob(png), (c) => c.charCodeAt(0));
  const bmp = await createImageBitmap(new Blob([bytes], { type: 'image/png' }));
  const ctx = new OffscreenCanvas(bmp.width, bmp.height).getContext('2d');
  ctx.drawImage(bmp, 0, 0);
  return boxes.map(([bx, by, bw, bh]) => {
    const x0 = Math.max(0, Math.round(bx) + 2), y0 = Math.max(0, Math.round(by) + 2);
    const w = Math.min(bmp.width - x0, Math.round(bw) - 4), h = Math.min(bmp.height - y0, Math.round(bh) - 4);
    if (w <= 0 || h <= 0) return null;
    const d = ctx.getImageData(x0, y0, w, h).data;
    const bg = [d[0], d[1], d[2]];
    let ink = 0, minX = w, minY = h, maxX = -1, maxY = -1;
    const colors = new Map();
    for (let y = 0; y < h; y++) for (let x = 0; x < w; x++) {
      const i = 4 * (y * w + x);
      if (Math.max(Math.abs(d[i] - bg[0]), Math.abs(d[i + 1] - bg[1]), Math.abs(d[i + 2] - bg[2])) <= 40) continue;
      ink++;
      if (x < minX) minX = x; if (x > maxX) maxX = x; if (y < minY) minY = y; if (y > maxY) maxY = y;
      const key = (d[i] >> 5) + ',' + (d[i + 1] >> 5) + ',' + (d[i + 2] >> 5);
      colors.set(key, (colors.get(key) || 0) + 1);
    }
    const main = [...colors.values()].filter((c) => c >= 0.02 * ink).length;
    return { coverage: ink / (w * h), colors: main,
             bbox: ink ? [minX / w, minY / h, (maxX + 1) / w, (maxY + 1) / h] : null };
  });
}"""

# select() wants the global environment index too: build it with the visualizer's own
# indexer (private fields of chemiscope's visualizers, present in all three modes).
SELECT_JS = r"""(t) => {
  const v = window.chemiscopeViewer, ix = v._indexer;
  if (!ix) return v.select(t);
  const target = v._target || 'structure';
  const idx = t.atom !== undefined ? ix.fromStructureAtom('atom', t.structure, t.atom)
            : target === 'atom' ? ix.fromStructure(t.structure, 'atom')
            : ix.fromStructureAtom('structure', t.structure);
  if (!idx) throw new Error('no structure/environment matches ' + JSON.stringify(t));
  v.select(idx);
}"""

EMPTY = 0.0005  # below this fraction of drawn pixels, a panel counts as empty


async def measure(page: Page) -> tuple[dict, list]:
    """Describe the page and measure the drawn pixels of the map and of each viewer."""
    report = await page.evaluate(DESCRIBE_JS)
    boxes = ([report["map"]["area"]] if report["map"] else []) + report["viewers"]
    await page.evaluate(OVERLAYS_JS, False)
    png = base64.b64encode(await page.screenshot()).decode("ascii")
    await page.evaluate(OVERLAYS_JS, True)
    ink = await page.evaluate(INK_JS, {"png": png, "boxes": boxes}) if boxes else []
    return report, ink


async def settle(page: Page, seconds: float) -> tuple[dict, list]:
    """Wait until every panel has drawn something (WebGL can lag), at most `seconds`."""
    deadline = time.monotonic() + seconds
    while True:
        report, ink = await measure(page)
        drawn = all(panel is not None and panel["coverage"] > EMPTY for panel in ink)
        if drawn:
            await page.wait_for_timeout(500)  # let the last frame finish
            return await measure(page)
        if time.monotonic() > deadline:
            return report, ink
        await page.wait_for_timeout(500)


def describe(report: dict, ink: list) -> tuple[list[str], list[str]]:
    """Turn the measurements into report lines and a list of likely problems."""
    lines, checks = [], []
    if report["title"]:
        lines.append(f"title: {report['title']}")
    viewer_ink = list(ink)
    plot = report["map"]
    if plot:
        plot_ink = viewer_ink.pop(0)
        names = "xyz"
        axes = ", ".join(f"{names[i]}={axis or '?'}" for i, axis in enumerate(plot["axes"]))
        hidden = plot["n"] - plot["finite"]
        sampled = plot["drawn"] < plot["finite"]
        lines.append(f"map ({'3D' if plot['is3d'] else '2D'}): {axes}; color={plot['colorTitle'] or 'none'}; "
                     f"{plot['n']} points" + (f", {hidden} hidden by NaN" if hidden else "")
                     + (f"; {plot['drawn']} drawn in this view (chemiscope samples large maps, "
                        "zooming in shows more)" if sampled else ""))
        if plot_ink is not None:
            lines.append(f"map drawing: {100 * plot_ink['coverage']:.2f}% of the plot area inked, "
                         f"{plot_ink['colors']} main colours")
        if plot["finite"] == 0:
            checks.append("the map has no point to show (empty or all-NaN properties)")
        elif plot_ink is not None and plot_ink["coverage"] <= EMPTY:
            checks.append("the map has points in its data but none were drawn (WebGL or loading problem)")
        for i, distinct in enumerate(plot["distinct"]):
            if plot["finite"] > 1 and distinct == 1:
                checks.append(f"every point has the same {names[i]} value ({plot['axes'][i]}): "
                              "wrong axis property?")
        if plot["colorTitle"] and plot["finite"] > 1 and plot["colorCount"] == 1:
            checks.append(f"every point has the same colour ({plot['colorTitle']})")
    for number, panel in enumerate(viewer_ink):
        label = f"structure viewer {number}" if len(viewer_ink) > 1 else "structure viewer"
        if panel is None or panel["coverage"] <= EMPTY:
            lines.append(f"{label}: nothing drawn")
            checks.append(f"{label} is empty (atoms hidden, no shape, or a WebGL problem)")
            continue
        x0, y0, x1, y1 = panel["bbox"]
        lines.append(f"{label}: {100 * panel['coverage']:.1f}% inked, {panel['colors']} main colours, "
                     f"drawing spans x {x0:.2f}-{x1:.2f}, y {y0:.2f}-{y1:.2f} of the viewer")
        edges = sum([x0 < 0.01, y0 < 0.01, x1 > 0.99, y1 > 0.99])
        if edges >= 3 and panel["coverage"] > 0.5:
            checks.append(f"{label} is filled edge to edge: shapes too large or the view is zoomed in")
        elif max(x1 - x0, y1 - y0) < 0.1:
            checks.append(f"{label} draws something very small: structure far away or shapes tiny")
    if report["info"]:
        lines.append("info: " + "; ".join(report["info"][:12]))
    return lines, checks


async def main(a: argparse.Namespace) -> int:
    async with async_playwright() as p:
        try:
            browser = await p.chromium.launch(
                args=["--use-gl=swiftshader", "--enable-webgl", "--ignore-gpu-blocklist"]
            )
        except Exception as e:  # no browser binary available
            sys.exit(f"could not start Chromium ({type(e).__name__}): run `playwright install chromium`")
        page = await browser.new_page(viewport={"width": a.width, "height": a.height})
        problems = []
        page.on("pageerror", lambda e: problems.append(f"page error: {str(e)[:300]}"))
        page.on("console", lambda m: m.type == "error" and problems.append(f"console error: {m.text[:300]}"))
        page.on("console", lambda m: m.type == "warning" and "GL Driver" not in m.text
                and "willReadFrequently" not in m.text
                and problems.append(f"warning: {m.text[:300]}"))

        await page.goto("file://" + os.path.abspath(a.page))
        try:
            await page.wait_for_function("document.body.dataset.csReady === '1'", timeout=a.timeout * 1000)
        except Exception:
            shown = await page.evaluate(
                "() => { const e = document.getElementById('cs-error'); return e ? e.textContent : ''; }")
            await page.screenshot(path=a.shot)
            print(f"NOT LOADED after {a.timeout}s. {shown}".strip())
            for line in problems:
                print("  " + line)
            print("VERDICT: CHECK")
            await browser.close()
            return 1

        targets = [None] if not a.select else [
            {"structure": structure, **({"atom": a.atom} if a.atom is not None else {})} for structure in a.select]
        root, ext = os.path.splitext(a.shot)
        checks = []
        for number, target in enumerate(targets):
            if target is not None:
                try:
                    await page.evaluate(SELECT_JS, target)
                except Exception as e:
                    message = str(e).splitlines()[0][:200]
                    print(f"NOT SELECTED {target}: {message}")
                    checks.append(f"could not select {target}: {message}")
                    continue
            report, ink = await settle(page, a.settle)
            path = a.shot if len(targets) == 1 else f"{root}-{number}{ext}"
            await page.screenshot(path=path)
            lines, found = describe(report, ink)
            print(f"OK {path} ({'initial view' if target is None else f'selected {target}'})")
            for line in lines:
                print("  " + line)
            checks += [check for check in found if check not in checks]
        for line in problems[:20]:
            print("  " + line)
        print("VERDICT: OK" if not checks else "VERDICT: CHECK")
        for check in checks:
            print("CHECK: " + check)
        await browser.close()
        return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("page")
    ap.add_argument("shot")
    ap.add_argument("--select", type=int, action="append")
    ap.add_argument("--atom", type=int, default=None)
    ap.add_argument("--width", type=int, default=1300)
    ap.add_argument("--height", type=int, default=820)
    ap.add_argument("--timeout", type=int, default=60, help="seconds to wait for loading")
    ap.add_argument("--settle", type=float, default=10, help="seconds to wait for panels to draw")
    sys.exit(asyncio.run(main(ap.parse_args())))
