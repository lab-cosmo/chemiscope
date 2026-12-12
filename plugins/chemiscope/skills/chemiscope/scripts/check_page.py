#!/usr/bin/env python3
"""Open a page made by to_html.py in a headless browser and screenshot it.

Use it to look at a visualization before handing it over: wrong axes, a blank viewer,
shapes that are far too big, or a load error all show up here.

    python check_page.py page.html shot.png [--select 3] [--atom 12] [--width 1300]

  --select N   select structure N before the screenshot (repeatable: one shot each)
  --atom A     with --select, also select atom A of that structure (atom-target datasets)

Prints one line per screenshot and any page errors; exits 1 if the page failed to load.
Needs `pip install playwright` and a Chromium for it (`playwright install chromium`).
"""
import argparse
import asyncio
import os
import sys

try:
    from playwright.async_api import async_playwright
except ImportError:
    sys.exit("playwright is not installed: pip install playwright && playwright install chromium")


async def main(a):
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
                and "willReadFrequently" not in m.text and problems.append(f"warning: {m.text[:300]}"))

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
            await browser.close()
            return 1

        await page.wait_for_timeout(1500)  # let 3Dmol finish drawing
        shots = []
        if not a.select:
            await page.screenshot(path=a.shot)
            shots.append((a.shot, "initial view"))
        else:
            root, ext = os.path.splitext(a.shot)
            for n, s in enumerate(a.select):
                target = {"structure": s}
                if a.atom is not None:
                    target["atom"] = a.atom
                await page.evaluate("(t) => window.chemiscopeViewer.select(t)", target)
                await page.wait_for_timeout(1500)
                path = a.shot if len(a.select) == 1 else f"{root}-{n}{ext}"
                await page.screenshot(path=path)
                shots.append((path, f"selected {target}"))
        for path, what in shots:
            print(f"OK {path} ({what})")
        for line in problems[:20]:
            print("  " + line)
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
    sys.exit(asyncio.run(main(ap.parse_args())))
