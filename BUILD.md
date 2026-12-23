# Proxima · X-Ray

Open docs/index.html in a desktop browser. The offline HTML includes the original CorelliaLab React viewer with Proxima preloaded, embedded fonts and an explanation panel. The same web/src/demos/Proxima.xray.json works in the unmodified X-Ray viewer via Try Your Code → Load Snapshot. That viewer displays the notes as docstrings in its inspector. The separate bottom panel belongs to the bundled build.

[Paper-to-code guide](docs/PAPERS_TO_CODE.md) · [X-Ray specification](docs/HOW_TO_BUILD_AN_XRAY.md) · [Upstream overview](XRAY.md)

## A first walk

Choose Packages for the eight research tracks. Switch to Files to see all 37 documents. Double-click a paper, then a group of headings. Select a heading and follow a link in the inspector. Toggle numbered tethers with T and the dominator spine with D. Select Clock correction or Delivery trials, then Isolate Symbols. Back to Full Map restores the previous graph. The T and D shortcuts work when focus is outside a text input. On narrow screens choose Index, Map or Inspector. Scroll the top controls horizontally. Cross-pane tethers require the desktop layout.

## What a link means

- READS is a curated guide from a paper section to a premise, earlier result or implementation. It is neither an automated citation extraction nor a claim of experimental verification. The timing revision in VII points back to VI.
- CALLS and IMPORTS use static Python name and scope matching with source lines. Dynamic dispatch, aliased imports and callbacks can be missed or misidentified. The files are source records, not a complete installable simulation environment. See the study folder for data and figures.
- Paper and Python file nodes share one graph. Headings and functions containing children use type so the viewer can drill into them. Leaves use callable. Original lines are in the inspector. Each heading span includes its descendants. The eight top-level packages are editorial research tracks.
- Structural metrics measure the resulting graph, including the curated links. They do not measure scientific importance or correctness. The study did not establish faster-than-light transport.

## Build

Use Python 3.12, Node 22 and npm. Run from this directory.

    (cd study && PYTHONPATH=../python/src python extract.py)
    python scripts/paper_links.py
    python scripts/paper_links.py --check
    (cd web && npm ci && npm run build && python pack.py && cp Proxima-XRay.html ../docs/index.html)

The study-specific parser uses source order and fixed editorial annotations for this snapshot. Review the mappings in extract.py and annotation text files when changing the corpus. The repository's own structural analysis, circuit slicer and exporters run after extraction. Circuit discovery is capped at 13 to include the clock correction and shutdown schedule. Labels and display order are adapted for reading. The JSON and XML in web/src/demos are the canonical outputs.

To repeat browser smoke checks, install Playwright for Python and set CHROMIUM to the Chromium executable path. Run verify.py and extra.py from web/ on Linux. They use temporary screenshot paths under /tmp.

Based on https://github.com/CorelliaLab/xray and its AGENTS.md and docs/HOW_TO_BUILD_AN_XRAY.md. The included files are a buildable subset with the upstream viewer, analysis modules, schema and Proxima changes. See XRAY-LICENSE for upstream software and licenses/ for bundled dependencies.
