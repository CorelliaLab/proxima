# Proxima build instructions

Read [the X-Ray specification](docs/HOW_TO_BUILD_AN_XRAY.md) and [the paper-to-code guide](docs/PAPERS_TO_CODE.md) before changing this map. These Proxima instructions take precedence over the upstream examples below.

- Keep the shared viewer. Preserve the selected-block explanation panel and the original source in the inspector.
- Generate the mixed snapshot from `study/extract.py` using [BUILD.md](BUILD.md). The upstream Python-only scanner cannot rebuild the papers. Use the local verification commands below in place of upstream demo and test commands.
- Keep section nesting separate from cross-references. Use `READS` with an editorial label for paper links. Reserve `CALLS` and `IMPORTS` for Python. Check that the exact section, target and line agree with the source before publishing.
- Change the annotation inputs, regenerate both snapshots, regenerate the [link index](docs/PAPER_CODE_INDEX.md) and review its diff. Rebuild `docs/index.html` after source or viewer changes. Never edit the compiled viewer by hand.

From the repository root, check an existing snapshot with `python scripts/paper_links.py --check`. Run the full build and browser checks described in [BUILD.md](BUILD.md) after changing the graph.

---

Upstream reference from [CorelliaLab X-Ray](https://github.com/CorelliaLab/xray/tree/50ac96170723e38a956e59a65880c56b6eec24b0), under the [MIT license](XRAY-LICENSE). The quick commands at the end refer to that repository.

# AGENTS.md — Instructions for AI Agents Working with X-Ray

Read [`docs/HOW_TO_BUILD_AN_XRAY.md`](docs/HOW_TO_BUILD_AN_XRAY.md) in full before building a new X-Ray, extending an extractor, or modifying the viewer.

## Decision Rule: Do NOT Rebuild the UI Unless Explicitly Asked

1. **X-Raying a new repo, language, or domain (Default — Path A):**
   - Implement a deterministic extractor (subclass [`BaseExtractor`](python/src/xray/extractors/base.py) or write a script in any language) that emits valid **X-Ray IR v1 JSON** matching [`schema/xray-ir.schema.json`](schema/xray-ir.schema.json).
   - Load the `.xray.json` directly into the existing viewer (`web/` or `https://corellialab.github.io/xray/`).
   - Do **not** invent a separate custom diagram UI when emitting `X-Ray IR v1` works.

2. **Building a custom or standalone X-Ray viewer (Path B):**
   - Follow every visual token, abstraction rule, tether contract, and verification step in [`docs/HOW_TO_BUILD_AN_XRAY.md`](docs/HOW_TO_BUILD_AN_XRAY.md).

## Hard Invariants (Never Violate These)

- **100% Deterministic Core:** Extraction, edge lifting, PageRank, Brandes betweenness, Tarjan SCCs, Cooper–Harvey–Kennedy dominators, circuit slicing, and Walk-Back Reading Order must be deterministic and reproducible.
- **Exact Visual Language (Light Scientific Atlas):** Warm paper surfaces (`#f5f4ef`, `#f8f7f3`, `#fbfaf7`, `#ffffff`), `IBM Plex Sans` + `IBM Plex Mono`, Connected Papers teal-slate depth scale (`#0e5862` → `#9ec8c7`), Altium emerald signal traces (`#1a9b4b`), ochre dominator spine (`#b86114`). **Never** produce dark-mode neon/purple UIs, grid-line backgrounds, or static Mermaid diagrams.
- **Multi-Level Abstraction + Edge Lifting:** Never dump all symbols into one flat hairball. Support `Packages` ↔ `Files` ↔ `Container Drill-Down` (with Left/Right **Ghost Boundary Ports**) ↔ `Isolated Circuit Symbols`, with automatic edge lifting and breadcrumb navigation. Reference: [`web/src/engine/graphView.ts`](web/src/engine/graphView.ts).
- **Altium OutJob Cross-Pane Tethers (`T` hotkey, ON by default):** Always include the full-viewport `pointer-events: none` SVG overlay physically drawing numbered emerald dogleg leader arrows from Left Explorer rows (`data-xray-tree-id`) across the divider onto Center Canvas nodes (`data-xray-canvas-id`), with collapsed-folder ancestor fallback. Reference: [`web/src/components/TetherOverlay.tsx`](web/src/components/TetherOverlay.tsx).
- **Three Coordinated Lenses:** Constellation (force topology: size = centrality, color = depth), ELK Layered Schematic (orthogonal left-to-right flow), and Sortable Metrics List. Reference: [`web/src/engine/layout.ts`](web/src/engine/layout.ts).
- **Grounded Inspector:** Right pane always resets scroll to top on selection change; grounded source code scrolls internally without hijacking outer scroll.

## Key Reference Files

| Responsibility | Canonical Reference |
| :--- | :--- |
| Open IR Contract | [`schema/xray-ir.schema.json`](schema/xray-ir.schema.json) |
| Full Agent Blueprint & Checklist | [`docs/HOW_TO_BUILD_AN_XRAY.md`](docs/HOW_TO_BUILD_AN_XRAY.md) |
| Python Extractor & Graph Algorithms | [`python/src/xray/extractors/python_ast.py`](python/src/xray/extractors/python_ast.py), [`analysis.py`](python/src/xray/analysis.py), [`circuits.py`](python/src/xray/circuits.py) |
| Multi-Level Projection, Edge Lifting & Ghost Ports | [`web/src/engine/graphView.ts`](web/src/engine/graphView.ts) |
| Constellation + ELK Schematic Layouts | [`web/src/engine/layout.ts`](web/src/engine/layout.ts) |
| Altium Cross-Pane Tether Overlay | [`web/src/components/TetherOverlay.tsx`](web/src/components/TetherOverlay.tsx) |
| Design Tokens & 3-Pane Layout CSS | [`web/src/index.css`](web/src/index.css) |

## Quick Commands

```bash
# Run deterministic Python tests
PYTHONPATH=python/src python3 -m unittest discover -s python/tests -v

# Regenerate bundled demo snapshots (web/public/demos + web/src/demos)
python3 scripts/build_demos.py

# Build & verify web viewer
cd web && npm run build
```
