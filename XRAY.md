> **Upstream reference** · This is the [original project overview](https://github.com/CorelliaLab/xray/tree/50ac96170723e38a956e59a65880c56b6eec24b0) with links adjusted for this copy. Demo, installation and CI instructions refer to the upstream repository. For this mixed research project use [BUILD.md](BUILD.md) and [Papers to code](docs/PAPERS_TO_CODE.md).

# X-Ray

**See the bones, joints, and information-flow circuits inside complex software — 100% deterministically.**

**[Live Interactive Demo → corellialab.github.io/xray](https://corellialab.github.io/xray/)** *(explore 3 real Python codebases or drop your own local folder straight into the browser — zero install)*

> AI agents can now catapult us directly to working solutions, like flying straight to a remote destination. **X-Ray** is the instrument for *walking back*: stripping away surface noise so humans can see the load-bearing skeleton, trace how components actuate each other, and learn the critical path from problem to solution.

---

## What X-Ray Does (Zero LLMs, 100% Deterministic)

1. **Canonical Sitemap Ontology (`.xray.json` + `.xray.xml`)**
   Compiles a codebase into a strict containment tree (`workspace → package → file → type → callable → state`) separated from typed actuation & data-flow edges (`CALLS`, `DISPATCHES`, `INSTANTIATES`, `INHERITS`, `READS`, `WRITES`, `IMPORTS`, `USES_TYPE`).
2. **Automatic Edge Lifting & Semantic Zoom**
   Explore at the **Package** or **File** level with fine-grained symbol edges automatically rolled up ("lifted") onto visible containers. Double-click any container to drill inside—external callers and callees stay pinned along the left and right margins as **Ghost Boundary Ports** so you never lose context.
3. **Dual Visual Lenses (Connected Papers + ELK Schematic)**
   - **Constellation View:** Connected Papers–inspired topology where node **size = PageRank centrality** (load-bearing bones) and **color = architectural depth** (Entry → Core → Sink).
   - **Schematic View:** Real **ELK Layered** (`elkjs`) left-to-right orthogonal routed diagram with explicit ports.
   - **Metrics List View:** Sortable structural table ranking components by Centrality, Hinge (Brandes Betweenness), Fan-In, Fan-Out, Depth, and Circuits.
4. **Altium OutJob–Inspired Cross-Pane Tethers (`T`)**
   Toggle crisp surgical-green numbered leader traces (`1`, `2`, `3`...) that physically cross the gutter from rows in the Left Sitemap Explorer straight onto their corresponding nodes in the Graph Canvas.
5. **Automatic Circuits, Dominator Spines & Walk-Back Reading Order**
   Pure graph theory slices entry-to-sink **Circuits**, computes **Cooper–Harvey–Kennedy Dominator Trees** to mark mandatory choke-point bones (`SPINE`), detects **Tarjan SCC** feedback loops, and emits a bottom-up **Walk-Back Reading Order** (foundational leaves → dominator hinges → entry orchestrator).
6. **Agent-Addressable Context Packs**
   Click any bone, joint, or circuit to copy a minimal, grounded XML + line-span context pack ready to hand to any coding agent or learning tutor.

---

## Architecture: Python Engine + Static JS Viewer

```text
xray/
├── AGENTS.md                     # Hard invariants & guardrails read automatically by AI agents
├── docs/HOW_TO_BUILD_AN_XRAY.md  # Full self-contained visual & functional agent specification
├── schema/xray-ir.schema.json    # Open, domain-agnostic X-Ray IR v1 specification
├── python/                       # Real deterministic analyzer & CLI (zero third-party deps)
│   └── src/xray/
│       ├── ir.py                 # Canonical data model
│       ├── extractors/           # Plugin interface (BaseExtractor) + Python AST extractor
│       ├── analysis.py           # PageRank, Brandes betweenness, Tarjan SCC, communities, depth
│       ├── circuits.py           # Forward slicing, dominator spine, walk-back reading order
│       ├── serialize.py          # .xray.json, .xray.xml sitemap, Agent Context Packs
│       └── cli.py                # `xray scan`, `xray circuits`, `xray pack`
├── examples/                     # Real Python repos pre-analyzed for the interactive demo
│   ├── commerce_engine/          # Modular API, auth, pricing, inventory, payments & event bus
│   └── micro_autograd/           # Scalar autograd, MLP layers & SGD training loop
├── scripts/build_demos.py        # Regenerates web/public/demos/* deterministically
└── web/                          # 100% static React + TypeScript + elkjs viewer (GitHub Pages)
```

---

## Quickstart

### 1. Run the Python Analyzer on Any Python Repository

Requires Python 3.10+ (zero external dependencies):

```bash
pip install -e ./python

# Generate canonical JSON IR + XML Sitemap
xray scan ./path/to/your_repo -o my_repo.xray.json --xml my_repo.xray.xml

# Inspect automatically discovered information-flow circuits & walk-back reading order
xray circuits my_repo.xray.json

# Export a deterministic Agent Context Pack for a specific circuit or bone
xray pack my_repo.xray.json circuit:1
```

Then open the X-Ray web app and click **Try Your Code → Load `.xray.json` Snapshot** (or drop a folder of local `.py`/`.ts`/`.js` files directly into the browser for an instant zero-install scan).

### 2. Run the Interactive Web Viewer Locally

```bash
# Optional: regenerate demo snapshots from examples/ and python/src/xray
python3 scripts/build_demos.py

cd web
npm install
npm run dev
```

### 3. Deploy to GitHub Pages

This repository includes [.github/workflows/deploy-pages.yml](https://github.com/CorelliaLab/xray/tree/50ac96170723e38a956e59a65880c56b6eec24b0/.github/workflows/deploy-pages.yml). Pushing to `main` with GitHub Pages enabled (**Settings → Pages → Source: GitHub Actions**) automatically runs the Python test suite, regenerates all demo snapshots, builds `web/dist`, and publishes the static demo.

---

## Building an X-Ray with AI Agents

If you want another AI agent (Astra, Claude Code, Codex, Cursor, Antigravity, etc.) to build an X-Ray that faithfully matches this style and architecture, point it to:

- **[`docs/HOW_TO_BUILD_AN_XRAY.md`](docs/HOW_TO_BUILD_AN_XRAY.md)** — Complete, self-contained specification covering the exact light archival-paper design tokens, 3-pane layout, multi-level abstraction + edge lifting + Ghost Boundary Ports, Altium OutJob cross-pane SVG tether implementation, Constellation + ELK Schematic + Metrics List lenses, deterministic graph algorithms, non-software domain mappings, and a mandatory verification checklist.
- **[`AGENTS.md`](AGENTS.md)** — Concise repository-root guardrails read automatically by coding agents (prioritizing emitting `X-Ray IR v1` JSON over rebuilding the UI unless explicitly requested).

---

## Extending X-Ray

X-Ray is built as a **foundation** meant to be expanded by others:

- **New Programming Languages (TypeScript, Rust, Go, C++, SCIP):** Implement [`BaseExtractor`](python/src/xray/extractors/base.py) or write a converter from any **SCIP** index (`index.scip`) to [`schema/xray-ir.schema.json`](schema/xray-ir.schema.json). All graph algorithms, circuits, XML sitemaps, and the entire web UI work automatically.
- **Dynamic "Contrast Dye" Traces:** Overlay runtime coverage or OpenTelemetry spans onto the deterministic static edges to illuminate hot actuation paths vs. cold scaffolding.
- **Structural System Diffing:** Compare two `.xray.json` snapshots side-by-side to inspect added bones and rerouted circuits between two implementations.
- **Beyond Software:** Because the IR only knows about hierarchical containment (`<node>`), typed flow (`<joint>`), and pathways (`<circuit>`), future extractors can map hardware netlists, research claim graphs, or structured essays into the exact same viewer and curriculum engine.

---

## License

MIT — see [LICENSE](XRAY-LICENSE).
