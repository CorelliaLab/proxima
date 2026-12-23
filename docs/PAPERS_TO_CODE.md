# How to connect a paper to the code behind it

[Open Proxima](https://corellialab.github.io/proxima/) · [All paper-to-code links](PAPER_CODE_INDEX.md) · [X-Ray specification](HOW_TO_BUILD_AN_XRAY.md) · [Build locally](../BUILD.md)

Start with a sentence a reader might want to challenge. Find the smallest section containing that sentence, then find the function that produces the result. Put both on the same map. From there a reader can follow ordinary Python calls into the details.

## A two-minute experiment

In X-Ray, choose **Delivery trials** and **Isolate Symbols**. Start at §4.2. Select a block to read the short explanation beneath the graph. The inspector shows the original source. Follow the outgoing links, or use the direct links below.

| Stop | What to check |
| --- | --- |
| [Volume VIII, §4.2](../study/Proxima-P8-Stage/MONOGRAPH-VIII.md?plain=1#L203) | The paper says the two designs were evaluated on the same random draws. What did “same” mean? |
| [Trial driver, line 466](../study/Proxima-P8-Stage/p8_code/p8d_limits_and_robustness.py#L466) | The driver prepares a common collection of trials for each environment. |
| [Preset ring controller, line 525](../study/Proxima-P8-Stage/p8_code/p8d_limits_and_robustness.py#L525) | This call passes errors in ring spacing, mass, drive frequency and release time. |
| [Feedback cube, line 534](../study/Proxima-P8-Stage/p8_code/p8d_limits_and_robustness.py#L534) | This call shares starting conditions and background disturbances, but uses its own sensor noise model. |
| [Saved trial rows](../study/Proxima-P8-Stage/p8_data/p8d_monte_carlo.csv) | Compare the two rows with the same regime and trial number. The table is a separate check outside the current graph. |

**What can we conclude?** The simulations compare two complete designs. Hardware, controller and some sources of error change together. To isolate the effect of feedback, a follow-up would hold the hardware and disturbances fixed while changing the controller. The reader can discover this limitation by inspecting two calls.

## Where the arrows come from

The first arrow in this example is an editorial judgment. Someone checked what the section describes and selected the experiment driver. The next two arrows come from parsing Python. X-Ray can display all three together because the paper and the code share one set of node IDs.

| Relationship | Representation | Meaning |
| --- | --- | --- |
| Paper contains §4, which contains §4.2 | Parent and child IDs | Where the reader is in the paper |
| §4.2 → trial driver | READS, related implementation | Where to inspect the calculation |
| Driver → each simulation | CALLS | A call site found in Python source |
| Section → earlier premise | READS, builds on | A recommended explanation to read next |
| VII §1.1 → VI §4.4 | READS, revises the timing claim | A correction points back to the earlier claim |

Containment and flow are separate. Sibling sections do not automatically depend on each other. At file level the viewer combines several links between the same two files into one weighted connection. Select that connection to inspect the individual links and lines. Follow the labels before interpreting the direction. A READS arrow does not assert that the paper executed the code or that the code proves the claim.

## Make a mixed X-Ray of your own

### 1. Choose a small unit of review

Start with one Markdown paper and one or two Python modules. Decide which question, result or assumption a reader should be able to check. Record a source revision. Preserve the source text so a third party can read the exact passage used for the map.

Use the [IR schema](../schema/xray-ir.schema.json) and the existing viewer. The [Python extractor interface](../python/src/xray/extractors/base.py) accepts a custom extractor. The stock Python scan alone will skip Markdown.

### 2. Build a containment tree

| IR kind | Proxima example |
| --- | --- |
| workspace | The research programme |
| package | A research track containing a paper and its scripts |
| file | One monograph or Python module |
| type | A section with subheadings, class or function with nested definitions |
| callable | A leaf heading or function |

Read the first title as the paper node. For each later heading, pop headings at the same or deeper level off a stack. Attach the new heading to the remaining parent. Its span starts on its heading line and ends immediately before the next equal or shallower heading, or at end of file. Count from one. An enclosing section includes its subsections.

Proxima uses a simple line matcher for headings beginning with hashes. Before applying it to arbitrary papers, handle fenced code, alternate heading syntax and duplicate headings. PDFs need conversion to a stable text source and a page reference if page-level review matters.

### 3. Resolve code and review the bridges

Parse definitions and calls without executing the scripts. Resolve a function by file and qualified name, then verify the line. Use a file-level target when the whole module matters. Prefer the exact function when a claim depends on a single calculation. Leave a claim unmapped if you cannot identify its implementation.

The following is an actual subset of the [Proxima snapshot](../web/src/demos/Proxima.xray.json). The first line number belongs to the paper. The others are Python call sites.

```json
[
  {"id":"e703","source":"s8_16","target":"n27_466","kind":"READS","weight":1,"line":203,"label":"Reading guide · related implementation"},
  {"id":"e670","source":"n27_466","target":"n27_34","kind":"CALLS","weight":1,"line":525,"label":"Static Python call"},
  {"id":"e671","source":"n27_466","target":"n27_327","kind":"CALLS","weight":1,"line":534,"label":"Static Python call"}
]
```

In a new project, keep a reviewed mapping from paper path and heading ancestry to module path and qualified function name. Require each endpoint to resolve exactly once. Generate line spans from the current sources. A repeated title or a renamed function should prompt review. Static Python resolution can miss callbacks or misidentify dynamic calls.

### 4. Write the short explanation

Use the first sentence to say what the selected block does. Follow with one assumption or limitation that changes how someone should read it. Keep detailed mathematics in the source. Store the explanation as the node’s `docstring`. The stock inspector can read it, and [Proxima’s lower panel](../web/src/App.tsx#L635) displays it on selection.

For example, the trial driver might say “Run both designs from the same starting points and count successful deliveries. Because the hardware also changes, this comparison cannot tell us how much feedback alone helps.”

### 5. Run the shared analysis and inspect the result

Pass the nodes, typed edges and source map to [the pipeline](../python/src/xray/pipeline.py). It computes metrics, finds circuits and builds the walk-back order. A circuit is a suggested path through the graph. Its importance score measures connectivity. Scientific confidence requires separate evidence.

Follow [BUILD.md](../BUILD.md) to regenerate JSON, XML and HTML. Check the path in both directions. Can you get from a surprising conclusion to the relevant function? Starting from that function, can you see which sections a change could affect?

## Editing this specific snapshot

- [collect.py](../study/collect.py) lists the eight papers and discovers the Python files. [extract.py](../study/extract.py) builds the shared graph. Run both from the study directory.
- [Section notes](../study/sections.txt) use one line per volume. A vertical bar separates entries. The first entry occupies the title slot. Paper summaries come from the extractor’s `desc` list.
- [Function notes](../study/functions.txt) use one line per discovered script. The first entry describes the file. Top-level definitions consume subsequent entries with special cases for main routines and figures. [Helper notes](../study/helpers.txt) supply descriptions for nested definitions.
- The `chap` and `anchors` arrays map the sorted file list to volume and section numbers. The two `Related code` loops add function targets. The `Evidence` chains point from a later claim to work it uses. The final conversion assigns labels and edge types.
- The snapshot uses positional IDs. Inserting a heading, moving a function or renaming a file can shift mappings. Check every changed row of the generated index, even when the file counts match. The project-specific collector is a worked example, not a drop-in parser for arbitrary corpora.

## Verify before sharing

From the repository root, run `python scripts/paper_links.py --check`. It compares all embedded sources with the working files and checks section lines, target definitions and the published index. After an intentional map change, run `python scripts/paper_links.py` and inspect the diff. A correct line number cannot verify the meaning of a link.

Review the text, data and code before embedding them. The offline viewer and JSON carry full source text, including comments. Exclude private material. Ask a new reader to identify one limitation of a result and point to the exact lines supporting their answer.
