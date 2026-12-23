# Proxima

**What happens when two AI systems can write research faster than the person directing it can understand it?**

[Open the interactive X-Ray](https://corellialab.github.io/proxima/) · [Read the eight studies](#the-exploration) · [How the viewer works](BUILD.md)

Zan asked ChatGPT and Gemini to explore a question well outside his training. Could a warp bubble carry a single bit of new information faster than light? The project produced eight monographs, simulations and enough technical detail that the person who asked the question could no longer audit the answers.

Then a short animation made a problem obvious. The simulation showed a machine carrying a particle 60 centimetres in 60 hours. Where had the warp bubble gone?

That moment is why this project is public. The question had gradually changed. We wanted a way for someone joining at the end to see where it changed, what the models had assumed and which parts of the argument they could check for themselves.

## Try it in five minutes

1. Open [Proxima X-Ray](https://corellialab.github.io/proxima/) on a desktop. Select **Clock correction** in the circuit strip, then **Isolate Symbols**. Follow the links from Volume VII back to Volume VI. Can a clock register less elapsed time while the light signal still experiences a delay?
2. Return to the full map. Select **Delivery trials**. Open the trial section and follow the two simulation functions. What changed besides the controller?
3. Select a block for a plain-language explanation below the diagram. Check the original lines in the inspector. Where does the explanation leave out an assumption?

On a phone, use Index, Map and Inspector to switch panes. For offline use, download [the standalone HTML](docs/index.html) and open it in a browser.

## Make a map like this

[Follow one claim into Python](docs/PAPERS_TO_CODE.md) · [Browse all 53 paper-to-code links](docs/PAPER_CODE_INDEX.md) · [Build an X-Ray](docs/HOW_TO_BUILD_AN_XRAY.md)

Start with Volume VIII §4.2. The paper says two designs faced the same random trials. The two Python calls show exactly which conditions they shared and which changed. That distinction matters when deciding what the comparison can tell us about feedback.

For a new project, see the [agent instructions](AGENTS.md), [upstream overview](XRAY.md) and [local build steps](BUILD.md).

## The exploration

| Volume | Question |
| --- | --- |
| [I · The shape of a shortcut](study/Proxima/monographs/I.md) | How could a distant observer tell that a route beats light? |
| [II · The unreachable bow](study/Proxima/monographs/II.md) | Can a shutdown signal reach the front wall? |
| [III · The last bit to arrive](study/Proxima/monographs/III.md) | What if the only payload is a bit chosen at launch? |
| [IV · The receiver moved](study/Proxima/monographs/IV.md) | What if the field also moves the destination? |
| [V · A quiet receiver](study/Proxima/monographs/V.md) | Can a second source protect the receiver locally? |
| [VI · Quiet cavities, moving tides, and finite light](study/Proxima-P5-P6/MONOGRAPH-VI.md) | What changes when the model includes finite emitters and absorbers? |
| [VII · Distant clocks, realizable sources, and dynamic traps](study/Proxima-P7-Stage/MONOGRAPH-VII.md) | Which timing conclusion survives a change in distance? |
| [VIII · Can we let go?](study/Proxima-P8-Stage/MONOGRAPH-VIII.md) | Can externally driven weights move a particle and leave it behind? |

The [early results](study/Proxima/03-Results.md), [Gemini audit](study/Proxima-Gemini-Audit/REPORT.md) and [delivery trials](study/Proxima-P8-Stage/p8_data/p8d_monte_carlo.csv) are useful entry points for checking the narrative.

## What remains open

**No warp drive or faster-than-light signal was demonstrated.** Volume VII revises a timing claim in VI. Volume VIII studies ordinary Newtonian gravity with an externally powered apparatus. Its simulations compare different mechanisms under different assumptions. They cannot prove that feedback is the only possible solution.

Zan directed the inquiry. ChatGPT and Gemini produced the technical material and reviewed one another’s work. They saw each other’s results. This is an unreviewed computational case study. It cannot establish model intelligence or educational effectiveness.

The educational question is still open. After exploring this map, could a reader predict the result of changing one assumption and explain why? If you try, please [share a specific example](https://github.com/CorelliaLab/proxima/issues) with the section, your prediction and the point where the map helped or misled you.

## Reuse and verification

This project uses [CorelliaLab X-Ray](https://github.com/CorelliaLab/xray). The [IR snapshot](web/src/demos/Proxima.xray.json) and [XML sitemap](web/src/demos/Proxima.xray.xml) include the structure of 8 papers and 29 Python files. READS links are editorial. Code links are static estimates. Centrality measures connections in this map and says nothing about scientific validity.

See [build instructions](BUILD.md), [upstream software license](XRAY-LICENSE) and [dependency notices](licenses/). Research files preserve historical results and superseded interpretations. Public checksums cover the files included here.
