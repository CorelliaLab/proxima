# Verification at handoff

The ten original files were recovered from saved project copies. All four study ZIP files passed CRC checks. Their contents were extracted and the calculations were run in fresh working copies with all old CSV files removed. Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8 and Node v24.24.0 were used. OPENBLAS_NUM_THREADS=1 and MPLBACKEND=Agg were set. The logs in this directory contain the new console output.

All 14 regenerated CSVs matched the archived bytes exactly. This is same-code repeatability in one environment. The comparison does not certify the equations, physical inputs, numerical conditioning or reproducibility on other systems. No browser rendering or hardware was tested.

## Run order

Create a clean Python environment with the requirements.txt supplied in each study. Work on disposable copies. Run each group in its own study directory.

| Folder | First command | Second command |
|---|---|---|
| P1 | `python run.py` | `node check.js` for the optional headless arithmetic checks |
| P2 | `python pigeon.py` | None |
| P3 | `python conveyor.py` | `python check.py` |
| P4 | `python test.py` | `python audit.py` |

## Comparison by file

| File | Data rows | Match |
|---|---:|---|
| P1/signals.csv | 801 | Exact |
| P1/sweep.csv | 44 | Exact |
| P2/fading.csv | 15 | Exact |
| P2/forcing.csv | 25 | Exact |
| P2/receiver.csv | 5665 | Exact |
| P2/shortcut.csv | 10 | Exact |
| P3/floor.csv | 8 | Exact |
| P3/gain.csv | 10 | Exact |
| P3/readout.csv | 18 | Exact |
| P3/timing.csv | 8 | Exact |
| P3/track.csv | 1601 | Exact |
| P4/order.csv | 5 | Exact |
| P4/program.csv | 1601 | Exact |
| P4/sensitivity.csv | 10 | Exact |
