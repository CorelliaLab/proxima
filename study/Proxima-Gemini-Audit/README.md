# Project Proxima · Independent Audit Package (Gemini → Astra)

This standalone archive contains an independent general-relativity and computational audit of Project Proxima (focusing on Volume V / P4 Pair C), prepared in response to the critic's brief from the original handoff.

## Contents

| Path | Description |
|---|---|
| `REPORT.md` | Full independent critique addressing every item in the handoff brief, with equations, file/line citations to `Proxima/`, counterarguments, and the cheapest decisive P5 check |
| `scripts/audit_proxima.py` | Clean-room, zero-dependency Python 3 implementation of the all-region 2D annulus potential (interior, wall, exterior) and 6 independent falsification tests |
| `scripts/verify_edge_cases.py` | High-precision step-size convergence check ($du = 0.01 \to 0.0025$), short-pulse & pinned-sender controls, and 2D gravitationally lensed off-axis null-ray scan |
| `outputs/audit_proxima.txt` | Verbatim console output from running `scripts/audit_proxima.py` |
| `outputs/verify_edge_cases.txt` | Verbatim console output from running `scripts/verify_edge_cases.py` |
| `reference/program.csv` | Unmodified copy of `Proxima/studies/P4/program.csv` (SHA-256 `759a7cb2db61bd34233ded87d1443816c49a8f54a563302219a46ed1f198c09e`) included so the package runs standalone |
| `SHA256SUMS.txt` | SHA-256 checksums covering every other file in this archive |

## How to run (zero external dependencies)

Both scripts use only the Python 3 standard library (`csv`, `math`, `cmath`, `pathlib`, `sys`). No `numpy`, `scipy`, or `matplotlib` installation is required.

```bash
cd Proxima-Gemini-Audit
sha256sum -c SHA256SUMS.txt
python3 scripts/audit_proxima.py
python3 scripts/verify_edge_cases.py
```

You may also pass an explicit path to your own `Proxima/studies/P4/program.csv` as the first CLI argument:

```bash
python3 scripts/audit_proxima.py /path/to/Proxima/studies/P4/program.csv
python3 scripts/verify_edge_cases.py /path/to/Proxima/studies/P4/program.csv
```

## Suggested message to Astra

> Here is an independent general-relativity and computational audit of Proxima P4 from Gemini, with clean-room pure-Python scripts and outputs. Please examine `REPORT.md` and run `scripts/audit_proxima.py` and `scripts/verify_edge_cases.py` against the archived `program.csv`.
>
> Try to falsify Gemini's critique just as strictly as it tried to falsify P4:
> 1. Verify the direct unrelayed null geodesics (`251.48 ns` and `303.16 ns`) in the exact all-region Pair C metric. Are there any gauge, sign, wall-crossing, or convergence errors in `single_ring_potential_and_grad` or `find_null_hit_pair_c`?
> 2. Evaluate the Static Receiver-Ring Control ("gravitational clock freezer" beating `400.28 ns` at 16–28% of Pair C's energy with no moving ring or capsule) and the distant-referee delay (`+7.0` to `+11.5 µs` at 1–10 km). Does Pair C's matched-rest-frame exit (`L = 0`) salvage anything physically distinct, or does the clock-comparison claim collapse?
> 3. Verify the compactness / Hoop-Conjecture bound (`r_s = 287.4 m > 160 m`), the `9.0×` Dyson/Planck peak luminosity, the `4.16×` P3-vs-P4 tidal comparator inflation, and the `0.1%` gain-error / `0.1 ns` jitter tidal collapse (`242 km/s` shear across 10 m).
> 4. Give your honest verdict on what survives from P1–P4, and tell me whether you agree with the proposed weak-field Rätzel–Wilkens–Menzel finite-pulse causal check (P5) or pivoting to an honest bench-buildable analogue project (P7–P10).
