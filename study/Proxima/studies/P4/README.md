# Proxima P4 • Two-ring confinement
Read the accompanying monograph for assumptions, field equations and clock conventions. These scripts model ideal null dust and point probes in GR. They do not simulate finite emitting or absorbing hardware.

In a fresh Python 3.12 environment run the following from the extracted folder.

    python -m pip install -r requirements.txt
    python test.py
    python audit.py

The second script reads program.csv from the first. The runs rewrite CSVs and PNGs. Console results from the original runs are in log.txt and audit.txt. If needed set OPENBLAS_NUM_THREADS=1 for faster small linear solves.

- trajectory.py gives X and its derivatives in u = ct − z. Length units are metres. Divide receiver ct by 0.299792458 for ns.
- rings.py constructs the two coupled harmonic systems, with dimensionless source weights. balance, equal and match are pairs A, B and C.
- test.py evaluates fields, integrates geodesics, audits selected points by direct quadrature and generates the sensitivity and angular order sweeps.
- single.py contains the original P3 field control, moved to the 160 m receiver baseline. audit.py runs it, checks the same-field relay time, maps tidal curvature and resamples the test circles at higher time resolution.
- program.csv is pair C at 1601 layers. C0 and R0 are the mean weights on the moving and receiver rings. C1–C8 and R1–R8 are their cosine coefficients.
- order.csv gives peak field-gradient and tidal measures on 5 m circles for 161 layers and 96 angles. Peak ratios in audit.txt use the finer time samples. sensitivity.csv gives positions and slopes on the u=80 exit sheet. Site 1 means receiver, 0 means capsule. Gain changes the entire receiver ring.
- map.png masks the source bands. order.png and power.png show the harmonic test and normalized feed. The energy proxy is not a device electricity estimate.
- refs.json lists sources in citation order. Bare identifiers follow https://arxiv.org/abs/ .
