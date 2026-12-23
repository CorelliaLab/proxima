# Proxima P3 — Radiation conveyor

Use a fresh Python 3.12 environment. Run in this directory.

    python -m pip install -r requirements.txt
    python conveyor.py
    python check.py

These commands regenerate the CSV and PNG files. Captured console output is in results.txt and post.txt. The computations use metres, u = ct − z, initial rest, propagation along +z and a transverse sweep along +x. See the companion monograph for the equations. No emitter hardware, direct matter interactions or backreaction of the payload is simulated.

- track.csv gives the reference X, source weights K and J, capsule and receiver coordinates, slopes p = dx/du and a symmetric control.
- gain.csv scales J alone. floor.csv varies the symmetric illumination. Exit values x,p,z and rx,rp,rz are at each object's u=80 m event. final_gap is simultaneous in the outgoing frame at the later exit, after coasting the earlier object forward. normalization_J is an integral of the source profile.
- readout.csv gives the common-time gap, sign diagnostic for approach (negative) versus recession (positive), receiver clock at first contact, post-release light flight in the outgoing frame, and relative speed.
- timing.csv reports the bound and optimized receiver clock after rescaling the entire baseline waveform for each floor. B_m is called Q in the text. Divide ct in metres by 0.299792458 for nanoseconds.
- refs.json uses citation order. Bare identifiers follow https://arxiv.org/abs/ .
