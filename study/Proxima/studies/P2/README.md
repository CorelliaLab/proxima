# Proxima P2
Read Proxima-P2.pdf separately. With Python 3.12 in a clean environment run
`python -m pip install -r requirements.txt` then `python pigeon.py`.
The script regenerates four CSVs and both figures and runs its assertions.
The console output in run.txt is from the supplied run.

Distances and s=ct use metres. Divide ct by 0.299792458 to get nanoseconds.
- receiver.csv gives free tensor waves for two input histories, two imposed traces and two identical prerecorded traces. Columns are normalized amplitudes.
- forcing.csv compares the fitted vacuum residual coefficient to 1-1/b².
- fading.csv gives outgoing characteristics with loss and a 1% read threshold.
- shortcut.csv describes the time-dependent external metric. The first-ray arrival and duration refer to a four-metre optical train. The stored bit column gives the onset of a separate transmission released at the centre after the metric returns to flat space.
- refs.json lists references in citation order. Bare identifiers resolve at https://arxiv.org/abs/ followed by the ID.

Only the free-wave model evolves the linearized vacuum field equation. The imposed 2c examples and shortcut assume external inputs. No physical drive or source is demonstrated.
