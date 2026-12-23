# Proxima P1

Open Proxima-Lab.html in a browser. Select Reset and Play, then compare the same run with preset braking enabled. Time is ct in metres. This is a prescribed spacetime, with no physical source or actuator.

## Reproduce the calculations

In a fresh Python 3.12 environment, run `python -m pip install -r requirements.txt` followed by `python run.py` from the extracted directory. It regenerates both plots and CSV files and asserts numerical agreement. Optional `node check.js` tests the HTML script with a mock display. It tests numbers only.

- signals.csv gives ct and signed axial positions in metres. b05 means 0.5c, b2_stop is the externally scheduled stop. The negative pulse is b2_rear.
- sweep.csv has 44 steady configurations. nan means no forward fixed point below c or no forward exit at and above c. Energy is signed Eulerian slice energy.
- refs.json stores the shared bibliography in citation order. For bare identifiers prepend https://arxiv.org/abs/ to obtain the record.
- See Volume II for derivations and scope. Figures and sweeps use SI constants from run.py.
