# simulations/

Python scripts behind the experiments, the framework package and the stored results.

- `framework/`: the cockpit package (`import framework as fw`), with its tests.
- Area folders, the same areas as `experiments/`: `mirror/`, `spectral/`, `crossing/`, `dynamics/`, `hardware/`,
  `gamma/`, `nmr/`, `seats/`, `foundations/`, `substrates/`, `verification/`. A script sits in the area of the
  experiment it serves.
- `results/`: output of the scripts, one subfolder per experiment where there are several files.
- `flight/`, `neural/`, `carbon/`, `water/`, `tests/`: the flight runners, the substrate threads and the script
  tests.

The scripts still at the top level are the ones a move would change in code, not only in name: scripts other
scripts import, scripts that compute paths from `__file__`, and scripts that import `framework` or a sibling
script by relying on `simulations/` being on the path. They move in later steps, each checked script by script.
Scratch scripts named `_*.py` stay at the top level and are never committed.
