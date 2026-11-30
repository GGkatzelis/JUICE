# Changes in JUICE

One entry per release, newest first. The branch `main` always holds the latest release; work between releases
is on the branch `dev`. To update an installation, run `git pull` in the JUICE folder (and `pip install -e .`
again if the entry says the dependencies changed).

## 1.0 — 30 November 2026

The first public release.

- Box-model runs of chamber experiments and field observations, set up in the windows or from Python.
- Chemistry: the MCM, GECKO-A output, and mechanisms converted from F0AM (CRACMM2, CRACMM1 aq, RACM2).
- Three solver profiles (fast, precise, twostep); results agree with FACSIMILE on the SAPHIR reference scenes.
- Results viewer with budgets, comparison with measurements and figure lists; studies over many runs.
- A test suite of about 950 tests, run on GitHub on every change.
