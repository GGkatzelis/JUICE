# Changes in JUICE

One entry per release, newest first. The branch `main` always holds the latest release; work between releases
is on the branch `dev`. To update an installation, run `git pull` in the JUICE folder (and `pip install -e .`
again if the entry says the dependencies changed).

## 1.0.1 — 1 December 2026

Found by F. Rohrer on his first use of 1.0:

- **Process Analysis, Reactivity and Pathways showed wrong rates** for every reaction whose rate depends on
  water or on the dilution, and for O1D. The viewer calculated the rates a second time and read ENZ inputs
  from the wrong column (in the tutorial's isoprene run 648 of 2576 reactions: dilution at 55 % of its size,
  the reactions with water many orders of magnitude too large). The results of the runs (`.cs`, `.kv`, `.pd`)
  were never affected. The viewer now shows the rates the run wrote and calculates none itself; a run without
  its rate files leaves these tabs empty and says why.
- Process Analysis: the bars are the mean of the time window shown on the left, the window can be typed, and
  the first output time (the starting state) is left out.
- Import of a FACSIMILE experiment: a picked `.elog` is read as such, also when a `.easy` lies next to it.
- `JUICE.bat` takes the first Python environment that has JUICE's packages and says so when there is none;
  before, an environment without PyQt6 gave no window and no message.
- New experiments go to `runs/` in the JUICE folder, which is created when it is not there. After a fresh
  clone they went into the folder of the reference scenes (`validation/IDL Input`).

New:

- Partitioning: the wall capacity C_w can be held constant above a chosen C* (row *Wall capacity* of the
  partitioning panel, `exp.partition_cw_cap` from code). Off by default, so existing experiments give the same
  results. With the limit at 1e4 µg m⁻³, far less of the volatile compounds (an injected VOC) goes to the wall.

## 1.0 — 30 November 2026

The first public release.

- Box-model runs of chamber experiments and field observations, set up in the windows or from Python.
- Chemistry: the MCM, GECKO-A output, and mechanisms converted from F0AM (CRACMM2, CRACMM1 aq, RACM2).
- Three solver profiles (fast, precise, twostep); results agree with FACSIMILE on the SAPHIR reference scenes.
- Results viewer with budgets, comparison with measurements and figure lists; studies over many runs.
- A test suite of about 950 tests, run on GitHub on every change.
