# Changes in JUICE

One entry per release, newest first. The branch `main` always holds the latest release; work between releases
is on the branch `dev`. To update an installation, run `git pull` in the JUICE folder (and `pip install -e .`
again if the entry says the dependencies changed).

## On `dev`, not yet released

- **Run an EASY or elog file as it is** (Chambers menu, File menu, `python -m juice.core.easy_direct`): a script
  of your own goes to the solver unchanged, in a copy; the originals are never touched. For files outside the
  SAPHIR template, which the FACSIMILE import rebuilds into another model (F. Rohrer, with a GECKO-A nonanal
  experiment; the route follows his `scenario_from_easy.py`).
- The import dialog says in one sentence when the files it would write differ from yours, and has a button for
  the route above.
- In that window: *Compare with FACSIMILE* after the run, when FACSIMILE results lie next to the original file;
  and the list of include files with the folder each was taken from (a name found in two folders is said).
- Include folders without picking them: a line `;EASY_DIR=dir1;dir2` in the `.easy` (relative to its folder) and
  the environment variable `EASY_DIR`. Used by the route above and by the import.
- Two solver messages that read like errors and were none: a setting that divides by zero only with the
  placeholder inputs of the set-up test is now a note, not "failed to evaluate"; and a transfer between phases
  written with a counter species (GECKO-A: `GTE3000 + AIN --> ATE3000`) is no longer warned as a rate beyond
  physical values.
- The Chamber step of the experiment window is no longer ticked whatever was loaded: it warns for an imported
  experiment whose files JUICE would write differently.
- The experiment window no longer freezes when the SAPHIR archive drive is mapped but does not answer:
  the check gives up after two seconds and the archive counts as not there.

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

After this bug, every place where the viewer or a tool calculated something the run already knows was
checked against two runs. Nothing else showed wrong numbers for an MCM run in SAPHIR; these
places carried their own chemistry and now use the run's, or say that they cannot:

- Overview, *Chamber sources and conditions*: the HONO and HCHO wall sources, dark HONO and the dilution are
  the rates of the run. Before, SAPHIR's formulas were evaluated from the chamber settings, whatever the run
  used. Without rate files the formulas are drawn dotted and marked as an estimate.
- Chemical Space and Budgets: the volatility is that of the method the run partitioned with (SIMPOL by
  default); the plot names the method. Before, always Li et al. (2016).
- Studies: P(O3) and the regime indicator are computed with the MCM's rate constants. For RACM2, CRACMM and
  GECKO-A runs they are now empty instead of a number that does not belong to the mechanism, and nothing is
  assumed for a missing water or temperature column (before: 1 % water, 298 K).
- Comparison tab: sorting by carbon or nitrogen number uses the species table, not the letters of the name.
- Process Analysis of a species held to measurements: the net line is labelled as the net of the reactions.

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
