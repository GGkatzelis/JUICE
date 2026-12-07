# Changes in JUICE

One entry per release, newest first. The branch `main` always holds the latest release; work between releases
is on the branch `dev`. To update an installation, run `git pull` in the JUICE folder (and `pip install -e .`
again if the entry says the dependencies changed).

## On `dev`, not yet released (version 1.0.3.dev0)

- **The reaction rates are taken during the run, row by row.** After each output row the rate evaluation of
  the solver is called once more at the state that is written; the rate constant and the turnover of every
  reaction are copied from its buffers as the row of the rate tables (`.kv`, `.pd`, the rates of the viewer,
  the column `KOH`). Until now all settings and all rate expressions were evaluated a second time after the
  run, from the results. For a GECKO-A nonanal run (129 061 reactions, 620 output times) that took 57 s; the
  rows taken during the run cost 2.3 s, and the whole run went from 5 min 34 s to 4 min 35 s. The result
  files are the same value for value on nonanal (TWOSTEP), on a limonene run with per-species partitioning
  (TWOSTEP and BDF) and on a RACM2 run (TWOSTEP and BDF); with live settings the numbers of the two ways
  differ by rounding in float64 at most (3e-15 relative). **One case changes:** with `live_settings = false`
  the rate constants that depend on a setting built from species (the RO2 sum, COA) are now written with the
  value held during the row, which is what the calculation used; the former calculation wrote them with the
  value of the row's end state. The results (`.cs`) are untouched. Taken during the run: the row-by-row modes
  TWOSTEP and warm BDF of a scenario from an EASY or elog file; every other mode calculates the rates after
  the run as before, and so does a run with the option `rates_in_run = false` (F. Rohrer).
- **One box for the number of cores.** *Cores for a calculation* in the start window, and *Cores* in the window
  of "Run an EASY or elog file as it is", set how many cores a calculation uses; next to it stands the number
  of cores of the computer, which is the largest number that can be chosen. It is one choice for all of JUICE,
  kept per user (`~/.juice/settings.json`; `python -m juice.core.cores [number | default]`) and read by every
  run, also one started from the command line. Without a choice: 4, or all cores of a computer with fewer.
  Until now the number was `ode_threads` in the settings file, with no place in a window. A scenario file or a
  command line that names `ode_threads` keeps its own number; the log of a run says how many cores it used and
  where the number came from, and the compact file stores it (`cores_used`). What uses it today: the reaction
  terms of mechanisms with at least 20 000 reactions (results identical to one core) (F. Rohrer).
- **The viewer reads the reaction rates from the compact file; the npz file is no longer needed for such a
  run.** Process Analysis, Reactivity and Pathways take rate constant and turnover from the table `kv` of
  `<name>.cs.h5`, one reaction at a time, and the list of the reactions from the same file (new table
  `reactions`). A run written as the compact file with rate tables therefore writes no `<name>_kinetics.npz`
  and no `<name>_reactions.csv` any more (run option `rate_npz = true`, or the box of the run window, writes
  them all the same). For a GECKO-A nonanal run (129 061 reactions, 620 output times) that is 0.32 GB and 20 to
  60 s less to write, and the viewer no longer loads 0.64 GB of rates when it opens the run. The numbers are
  the same: every reaction of that run read from the compact file equals the npz file. Runs with text files,
  and runs without rate tables, keep the npz file. A compact file written before this version has the table
  `kv` but not the list of the reactions: its `<name>_reactions.csv` or its npz file is used, as before
  (F. Rohrer).
- **The branch `dev` has a version number of its own between releases:** the number of the next release with
  `.dev0`, now `1.0.3.dev0`. Until now `dev` kept the number of the last release, so a result file written by
  the code of `dev` said `Calculated by JUICE v1.0.2` like one written by the release. The check for a newer
  release counts `1.0.3.dev0` as after 1.0.2 and before 1.0.3 (F. Rohrer).
- **The result files are written on this computer first and moved to the run folder at the end** when the run
  folder is on a network drive and this computer has the space for them (run option `local_write` = `auto`,
  the default; `true`: always; `false`: straight into the run folder, as before; `local_write_dir` names the
  local folder, default the temporary folder of the system; box in the window of "Run an EASY or elog file as
  it is", `--local-write` / `--no-local-write` of `easy_direct`). The compact file and the rate tables are
  written in many small pieces: for a GECKO-A nonanal run that took 231 s on a network drive and about 40 s on
  the local disk. Each file is copied under the name `<file>.part` and gets its name when it is complete; the
  log says which way was taken, why, and the speed of the copy. A run folder on a disk of this computer is
  written directly, as before. The files are the same either way (F. Rohrer).
- **Fault of 1.0.2: Process Analysis, Reactivity and Pathways were empty for a run written as the compact file
  with rate tables** (the choice the window of "Run an EASY or elog file as it is" proposes) when the mechanism
  is large. The rate tables are added to `<name>.cs.h5` after the npz file, minutes later for 129 000 reactions,
  and the viewer took the npz file for that of an earlier run because it was older than the results file. The
  results now count from the time their table was written (`run_rates.results_written`). Runs made with 1.0.2
  open with their rates; nothing has to be run again. Rate files of an earlier run are still refused.
- **The time axes of the results viewer name the day of the run**: "Time of Day (UTC), 2012-08-18" in the
  tabs, "hour (UTC), 2012-08-18" under the panel grids of Overview and Timeseries, and "… to 2012-08-19" for a
  run that goes past midnight. Before, nothing in a plot said which day it showed. A run whose time is counted
  from zero has no day and keeps the label it had (`ResultsViewer.time_label()`; F. Rohrer).
- **The measured OH reactivity of the older archive years is found**: the kOH file is `LIF_Container_TauOH.kOH.nc`
  on the days of 2011 to 2013 and `LIF-SAPHIR.kOH.nc` in 2015; the viewer knew two other names only and showed
  no measured kOH for an experiment of 2012. An observation file written before is read from the archive once
  more when the archive has a series the file lacks (a file a field case wrote from its own table is never
  touched).
- **The observation file names the file each series was read from**, and the label in the plots says where an
  older series comes from: NO of 2012 is "NO (NOxContainer)" from `NOxContainer.no.nc`. Before, the file and the
  label named the file and the instrument of the current archive ("NO (TR43)", `SAPHIR.TR43.NO_NO2_NOx.nc`)
  also when another file had been read.

## 1.0.2 — 4 December 2026

- **Run an EASY or elog file as it is** (Chambers menu, File menu, `python -m juice.core.easy_direct`): a script
  of your own goes to the solver unchanged and runs in its own folder, as with EASY (output next to the `.easy`
  and the ENZ), or from a copy in a run folder you choose; a folder with a FACSIMILE run of the same name is
  never used. For files outside the
  SAPHIR template, which the FACSIMILE import rebuilds into another model (F. Rohrer, with a GECKO-A nonanal
  experiment; the route follows his `scenario_from_easy.py`).
- **A species held to a measurement was calculated with 0** when its value came through a setting with a name
  of its own (`NO_in = INPUT(M_NO)`, `GNO = CONST(NO_in*1e-9*M)`) and the species was also the target of an
  injection line (`QNO --> GNO`). The held value was calculated before the settings of the row, `NO_in` was not
  known yet and counted as 0, without a message, while the `.cs` and the rate files showed the measured values
  (a GECKO-A nonanal run: no NOx chemistry in the whole day; OH production 8 to 11 times its destruction in
  Process Analysis). The held value is now calculated with the settings of the row, the log names the first
  value used for every held species, and a held species is written to the output with the value the calculation
  used: if the setting evaluated for the output ever differs from it, the value used is written and a warning
  names the species. The form the field tool writes (`C_NO = INPUT(C_NO)`, `NO = CONST(C_NO*1e-9*M)`) is
  unchanged, its output byte for byte.
- **Results as one compact file** (run option `output_format` = `cs` | `h5` | `both`; *Result files* in the
  window of "Run an EASY or elog file as it is", `--output` of `easy_direct`): `<name>.cs.h5` holds the tables
  of `.cs`, `.kv` and `.pd` as HDF5 with one block per column (`juice/core/juice_h5.py`, from F. Rohrer's
  MCM_SAPHIR_Tool). The viewer, `load_column_file` and `read_columns` find a table there under the name of its
  text file, so nothing else had to learn a new name. Default unchanged: text files, byte for byte.
- **OH reactivity as a column of the results** (run option `koh_column`, *OH reactivity as a column* in the same
  window, `--koh`): column `KOH` in 1/s, the same numbers as `kOH` of the `.pd`, without the rate files. The
  Overview shows it when there is no `.pd`. The OH radical may be named `GHO` (GECKO-A names) or by
  `koh_species`; the `kOH` of the `.pd` follows the same rule (it was missing for such scripts).
- **What a run writes, chosen in parts** (window of "Run an EASY or elog file as it is"; `--output`,
  `--no-tables`, `--no-npz` of `easy_direct`; run options `output_format`, `rate_tables`, `rate_npz`): the
  results only or the results and the rate tables `.kv` / `.pd`, as text, as the compact file, or both; and,
  apart from that, the rate files of the viewer (`_kinetics.npz`, `_reactions.csv`) as a box of its own, *the
  reaction rates in a npz file*. Before, one box switched the tables and the npz file together, so Process
  Analysis could not be had without a `.kv` of gigabytes for a large mechanism. The choices are written into
  the scenario file. That window now proposes TWOSTEP, the compact file with the rate tables, the npz file and
  the column `KOH`. In the other windows nothing changes (`export_kv_pd` switches both, as before).
- **The log of that window as a text file** (box *the log of this window as a text file*, ticked):
  `<name>_juice.log` in the run folder holds every line of the log window, each with the time at which it
  came, the command of the run in its head and how the run ended in its last line. It is written line by line,
  so it can be read while the run goes on. Not written into a folder that holds a FACSIMILE run of the same
  name (that folder is refused anyway).
- Check boxes have a visible box in every window, empty or ticked (the theme drew only the tick, and nothing
  for a box that was not ticked).
- A path is written in one way in every window, with the separators of the system: the file dialogs of Qt
  returned `Z:/a/b.easy` next to `Z:\a\b` from the rest of JUICE.
- **Is there a newer JUICE?** The start window asks the repository site (not the local copy) once a day, in
  the background, and says what came out in one line: the check worked and this is the newest release, an
  update is available (with how to get it and a link to the changelog), or the check did not work (and why).
  *check now* asks at once. Advice only: JUICE never updates itself. The release is read from
  `juice/version.py` of the branch `main`, not from the highest tag (the repository has a tag `v4.0` that is
  no release). A working copy on another branch is told whether it has the newest state of that branch.
  Switch: `[updates] check` in `settings.toml`; `python -m juice.core.update_check` from a terminal
  (`juice/core/update_check.py`; F. Rohrer).
- The version and its date stand in brackets right of the name JUICE in the windows shown while a JUICE window
  opens ("Opening the experiment window …", and the one of the results viewer), and next to the version in the
  start window. For a checkout that is ahead of the release the viewer's window also names the branch, the
  commit and its date (`juice.version.describe()`).
- "Run an EASY or elog file as it is" runs in the folder of the file by default, as EASY does; names that
  differ only in upper and lower case are kept apart as in EASY (a lower-case letter x reads `_X` in JUICE's
  own files and in the output; the script is not changed); `p`, `m`, `t` written in lower case are named in
  red above the log; the route has a button next to the import on the Experiment step.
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
