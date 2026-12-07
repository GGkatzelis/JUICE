# JUICE user guide

Everything about using JUICE, in one place: the windows, field observations, experiments set up for
FACSIMILE, the command line, other chambers and UV lamps, your own measured conditions, studies, the
validation against FACSIMILE, the mechanisms beyond the MCM, the solver profiles and the repository layout.

New to JUICE? Start with the [tutorial](tutorial.md); from Python, with [JUICE from code](juice_from_code.md).
How JUICE is built: [architecture](architecture.md).

## Getting started

New here? [docs/tutorial.md](tutorial.md) walks through a chamber experiment, the same under UV
lamps, a field case and a study, step by step, without archive access.

Prefer code? [docs/juice_from_code.md](juice_from_code.md) runs the same experiments from Python
(`import juice`), and every experiment the windows prepare also gets a `<name>_run.py` that rebuilds
and runs it. Examples: [examples/](../examples).

### Desktop icon (Windows)
```bash
python -m juice.tools.make_shortcut              # the JUICE icon on the Desktop
python -m juice.tools.make_shortcut --startmenu  # also in the Start menu
```
The **JUICE** icon ([JUICE.bat](../JUICE.bat) → [juice_start.py](../juice/gui/juice_start.py)) opens the start
window ([juice_hub.py](../juice/gui/juice_hub.py)): the logo with one circle for **Chambers** and one for **Field**.
It stays open, so the next window is one click away. The Chambers circle opens this menu:

| Model an experiment | Look at results |
|---|---|
| New experiment (from scratch) | Results of one experiment (`.cs`) |
| Open a saved experiment (`.experiment.json`) | Results of a study (`.study.json`) |
| New study (sweep, or several experiments with one change) | |
| Import a FACSIMILE experiment (`.easy` + ENZ) | |
| Run an EASY or elog file as it is | |

- **One window per choice.** The choice opens in its own window and the menu closes. Click the icon
  again for another window at any time, while others are still open.
- **Dropping a file on the icon** opens it straight away: a `.cs` in the results viewer, a
  `.study.json` in the study window, an `.experiment.json` in the experiment window, an `.easy` or
  `.elog` in the experiment window with the FACSIMILE import open on it.
- **Shortcuts are not in git.** They hold this PC's paths, so run the script once after cloning.
  It also removes the separate "JUICE Results" icon of earlier versions.
- **How many cores?** The box *Cores for a calculation* at the top of the start window: one number for
  everything JUICE calculates on several cores, with the number of cores of this computer next to it. See
  [Live settings](#live-settings) for what uses it.
- **Which JUICE is running, and is there a newer one?** The start window names the version and its date, and
  below it one line says what the check for a new version found: *Checked at github.com/…: version … is the
  newest release*, or *An update is available: version … (installed: …)* with how to get it (`git pull` in the
  JUICE folder; *what is new* opens the changelog), or *The check for a new version did not work* with the
  reason (no network, for example). The check asks the repository site, not your local copy, in the background
  and at most once a day; *check now* asks again at once. JUICE never updates itself. A working copy on a
  branch (`dev`) is also told whether it has the newest state of that branch. To switch the check off:
  `check = false` under `[updates]` in `settings.toml`; from a terminal `python -m juice.core.update_check`
  asks and prints the answer. The small windows shown while a JUICE window opens carry the version and its
  date in brackets right of the name.

### The experiment window
```powershell
python -m juice.gui.juice_gui
```
The window behind "New experiment" in the start menu (`python -m juice.gui.juice_gui <name>.experiment.json`
opens a saved one). Five steps down the left, a review panel on the right that
always shows what the experiment contains:

1. **Experiment**: name, folder, date and time window, chamber, conditions (SAPHIR archive, your own
   measured file or an ENZ, or constants), roof or lamp schedule; or start from a template, a saved
   experiment, an imported SAPHIR wiki log, or an imported FACSIMILE experiment.
2. **Chemistry**: precursors (the MCM subset is extracted for you) or an existing include set (from
   JUICE's include folder or any include folder you add), add-on chemistry, reaction-rate adjustments.
3. **Injections**: what, how much (ppb, µl by syringe, gas syringe, mass-flow controller) and when;
   mixtures; the OH reactivity each injection adds.
4. **Chamber**: wall deposition, wall sources, background reactivity, dilution, initial values.
5. **Run**: writes the input files, runs the solver and opens the results.

You only edit the experiment description (`<name>.experiment.json`); the ENZ, EASY and scenario JSON
are generated from it and can be opened from the review panel.

### Field observations
```powershell
python -m juice.gui.field_window                     # or: JUICE icon → Field → New field case
python -m juice.core.field_scenario case.field.json --run   # the same without the window
```
The field path has the same five steps as the chamber window, with one input table in place of the
chamber's archive: one row per time with the conditions (T, p, H2O or RH, lat/lon, boundary-layer
height h, kdil), photolysis columns (jNO2 …) and species columns `E_<species>` (emission),
`B_<species>` (background the air is diluted towards), `C_<species>` (held to the measurement) and
`O_<species>` (measured only for comparison), each with an optional unit in brackets. Three kinds of run share the table:

| kind | what is held / added | typical question |
|---|---|---|
| Constrained site | measured species held; everything else runs free with a generic lifetime; spin-up days | radical budget, ozone production rate, closure of HCHO or PAN |
| Plume or transect | dilution towards background (kdil from the table, a constant, or the decay of a tracer) | ageing of a plume |
| Lagrangian air parcel | emissions E/(h·A), boundary-layer growth as dilution, background, deposition | does the inventory reproduce the site? NOx/VOC sensitivity |

1. **Field case**: kind of run, name, folder, site, input table (a template is written on request); the
   case as one picture ("The model at a glance": what enters the box and where each input is defined), with
   switches that leave single inputs of the table out of the run.
2. **Chemistry**: the chamber window's chemistry step (MCM subset or an existing mechanism include set).
3. **Emissions and constraints**: what the table emits or holds, against time.
4. **Mixing and deposition**: dilution source, background, deposition velocities or lifetimes, the ambient
   aerosol for gas–particle partitioning, the lifetime of the species that are not held, initial values.
5. **Run**: input files, solver, results viewer. The `O_` columns are written next to the run in the viewer's
   observation format and the log reports bias, NMB, RMSE and R² against them (`<name>_skill.csv`).
   "Many tables as a study…" runs the case with a folder of input tables (one per trajectory or day),
   optionally over NOx and VOC emission factors, in the study window: a field study (`field_case` and
   `tables` in the `.study.json`; `python -m juice.core.study_runner` runs it from the command line as well).

Three synthetic examples, one per kind of run, are in [examples/field/](../examples/field/) with a commented
table each ("Load an example" copies one into your project folder; the README there explains the columns).

Everything the field adds is written as ordinary EASY statements, so the generated files run in
FACSIMILE as well: `QE_X = INPUT(QE_X)` with `QE_X --> X`, dilution through the mechanism's
`X + DIL -->` reactions with `DILUTE = CONST(KDIL + …)`, background as `B_X --> X` with
`k = CONST(KDIL*1e-9*M)`, a held species as `X = CONST(C_X*1e-9*M)`, deposition as `X -->`.
The ENZ has one row per output step (60 s by default); emissions are held from one table row to the
next, everything else is interpolated. A species held to a measurement takes the value read at the
start of each row (FACSIMILE's convention); pressure may vary along the path (`P = INPUT(P)`).
`tests/regression/test_field_scenario.py` checks the generated files and, on a dark night, the solver against
the analytic solutions for emission, dilution towards a background, a held ramp and deposition.

### Experiments set up for FACSIMILE
```powershell
python -m juice.gui.juice_gui path\to\<name>.easy      # the experiment window, import dialog open on the file
```
"Import a FACSIMILE experiment" (start menu, the Experiment step, or the File menu): an experiment
modelled with FACSIMILE earlier becomes an ordinary JUICE experiment. The dialog takes the `.easy`
or the `.elog`, finds the ENZ the `FILES[ENZ]` line names,
and reads both back into the experiment description ([facsimile_import.py](../juice/importers/facsimile_import.py)):

- the ENZ gives the date, time window and step, the roof times, and the start and duration of every
  injection (its pulse columns); it is copied into the experiment folder as
  `<name>.measured.enz` and serves as the measured-inputs file (T, humidity, flow, solar zenith
  angle, J values, NO/NO2/O3 — the "from a file" source on the Experiment step accepts an ENZ);
- the `.easy` gives the mechanism include set, the chamber effects and their strengths, the
  J-value source, pressure, initial values, the injection channels and amounts, delayed-release
  chains, every `k[...] = CONST(...)` as a reaction adjustment, and whatever else as expert
  overrides (verbatim).

The dialog shows what it found and checks itself: the EASY regenerated from the description is
compared statement by statement with the original and the ENZ columns column by column; what
could not be read back exactly is listed and kept with the experiment under "Needs attention".
Then everything is on the steps as for any other experiment — look, change, prepare, run. The
include files stay where they are: the experiment folder and its `chemistry\` subfolder are added to
the experiment's **include folders** (Chemistry step; add more when the mechanism lives elsewhere),
and "Prepare" lists any include file still not found. When the FACSIMILE results (`<name>.cs`) lie
next to the inputs, the Run step offers **Compare with FACSIMILE** after the run (±2 %, as the
benchmark; the full report goes to the experiment folder).

When only the `.elog` is left (the expanded file EASY writes, with every include inline between
`;#include name ! folder` markers), the dialog rebuilds the `.easy` and every include file from it into
`<name>.from_elog\` next to the elog and imports that. This needs none of the folders the elog names
(`E:/…`, `S:/…`) and gives back exactly what FACSIMILE ran, which may differ from the include files on
disk today if they were edited after the run.

JUICE reads the EASY version that made the run from the `.fac` / `.out` next to it and keeps it with
the experiment, because EASY 5.96b and 6.00 differ in one rule: a `FUNCTION` macro defined more than
once (as `PHTFKT` is in a SAPHIR scenario: clear-sky first, jNO2-scaled later) applies from its own
line on in 5.96b, while in 6.00 the last definition applies everywhere. The J values differ by about
40 % between the two, so the run follows the rule of its EASY. Without a `.fac` / `.out`, JUICE uses
the 6.00 rule, as for its own experiments.

### Run an EASY or elog file as it is
```powershell
python -m juice.gui.easy_run_window path\to\<name>.easy      # the window
python -m juice.core.easy_direct path\to\<name>.easy --run   # the same without a window
```
The entry *Run an EASY or elog file as it is* (Chambers menu, File menu of the experiment window, and the button
*Run the file as it is …* in the import dialog) hands a script of your own to the solver unchanged. Nothing is
translated into an experiment description and written again, so the run is the model of your file. This is the
route for a script that does not follow the SAPHIR template of the IDL tools: the chemistry written in the
master file, other names for roof and light, injection columns that carry amounts, species held to measured
columns.

- **Which route?** *Import a FACSIMILE experiment* makes an experiment you can change in the five steps, by
  rebuilding the files from the template. Its dialog compares the rebuilt files with yours; when they differ
  it says so in one red sentence above the buttons, and then this route is the one that runs your file.
- **What you choose:** the file (`.easy` or `.elog`), its ENZ (found from `FILES[ENZ]`), include folders (for an
  `.easy`; an `.elog` holds its include files), the run folder, the solver profile (TWOSTEP is proposed: a
  script that comes here is usually a large one), the result files, and four boxes: the reaction rates in a
  npz file (ticked only when the viewer needs it, see below), the OH reactivity as a column, the log of the
  window as a text file, and writing the result files on this computer first (these three are ticked when the
  window opens).
- **Include folders without picking them:** a line `;EASY_DIR=dir1;dir2` in the `.easy` names folders for its
  include files (a comment for EASY and FACSIMILE; names that are not absolute are relative to the folder of
  the `.easy`), and so does the environment variable `EASY_DIR` (folders separated by `;`). The search order
  is: the folder of the file, the `;EASY_DIR=` line, the environment variable, the folders of the window,
  JUICE's include folder; every folder below them is searched too, and the first hit is taken. The log lists
  every include file with the folder it came from and says when the same name exists in another folder. The
  import of a FACSIMILE experiment uses the same folders.
- **Result files:** two things are chosen in one list. What is written: the results only (concentrations and
  settings, the table `cs`), or the results and the rate tables (`kv`: rate constant and turnover of every
  reaction; `pd`: production and destruction of every species). And the kind of file: text (`<name>.cs`, `.kv`,
  `.pd`), compact, or both. The compact file `<name>.cs.h5` is ONE file that holds the tables `cs`, `kv` and
  `pd` (HDF5, one block per column, numbers with 7 digits); there is no separate `kv` or `pd` file. A large run
  is then written in a fraction of the time and space, and one column is read without reading the rest. The
  window proposes results and rate tables in the compact file. The viewer opens either kind, and everything
  that reads a `.cs`, `.kv` or `.pd` in JUICE finds the table in the `.cs.h5` under the name of the text file.
  Programs outside JUICE, and the comparison with FACSIMILE, need the text files;
  `python -m juice.core.juice_h5 convert <name>.cs` makes the compact file from text files afterwards. Options
  from code or in a scenario file: `output_format` (`cs`, `h5`, `both`) and `rate_tables` (true, false).
- **The reaction rates in a npz file:** `<name>_kinetics.npz` and `<name>_reactions.csv`. Process Analysis,
  Reactivity and Pathways in the viewer take the rates of the run from one of two places. With the rate tables
  in the compact file, they read the table `kv` of `<name>.cs.h5`, one reaction at a time: the file alone is
  enough (it also holds the list of the reactions), a run of 130 000 reactions opens without loading 0.6 GB,
  and the npz file is not needed. The box is then not ticked, and the run saves the time and the space of that
  file. With text files, or without rate tables, the viewer has the rates only from the npz file (it does not
  read the text `.kv` for them): the box is then ticked, and it decides whether those tabs have data. The box
  follows the choice of the result files; you can still set it by hand. Option: `rate_npz`. (In the other
  windows one box, *Also write the reaction rates*, switches the tables and the npz file together:
  `export_kv_pd`; a run with the compact file then writes no npz file either.)
- **OH reactivity as a column:** with the box ticked the results get a column `KOH` (1/s): the sum over the
  reactions of OH of rate constant × the other reactants, at every output time, from the same rate constants as
  the rate files (it equals the column `kOH` of the `.pd`). It needs no rate files. The OH radical is the species
  `OH`, or `GHO` in a script with GECKO-A names; the option `koh_species` names another one. Option: `koh_column`.
- **Where the rates come from:** the rate constant and the turnover of every reaction are taken during the
  run. After each output row the solver's own rate evaluation is called once more at the state that is
  written, and what it holds is the row of the rate tables: the values the calculation worked with (the
  settings of the row that produced the result, the species of the result). This is done in the row-by-row
  modes TWOSTEP and warm BDF; the other modes, and a run with the option `rates_in_run = false`, evaluate all
  settings and rate expressions again after the run, from the results. With `live_settings = false` the two
  ways differ for rate constants that use a setting built from species (RO2, COA): taken during the run they
  carry the value held during the row.
- **Result files on this computer first:** for a run folder on a network drive the result files are written
  into the temporary folder of this computer and moved to the run folder when they are complete, one copy each.
  That is much faster than writing them over the network piece by piece. It is done when the local disk has
  the space for the files (the log says which way was taken and why); until the move the run folder holds no
  result file of the run. A run folder on a disk of this computer is written directly. Options: `local_write`
  (`auto`, `true`, `false`) and `local_write_dir` (another local folder), also in `[solver]` of the settings
  file.
- **The log as a text file:** with the box ticked, `<name>_juice.log` in the run folder holds every line of the
  log of the window, each with the time at which it came. Its head names the JUICE version and the command of
  the run; its last line says how the run ended and after what time. The file is written line by line, so you
  (or somebody who helps you) can open it while the run goes on. A new run of the same file replaces it.
- **Species held to measurements:** a species defined by `X = CONST(...)` from an ENZ column is not integrated
  but held to that value in every row, also when the value comes through a setting of its own name
  (`NO_in = INPUT(M_NO)`, `NO = CONST(NO_in*1e-9*M)`). The log names the first value used for each
  (`[HELD] ...`), and the results show the value the calculation used.
- **Where it runs:** in the folder of the file, as with EASY: a scenario folder holds the `.easy` and the ENZ,
  and all output appears next to them. When you choose another run folder, the file and its ENZ are copied
  into it. The file and its ENZ are never changed. A folder that holds a FACSIMILE run of the same name is
  refused as run folder (the results have the same file names); when that is the folder of the file, the
  window proposes `runs/<name>`.
- **What you see:** what the parser found in the file (reactions, injections, species held to measurements,
  ENZ columns used), the solver's log, and *Open results* when the run is done. When FACSIMILE results (`.cs`)
  lie next to the original file, *Compare with FACSIMILE* sets the two runs against each other; its report is
  written into the run folder. The steps Chemistry, Injections and Chamber do not apply to such a run.
- **The record:** the scenario notes the files it was built from with their checksums
  (`built_from` in `<name>.json`); `juice.core.easy_direct.verify` tells whether one changed since.

The idea and the safeguards are F. Rohrer's `scenario_from_easy.py`.

### Results without the window
```powershell
python -m juice.gui.results_viewer path\to\<name>.cs
```
or drop a `.cs` file on the **JUICE** icon. Without a file, the viewer first asks whether you want
the results of one experiment or of a study (a study opens in the study window).

**Process Analysis, Reactivity and Pathways show the rates of the run itself.** The run writes the turnover of
every reaction at every output time and the reactions with their coefficients: in the compact file
`<name>.cs.h5` (tables `kv` and `reactions`), or as `<name>_kinetics.npz` and `<name>_reactions.csv` for a run
with text files. The viewer reads these and calculates no rate a second time. A run made
without them ("Also write the reaction rates …" unticked, `kv_pd=False`) leaves the three tabs empty, with a
line that says so. In Process Analysis the bars on the right are the mean of the time window shown on the
left: zoom the left panel, or type the window into *mean from … to …*; *whole run* sets it back. The first
output time is in no mean and is not drawn: it is the starting state, not one the chemistry has reached. A
species that stands on both sides of a reaction (`ROOH + OH --> … + OH`) is counted as produced and as
consumed, as in the run's `.pd` file. For a species held to measurements the dashed line is the net of the
reactions, not its change: the measurement supplies the rest.

The same rule holds elsewhere in the viewer. The *Chamber sources* panel of the Overview shows the turnover of
the run's own source reactions (dotted lines marked "estimate" are SAPHIR's formulas from the chamber settings,
drawn only when a run has no rate files). The Chemical Space and Budgets tabs take the volatility from the
method the run partitioned with and name it under the plot; a run without partitioning is drawn with Li et al.
(2016). In a study, P(O3) and the regime indicator are computed with the MCM's rate constants and are left
empty for RACM2, CRACMM and GECKO-A runs.

The **Pathways** tab draws the reaction chains that formed a species, back to the injected compounds:
double-click a species in the list on the left (or a box in the drawing) to trace it. Each box shows the
structure, name and formula and the share of the species that passed through it; each arrow is as wide
and as dark as its share, labelled with the reaction partner (+OH, +NO, hν …). The time window, the share
below which steps are summed as "other routes", and the number of steps back are set above the drawing.
Shares are net of equilibria (a fast shuttle such as CH3O2 ⇌ CH3O2NO2 is not a source), and a dashed box
is a source without carbon of its own (an injection's holding species, a chamber wall source).

For a run with gas–particle–wall partitioning the **Phases** tab shows where the organic carbon (or oxygen)
is: in the gas (every organic species but CO and CO2), in the particles, taken up by the wall as vapour, lost
to the wall with particles, and flushed out of the chamber by the replenishment flow (summed over the run);
the legend gives the O:C of each. On the right, at a chosen time, the partitioning species by decade of C*,
split the same way. In a SAPHIR α-pinene run the parts add up, with the CO and CO2 formed, to the carbon
injected within a few per cent.

### Command line
```powershell
python -m juice.core.scenario_runner path\to\<name>.json --toml settings.toml          # one prepared run
python -m juice.core.study_runner path\to\<name>.study.json --workers 4 --yes        # a study
python -m juice.core.scenario_runner path\to\<name>.json --solver precise            # the same run, precise profile
python -m juice.tools.run_benchmark --workers 4                                       # JUICE vs FACSIMILE, scene_01..09
python -m juice.tools.run_benchmark --workers 4 --solver precise                      # ... with the precise profile
python -m juice.tools.run_benchmark --workers 4 --solver twostep                      # ... with Verwer's TWOSTEP (no Jacobian)
python -m juice.tools.compare_juice_facsimile scene_04 --tol 0.02 --no-stop --juice-dir "runs\benchmark\fast\scene_04"
```
`<name>.json` is the scenario the Run step writes next to the experiment's EASY and ENZ files. The
benchmark writes its runs to `runs\benchmark\<profile>\` (not in
git); the last line compares one of them again and lists every column.

### Tests
```powershell
pip install -e .[dev]             # adds pytest
python -m pytest -n auto          # about 900 tests, about 10 minutes on all cores
python -m pytest -m unit          # one function at a time, under a minute
python -m pytest -m "not slow"    # everything except the longest solver runs
```
The tests come in four layers (folders of `tests/`, see `tests/README.md`). *Unit* tests call one function
with a small hand-made input: the expression evaluator, the injection and mixture calculations, the ENZ
columns, the SAPHIR archive and wiki readers, lamp photolysis, the study grid and its results. *Integration*
tests run several modules in a chain: the MCM download against its checksums, the EASY round-trip and
builder for every reference scene, the experiment-description goldens (scene_05 and scene_09 rebuilt from
a description give the IDL-written files), the importers, the Python interface. *Regression* tests compare
with a reference: scene_04 against FACSIMILE, the analytic scenes, a small experiment whose every result
has a closed form in each solver profile, and the UV-lamp chamber. *Window* tests open the windows without
a screen. On GitHub the quick part runs for every push to `main` and `dev`, and the whole suite every night with
a table of the lines no test reached.

## Chambers other than SAPHIR

The chamber is a profile, `setups/chambers/<id>.chamber.json`: volume, leak flow (the `DILUTE` expression is built
from them), wall material, light source (`sun` with latitude/longitude, `lamps` with their jNO2, or `dark`),
a data archive JUICE can read (SAPHIR only, so far), the default chamber effects, and per-species wall
losses. Choose the chamber on *Where and when*; picking another one applies that profile's switches and
`DILUTE` to the *Chamber* step, loading a saved experiment never does. `setups/chambers/` ships SAPHIR (identical
to the built-in profile, checked by `python -m juice.core.chambers --selftest`) and ~18 chambers from
[docs/chamber_survey.md](chamber_survey.md) with public numbers, marked `verified: false`. *Edit …* next
to the chamber list changes a profile (volume, leak flow, light source, archive, default effects, wall losses,
injection standards), *New …* adds your own chamber pre-filled with a copy of the selected one; both write the
JSON file. SAPHIR opens read-only — *Save as new chamber …* derives another chamber from it.

**Lamp chambers** (profile light type `lamps`) do not use the sunlight parametrisation. jNO2 comes from the
measured column of your conditions file or from the profile's jNO2 at full power × the lights schedule
(a `lights` column may be 0–1 for dimmed lamps); every other photolysis frequency is
`J<n> = jNO2 × ∫σφF dλ / ∫σφF dλ (NO2)` with F the relative lamp spectrum — the method of Carter/SAPRC,
of the MCM's own chamber evaluations and of F0AM (see [docs/lamp_photolysis_practice.md](lamp_photolysis_practice.md)).
σ·φ at 298 K for the MCM J numbers is `chemistry/photolysis/sigma_phi_298K.csv`, built from the NCAR tuv-x data
(JPL/IUPAC) by `chemistry/photolysis/build_sigma_phi.py`. The profile gives the spectrum as a two-column file
(`light.spectrum`), a synthetic stand-in (`light.spectrum_builtin`: `blacklight_350`, `blacklight_365` — a
Gaussian guess; j(O1D) and j(H2O2) hinge on the lamps' 300–320 nm tail, which only a measured spectrum
settles), `solar_like` for a Pyrex-filtered Xe/Ar arc (MCM clear-sky ratios at `effective_sza`), and
measured ratios `light.j_ratios` that override everything. The generated EASY states the ratios next to
the clear-sky ones. Measured J columns (jO1D, jHONO, …) always win. Literature values per lamp type:
[docs/lamp_photolysis_literature.md](lamp_photolysis_literature.md). First-order wall losses of a
profile (`wall_loss_s1`) become `k[X --> ] = CONST(k)` lines, switchable on the *Chamber* step.
`python -m juice.chemistry.lamp_photolysis --selftest` prints the ratios of the stand-ins and of every lamp profile.
Indoor chambers have no SAPHIR-like wall HONO source and blacklights give little j(O¹D), so experiments
add an OH precursor: typically ~1 ppm H₂O₂ (UCR, Caltech, GTEC; J3 photolysis), HONO from NaNO₂ + H₂SO₄
(tens to hundreds of ppb, low-NOx) or CH₃ONO with NO (ppm, high-NOx; needs an add-on mechanism). The
UV-chamber template starts with 1 ppm H₂O₂ as an initial value.

## Measured chamber conditions from your own file

JUICE needs the physical conditions of the chamber over time. At SAPHIR they are read from the
archive; anywhere else, choose **Measured — from a file you provide** on the *Where and when*
step and give one table (CSV or Excel, first sheet). `Template …` writes an example with the
recognised columns, units and time formats; `setups/templates/measured_inputs_template.csv` is the same file.

| column | aliases | unit in the file | notes |
|---|---|---|---|
| time | utc, datetime, hour | `YYYY-MM-DD HH:MM` (UTC), `HH:MM` of the day, hours of day, unix s or s since 2000 | first column if none matches |
| T | temp, temperature, TK | K (°C recognised when < 150) | chamber air temperature |
| p | press, pressure | hPa (Pa when > 5000) | optional |
| H2O | water, H2O_percent | vol-% (ppm when > 100) | or give `RH` in % → converted with T and p |
| flow | dilute, total_flow | m³/h | dilution / replenishment flow |
| roof | hv, lights, open | 0 / 1 | optional; replaces the typed roof times |
| jNO2 jO1D jHONO jH2O2 jHCHO_r jHCHO_m | | 1/s | any subset; the rest is modelled |
| NO NO2 O3 | | ppb | only to hold a species to its measurement |

Unknown columns are ignored and listed. Missing conditions fall back to the typed constants, and
the review's *Needs attention* says so. Photolysis: give `jNO2` whenever you have it — every J value
the file lacks is then modelled from it (mechanism clear-sky spectrum scaled by your jNO2); without
`jNO2` the run uses the clear-sky model. The template *SAPHIR — measured conditions from a file* on
the first step starts such an experiment. The *What goes into the input files* list states for every
input whether it is measured, a constant, or modelled. Measurements for comparison in the results
viewer are a separate file, `<date>.observations.csv` next to the result (`hour_utc,key,value`).

## Studies: many experiments at once, or a parameter sweep

File → "Study: several experiments at once, or a sweep …" (or `python -m juice.gui.study_window`). A study takes
your saved experiments and runs them all with one consistent change — a reaction rate (expression or
× factor), an extra add-on chemistry, a chamber parameter, scaled injections, initial values — and/or
a sweep over one or two axes (e.g. initial NO 0.1 … 20 ppb log × injected VOC × 0.5 … 4) to draw an
ozone isopleth or sensitivities. Every run gets its own folder under `<study>/runs/`, with provenance
lines in its `.easy`; the base experiments are never modified. "Run pilot, then estimate" runs the
first case alone, measures it and asks before starting the rest; finished runs are skipped when a
study is repeated or extended. Results: a table and CSV of metrics (O3 maximum, Ox gain while lit,
OH mean, NOx at the end, …), an isopleth plot for two axes, lines with normalised sensitivities for
one axis. Headless: `python -m juice.core.study_runner <name>.study.json --workers 4 --yes`.

## Validation

`python -m juice.tools.run_benchmark` takes every reference scene in `validation/IDL Input` that has
the IDL-written `.easy`, its `.enz` and the FACSIMILE result `.cs`, runs it through the full JUICE
pipeline with the validated solver settings, and compares **every column** of the result with
FACSIMILE: the maximum relative deviation over the whole run, not a median. Concentrations are
measured against max(max|FACSIMILE|, 100 molecules/cm³), the solver's absolute tolerance, so species
the solver does not resolve in either program are not reported as 100 % off.

Result of 3 November 2026 (tolerance ±2 %, 4 solver processes in parallel):

| scene | settings within ±2 % | species within ±2 % | worst species | species within ±0.1 % | run time |
|---|---|---|---|---|---|
| scene_04 | 61/61 | 30/30 | NO3 0.24 % | 26/30 | 28 s |
| scene_05 | 78/78 | 57/57 | NO3 0.12 % | 55/57 | 28 s |
| scene_06 | 107/107 | 747/747 | C531O2 0.35 % | 670/747 | 66 s |
| scene_07 | 92/92 | 1162/1165 | C924O2 2.6 % ¹ | 1098/1165 | 61 s |
| scene_08 | 95/95 | 612/612 | SA 0.31 % | 603/612 | 53 s |
| scene_09 | 110/110 | 3225/3228 | NC4PDCO2H 6.7 % ¹ | 1750/3228 | 3.8 min |
| scene_01 | 8/8 | 2/2 | Y 0.034 % ² | 2/2 | 10 s |
| scene_02 | 8/8 | 2/2 | Y 0.034 % ² | 2/2 | 10 s |
| scene_03 | 56/56 | 22/22 | N2O5 0.91 % ² | 16/22 | 19 s |

Scenes 04–09 are SAPHIR experiments (one ENZ row per minute, as the archive and the step window write
them): every setting (J values, rate constants, T, M, dilution) agrees, and so does essentially every
species.
¹ The three species outside ±2 % in scene_07 and in scene_09 peak at a few molecules per cm³.
² scene_01–03 are small hand-written tests whose ENZ starts at t = 0 and has only a few rows (lights
on at 3600 s, the next row an hour later). Until 17 November 2026 JUICE applied each new row one output
step late when the ENZ times start near 0 (scene_01–02 Y 8.4 %, scene_03 O 91 %); fixed by F. Rohrer,
with his test scene `validation/scene_T1` (scenes 04–09 unchanged, bit for bit).

The table is the **fast** solver profile, the default.

### Mechanisms and add-ons from the F0AM chemistry library

The Chemistry step lists every mechanism and add-on of the F0AM chemistry library
([github.com/AirChem/F0AM](https://github.com/AirChem/F0AM), `Chem/`; GPL-3.0 like JUICE), in
`chemistry/mechanisms/catalog.json`. Those not converted yet are greyed out. `f0am_import.py` writes an F0AM
mechanism as EASY includes, so it runs in FACSIMILE too. Each converted file names its source and
authors.

- **CRACMM 2** (Skipper et al., 2024): a base mechanism with 193 species and 526 reactions, used as a
  whole.
  - MCM names of its explicit species (`C5H8`, `TOLUENE`, `C2H5OH`, ...) work for injections; the
    output carries CRACMM's own names (`ISO`, `TOL`, `EOH`).
  - Its photolysis frequencies are the MCM J values (sun, measured or lamps). F0AM's channels without
    an MCM number come from fits to F0AM's clear-sky table (`chemistry/photolysis/f0am_jn_clear_sky.csv`).
  - F0AM's map gives HNO4 the NO2 photolysis frequency; JUICE uses F0AM's own HO2NO2 channels instead.
  - Against F0AM running its own CRACMM2 files, every species above 1 ppt agrees within 0.4 %
    (median 0.1 %, dark and lit with the same J values).
- **CRACMM 1 with aqueous chemistry** (Place et al., 2023): 178 species, 501 reactions. CH4 is held at
  1850 ppb, as in CMAQ and F0AM. F0AM's version also applies a marine-halogen O3 sink (about 2e-6 s⁻¹,
  0.7 % per hour) at any zenith angle; JUICE leaves it out (no ocean in a chamber). Without that sink in
  both models, they agree within 0.3 % (median 0.06 %), dark and lit.
- **RACM2** (Goliff et al., 2013): 116 species, 360 reactions. The rate constants of F0AM's K file
  (fall-offs, equilibria) are written out and equal F0AM's values to six digits.
  - F0AM's reaction R268 (RCO3 + MO2) consumes ACO3 instead of RCO3, copied from R267. JUICE uses
    the stated reactants.
  - H2 is a RACM2 species and starts at zero, as in F0AM.
  - Against F0AM (with R268 corrected there too): dark max 0.4 %, lit max 1.0 % (HCHO, HO2;
    medians 0.07 / 0.15 %).
- **NOAA biomass burning** (Decker et al., 2019; Coggon et al.): an add-on to the MCM v3.3.1. It adds
  furan, the methylfurans, furfural, methylfurfural, guaiacol, methylguaiacol and syringol: 78
  reactions and 47 species, 12 of them counted in RO2. It is built as the difference between F0AM's
  NOAA MCM and F0AM's own MCM, and matches F0AM's maintained version reaction for reaction.
  - Benzaldehyde photolysis uses IUPAC cross sections.
  - Furfural photolysis is integrated from F0AM's cross section and its TUV actinic fluxes, the way
    F0AM computes it.

These four are marked *reviewed* (12 Nov 2026), on the agreement with F0AM above; a newly converted
mechanism starts as *draft*. The other mechanisms of the catalogue (CB05, CB6r2, CB7,
SAPRC-07B, GEOS-Chem, MCM v3.2) are listed but not converted yet.

### GECKO-A mechanisms

JUICE reads the output of the GECKO-A mechanism generator (Aumont et al.; v1.0, 2026) and writes it as
EASY includes, so a GECKO-A mechanism runs like any other chemistry — in FACSIMILE as well as in JUICE.
The importer is Franz Rohrer's (`gecko_mechanism.py`, `gecko_photolysis.py`, `gecko_notation_to_smiles.py`,
`gecko_to_easy.py`, `make_soa_condensation.py`, table `chemistry/photolysis/solarlight.phot`), taken over from the
MCM_SAPHIR_Tool branch `easy-start-gui` on 9 Nov 2026 with his notes. From a generator folder
(`dictionary.out`, `reactionswithcom.dum`, `pvap.nan.dat`, `pero*.dat`, `scheme.log`) it writes:

- `anorg.geckoa.incl` — GECKO-A's inorganic core, and `geckoa.aliases.incl` — the GECKO-A names (HO, HNO2,
  HNO4, O3P, SULF) as `ALIAS` synonyms of the EASY/MCM names; a scenario loads this core *or* the MCM one;
- `<name>.geckoa.organic.incl` — the organic chemistry with GECKO-A's kinetics 1:1 (`A·Tⁿ·exp(−Ea/T)`,
  `TBODY`, `OXYGEN`, RO₂ counter classes as settings, Troe fall-off as `GTROE(...)`, the `EXTRA` forms
  written out, `ISOM` polynomials); multi-channel duplicates merged into summed rates; species whose fastest
  loss exceeds 1e6 s⁻¹ rescaled to the MCM `KDEC` convention with branching ratios unchanged;
- photolysis: GECKO-A tabulates J at 11 solar zenith angles per label and has no formula; each label is fitted
  to the MCM form l·cosᵐ(SZA)·exp(−n·sec SZA) and written as `GPHOT(...)`, the SZA-dependent ratio to the
  measured jNO₂ or jO¹D — the same construction as `j_clear_sky.incl`; the six SAPHIR-measured channels are
  used directly;
- `<name>.geckoa.names.incl` — MCM names where the structure is unambiguous (C2H5OH, HOCH2CH2O2, PAN, …),
  otherwise `G<GECKO code>`, every code accepted as an `ALIAS`; `<name>.dil.incl`; `<name>.SOA.include` —
  the Krechmer gas↔particle↔wall partitioning for the species GECKO-A itself partitions, with C* from its
  Nannoolal vapour pressures; `<name>.species.tsv` with SMILES (rdkit).

**In the app:** the Chemistry step has *Import GECKO-A output…* next to the base-mechanism chooser. Pick the
generator folder, name its primary species (the MCM name the Injections step will use, suggested where
known), optionally a generation cut, a C* limit and the wall scheme; the converter runs in the background
and files the result under `chemistry/mechanisms/base/GECKOA_<name>/` with a manifest (`kind: gecko`, the generator
files' SHA-256, the options). From then on it is a base mechanism like the MCM download: choose
"GECKO-A: …", and the page leaves two decisions — the **inorganic core** (GECKO-A's own, with its photolysis
anchored on the measured jNO₂/jO¹D; or the MCM v3.3.1 core with the SAPHIR measured-J include, GECKO-A's
names aliased, for a like-for-like comparison with an MCM run) and whether the **partitioning** include is
loaded.

The partitioning panel on the Chemistry step draws the scheme and lists the rate constants the run uses. The
**particles** set the condensation sink CS (Fuchs–Sutugin, D_g = 5e-6 m² s⁻¹, M = 200 g mol⁻¹, α = 1):

- *None* (the default): CS = 0, the condensable species exchange with the walls only.
- *One size*: a diameter and a number concentration, e.g. 100 nm and 1e4 cm⁻³, held constant.
- *Size distribution file* (SMPS or similar): CS at every time, written to the ENZ file as column `CS`. The
  first column is the time (any form the measured-inputs file takes); every other column is one size bin with
  its mid diameter in nm as the header (`100`, `100.5 nm`, `Dp_100.5`); values dN/dlogDp or number per bin, in cm⁻³.

The wall terms of the include were set for SAPHIR (A/V = 320 m² / 276 m³). In another chamber the gas–wall
deposition k_gw and the wall capacity C_w are scaled with the chamber profile's A/V; a profile without its wall
area keeps SAPHIR's values (noted under 'Needs attention'). The particle wall loss k_pw is not per chamber yet.

**The wall capacity above a chosen C\*.** The capacity is C_w = s · 5.33 · max(1, C\*^0.6) µg m⁻³ (Krechmer et al.,
2016, scaled to the chamber). By default the rise with C\* has no upper limit, so volatile compounds, such as an
injected VOC and its first products, see a large wall reservoir. The row *Wall capacity* of the panel has the
option *Hold C_w constant above C\* =* (1e4 µg m⁻³ when ticked, Krechmer's cap; any value can be typed): every
species above it gets the capacity at the limit. At SAPHIR's values the wall then holds 0.13 % of a compound with
C\* = 10⁶ µg m⁻³ at equilibrium, against 2.1 % without the limit; the panel shows these numbers for the chamber
of the experiment. The option applies to the MCM and to a GECKO-A base with the Krechmer wall; it is off unless
ticked, so earlier experiments run as before. From code: `exp.partition_cw_cap = 1e4`.

**Partitioning with the MCM.** With chosen compounds the same scheme is available for the MCM; it is off unless
ticked. Every closed-shell organic species of the mechanism subset and its add-ons gets the six reactions
(radicals, CO, CO₂ and CH₄ do not), written to `chemistry/<name>.SOA.include`. Their volatility C* comes from
the method chosen in the drop-down, which is one entry each in `juice/chemistry/volatility.py`:

| Method | Needs | Reference |
|---|---|---|
| SIMPOL.1 (default) | the structure | Pankow and Asher (2008) |
| Nannoolal (what GECKO-A uses) | the structure; UManSysProp and Open Babel | Nannoolal et al. (2008, 2004) |
| EVAPORATION (not for aromatics) | the structure; UManSysProp and Open Babel | Compernolle et al. (2011) |
| Li et al. with EVAPORATION for organic nitrogen | the formula | Li et al. (2016); routing F. Rohrer |
| Li et al., volatility basis set | the formula | Li et al. (2016) |
| Donahue et al., 2-D volatility basis set | the formula | Donahue et al. (2011) |

The answers differ by orders of magnitude, so the choice is a modelling decision: the structure methods agree
with each other within about 0.1 orders in the median (F. Rohrer, 387 limonene products). On the 571
closed-shell products of α-pinene and limonene in the MCM, the medians against SIMPOL are: Li et al. +0.7 orders
for CHO species and −2.4 for nitrogen-containing ones; Donahue et al. −2.2 and −7.5 (it counts the nitrate oxygens
and has no nitrogen term, so organic nitrates and PANs become condensable). The two UManSysProp methods are
listed but not selectable until Open Babel and UManSysProp are there: `python -m pip install openbabel-wheel
"setuptools<81"` with the Python that runs JUICE, and UManSysProp_public (no installer) unpacked as
`GitHub/_external/UManSysProp_public` next to the JUICE folder, or anywhere with `UMANSYS` pointing to it. *Leave out species with C\* above* (default 1e7 µg m⁻³)
keeps the mechanism small; *Show the species* builds the subset and lists what partitions. A lumped mechanism
(RACM2, CRACMM) has no structure per species; partitioning stays pending there. From code:
`exp.partitioning = True; exp.volatility_method = 'li2016'; exp.particles = 'mono'`.

*Compare methods* opens a window with every method at once: each closed-shell organic species of the experiment at its log₁₀ C\* and oxidation state (OSc = 2 O/C − H/C − 5 N/C, nitrogen counted as in a nitrate; Kroll et al., 2011), drawn as one cloud per method holding 80 % of the species, the chosen method in bold. A second tab splits one method's cloud into structural groups (PANs, organic nitrates, aromatics, hydroperoxides and peracids, acids, carbonyls, other oxygenates, hydrocarbons); a group with fewer than ten species is shown as points. Once the experiment has run, each species can be weighted by the square root of its peak concentration (the default then), by the concentration itself, or not at all; *Use this method* sets the panel to the method on show.

Everything else — injections, chamber sources, dilution, photolysis, field emissions, studies —
is written as for any experiment; the run folder gets the includes under `chemistry/`, so FACSIMILE runs
it too, and the EASY header states the generator provenance. Two things an MCM include set brings in its
`.saphir.incl` and a GECKO-A mechanism has to bring itself are written by the import and the writer: the
physics lines (`CONST`, `DENSITY`, `M = DENSITY(P,T)`, `O2`, `N2` in `geckoa.physics.incl`, loaded first —
without them every termolecular rate, GECKO-A's `TBODY`/`OXYGEN` as much as the MCM `KMT` fall-offs, is
zero and OH runs away), and the six measured-J names GECKO-A's GPHOT ratios anchor on: the ones a run does
not measure are defined as the MCM clear-sky `PHTFKT(l,m,n)` (with the HV switch and the jNO₂ scaling of
`j_clear_sky.incl`) or, in a lamp chamber, from the lamp `J<n>`. Checked on a synthetic SAPHIR day with
the ethanol generator output: with either core O₃, OH, HONO and the ethanol decay follow the MCM-subset
run of the same experiment within a few per cent. The same import works from the command line:

```
python -m juice.importers.gecko_import <generator folder> --id GECKOA_isoprene --voc C5H8 [--maxgen N] [--cstar-max X] [--wall krechmer|gecko]
python -m juice.importers.gecko_to_easy <generator folder> --template <SAPHIR .easy> --name Isopren_GECKOA --mode pure --out <EASY root>
```

The second form is Franz's original converter: a complete scenario from a SAPHIR template EASY (`--mode
pure` = GECKO-A core, `--mode mcmcore` = the template's MCM core with only the organic includes replaced).
Every generated file carries the SHA of the generator files it came from. Imported mechanisms are
git-ignored (`chemistry/mechanisms/base/GECKOA_*/`): regenerate them from the generator output rather than share
them. Verified 9 Nov 2026 on the isoprene mechanism (9 909 species, 44 204
generator reactions → 31 340 EASY reactions): regenerated from the raw output, the includes are byte for
byte those of Franz's run; JUICE parses them to the same 49 741 reactions; with the twostep profile the
SAPHIR day 18.07.2023 runs in 3 min 17 s (12 015 species with partitioning) and agrees with his BDF run to
0.035 % (median over species; O₃ 0.04 %, OH 0.34 %). The monoterpenes followed on 10 Nov 2026 (a
synthetic SAPHIR day, 20 ppb precursor + 5 ppb NO, MCM core, partitioning on, laptop): limonene (183 861
species / 936 583 reactions in the generator output; 213 110 species and 1 058 353 reactions in the ODE
system) imports in 1.3 min and integrates six chamber hours in 35 min, α-pinene (243 071 / 1 229 688;
284 234 species and 1 453 782 reactions in the ODE) imports in 1.6 min and takes 49 min — about 17 000
steps each, none rejected, 3.0 sweeps per step, the same step count as toluene, so the cost is linear in
the number of reactions. The toluene mechanism (118 165 species) runs a full 24-h day in 29.5 min. The
direct test of the solver against BDF on identical input is the 2-h toluene case without partitioning
(57 814 species, 348 108 reactions): TWOSTEP 2 min 26 s, BDF fast 9 h 1 min (1.64 M Jacobian terms); all
291 species above 1 ppt agree within 0.57 % of their run maximum (median 0.14 %; at the end O₃ 0.005 %,
OH 0.09 %, toluene 0.03 %). Output size is the next limit: the 24-h toluene `.cs` is 2.2 GB, the
α-pinene 6-h one 1.35 GB. GECKO-A
itself is open source (GPL-3.0-or-later on Zenodo, AGPL-3.0 in its GitLab repositories); JUICE reads its output and ships none of its code (the test fixture
`tests/fixtures/gecko_ethanol` is a small generator output folder).

### Live settings

Settings that depend on the model state — the RO2 sum, the organic aerosol mass COA of the partitioning,
anything you build from species or from the model time `time` — are re-evaluated at every step the solver
takes (*live settings*, the default since 15 November 2026, as in EASY 7.01 and later). EASY 6.00 and
earlier held them for an output step; with one-minute steps that moves O3, NOx and OH by less than
0.15 %, HO2 by up to 0.75 % and single peroxy radicals by a few per cent, and with hourly steps by much
more. The old behaviour is `live_settings = "false"` in `settings.toml [solver]`, `--set live_settings=false`
on `scenario_runner`, or `options={'live_settings': False}` in `juice.run`. `run_benchmark` uses it by
default, because the FACSIMILE references were made that way (`--live` runs the default instead).
Mechanisms with more than 20 000 reactions use several cores for the reaction terms; the results are
identical to one core. How many is one choice for all of JUICE: the box **Cores** in the start window and in
the window of *Run an EASY or elog file as it is* (both show the same number and say how many cores the
computer has). Without a choice it is 4, or all cores of a computer with fewer. The choice is kept per user
(`~/.juice/settings.json`; `python -m juice.core.cores` shows it, `python -m juice.core.cores 6` sets it) and
is read by every run, also one started from the command line. A scenario file that names `ode_threads`, or
`--threads` on the command line, keeps its own number for that run; `ode_threads` in `settings.toml [solver]`
is the number for a user who chose none. The log of a run says how many cores it used and where the number
came from. The number of runs a study makes side by side is another box (*Parallel runs* in the study window).

### Solver profiles: fast, precise or twostep

JUICE has three validated ways to solve the same chemistry. Choose one in the Run step of the
experiment or field window, in the study window (one profile per study), or with
`--solver fast|precise|twostep` on `scenario_runner.py` and `run_benchmark.py`. The default is
`profile` in `settings.toml [solver]`. Fast and precise are scipy's BDF with the exact sparse Jacobian;
twostep is Verwer's TWOSTEP, which needs no Jacobian (see below).

| | **fast** (default) | **precise** |
|---|---|---|
| Numerics | rtol 1e-4, warm BDF continuation across ENZ rows | rtol 1e-6, cold restart at every ENZ row |
| Run time | 1× (scene_09: 3.8 min) | about 2× (scene_09: 7.2 min) |
| O3, NO, NO2, OH, HO2 vs FACSIMILE | within 0.25 % | within 0.03 % in scene_06–09 |
| Every species above 1 ppt | within 0.6 % | within 0.35 % (scene_09: 0.06 %) |
| Species below 0.01 ppt | at most 7 % off (all below 1e-6 ppt) | rare large *relative* excursions, up to 5× (≤ 5·10⁴ molecules/cm³, ≈ 0.002 ppt) |
| Use for | O3, SOA and product studies, sweeps, isopleths | validation against FACSIMILE, reference runs |

Benchmark of 4 November 2026, scenes 04–09; "within" = maximum relative deviation over the whole
run. Both profiles give the same answer for anything a chamber instrument can measure (~1 ppt
detection limit). In the small mechanisms (scene_04/05) fast is even slightly tighter. Under precise,
`run_benchmark.py` reports scene_04 as FAIL: sulfuric acid (SA), peaking far below 1 ppt, is 96 % off.
Compare runs only within one profile: the difference between the profiles (up to 0.5 %) is larger
than the difference between two runs with the same profile.

**twostep** is the solver of the GECKO-A box model: Verwer's TWOSTEP (SIAM J. Sci. Comput. 15, 1243,
1994; Verwer and Simpson 1995), a variable-step BDF2 whose implicit stage is solved by fixed-point
sweeps y ← (w + gP)/(1 + gL) on the production/loss form instead of Newton iterations with an LU
factorisation — at least three sweeps, more (up to ten) until the iterate has converged to a tenth of
the tolerance, because an unconverged iterate pollutes the error estimate and forces needless small
steps (isoprene peroxy radicals did exactly that with a fixed count). Species that interconvert by
first-order reactions much faster than the step (CH3SO + O2 ⇌ CH3SOO2 in the DMS chemistry of the complete
MCM, the isoprene–OH adducts and their peroxy radicals) are found in the mechanism and solved as exact pairs
inside every sweep; without that, TWOSTEP sat at its minimum step on the complete MCM (since 10 Nov 2026:
complete MCM in 72 s against 555 s with fast, median deviation from FACSIMILE 0.027 %). No Jacobian is built, so the cost
per step is three to five rate evaluations and the run time grows with the number of reactions rather
than with the fill-in of the Jacobian factorisation
— the term that stops BDF in GECKO-A mechanisms (on this laptop, toluene GECKO-A without partitioning,
57 814 species / 348 108 reactions, two chamber hours: 2 min 26 s against 9 h 1 min with fast; on
F. Rohrer's machine 79 000 species: 73 min against 15 h, 118 000 species / 469 000 reactions: 2.5 h,
where BDF did not finish in 20 h; α-pinene GECKO-A, 284 234 species / 1.45 M reactions: six hours in
49 min). It restarts at
every ENZ row (implicit Euler), rtol 1e-3 with Verwer's max-norm error test, atol floor 100. Written
by Franz Rohrer ([twostep_solver.py](../juice/core/twostep_solver.py), an independent Python implementation of the
published algorithm, no code from boxmodel4gecko). Against FACSIMILE (9 Nov 2026, adaptive iteration):
every species above 1 ppt in scenes 04–09 within 0.72 % except ISOPBO2 in scene_08 at 1.6 %, 1.1 % with the pair solve (fast:
0.56 %), and in scenes 06, 07 and 09 *more* species within 0.1 % than fast; the median deviation from
fast over all species above 1e7 molecules/cm³ is 0.05–0.07 %.
Species below about 30 × the absolute-tolerance floor (3000 molecules/cm³ ≈ 1e-13 ppb at the default
`atol_floor` of 100) are numerical zero in its output: after every restart the two-step history of BDF2
carries the last real increment on (parasitic root 0.8 when the step doubles), by an amount the absolute
tolerance permits — so a species that should hold 3 molecules/cm³ can end at thousands (SA in scene_07/08),
and `run_benchmark.py` at its 100-molecule floor reports FAILs there, as it does for precise, whose cold
restarts show ≈ 1 × atol of the same effect. If sub-ppt species matter, lower `atol_floor`. Run time (two
benchmark workers, scenes 04–09 together): 191 s for the nine scenes against 465 s with fast; scene_08
15 s against 24 s, scene_09 75 s against 161 s on an idle machine; 3.1–4.6 sweeps per step. Its purpose
is the mechanism BDF cannot run. Per-ENZ-row mode only;
`JUICE_TS_CHECK=1` verifies at every row start
that P − L·y equals the BDF right-hand side, `JUICE_TS_ROWS=430,431` additionally integrates those rows
with BDF at rtol 1e-8 and prints the largest deviations.

Lamp chambers have no FACSIMILE reference; `python -m juice.tools.check_lamp_chamber` is their gate: a fixed
experiment in the generic UV-lamp chamber (NO₂ + H₂O₂ in the dark → lights on → ethanol → lights off)
is run headless and checked against physics that must hold (every J = 0 in the dark, dilution rate,
extended photostationary state jNO₂·[NO₂] = [NO]·(k·[O₃] + k·[HO₂] + k·[RO₂]), H₂O₂ loss = J3 + k[OH], Ox
production only while lit, N₂O₅ at night) and against the pinned result in
`validation/UV lamps/` (every species within ±2 %; `--update` accepts a deliberate change).

See [architecture.md](architecture.md) for how JUICE is built, the solver conventions, the known
limitations, and the development history.

## Repository layout

```
juice/                       the Python package
  api.py                     JUICE from code: "import juice" (docs/juice_from_code.md); every prepared run also gets <name>_run.py
  core/                      the run path
    experiment_spec.py       experiment description → ENZ + EASY (easy_builder.py, easy_scene.py, enz_builder.py)
    field_spec.py, field_scenario.py   a field case and its table → ENZ + EASY → scenario
    chambers.py              chamber profiles (data in setups/chambers/)
    measured_inputs.py, injection_calc.py   your own conditions file; µl / syringe / MFC → ppb, mixtures
    scenario_prep.py         EASY + ENZ → scenario JSON (elog_generator.py, idl_parser.py, easy_parser.py, evaluator.py)
    scenario_runner.py       the solver; twostep_solver.py is Verwer's TWOSTEP (profile 'twostep')
    study.py, study_runner.py   studies; study_runner runs one from the command line
  chemistry/
    mechanism_registry.py    which chemistry, which version (data in chemistry/mechanisms/)
    mcm_converter.py         MCM subset → EASY include files; mcm_species_db.py, species_db.py
    lamp_photolysis.py       photolysis frequencies under lamps (σ·φ table in chemistry/photolysis/); oh_reactivity.py
  importers/
    f0am_import.py           an F0AM mechanism → base mechanism (CRACMM2, CRACMM1, RACM2) or add-on (NOAA_BB)
    f0am_export.py           a JUICE scenario as an F0AM run
    gecko_import.py          a GECKO-A generator folder → base mechanism (gecko_to_easy.py, gecko_mechanism.py,
                             gecko_photolysis.py, gecko_notation_to_smiles.py, make_soa_condensation.py)
    facsimile_import.py      an experiment set up for FACSIMILE (.easy + ENZ) → experiment description
    saphir_wiki.py           a SAPHIR wiki action log → injections
  gui/
    juice_hub.py             start window (the JUICE icon): a circle for Chambers and one for Field
    juice_start.py           the menu behind each circle: opens one of the windows below
    juice_gui.py             experiment window; step pages in experiment_wizard.py, chamber_editor.py
    field_window.py          field observations window
    study_window.py          study window
    results_viewer.py        results viewer; tabs in overview_tab.py, timeseries_tab.py; figure list in report_dock.py
  tools/
    run_benchmark.py, compare_juice_facsimile.py   JUICE vs FACSIMILE on the reference scenes
    check_easy_roundtrip.py, check_lamp_chamber.py   checks of the written input files
    make_shortcut.py         the desktop icon
examples/
  chamber/                   chamber experiments as scripts (SAPHIR, UV-lamp chamber)
  field/                     a field case as a script (field_site.py) and three synthetic field cases
                             (site, plume, Lagrangian parcel); make_examples.py writes them
docs/                        tutorial, JUICE from code, the run path, architecture, chamber survey, lamp photolysis
tests/                       the test suite (python -m pytest; layers and rules in tests/README.md)
chemistry/                   the chemistry JUICE can run
  mechanisms/                MCM v3.3.1 as downloaded (checksums), CRACMM, RACM2, a GECKO-A example (ethanol),
                             add-ons, catalog.json
  photolysis/                cross sections x quantum yields for lamps (and their build script), the clear-sky
                             J parametrisations of the MCM and of the F0AM-library mechanisms, GECKO-A's table
setups/                      what an experiment starts from
  chambers/                  one profile per chamber (<id>.chamber.json): volume, light, wall processes
  templates/                 starting experiments per experiment type
  mixtures/                  injection mixtures
validation/                  the reference scenes with their FACSIMILE results and include files (IDL Input/),
                             the UV-lamp reference (UV lamps/)
runs/                        your own experiments and results (not in git; another place: settings.local.toml)
settings.toml                the validated solver settings; your own paths in settings.local.toml
JUICE.bat, pyproject.toml    the launcher; the package description for "pip install -e ."
```
