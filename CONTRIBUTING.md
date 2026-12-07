# Contributing to JUICE

Bug reports, questions and changes are welcome. JUICE is research software maintained by a small group, so
please allow a few days for an answer.

## Report a problem or ask a question

Open an issue at <https://github.com/GGkatzelis/JUICE/issues>. For a problem with a run, please include:

- the JUICE version (shown in the results viewer under "About JUICE…", or `python -c "import juice.version as v; print(v.__version__)"`),
  your Python version and operating system;
- what you did, what you expected, and what happened instead;
- the experiment, if you can share it: the `<name>_run.py` that JUICE writes next to every run rebuilds it,
  and the solver's messages are in the Run step or the terminal.

If the data cannot be made public, write to the authors instead (addresses in [CITATION.cff](CITATION.cff)).

## Propose a change

1. Fork the repository, make a branch from `dev`, and install the development tools: `pip install -e .[dev]`.
   The branch `main` holds the latest release and changes only at a release; work between releases is on `dev`.
   Between releases `juice/version.py` on `dev` carries the number of the next release with `.dev0`
   (`1.0.3.dev0`), so that a result file says which code wrote it; a release sets the plain number, and the
   first commit on `dev` after it the next one with `.dev0`.
2. Make the change. For anything larger than a fix, open an issue first so we can agree on the approach;
   some long functions of the solver and the parsers are due to be split, and a large change there is best
   coordinated with us.
3. Add a test. Every bug fix comes with a test that fails without the fix, and new code comes with unit
   tests. The layout and the rules are in [tests/README.md](tests/README.md).
4. Run the tests: `python -m pytest -n auto -m "not slow"` (a few minutes). GitHub runs the same set on
   every pull request and the full suite every night.
5. If the change touches how the input files are written, the parsers or the solver, also run the
   comparison with FACSIMILE, `python -m juice.tools.run_benchmark`, and say in the pull request that the
   numbers did not move (or why they should). Agreement with FACSIMILE on the SAPHIR reference scenes is
   what JUICE's results rest on.
6. Open a pull request against `dev` that says what changed and why, and add a line to
   [CHANGELOG.md](CHANGELOG.md) if users will notice the change.

## Chemistry and data

Mechanisms and photolysis data that others developed keep their own terms and citations; see the table
"Chemistry from others" in the [README](README.md). When you add a mechanism or an add-on, include its
source, version, citation and licence in its manifest, and do not add files whose terms forbid redistribution.

## Licence

JUICE is published under the GNU General Public License, version 3 or later ([LICENSE](LICENSE)). By
contributing you agree that your contribution is published under the same licence.
