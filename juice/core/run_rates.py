"""The reaction rates a run wrote, for everything that shows them afterwards (Process Analysis, Reactivity, Pathways).

A run with "Also write the reaction rates" (export_kv_pd) saves the rate constant and the turnover (molecules
cm-3 s-1) of every reaction at every output time, computed by the runner from the settings and concentrations of
the run itself (scenario_runner: "Computing reaction kinetics").  They are read from one of two places:

    <stem>.cs.h5            the compact result file, when it holds the rate tables: group kv (columns k_R00000,
                            v_R00000, k_R00001, ...) and group reactions (the list of the reactions).  A reaction
                            is read from the file when it is asked for (_KvTable): opening a run of 130 000
                            reactions takes no time and no memory, and the rates are those of the results by
                            construction (one file).  No other file is needed.
    <stem>_kinetics.npz     time_s, k_values and turnovers, one row per output time and one column per reaction,
    <stem>_reactions.csv    and the reactions in the same order: reactants, products (with their coefficients)
                            and the rate expression.  Read as a whole.  Written for runs with text files only
                            (run option rate_npz).

These are the only source of rates for the viewer.  Until 30 Nov 2026 the viewer evaluated every setting and rate
expression a second time from the columns of the .cs, with its own rules for INPUT(), O1D and RH; in a run of
F. Rohrer 2027 of 7734 turnovers then differed from the run's (dilution, water, O1D).  Nothing is evaluated here:
a run without rates has none to show, and RatesMissing says what to do.
"""
from __future__ import annotations

import os
from dataclasses import dataclass
from typing import Dict, List, Tuple

import numpy as np

Term = Tuple[float, str]            # (coefficient, species name in upper case)


class RatesMissing(Exception):
    """The run's rate files are not there, or do not belong to the results that are shown."""


def parse_side(text: str) -> List[Term]:
    """'OH + 2*HO2' -> [(1.0, 'OH'), (2.0, 'HO2')]; '(none)' and '' -> []."""
    out: List[Term] = []
    for part in (text or "").split(" + "):
        s = part.strip().upper()
        if not s or s == "(NONE)":
            continue
        head, star, tail = s.partition("*")
        if star:
            try:
                out.append((float(head), tail.strip()))
                continue
            except ValueError:
                pass
        out.append((1.0, s))
    return out


def reaction_label(reactants: List[Term], products: List[Term], shown=(3, 4)) -> str:
    """'OH + HO2 → H2O + O2', coefficients other than 1 written out ('N2O5 → 2 NA'); a side longer than `shown`
    terms ends with the number of terms left out."""
    def side(terms, n):
        t = [s if c == 1 else f"{c:g} {s}" for c, s in terms]
        return " + ".join(t[:n]) + (f" + … ({len(t) - n} more)" if len(t) > n else "")
    return f"{side(reactants, shown[0]) or '(no reactant)'} → {side(products, shown[1])}"


def results_written(cs: str) -> float:
    """When the results of a run were written (seconds as os.path.getmtime gives them), to tell rate files of an
    earlier run from those of this one.  A text .cs: the time of the file.  A compact file <stem>.cs.h5: the time
    its results table was written (root attribute `created`), not the last change of the file: the rate tables kv
    and pd are added to the same file AFTER the npz file, minutes later for a large mechanism, and the file then
    looked newer than its own rate files (1.0.2: Process Analysis, Reactivity and Pathways empty for such a run)."""
    mtime = os.path.getmtime(cs)
    if not cs.lower().endswith(".h5"):
        return mtime
    try:
        import time as _time
        import netCDF4
        with netCDF4.Dataset(cs) as ds:
            created = _time.mktime(_time.strptime(str(ds.getncattr("created")), "%Y-%m-%d %H:%M:%S"))
        return min(created, mtime)              # a copy of the file can be older than what it says inside
    except Exception:
        return mtime


@dataclass
class RunReaction:
    index: int
    name: str                       # 'R00012', as in the .kv
    reactants: List[Term]
    products: List[Term]
    rate_expression: str
    label: str


def run_base(result_path: str) -> str:
    """Folder and stem of the run of a result or scenario file (.cs, .cs.h5, .json, 'x_juice.cs')."""
    p = os.path.abspath(result_path)
    base = p[:-len(".cs.h5")] if p.lower().endswith(".cs.h5") else os.path.splitext(p)[0]
    if base.endswith("_juice"):
        base = base[:-len("_juice")]
    return base


def rate_files(result_path: str) -> Tuple[str, str]:
    """(<stem>_kinetics.npz, <stem>_reactions.csv) of a result or scenario file (.cs, .cs.h5, .json, 'x_juice.cs')."""
    base = run_base(result_path)
    return base + "_kinetics.npz", base + "_reactions.csv"


def _reactions_of(table) -> List[RunReaction]:
    """The reactions of a table with the columns label, reactants, products, rate_expression (the reaction list)."""
    reactions = []
    for i, row in enumerate(table.itertuples(index=False)):
        re_, pr = parse_side(row.reactants), parse_side(row.products)
        reactions.append(RunReaction(i, row.label, re_, pr, row.rate_expression, reaction_label(re_, pr)))
    seen: Dict[str, int] = {}
    for r in reactions:
        seen[r.label] = seen.get(r.label, 0) + 1
    for r in reactions:                             # two reactions that read the same stay two entries
        if seen[r.label] > 1:
            r.label = f"{r.label}  [{r.name}]"
    return reactions


class _KvTable:
    """The table kv of a compact file: rate constant of reaction i in column 2 i, its turnover in column 2 i + 1.
    A column is read when it is asked for, as the whole block of the file it lies in (16 columns over all times,
    so the reactions next to it come with it); the blocks read last are kept, up to CACHE_BYTES (the npz file
    of the same run would take the whole table into memory: 0.64 GB for 129 000 reactions x 620 times)."""
    CACHE_BYTES = 768e6

    def __init__(self, run):
        from collections import OrderedDict
        self.run = run
        self.var = run.data("kv")
        self.n_cols, self.n_t = self.var.shape
        try:
            self.chunk = int((self.var.chunking() or [16])[0])
        except Exception:
            self.chunk = 16
        self._blocks = OrderedDict()
        self._max = max(4, int(self.CACHE_BYTES // max(1, self.chunk * self.n_t * 4)))

    def column(self, j: int) -> np.ndarray:
        c = j // self.chunk
        blk = self._blocks.get(c)
        if blk is None:
            blk = np.asarray(self.var[c * self.chunk:min(self.n_cols, (c + 1) * self.chunk), :], dtype=np.float32)
            self._blocks[c] = blk
            if len(self._blocks) > self._max:
                self._blocks.popitem(last=False)
        else:
            self._blocks.move_to_end(c)
        return blk[j - c * self.chunk]

    def whole(self, which: int) -> np.ndarray:
        """All rate constants (which = 0) or turnovers (1) as one (n_t, n_reactions) array: reads half the table."""
        out = np.empty((self.n_t, self.n_cols // 2), dtype=np.float32)
        for a in range(0, self.n_cols, 4096):
            b = min(self.n_cols, a + 4096)
            blk = np.asarray(self.var[a:b, :], dtype=np.float32)
            j = np.arange(a, b)
            sel = (j % 2) == which
            out[:, j[sel] // 2] = blk[sel].T
        return out


class _KvColumns:
    """The rate constants (which = 0) or turnovers (which = 1) of a _KvTable, used like the (n_t, n_reactions) array
    of the npz file: x[:, i] reads reaction i from the file; anything else (np.asarray(x), x[rows]) reads all."""
    ndim = 2
    dtype = np.dtype(np.float32)

    def __init__(self, table: _KvTable, which: int):
        self._table, self._which = table, which
        self.shape = (table.n_t, table.n_cols // 2)

    def __len__(self):
        return self.shape[0]

    def __getitem__(self, key):
        if isinstance(key, tuple) and len(key) == 2 and isinstance(key[1], (int, np.integer)):
            i = int(key[1])
            if i < 0:
                i += self.shape[1]
            if not 0 <= i < self.shape[1]:
                raise IndexError(key[1])
            return self._table.column(2 * i + self._which)[key[0]]
        return np.asarray(self)[key]

    def __array__(self, dtype=None, copy=None):
        a = self._table.whole(self._which)
        return a if dtype is None else a.astype(dtype, copy=False)


class RunRates:
    def __init__(self, time_s: np.ndarray, turnovers: np.ndarray, k_values: np.ndarray, reactions: List[RunReaction],
                 source: str = ""):
        self.time_s, self.turnovers, self.k_values, self.reactions, self.source = time_s, turnovers, k_values, reactions, source
        self._by_species: Dict[str, List[Tuple[int, float, bool]]] = {}        # name -> [(reaction, coefficient, is product)]
        for r in reactions:
            for c, s in r.reactants:
                self._by_species.setdefault(s, []).append((r.index, c, False))
            for c, s in r.products:
                self._by_species.setdefault(s, []).append((r.index, c, True))

    def close(self) -> None:
        """Close the compact file the rates are read from (nothing to do for rates read from the npz file)."""
        run, self._run = getattr(self, "_run", None), None
        if run is not None:
            try:
                run.close()
            except Exception:
                pass

    @classmethod
    def from_compact(cls, compact: str, man: str = "") -> "RunRates | None":
        """The rates in the rate table kv of a compact file <stem>.cs.h5; None when the file has no such table.
        The list of the reactions is the one stored in the file, else `man` (<stem>_reactions.csv next to it).
        RatesMissing when the table is there but cannot be used; the message says why."""
        import io
        import pandas as pd
        from juice.core import juice_h5
        name = os.path.basename(compact)
        try:
            run = juice_h5.H5Run(compact)
        except Exception as e:
            raise RatesMissing(f"{name} could not be opened ({type(e).__name__}: {e}).")
        keep = False
        try:
            if "kv" not in run.groups:
                return None
            text = os.path.splitext(compact)[0]                       # <stem>.cs of a run that wrote text files too
            if os.path.isfile(text) and os.path.getmtime(compact) < os.path.getmtime(text) - 5.0:
                raise RatesMissing(f"{name} is older than {os.path.basename(text)}: its rate table is that of an "
                                   "earlier run of this experiment.")
            csv, where = run.reactions_csv(), name
            if csv is None and man and os.path.isfile(man):
                with open(man, encoding="utf-8") as fh:
                    csv, where = fh.read(), os.path.basename(man)
            if csv is None:
                raise RatesMissing(f"{name} holds the rate table kv but not the list of the reactions (written by a "
                                   f"JUICE before 1.0.3), and {os.path.basename(man) if man else 'the reaction list'} "
                                   "is not next to it.")
            table = pd.read_csv(io.StringIO(csv), comment="#", dtype=str, keep_default_na=False)   # 'NA' is a species
            kv = _KvTable(run)
            first = run.data("kv").group().variables["name"][0:2] if kv.n_cols >= 2 else []
            if kv.n_cols != 2 * len(table) or kv.n_t != len(run.time) or [str(x)[:8] for x in first] != ["k_R00000", "v_R00000"]:
                raise RatesMissing(f"{where} lists {len(table)} reactions, the rate table kv of {name} has "
                                   f"{kv.n_cols} columns: they are not of the same run.")
            out = cls(run.time.copy(), _KvColumns(kv, 1), _KvColumns(kv, 0), _reactions_of(table), compact)
            out._run = run
            keep = True
            return out
        finally:
            if not keep:
                run.close()

    @classmethod
    def load(cls, result_path: str) -> "RunRates":
        import pandas as pd
        npz, man = rate_files(result_path)
        compact, why = run_base(result_path) + ".cs.h5", ""
        if os.path.isfile(compact):                     # the compact file with its rate table: nothing else is needed
            try:
                got = cls.from_compact(compact, man)
                if got is not None:
                    return got
            except RatesMissing as e:
                why = str(e) + "\n"
        missing = [os.path.basename(p) for p in (npz, man) if not os.path.isfile(p)]
        if missing:
            raise RatesMissing(
                why + f"The reaction rates of this run were not written ({' and '.join(missing)} not found next to the "
                "results" + (f", and {os.path.basename(compact)} holds no rate table" if os.path.isfile(compact) and not why else "")
                + ").\nThis view shows the rates of the run itself and calculates nothing a second time.\n"
                "Run the experiment again with 'Also write the reaction rates …' ticked on the Run step "
                "(from code: kv_pd=True).")
        cs = os.path.splitext(npz[:-len("_kinetics.npz")] + ".cs")[0] + ".cs"
        if not os.path.isfile(cs) and os.path.isfile(cs + ".h5"):      # output_format = h5: the results are in <stem>.cs.h5
            cs = cs + ".h5"
        if os.path.isfile(cs) and os.path.getmtime(npz) < results_written(cs) - 5.0:
            raise RatesMissing(
                f"{os.path.basename(npz)} is older than {os.path.basename(cs)}: the rates are those of an earlier run "
                "of this experiment.\nRun it again with 'Also write the reaction rates …' ticked on the Run step.")
        try:
            with np.load(npz) as z:
                time_s, v, k = z["time_s"], z["turnovers"], z["k_values"]
        except MemoryError:
            raise RatesMissing(f"{os.path.basename(npz)} does not fit into the memory of this computer.")
        table = pd.read_csv(man, comment="#", dtype=str, keep_default_na=False)   # 'NA' is a species, not a gap
        if len(table) != v.shape[1] or v.shape[0] != len(time_s):
            raise RatesMissing(f"{os.path.basename(man)} lists {len(table)} reactions, {os.path.basename(npz)} holds "
                               f"{v.shape[1]}: the two files are not of the same run.")
        return cls(time_s, v, k, _reactions_of(table), npz)

    def check_rows(self, n: int) -> None:
        if n != len(self.time_s):
            raise RatesMissing(f"The results have {n} rows, the rate file {len(self.time_s)}: they are not of the same run.")

    def of(self, species: str) -> List[Tuple[int, float, bool]]:
        """[(reaction index, coefficient, True for a product / False for a reactant)] of a species."""
        return self._by_species.get(species.upper(), [])

    def turnover(self, i: int) -> np.ndarray:
        """Turnover of reaction i at every output time, molecules cm-3 s-1."""
        return self.turnovers[:, i].astype(np.float64)

    def net_rate(self, species: str) -> np.ndarray:
        """Production minus loss of a species at every output time (molecules cm-3 s-1): the sum over all reactions
        of (coefficient as product - coefficient as reactant) x turnover."""
        out = np.zeros(len(self.time_s))
        for i, c, is_product in self.of(species):
            out += (c if is_product else -c) * self.turnover(i)
        return out
