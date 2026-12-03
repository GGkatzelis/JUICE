"""The reaction rates a run wrote, for everything that shows them afterwards (Process Analysis, Reactivity, Pathways).

A run with "Also write the reaction rates" (export_kv_pd) saves, next to its results,

    <stem>_kinetics.npz     time_s, k_values and turnovers (molecules cm-3 s-1), one row per output time and one
                            column per reaction, computed by the runner from the settings and concentrations of
                            the run itself (scenario_runner: "Computing reaction kinetics")
    <stem>_reactions.csv    the reactions in the same order: reactants, products (with their coefficients) and the
                            rate expression

These are the only source of rates for the viewer.  Until 30 Nov 2026 the viewer evaluated every setting and rate
expression a second time from the columns of the .cs, with its own rules for INPUT(), O1D and RH; in a run of
F. Rohrer 2027 of 7734 turnovers then differed from the run's (dilution, water, O1D).  Nothing is evaluated here:
a run without these files has no rates to show, and RatesMissing says what to do.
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


@dataclass
class RunReaction:
    index: int
    name: str                       # 'R00012', as in the .kv
    reactants: List[Term]
    products: List[Term]
    rate_expression: str
    label: str


def rate_files(result_path: str) -> Tuple[str, str]:
    """(<stem>_kinetics.npz, <stem>_reactions.csv) of a result or scenario file (.cs, .json, 'x_juice.cs')."""
    base = os.path.splitext(os.path.abspath(result_path))[0]
    if base.endswith("_juice"):
        base = base[:-len("_juice")]
    return base + "_kinetics.npz", base + "_reactions.csv"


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

    @classmethod
    def load(cls, result_path: str) -> "RunRates":
        import pandas as pd
        npz, man = rate_files(result_path)
        missing = [os.path.basename(p) for p in (npz, man) if not os.path.isfile(p)]
        if missing:
            raise RatesMissing(
                f"The reaction rates of this run were not written ({' and '.join(missing)} not found next to the "
                "results).\nThis view shows the rates of the run itself and calculates nothing a second time.\n"
                "Run the experiment again with 'Also write the reaction rates …' ticked on the Run step "
                "(from code: kv_pd=True).")
        cs = os.path.splitext(npz[:-len("_kinetics.npz")] + ".cs")[0] + ".cs"
        if not os.path.isfile(cs) and os.path.isfile(cs + ".h5"):      # output_format = h5: the results are in <stem>.cs.h5
            cs = cs + ".h5"
        if os.path.isfile(cs) and os.path.getmtime(npz) < os.path.getmtime(cs) - 5.0:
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
        return cls(time_s, v, k, reactions, npz)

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
