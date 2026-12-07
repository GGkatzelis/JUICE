from juice._root import ROOT as _JUICE_ROOT
import os
import json
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.sparse import coo_matrix
from scipy.interpolate import interp1d
import sys
import re
import warnings
import time
import datetime

try:
    from juice.version import __version__ as JUICE_VERSION
except ImportError:
    JUICE_VERSION = "unknown"

# ── Numba @njit stoichiometry kernel ────────────────────────────────────────
# Defined at module level so Numba's cache=True persists across _solve() calls.
# Replaces the per-reaction Python loop in system_ode: computes reaction
# velocities from k_buf + y + env_vals, then scatters dydt contributions.
try:
    import numba as _numba

    @_numba.njit(cache=True)
    def _stoich_eval_numba(k_buf, y, env_vals,
                           ode_r_rxn, ode_r_sp, ode_r_coeff,
                           env_r_rxn, env_r_name_idx, env_r_coeff,
                           stoich_rxn, stoich_sp, stoich_sc,
                           v_buf, dydt_out):
        """In-place kernel: fills dydt_out (pre-zeroed) and uses v_buf as scratch.
        No internal array allocations — caller owns both buffers."""
        for i in range(len(k_buf)):
            v_buf[i] = k_buf[i]
        for j in range(len(ode_r_rxn)):
            i = ode_r_rxn[j]
            if v_buf[i] != 0.0:
                v_buf[i] *= y[ode_r_sp[j]] ** ode_r_coeff[j]
        for j in range(len(env_r_rxn)):
            i = env_r_rxn[j]
            if v_buf[i] != 0.0:
                ev = env_vals[env_r_name_idx[j]]
                v_buf[i] *= ev ** env_r_coeff[j]
        for j in range(len(stoich_rxn)):
            dydt_out[stoich_sp[j]] += v_buf[stoich_rxn[j]] * stoich_sc[j]

    _NUMBA_AVAILABLE = True
except ImportError:
    _NUMBA_AVAILABLE = False

    def _stoich_eval_numba(*_a, **_kw):  # noqa: F811
        raise RuntimeError("numba not installed")

_FAC_AMP = "&" * 44   # separator line before data (≥8 & required)
_FAC_TIME_COL = "TIME / SEC SINCE 1.1.2000 00:00:00"


def _col_to_fac_header(col: str, col_idx: int, file_type: str) -> str:
    """Map a DataFrame column name to a FACSIMILE-style COLUMN N= header string."""
    if col_idx == 1:  # first column is always TIME
        return _FAC_TIME_COL
    if file_type == 'kv':
        m = re.match(r'^([kv])_R(\d+):(.+)$', col)
        if m:
            return f"{m.group(1)}<{int(m.group(2))},0> !U{m.group(3)}!N"
        return f"{col}<0>"
    if file_type == 'pd':
        if col.startswith('P_'):
            return f"p<0> {col[2:]}"
        if col.startswith('D_'):
            return f"d<0> {col[2:]}"
        return f"{col}<0>"
    return f"{col}<0>"   # cs: every column gets <0>


def _write_csv(path: str, df: pd.DataFrame, comment: str = "",
               file_type: str = 'cs') -> None:
    """Write a FACSIMILE-compatible output file (COLUMN headers + &&&& + space-sep data).

    Format:
      # comment
      COLUMN 1=TIME / SEC SINCE 1.1.2000 00:00:00
      COLUMN 2=OH<0>          (cs)  or  k<1,0> !U...!N  (kv)  or  p<0> SP  (pd)
      ...
      NUMBER OF COLUMNS=N
      &&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&
       value value ...         ← space-separated data rows
    """
    all_cols = [df.index.name or 'TIME_s'] + list(df.columns)
    idx_vals = df.index.values.astype(float)
    col_arrs = [df[c].values.astype(float) for c in df.columns]

    with open(path, 'w', newline='', encoding='utf-8') as fh:
        if comment:
            fh.write(f"# {comment}\n")
        for i, col in enumerate(all_cols, 1):
            fh.write(f"COLUMN {i}={_col_to_fac_header(col, i, file_type)}\n")
        fh.write(f"NUMBER OF COLUMNS={len(all_cols)}\n")
        fh.write(_FAC_AMP + "\n")
        # Time column with full float64 precision (.15E = 16 sig figs) so that
        # BDF boundary times like 773812899.9999847 are never rounded to the same
        # value as the exact boundary 773812900.0 (relative diff ~2e-14 needs >=14 sig figs).
        # One formatting call per row ('%' with a tuple runs in C; the text is byte-identical to the former
        # per-cell f-strings: both end in the same float formatter, including NAN / INF).  Written in blocks,
        # so the text of a large file (GECKO-A .cs: 1.2 GB) is never held in memory as a whole.
        data = np.column_stack(col_arrs) if col_arrs else np.empty((len(idx_vals), 0))
        _block = max(1, 4_000_000 // max(1, data.shape[1] + 1))          # rows per write, ~4 M cells
        for a in range(0, len(idx_vals), _block):
            fh.write(_format_rows((idx_vals[a:a + _block], data[a:a + _block])))


def _format_rows(job):
    """Format (times, 2-D data) into FACSIMILE data lines: time .15E, values .6E."""
    idx_vals, data = job
    fmt = '%.15E' + ' %.6E' * data.shape[1]
    tl = np.asarray(idx_vals, dtype=np.float64).tolist()
    out = [fmt % ((tl[t_i],) + tuple(data[t_i].tolist())) for t_i in range(len(tl))]
    return '\n'.join(out) + ('\n' if out else '')


def _juice_header(scenario_stem: str, backend: str = "python") -> str:
    """Return the standard JUICE file header comment."""
    ts = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    return (f"Calculated by JUICE v{JUICE_VERSION}  "
            f"Backend: {backend}  "
            f"Scenario: {scenario_stem}  "
            f"Date: {ts}")

def _load_step_col_patterns():
    """Return step-column patterns: hardcoded defaults + TOML additions.

    Layer 1 (always active): Q*  HV
    Layer 2 (from settings.toml [solver] step_column_patterns_extra): added on top
    Layer 3 (future): EASY-script comment annotations — see
             docs/plan_easy_step_col_annotation.md
    """
    defaults = ['Q*', 'HV']
    toml_path = os.path.join(_JUICE_ROOT, "settings.toml")
    try:
        import tomllib
        with open(toml_path, 'rb') as fh:
            cfg = tomllib.load(fh)
        extra = cfg.get('solver', {}).get('step_column_patterns_extra', [])
        if isinstance(extra, str):
            import ast as _ast
            try: extra = _ast.literal_eval(extra)
            except Exception: extra = []
        # Merge defaults + extras, preserving order and removing duplicates
        seen = set(p.upper() for p in defaults)
        combined = list(defaults)
        for p in extra:
            if p.upper() not in seen:
                combined.append(p)
                seen.add(p.upper())
        return combined
    except Exception:
        return defaults

# Internal Module Imports
from juice.core.mechanism_solver import MechanismSolver
from juice.core.easy_parser import EasyParser
from juice.core.evaluator import fortran_d_to_e
from juice.core.mechanism import Mechanism, Reaction
from juice.core.load_saphir_environment import load_saphir_environment
# mcm_kinetics is intentionally NOT imported into the execution path.
# All KMT/COMPRC/PHTFKT functions are inline-expanded by easy_parser.expand_macros
# at parse time — the EASY script is the single authoritative source.


_MODEL_TIME = 'MODELTIME__'   # internal name of the model time (EASY/FACSIMILE 'time')

class CallableFloat(float):
    """A bulletproof float that returns 0.0 if accidentally called as a function."""
    def __call__(self, *args, **kwargs):
        return CallableFloat(0.0)

class SafeDict(dict):
    """A bulletproof dictionary for chemical math. If a variable is missing, it safely returns CallableFloat(0.0)."""
    def __missing__(self, key):
        return CallableFloat(0.0)

def _eval_rates_full(compute_fn, reactions, ctx, kbuf):
    """All rate constants into kbuf: the generated batch function; if it fails, one by one (0 for an
    expression that cannot be evaluated); non-finite values are set to 0."""
    try:
        compute_fn(ctx, kbuf)
    except Exception:
        for i, rxn in enumerate(reactions):
            try: kbuf[i] = eval(rxn.safe_expr, globals(), ctx)
            except: kbuf[i] = 0.0
    np.nan_to_num(kbuf, nan=0.0, posinf=0.0, neginf=0.0, copy=False)

class _RowRates:
    """Rate constants and turnovers of every output row, taken during the run (option rates_in_run).

    After each output row the solver's own rate evaluation is called once more at the state that is written; its
    buffers then hold the rate constant and the turnover of every reaction, and the values of the reactants that
    are no species (HV, DIL, O2 ...).  They are copied here as the row of the rate tables: the values the
    calculation works with, in place of a second evaluation of all settings and rate expressions after the run.
    `oh_rx` (indices of the reactions that consume OH): only these rate constants are kept and no turnovers (the
    OH reactivity alone is wanted)."""

    def __init__(self, n_t, n_rxn, env_names, oh_rx=None):
        self.oh = None if oh_rx is None else np.asarray(oh_rx, dtype=np.int64)
        self.k = np.zeros((n_t, n_rxn if self.oh is None else len(self.oh)), dtype=np.float64)
        self.v = np.zeros((n_t, n_rxn), dtype=np.float64) if self.oh is None else None
        self.env = np.zeros((n_t, len(env_names)), dtype=np.float64)
        self.env_names = list(env_names)
        self.n = 0                  # rows taken
        self.seconds = 0.0          # time the extra calls took
        self.error = ""             # why the rows cannot be used (the rates are then calculated after the run)

    def add(self, k_buf, v_buf, env_vals, seconds=0.0):
        i = self.n
        self.n += 1
        self.seconds += seconds
        if self.error or i >= len(self.k):
            return
        self.k[i] = k_buf if self.oh is None else k_buf[self.oh]
        if self.v is not None:
            self.v[i] = v_buf
        self.env[i] = env_vals

    def fail(self, why):
        if not self.error:
            self.error = str(why)

    def complete(self, n_t):
        return not self.error and self.n == n_t == len(self.k)


def _as_bool(v, default=False):
    """Option value -> bool: a bool as it is, None -> default, any other value is True only for the
    texts 1 / true / yes / on (any case)."""
    if isinstance(v, bool): return v
    if v is None: return default
    return str(v).strip().lower() in ('1', 'true', 'yes', 'on')

def _is_network_path(path) -> bool:
    """True for a folder on a network drive (Windows: a UNC path, or a drive letter that is a network connection).
    A drive made with `subst` from a local folder counts as local, as Windows reports it.  Elsewhere: False (the
    option local_write = true asks for the local route whatever the folder is)."""
    try:
        p = os.path.abspath(str(path))
        if p.startswith('\\\\') or p.startswith('//'):
            return True
        if os.name != 'nt':
            return False
        import ctypes
        drive = os.path.splitdrive(p)[0]
        return bool(drive) and ctypes.windll.kernel32.GetDriveTypeW(drive + '\\') == 4        # DRIVE_REMOTE
    except Exception:
        return False


class ScenarioRunner:
    def __init__(self, config_path):
        print(f">>> [DEBUG] Initializing ScenarioRunner with: {config_path}")
        if not os.path.exists(config_path):
            raise FileNotFoundError(f"Config file not found: {config_path}")
            
        with open(config_path, 'r') as f:
            self.cfg = json.load(f)
            
        self.root = self.cfg.get('folder', '') or os.path.dirname(os.path.abspath(config_path))
        # Derive output file stem from the JSON filename (e.g. scene_03.json → "scene_03")
        self._stem = os.path.splitext(os.path.basename(config_path))[0]
        self.mechanism = None
        self.solver = None
        self.t_span = None
        self.ctx_data = {}
        self.var_assignments = []
        self._param_src = {}      # NAME -> source expression (elog parameters)
        self._ctx_data_protected = set()   # raw ENZ aliases (e.g. H2O_IN) — never overwritten by var_assignments
        self._idl_params_upper  = set()    # idl_parameter names — allowed to override env_map
        self.last_progress_print_time = -1
        self.t_start = 0
        self.t_end = 0
        self.eval_count = 0
        self.real_start_time = 0.0
        self._o1d_prod_rxns = []   # populated in _solve() after mechanism is built
        self._o1d_loss_rxns = []
        self._sp_by_idx = {}       # idx → species name

    def _pss_o1d(self, ctx):
        """Compute [O1D] dynamically from mechanism production/loss reactions.

        Works with scalar (ODE/snap) and numpy-array (export) contexts.
        Production = Σ(rate × Π[other reactants]) for reactions producing O1D.
        k_eff      = Σ(rate × Π[other reactants]) per unit [O1D] for loss reactions.
        [O1D]      = production / k_eff
        """
        prod  = 0.0
        k_eff = 0.0
        for rxn in self._o1d_prod_rxns:
            try:
                v = eval(rxn.safe_expr, globals(), ctx)
                for r in rxn.reactants_parsed:   # ODE species: look up by idx
                    sp = self._sp_by_idx.get(r['idx'], '')
                    v = v * np.maximum(ctx.get(sp, 0.0), 0.0) ** r['coeff']
                for r in rxn.reactants_env:       # ENV/PSS species: look up by name
                    v = v * np.maximum(ctx.get(r['name'], 0.0), 0.0) ** r['coeff']
                prod = prod + np.maximum(v, 0.0)
            except Exception:
                pass
        for rxn in self._o1d_loss_rxns:
            try:
                v = eval(rxn.safe_expr, globals(), ctx)
                for r in rxn.reactants_parsed:
                    sp = self._sp_by_idx.get(r['idx'], '')
                    v = v * np.maximum(ctx.get(sp, 0.0), 0.0) ** r['coeff']
                for r in rxn.reactants_env:
                    if r['name'].upper() != 'O1D':   # exclude O1D itself (k_eff side)
                        v = v * np.maximum(ctx.get(r['name'], 0.0), 0.0) ** r['coeff']
                k_eff = k_eff + np.maximum(v, 0.0)
            except Exception:
                pass
        return prod / np.maximum(k_eff, 1e-30)

    def run(self):
        self.failed = False
        try:
            _run_start = time.time()
            print("\n>>> Starting SAPHIR Simulation Pipeline")
            print("-" * 40)
            if not self.cfg.get('elog_path'):
                # The early SAPHIR GUI wrote scenario files without an expanded EASY file (elog) and with the
                # reactions as lists in the JSON.  Nothing writes them any more and that route is untested: such a
                # file is refused (25 Nov 2026) instead of being run on it.
                raise RuntimeError("this scenario file has no expanded EASY file (elog_path): it is in the format of "
                                   "the early SAPHIR GUI, which JUICE no longer runs.  Prepare the experiment again "
                                   "from its .easy and .enz (window: Import a FACSIMILE experiment; code: "
                                   "juice.prepare, or scenario_prep.prepare_scenario).")
            self._setup_environment()
            self._build_mechanism()
            self._solve()
            out_path = self._export_results()
            _elapsed = time.time() - _run_start
            print("-" * 40)
            print(f">>> All steps completed successfully.  Total time: {_elapsed//60:.0f}m {_elapsed%60:.1f}s")
            _rw = getattr(self, '_rate_warnings', [])
            if _rw:
                print(f">>> WARNING: {len(_rw)} reaction rate(s) were not finite or beyond physical values "
                      f"(the [WARNING] lines above, e.g. {_rw[0][1]}): check the rate expressions before using these results.")
            if 'O1D' in getattr(self, '_pss_species', set()):
                print(">>> Note: O1D was not integrated by the ODE solver — its concentration "
                      "was computed analytically at each step as a pseudo-steady-state "
                      "(PSS: [O1D] = J1·[O3] / k_quench), matching FACSIMILE behaviour.")
            for _note in getattr(self, '_autolink_notes', []):
                print(f">>> Note: {_note}")
            self._show_results(out_path)
        except Exception as e:
            self.failed = True
            self._stage_abandon()
            print(f"\n[ERROR] [CRITICAL ERROR] Simulation failed!")
            print(f"Error Details: {str(e)}")
            import traceback
            traceback.print_exc()

    def _setup_environment(self):
        # Prefer an absolute enz_path stored in the config (written by FR_GUI),
        # then fall back to scanning the scenario folder for any *.enz file.
        cfg_enz = self.cfg.get('enz_path', '')
        if cfg_enz and not os.path.isabs(cfg_enz):
            cfg_enz = os.path.join(self.root, cfg_enz)
        if cfg_enz and os.path.isfile(cfg_enz):
            enz_path = cfg_enz
        else:
            enz_candidates = [f for f in os.listdir(self.root) if f.lower().endswith('.enz')]
            enz_file = next((f for f in enz_candidates if 'kammer' in f.lower()), None)
            if enz_file is None:
                enz_file = enz_candidates[0] if enz_candidates else None
            if enz_file is None:
                raise FileNotFoundError(f"No .enz file found in {self.root}")
            enz_path = os.path.join(self.root, enz_file)
        interp_mode = self.cfg.get('interpolation', 'linear')
        step_patterns = _load_step_col_patterns()
        providers, t_min, t_max, headers, enz_times, step_change_times = \
            load_saphir_environment(enz_path, interpolation=interp_mode,
                                    step_col_patterns=step_patterns)
        self._enz_times        = enz_times
        self._step_change_times = step_change_times
        print(f"  [ENZ] Interpolation mode: {interp_mode}  |  "
              f"step patterns: {step_patterns}  |  "
              f"{len(step_change_times)} restart point(s)")

        # Build output time grid: OUTSTEP regular grid + every ENZ row, merged & deduped
        outstep = self.cfg.get('outstep', None)
        if outstep and outstep > 0:
            grid = np.arange(t_min, t_max + outstep * 0.5, outstep)
            t_span = np.union1d(grid, enz_times)
            t_span = t_span[(t_span >= t_min) & (t_span <= t_max)]
            print(f"  [OUTSTEP] {outstep}s grid + {len(enz_times)} ENZ rows = {len(t_span)} output points")
        else:
            t_span = np.union1d(np.linspace(t_min, t_max, num=2000), enz_times)
        self.t_span = t_span

        # Load all ENZ columns under their raw (uppercased) names.
        # In ELOG mode this is sufficient: the EASY script uses INPUT(col) to
        # read them and CONST(formula) to derive everything else.
        for raw_header, interp_func in providers.items():
            self.ctx_data[raw_header.upper()] = interp_func
        # Remember raw ENZ column names for INPUT-alias auto-detection later.
        self._enz_providers_up = {h.upper() for h in providers}
        # Model time for EASY expressions (FR 2026-11-13): FACSIMILE's 'time' = seconds
        # since the first ENZ line.  Registered like an ENZ column under an internal
        # name, so INPUT(time) keeps returning the ENZ column (absolute time).  A bare
        # 'time' in a setting or rate constant is redirected to it in
        # _zero_implicit_enz_names.  With live settings (default, EASY 7.05) everything
        # that depends on it is evaluated in every RHS call; with live_settings = false
        # at the row start only (EASY 7.02).
        _t_first = float(enz_times[0]) if len(enz_times) else float(t_min)
        self._t_first = _t_first
        self.ctx_data[_MODEL_TIME] = (lambda t, _t0=_t_first: np.asarray(t, dtype=float) - _t0
                                      if isinstance(t, np.ndarray) else float(t) - _t0)
        self._enz_providers_up.add(_MODEL_TIME)

        _using_elog = bool(self.cfg.get('elog_path', ''))

        if _using_elog:
            # ELOG mode: only Fixed Constant env_map entries go into ctx_data.
            # SAPHIR File entries are already present as raw ENZ column names above.
            # No renaming, no overrides, no alias syncing — the EASY script handles all of that.
            for internal_key, mapping in self.cfg['env_map'].items():
                if mapping['type'] != "SAPHIR File":
                    val = float(mapping['value'])
                    self.ctx_data[internal_key] = (
                        lambda t, v=val: np.full_like(t, v) if isinstance(t, np.ndarray) else v)
                elif internal_key in ('TEMP', 'PRESS'):
                    # T / P read from an ENZ column of any name (e.g. 'Temp', 'Pressure'
                    # via T = CONST(T_in), T_in = INPUT(TEMP)): bind the physical key to
                    # that column so get_M and the snapshot see the ENZ value.
                    col = str(mapping['value']).lower()
                    hdr = next((h for h in providers if h.lower() == col), None)
                    if hdr is not None:
                        self.ctx_data[internal_key] = providers[hdr]
        else:
            # Non-ELOG (legacy mechanism_files) mode:
            # Process env_map fully: rename ENZ columns to internal names, force
            # DILUTE=0 to disable legacy .dil rate-constant abuse, sync T/TEMP aliases.
            self.ctx_data['DILUTE'] = lambda t: 0.0

            for internal_key, mapping in self.cfg['env_map'].items():
                if mapping['type'] == "SAPHIR File":
                    file_header = mapping['value'].lower()
                    if file_header not in providers:
                        actual_header = next((h for h in headers if h.lower() == file_header), None)
                        if actual_header:
                            file_header = actual_header
                    if file_header in providers:
                        self.ctx_data[internal_key] = providers[file_header]
                else:
                    val = float(mapping['value'])
                    self.ctx_data[internal_key] = (
                        lambda t, v=val: np.full_like(t, v) if isinstance(t, np.ndarray) else v)

            # Sync T↔TEMP and P↔PRESS so a Fixed Constant set under one name
            # also wins over any ENZ-sourced value stored under the other name.
            for const_key, enz_alias in (('TEMP', 'T'), ('T', 'TEMP'),
                                         ('PRESS', 'P'), ('P', 'PRESS')):
                cfg_entry = self.cfg.get('env_map', {}).get(const_key, {})
                if cfg_entry.get('type') not in ('SAPHIR File', '') and const_key in self.ctx_data:
                    self.ctx_data[enz_alias] = self.ctx_data[const_key]

    def get_M(self, t):
        temp_fn = self.ctx_data.get('TEMP') or self.ctx_data.get('T')
        press_fn = self.ctx_data.get('PRESS') or self.ctx_data.get('P')
        # Fallback: read Fixed Constant directly from env_map (handles JSONs where
        # idl_parser did not yet write T/PRESS into env_map)
        if temp_fn is None:
            for _k in ('TEMP', 'T'):
                _m = self.cfg.get('env_map', {}).get(_k)
                if _m and _m.get('type') != 'SAPHIR File':
                    _v = float(_m['value'])
                    temp_fn = lambda t, v=_v: v
                    self.ctx_data[_k] = temp_fn
                    break
        if press_fn is None:
            for _k in ('PRESS', 'P'):
                _m = self.cfg.get('env_map', {}).get(_k)
                if _m and _m.get('type') != 'SAPHIR File':
                    _v = float(_m['value'])
                    press_fn = lambda t, v=_v: v
                    self.ctx_data[_k] = press_fn
                    break
        if temp_fn is None:
            print("[WARNING] No temperature source found — defaulting to 295 K. "
                  "Add T=CONST(295) to the EASY file or set TEMP in env_map.")
            temp_fn = lambda t: 295.0
            self.ctx_data['TEMP'] = temp_fn
        if press_fn is None:
            print("[WARNING] No pressure source found — defaulting to 1013.25 hPa. "
                  "Add P=CONST(1013) to the EASY file or set PRESS in env_map.")
            press_fn = lambda t: 1013.25
            self.ctx_data['PRESS'] = press_fn
        temp = temp_fn(t)
        press = press_fn(t)
        # Use the EASY/FACSIMILE DENSITY convention: M = P / (T * 1.379e-19)
        # where P is in hPa and the constant 1.379e-19 = kB in hPa·cm³/K.
        # This matches the EASY DENSITY=FUNCTION[(%1)/((%2)*1.379E-19)] macro
        # used in every MCM .incl file. Using the exact kB (1.380649e-23 J/K)
        # instead would introduce a 0.116% offset in M that propagates into
        # every M-dependent rate expression.
        return press / (temp * 1.379e-19)

    def _zero_implicit_enz_names(self, m_part):
        """FACSIMILE semantics for ENZ column names in elog mode.

        In EASY/FACSIMILE an ENZ column is reachable ONLY through INPUT(col); the
        column name itself never becomes a FACSIMILE variable.  A name that is used
        in an expression, is not defined in the EASY script (setting, species,
        FUNCTION) and only happens to match an ENZ column is therefore undeclared
        in FACSIMILE -> default declaration PARAM 0.  JUICE loads every ENZ column
        under its name, so without this step such a name silently reads the ENZ
        (e.g. a commented-out 'jhono = AMAX(JHONO_in, 0)' -> 'jhono' would read
        the ENZ column JHONO).  Replace those references by 0 and warn.
        Expressions of the form X = INPUT(col) keep their column reference.
        """
        enz_up = getattr(self, '_enz_providers_up', set())
        if not enz_up:
            return
        defined = ({k.upper() for k in m_part.parameters}
                   | {s.upper() for s in m_part.species}
                   | {f.upper() for f in m_part.functions}
                   # env_map: in elog mode only Fixed-Constant entries and the
                   # TEMP/PRESS binding define a name (idl_parser lists every
                   # INPUT() column there as 'SAPHIR File' -- informational only)
                   | {k.upper() for k, v in self.cfg.get('env_map', {}).items()
                      if v.get('type') != 'SAPHIR File' or k.upper() in ('TEMP', 'PRESS')})
        cand = enz_up - defined
        # bare 'time' = model time (FACSIMILE variable), never an undeclared ENZ name
        _time_is_model = 'TIME' not in defined
        cand = cand - {'TIME', _MODEL_TIME} if _time_is_model else cand - {_MODEL_TIME}
        if not cand and not _time_is_model:
            return
        inp = {e.name.upper() for e in m_part.s_entries
               if re.match(r'\s*INPUT\s*\(', str(e.definition), re.I)}
        _id = re.compile(r'(?<![\w.])([A-Za-z_]\w*)(?![\w(])(?!\s*\()')
        hits = {}
        time_users = set()

        def _fix(expr, who):
            if not expr:
                return expr
            def _rep(mo):
                u = mo.group(1).upper()
                if u == 'TIME' and _time_is_model:
                    time_users.add(who)
                    return _MODEL_TIME
                if u in cand:
                    hits.setdefault(u, set()).add(who)
                    return '0.0'
                return mo.group(0)
            return _id.sub(_rep, expr)

        for name in list(m_part.parameters):
            if name.upper() not in inp:
                m_part.parameters[name] = _fix(m_part.parameters[name], name)
        for e in m_part.s_entries:
            if e.name.upper() not in inp:
                e.definition = _fix(e.definition, e.name)
        for r in m_part.reactions:
            r.rate_expression = _fix(r.rate_expression,
                                     'k[' + '+'.join(r.reactants) + ']')
        for e in m_part.k_entries:
            e.definition = _fix(e.definition, 'k[' + e.name + ']')
        for nm, users in sorted(hits.items()):
            print(f"[WARNING] '{nm}' is not defined in the EASY script but is the name "
                  f"of an ENZ column (used by {', '.join(sorted(users)[:4])}). FACSIMILE "
                  f"reads ENZ columns only via INPUT({nm}) and declares '{nm}' as "
                  f"PARAM 0 -> set to 0 (define it, e.g. {nm} = INPUT({nm}), to use the ENZ)")
        self._implicit_enz_zeroed = hits
        if time_users:
            print(f"  [TIME] model time (s since the first ENZ line) used by "
                  f"{', '.join(sorted(time_users)[:6])}")

    def _parse_elog_cached(self, parser, elog_path):
        """parser.parse(elog_path), with the parser state of large elog files kept in ~/.juice/parse_cache.
        The key is a hash of the elog text (includes resolved), the parser sources and the Python version, so
        any change of the inputs or of the parser gives a new entry.  `parse_cache = false` (JSON) switches it off."""
        import juice.core.parse_cache as _pc        # the body of this method, moved to parse_cache.py (2026-11-15)
        _on = _as_bool(self.cfg.get('parse_cache', 'true'), True)
        return _pc.parse_cached(parser, elog_path, enabled=_on, source_file=__file__)   # key: the parser sources next to this file

    def _build_mechanism(self):
        # If a JUICE elog exists (generated by FR_GUI preprocessor), use it as the
        # single authoritative flat input — no separate mechanism files needed.
        # This matches FACSIMILE's preprocessor: everything inline, last wins.
        elog_path = self.cfg.get('elog_path', '')
        if elog_path and not os.path.isabs(elog_path):
            elog_path = os.path.join(self.root, elog_path)
        self._va_src = getattr(self, '_va_src', {})     # NAME → source text of its compiled expression
        if elog_path and os.path.isfile(elog_path):
            print(f"  [MECHANISM] Using JUICE elog: {os.path.basename(elog_path)}")
            parser = EasyParser(base_path=os.path.dirname(elog_path))
            self.mechanism = Mechanism()
            m_part = self._parse_elog_cached(parser, elog_path)
            self._zero_implicit_enz_names(m_part)
            self.mechanism.species.extend(m_part.species)
            self.mechanism.reactions.extend(m_part.reactions)
            self.mechanism.functions.update(m_part.functions)
            # Phase 1/2/3 structured entries — copy from parsed result
            self.mechanism.function_entries.extend(m_part.function_entries)
            self.mechanism.k_entries.extend(m_part.k_entries)
            self.mechanism.s_entries.extend(m_part.s_entries)
            for p_name, p_expr in m_part.parameters.items():
                p_clean = p_expr.replace('@', '**')
                p_clean = fortran_d_to_e(p_clean)
                p_clean = p_clean.strip()
                try:
                    self._va_src[p_name.upper()] = p_clean
                    self.var_assignments.append(
                        (p_name.upper(), compile(p_clean, '<string>', 'eval')))
                    # source text, used by the unresolved-name check to tell a missing
                    # FUNCTION (call) from an undeclared variable
                    self._param_src[p_name.upper()] = p_clean
                except Exception as e:
                    print(f"[WARNING] Could not compile parameter {p_name}: {e}")
            # Store INITIAL[] directives from elog — used instead of cfg['initials']
            self._elog_initial_conditions = m_part.initial_conditions

            # CONST override of ENZ-sourced variables: if the elog ends with e.g.
            # HV=CONST(0) or DIL=CONST(1) after HV=INPUT(hv), "last wins" means
            # the CONST value should override the ENZ input.  Detect this by checking
            # which physical env variables appear in m_part.parameters (now that
            # easy_parser no longer excludes them in elog mode), and update env_map
            # to "Fixed Constant" so ctx_data no longer overrides them.
            _phys_overridden = {}
            for p_name, p_expr in m_part.parameters.items():
                p_up = p_name.upper()
                if p_up in self.cfg.get('env_map', {}):
                    # Evaluate the expression to get the constant value
                    p_clean = p_expr.replace('@', '**')
                    p_clean = fortran_d_to_e(p_clean).strip()
                    try:
                        val = float(eval(compile(p_clean, '<s>', 'eval'), {}, {}))
                        _phys_overridden[p_up] = val
                        print(f"  [OVERRIDE] {p_up} = CONST({val}) overrides ENZ input")
                    except Exception:
                        pass  # expression depends on other vars — keep ENZ source
            if _phys_overridden:
                cfg_env = self.cfg.get('env_map', {})
                for name, val in _phys_overridden.items():
                    cfg_env[name] = {'type': 'Fixed Constant', 'value': str(val)}
                    # Also remove from ctx_data so ENZ interpolator is no longer used
                    for k in list(self.ctx_data.keys()):
                        if k.upper() == name:
                            import scipy.interpolate
                            self.ctx_data[k] = lambda t, _v=float(val): _v

            self._finalize_mechanism(parser)
            return

        # Legacy path: parse mechanism files individually (no elog available)
        cfg_chem = self.cfg.get('chemistry_folder', '')
        chem_path = cfg_chem if (cfg_chem and os.path.isdir(cfg_chem)) \
                    else os.path.join(self.root, "chemistry")
        toml_include = ''
        try:
            import tomllib as _tl
            _tp = os.path.join(_JUICE_ROOT, "settings.toml")
            with open(_tp, 'rb') as _fh:
                toml_include = _tl.load(_fh).get('paths', {}).get('include_dir', '')
        except Exception:
            pass
        parser = EasyParser(
            base_path=chem_path,
            include_dir=toml_include if (toml_include and os.path.isdir(toml_include)) else None)
        self.mechanism = Mechanism()
        self._mechanism_s_names = set()   # s_entry names from mechanism_files (for cs export)

        mech_files = list(self.cfg['mechanism_files'])

        for f_name in mech_files:
            # Each file may reside in chem_path or include_dir — EasyParser._find_file handles both
            f_path = f_name if os.path.isabs(f_name) else os.path.join(chem_path, f_name)
            if not os.path.exists(f_path):
                # Try absolute path stored by idl_parser (resolved at parse time)
                if os.path.isabs(f_name) and os.path.exists(f_name):
                    f_path = f_name
                else:
                    print(f"[WARNING] Mechanism file not found (skipped): {f_path}")
                    continue
            m_part = parser.parse(f_path)
            self.mechanism.species.extend(m_part.species)
            self.mechanism.reactions.extend(m_part.reactions)
            for _e in m_part.s_entries:
                if not getattr(_e, 'is_synthetic', False):
                    self._mechanism_s_names.add(_e.name.upper())

            # Only use uncommented parameters — the parser already filters invalid names
            for p_name, p_expr in m_part.parameters.items():
                p_clean = p_expr.replace('@', '**')
                p_clean = fortran_d_to_e(p_clean)
                p_clean = re.sub(r'J\((\d+)\)', r'J\1', p_clean)
                p_clean = p_clean.strip()
                try:
                    self.var_assignments.append((p_name.upper(), compile(p_clean, '<string>', 'eval')))
                except Exception as e:
                    print(f"[WARNING] Could not compile parameter {p_name}: {e}")
                    
        self._finalize_mechanism(parser)

    def _finalize_mechanism(self, parser):
        """Common post-processing after all mechanism files (or elog) have been parsed."""
        # Post-process all accumulated reactions using the fully-populated rates_map.
        # When files are parsed in sequence, a later SAPHIR override file may update
        # rates_map entries for reactions already materialised in an earlier .mech file.
        # Re-applying the final rates_map here ensures those overrides take effect.
        _canon_memo = {}      # id(reaction) -> key: the key is needed three times below (rates, -/->, dedup)

        def _rxn_canon(r):
            k = _canon_memo.get(id(r))
            if k is None:
                reac_str = '+'.join(str(x) for x in r.reactants)
                prod_str  = '+'.join(str(x) for x in r.products)
                k = _canon_memo[id(r)] = EasyParser._canon_rxn_key(reac_str, prod_str)
            return k

        for rxn in self.mechanism.reactions:
            # rates_map is keyed exclusively on canonical form — single lookup.
            canon_key = _rxn_canon(rxn)
            final_rate = parser.rates_map.get(canon_key)
            if final_rate is None:
                # FACSIMILE rate-inheritance: bare reaction with no explicit rate
                # inherits the -/->-disabled rate for the same reactant pair.
                reac_key = frozenset(r.upper() for r in rxn.reactants)
                final_rate = parser._reactant_fallback_rates.get(reac_key)
            if final_rate is not None:
                rxn.rate_expression = final_rate

        # Remove reactions disabled by -/-> across all parsed files.
        # These are typically FACSIMILE override lines that replace an MCM reaction
        # with a SAPHIR-specific version (e.g. NO3+hv→NO2+O disabled, replaced by
        # NO3+hv→NO2+O3).  The parser may have materialised the original reaction in
        # an earlier file before encountering the -/-> in a later include file.
        if parser.disabled_rxn_keys:
            before_d = len(self.mechanism.reactions)
            self.mechanism.reactions = [
                r for r in self.mechanism.reactions
                if _rxn_canon(r) not in parser.disabled_rxn_keys
            ]
            removed_d = before_d - len(self.mechanism.reactions)
            if removed_d:
                print(f"  ... Removed {removed_d} reaction(s) disabled by -/-> notation")

        # Deduplicate reactions by canon key: when the same reaction (same reactants+
        # products) appears in multiple files (e.g. MCM phot.mech AND saphir override),
        # keep only the LAST occurrence so the later SAPHIR file's version wins.
        # This mirrors the single-file _rxn_map deduplication in EasyParser.parse().
        seen_canon = {}
        for i, rxn in enumerate(self.mechanism.reactions):
            seen_canon[_rxn_canon(rxn)] = i          # last index wins
        dedup_indices = set(seen_canon.values())
        before_dd = len(self.mechanism.reactions)
        self.mechanism.reactions = [
            r for i, r in enumerate(self.mechanism.reactions)
            if i in dedup_indices
        ]
        removed_dd = before_dd - len(self.mechanism.reactions)
        if removed_dd:
            print(f"  ... Deduplicated {removed_dd} reaction(s) (multi-file overrides)")

        # Apply blocked_parameters: explicit suppression from GUI Chemistry Overview tab
        blocked_params = {p.upper() for p in self.cfg.get('blocked_parameters', [])}
        if blocked_params:
            before = len(self.var_assignments)
            self.var_assignments = [(n, c) for n, c in self.var_assignments if n not in blocked_params]
            removed = before - len(self.var_assignments)
            if removed:
                print(f"  ... Blocked {removed} parameter(s): {', '.join(sorted(blocked_params))}")

        for j_target, j_expr in self.cfg.get('j_scalings', {}).items():
            j_clean = j_expr.upper().replace('@', '**')
            try: self.var_assignments.append((j_target.upper(), compile(j_clean, '<string>', 'eval')))
            except: pass

        # Detect whether the imported mechanism contains explicit per-species
        # dilution reactions ([SPECIES + DIL → ]). If so, the analytical
        # dilution path must be skipped to avoid double-counting (the explicit
        # reactions and the analytical decay use the same DILUTE rate).
        self._has_explicit_dil = any(
            any(r.strip().upper().split('*')[-1].strip() == 'DIL' for r in rxn.reactants)
            for rxn in self.mechanism.reactions
        )
        if self._has_explicit_dil:
            print(f"  [Dilution] Detected explicit +DIL reactions in mechanism — "
                  f"analytical dilution disabled to avoid double-counting")

        # IDL-mode computed parameters (FLOW, DILUTE, DIL, SZ, H2O, …) — evaluated
        # each ODE step. Prepended so chemistry-file parameters (e.g. COSX =
        # COS(SZ * 0.0174533) in j_clear_sky.incl) see the master-easy scenario
        # values. If SZ/COSX are evaluated AFTER the J-values that reference them,
        # the Js see stale zero values (Bug 5, April 2026).
        # Precondition (handled in idl_parser): source_consts that duplicate
        # env_map keys are NOT promoted here — their formulas may reference ENZ
        # column aliases that aren't in ctx and would silently zero the value.
        _using_elog = bool(self.cfg.get('elog_path', ''))

        # Prepend idl_parameters to var_assignments.
        # In elog mode these come from the EASY script (parsed via elog by idl_parser)
        # and set physical variables (H2O, COSX, T, P, etc.) early in var_assignments
        # so that dependent parameters (KMT06 uses H2O, J-values use COSX) see
        # correct values in the first evaluation pass.
        # idl_parameters come from the JSON (written by idl_parser) and may contain
        # unexpanded FUNCTION calls like COMPRC(...).  Apply expand_macros here using
        # the parser's function table so the JSON path gets the same inline-expansion
        # as the elog path.
        from juice.core.easy_parser import expand_macros as _expand_macros
        _idl_params = list(self.cfg.get('idl_parameters', {}).items())
        # idl_parameters are computed values (e.g. H2O = 1e-2*M*H2O_IN) that must
        # override raw ENZ-sourced values even when the name is in env_map/active_s.
        _idl_params_upper = {k.upper() for k, _ in _idl_params}
        self._idl_params_upper = _idl_params_upper   # expose for _solve / _export_results
        for p_name, p_expr in reversed(_idl_params):
            p_clean = p_expr.upper().replace('@', '**')
            p_clean = fortran_d_to_e(p_clean)
            p_clean = _expand_macros(p_clean, parser.functions)   # expand COMPRC, PHTFKT, …
            p_clean = p_clean.replace('@', '**')   # re-apply: macro bodies may reintroduce @
            p_clean = fortran_d_to_e(p_clean)   # re-apply D→E
            p_clean = p_clean.strip()
            try:
                self._va_src[p_name.upper()] = p_clean
                self.var_assignments.insert(0, (p_name.upper(), compile(p_clean, '<string>', 'eval')))
            except Exception as e:
                print(f"[WARNING] Could not compile IDL parameter {p_name}: {e}")

        all_species = set(self.mechanism.species)
        for b in self.cfg.get('burst_injections', []):
            if b.get('target'): all_species.add(b['target'].upper())
        for s in self.cfg.get('continuous_sources', []):
            if s.get('target'): all_species.add(s['target'].upper())

        if _using_elog and hasattr(self, '_elog_initial_conditions'):
            # Species named in INITIAL[X] are ODE species even if not in the mechanism
            # (e.g. H2O defined via INITIAL[H2O] instead of as a parameter formula).
            for spec in self._elog_initial_conditions.keys():
                if spec != '*':
                    all_species.add(spec.upper())
        elif not _using_elog:
            for spec in self.cfg.get('initials', {}).keys():
                all_species.add(spec.upper())

            for r in self.cfg.get('custom_reactions', []):
                if not r.get('rate'): continue
                reacts_str = r.get('reactants', '') or ''
                prods_str  = r.get('products',  '') or ''
                parts = re.split(r'\s*\+\s*|\s*->\s*|\s*=\s*', reacts_str + " + " + prods_str)
                for p in parts:
                    clean_p = p.strip().upper()
                    clean_p = re.sub(r'^[\d\.]+\s*\*\s*', '', clean_p)
                    if clean_p and not clean_p[0].isdigit(): all_species.add(clean_p)
                reactants = [x.strip().upper() for x in reacts_str.split('+') if x.strip()]
                products  = [x.strip().upper() for x in prods_str.split('+')  if x.strip()]
                self.mechanism.reactions.append(Reaction(reactants, products, r['rate']))

            mapped_up_set = {k.upper() for k in self.cfg.get('env_map', {})}
            for r in self.cfg.get('chamber_source_reactions', []):
                if not r.get('products') or not r.get('rate'): continue
                reacts_str = r.get('reactants', '')
                reactants = [x.strip().upper() for x in reacts_str.split('+') if x.strip()] if reacts_str.strip() else []
                products = [x.strip().upper() for x in r['products'].split('+') if x.strip()]
                for s in reactants:
                    clean_s = re.sub(r'^[\d\.]+\s*\*\s*', '', s.strip())
                    if clean_s and not clean_s[0].isdigit() and clean_s not in mapped_up_set and clean_s not in self.ctx_data:
                        all_species.add(clean_s)
                for s in products:
                    clean_s = re.sub(r'^[\d\.]+\s*\*\s*', '', s.strip())
                    if clean_s and not clean_s[0].isdigit(): all_species.add(clean_s)
                self.mechanism.reactions.append(Reaction(reactants, products, r['rate']))

            for r in self.cfg.get('injection_reactions', []):
                if not r.get('products') or not r.get('rate'): continue
                reacts_str = r.get('reactants', '')
                reactants = [x.strip().upper() for x in reacts_str.split('+') if x.strip()] if reacts_str.strip() else []
                products = [x.strip().upper() for x in r['products'].split('+') if x.strip()]
                for s in reactants:
                    clean_s = re.sub(r'^[\d\.]+\s*\*\s*', '', s.strip())
                    if clean_s and not clean_s[0].isdigit() and clean_s not in self.ctx_data:
                        all_species.add(clean_s)
                for s in products:
                    clean_s = re.sub(r'^[\d\.]+\s*\*\s*', '', s.strip())
                    if clean_s and not clean_s[0].isdigit(): all_species.add(clean_s)
                self.mechanism.reactions.append(Reaction(reactants, products, r['rate']))

            for r in self.cfg.get('idl_dilution_reactions', []):
                if not r.get('reactants') or not r.get('rate'): continue
                reacts_str = r['reactants']
                reactants  = [x.strip().upper() for x in reacts_str.split('+') if x.strip()]
                prods_str  = r.get('products', '')
                products   = [x.strip().upper() for x in prods_str.split('+') if x.strip()] if prods_str.strip() else []
                for s in reactants:
                    clean_s = re.sub(r'^[\d\.]+\s*\*\s*', '', s)
                    if clean_s and not clean_s[0].isdigit() and clean_s not in self.ctx_data:
                        all_species.add(clean_s)
                for s in products:
                    clean_s = re.sub(r'^[\d\.]+\s*\*\s*', '', s)
                    if clean_s and not clean_s[0].isdigit(): all_species.add(clean_s)
                self.mechanism.reactions.append(Reaction(reactants, products, r['rate']))
            n_dil = len(self.cfg.get('idl_dilution_reactions', []))
            if n_dil:
                print(f"  [IDL Dilution] Added {n_dil} per-species dilution reaction(s) from EASY file")

        # --- TwoReaction injections: virtual intermediate species + first-order decay reactions ---
        # Each TwoReaction burst gets three internal species:
        #   _INJ1_<uid>  — fast buffer tank  (fraction fast_frac of total)
        #   _INJ2_<uid>  — slow buffer tank  (fraction 1-fast_frac)
        #   _INJA_<uid>  — delivery pool     → TARGET  at k_delivery
        # The source term (filling the tanks during the valve-open window) is
        # applied in _solve() as a burst_eval entry, NOT as a reaction.
        self._tr_specs = {}  # burst_idx → {'uid', 'sp1', 'sp2', 'spa', 'fast_frac'}
        for b_idx, b in enumerate(self.cfg.get('burst_injections', [])):
            if b.get('profile', 'Gaussian') != 'TwoReaction':
                continue
            # IDL bursts are informational summaries — the actual delivery is
            # handled by the [QSIG]→TARGET injection_reactions chain. Skipping
            # avoids double-injection.
            if b.get('source') == 'IDL':
                continue
            if not b.get('target') or not b.get('ppb') or b['ppb'] == '':
                continue
            raw_uid = re.sub(r'[^A-Z0-9]', '_', b.get('name', f'INJ{b_idx}').upper())[:12].rstrip('_') or f'INJ{b_idx}'
            uid, suffix = raw_uid, 0
            while any(v['uid'] == uid for v in self._tr_specs.values()):
                suffix += 1; uid = f"{raw_uid[:10]}_{suffix}"
            sp1 = f'_INJ1_{uid}'
            sp2 = f'_INJ2_{uid}'
            spa = f'_INJA_{uid}'
            target_up = b['target'].upper()
            all_species.update([sp1, sp2, spa])
            try:
                k_fast     = float(eval(str(b.get('k_fast',     '0.01667'))))
                k_slow     = float(eval(str(b.get('k_slow',     '0.000556'))))
                k_delivery = float(eval(str(b.get('k_delivery', '0.01667'))))
                fast_frac  = float(eval(str(b.get('fast_frac',  '0.9'))))
            except Exception:
                k_fast, k_slow, k_delivery, fast_frac = 1/60.0, 1/1800.0, 1/60.0, 0.9
            self.mechanism.reactions.append(Reaction([sp1], [spa],       str(k_fast)))
            self.mechanism.reactions.append(Reaction([sp2], [spa],       str(k_slow)))
            self.mechanism.reactions.append(Reaction([spa], [target_up], str(k_delivery)))
            byp_t = b.get('byproduct_target', '').strip().upper()
            byp_f = 0.0
            if b.get('byproduct_frac'):
                try: byp_f = float(eval(str(b['byproduct_frac'])))
                except: pass
            if byp_t and byp_f > 0.0:
                all_species.add(byp_t)
                self.mechanism.reactions.append(Reaction([spa], [byp_t], str(k_delivery * byp_f)))
            self._tr_specs[b_idx] = {'uid': uid, 'sp1': sp1, 'sp2': sp2, 'spa': spa, 'fast_frac': fast_frac}
            print(f"  [TwoReaction] '{b.get('name')}' -> {sp1}/{sp2}/{spa} -> {target_up} "
                  f"(k_fast={k_fast:.4g}  k_slow={k_slow:.4g}  k_del={k_delivery:.4g}  "
                  f"f_fast={fast_frac:.2f})")

        # --- BUG FIX: Only purge explicitly mapped GUI variables, leave O3 alone! ---
        for mapped_key in self.cfg['env_map'].keys():
            all_species.discard(mapped_key.upper())
        for bg in ['RH', 'O2', 'N2', 'M']:
            all_species.discard(bg)

        # --- PSS species: O1D lifetime ~1 ns, far below ODE atol=1e4.
        # Remove from ODE state; compute analytically in ctx so reactions using
        # O1D as a reactant (e.g. O1D+H2O→2OH) see the correct PSS concentration.
        self._pss_species = set()

        # Determine which "auto" behaviours are needed because the EASY script
        # did not define the quantity explicitly.
        _idl_params  = set(self.cfg.get('idl_parameters', {}).keys())
        _env_map     = self.cfg.get('env_map', {})
        _j_scalings  = set(self.cfg.get('j_scalings', {}).keys())

        # H2O must be defined in the EASY script (CONST, INPUT, or formula).
        # No automatic unit conversion — if ENZ stores H2O in %, the EASY script
        # must convert explicitly (e.g. H2O = CONST(INPUT(h2o)/100 * M)).
        self._h2o_from_env_map = False   # no longer used for conversion
        self._h2o_from_easy    = 'H2O' in _env_map or 'H2O' in _idl_params

        self._autolink_notes = []
        if not self._h2o_from_easy:
            self._autolink_notes.append(
                "H2O auto-balancer was active: H2O is not defined in the EASY script — "
                "it was computed from RH (ENZ) at every ODE step. "
                "Add 'H2O = ...' to the EASY script to make the run fully self-contained.")
        if 'O1D' in all_species:
            all_species.discard('O1D')
            self._pss_species.add('O1D')
            # Dynamic PSS: pre-identify which reactions produce and consume O1D.
            # This works regardless of how the photolysis reaction is written
            # (O3+HV→O1D, O3→O1D, etc.) and uses the actual EASY-script rate.
            self._o1d_prod_rxns = []   # reactions that have O1D as a product
            self._o1d_loss_rxns = []   # reactions that consume O1D
            print("  [PSS] O1D removed from ODE — PSS computed dynamically from mechanism reactions")


        # --- O atom: kept in ODE (not PSS) ---
        # FACSIMILE also integrates O in the ODE.  Both models share the same
        # numerical treatment (O << atol=1e4, so both are inaccurate by the same
        # amount).  Switching JUICE to PSS while FACSIMILE stays in ODE would
        # cause systematic O3 disagreement (~20%) because FACSIMILE's elevated
        # numerical O drives faster O→O3 conversion.  The 16× O discrepancy in
        # the comparison reflects a shared numerical artefact, not a chemistry bug.

        self.mechanism.species = sorted(list(all_species))

        # Apply reaction exclusions / rate overrides defined in the scenario JSON
        excluded_rxns = self.cfg.get('excluded_reactions', [])
        if excluded_rxns:
            def _canon(species_list):
                result = set()
                for s in species_list:
                    name = s.split('*')[-1].strip().upper()
                    if name and not name.replace('.', '').isdigit():
                        result.add(name)
                return frozenset(result)

            exclude_keys = set()
            rate_overrides = []  # list of (r_canon, p_canon, new_rate_str)
            for e in excluded_rxns:
                r_canon = _canon([t.strip() for t in e['reactants'].split('+') if t.strip()])
                p_canon = _canon([t.strip() for t in e['products'].split('+') if t.strip()])
                if e.get('action', 'Remove') == 'Modify Rate' and e.get('rate', '').strip():
                    rate_overrides.append((r_canon, p_canon, e['rate'].strip()))
                else:
                    exclude_keys.add((r_canon, p_canon))

            before = len(self.mechanism.reactions)
            self.mechanism.reactions = [
                rxn for rxn in self.mechanism.reactions
                if (_canon(rxn.reactants), _canon(rxn.products)) not in exclude_keys
            ]
            removed = before - len(self.mechanism.reactions)
            if removed:
                print(f"  ... Excluded {removed} reaction(s) per scenario config.")

            # Patch rate expressions — safe_expr is compiled afterwards so this takes effect
            modified = 0
            for rxn in self.mechanism.reactions:
                rxn_key = (_canon(rxn.reactants), _canon(rxn.products))
                for r_canon, p_canon, new_rate in rate_overrides:
                    if rxn_key == (r_canon, p_canon):
                        rxn.rate_expression = new_rate
                        modified += 1
            if modified:
                print(f"  ... Modified rate for {modified} reaction(s) per scenario config.")

        # ── VALIDATION: no unresolved function names in var_assignments ──────────────
        # If expand_macros in easy_parser failed to inline-expand a FUNCTION call
        # (e.g. COMPRC, KMT01, PHTFKT), its name would appear as a co_name in the
        # compiled expression and evaluate to SafeDict(0.0) at runtime — silently
        # wrong.  Catch this here and STOP so the user can fix the EASY script.
        _va_names    = {n.upper() for n, _ in self.var_assignments}
        _sp_names    = {s.upper() for s in all_species}
        _env_names   = {k.upper() for k in self.cfg.get('env_map', {}).keys()}
        _ctx_names   = {k.upper() for k in getattr(self, 'ctx_data', {}).keys()}
        _math_names  = {'AMAX', 'AMIN', 'EXP', 'LOG', 'LOG10', 'SQRT', 'ABS',
                        'COS', 'SIN', 'TAN', 'NP', 'MAX', 'MIN', 'TRUE', 'FALSE',
                        'NONE', 'INT', 'FLOAT', 'STR', 'ROUND', 'POW',
                        # numpy attributes accessed via np.xxx (show up in co_names)
                        'MAXIMUM', 'MINIMUM', 'WHERE', 'POWER', 'INTERP',
                        'NANMAX', 'NANMIN', 'ISNAN', 'ISINF', 'ZEROS', 'ONES',
                        'FULL', 'ARRAY', 'ASARRAY', 'RAVEL', 'RADIANS',
                        'CONCATENATE', 'LINSPACE', 'ARANGE'}
        # Standard EASY/atmospheric variables that are always available in ctx
        # (T, M via get_M; HV, JNO2 from ENZ; COSX via var_assignments or SNZ).
        # RESERVED in easy_parser so they don't appear in m_part.parameters, but
        # they ARE correctly set in ctx at runtime — not a validation problem.
        _phys_names  = {'M', 'T', 'TEMP', 'P', 'PRESS', 'N2', 'O2', 'H2O',
                        'HV', 'RH', 'DIL', 'DILUTE', 'FLOW', 'SZ', 'SZA',
                        'COSX', 'JNO2', 'LNO2', 'MNO2', 'NNO2', 'JSCALE',
                        'JO3', 'JNO3', 'JNO2_1', 'DENSITY'}
        _pss_names   = {s.upper() for s in getattr(self, '_pss_species', set())}
        _known = (_va_names | _sp_names | _env_names | _ctx_names | _math_names | _phys_names
                  | _pss_names)
        _unresolved = []
        _va_src = getattr(self, '_va_src', {})
        _added_species = {}
        for va_name, code in self.var_assignments:
            for co_name in code.co_names:
                co_up = co_name.upper()
                if co_up in _known or co_up.startswith('_') or co_up in _added_species:
                    continue
                src = _va_src.get(va_name.upper(), '')
                if src and not re.search(rf'\b{re.escape(co_name)}\s*\(', src, re.I):
                    # A plain name, not a call: FACSIMILE takes any such name in an expression as
                    # a variable (a species with no reactions, holding INITIAL[*]).  Do the same,
                    # so a sum such as RO2 that names a species the mechanism does not have (a
                    # truncated include: 'COHM2CO' for COHM2CO3) runs as it did in FACSIMILE.
                    _added_species[co_up] = va_name
                    continue
                _unresolved.append((va_name, co_name))
        if _added_species:
            for co_up, va_name in _added_species.items():
                print(f"  [WARNING] '{co_up}' in {va_name} is in no reaction: kept as a species without "
                      f"chemistry, as FACSIMILE does (a misspelt species in the include file?)")
            self.mechanism.species = sorted(set(self.mechanism.species) | set(_added_species))
            all_species.update(_added_species)
        # The loop above checks the parameters only.  A name in a reaction's rate that the run does not define reads
        # as 0 at run time and switches the reaction off without a word (a misspelt species or setting in a rate
        # line).  Said here since 25 Nov 2026; the value stays 0, so results do not change.
        _rate_unknown = {}
        for _rx in self.mechanism.reactions:
            _rs = str(getattr(_rx, 'rate_expression', '') or '')
            try:
                _rcode = compile(fortran_d_to_e(re.sub(r'J\((\d+)\)', r'J\1', _rs.upper().replace('@', '**'))),
                                 '<rate>', 'eval')
            except Exception:
                continue
            for _n in _rcode.co_names:
                _nu = _n.upper()
                if not (_nu in _known or _nu.startswith('_') or _nu in _added_species):
                    _rate_unknown.setdefault(_nu, (_rx, _rs))
        for _nu, (_rx, _rs) in list(_rate_unknown.items())[:20]:
            _lbl = ' + '.join(_rx.reactants) + ' --> ' + ' + '.join(_rx.products)
            print(f"  [WARNING] '{_nu}' in the rate of {_lbl} ({_rs[:80]}) is defined nowhere: it reads as 0, so this "
                  f"reaction does not run (a misspelt name?)")
        if len(_rate_unknown) > 20:
            print(f"  [WARNING] ... and {len(_rate_unknown) - 20} more undefined names in reaction rates")
        if _unresolved:
            lines = '\n'.join(f"  {va} uses '{co}'" for va, co in _unresolved[:10])
            raise RuntimeError(
                f"Unresolved name(s) in compiled EASY parameters — "
                f"expand_macros may have missed a FUNCTION definition:\n{lines}\n"
                f"Fix: ensure the FUNCTION is defined in the EASY script before "
                f"it is used, or add it to the elog.")

        # ── Auto-register INPUT alias variables ──────────────────────────────────
        # Any var_assignment whose compiled expression has exactly ONE co_name and
        # that co_name is a raw ENZ column (present in _enz_providers_up) is an
        # INPUT alias — it just reads a raw ENZ column under a different name.
        # Examples:  H2O_IN = H2O,  T_IN = T,  HV_IN = HV,  FLOW = DILUTE
        # These must be frozen in the 3-pass evaluation loop so that downstream
        # formulas (DILUTE = f(FLOW), H2O = 1e-2*M*H2O_IN) always see the raw
        # ENZ value, not a value that was computed in a previous pass.
        _enz_up = getattr(self, '_enz_providers_up', set())
        for vn, ce in self.var_assignments:
            co = set(getattr(ce, 'co_names', []))
            if len(co) == 1:
                src = next(iter(co))
                if (src in _enz_up and vn not in self._ctx_data_protected
                        and not getattr(ce, 'co_consts', ())):
                    # Pure INPUT alias: vn = src (no constants, no operations).
                    # Formulas like OH = 3e6*HV have co_consts=(3e6,) → not an alias.
                    if vn not in self.ctx_data:
                        self.ctx_data[vn] = self.ctx_data[src]
                    self._ctx_data_protected.add(vn)

        # ── Phase 3: build k/s/c/enz/function vectors ────────────────────────
        # These run alongside the existing var_assignments for now.
        # Phase 3 wires them into the ODE loops; Phase 4 removes the old code.
        if self.cfg.get('elog_path'):
            from juice.core.mechanism import SEntry, EnzEntry
            from juice.core.evaluator import update_enz_vec as _uenz, update_s_vec as _us
            # enz_vec: one entry per raw ENZ column (original case)
            self._enz_vec = [EnzEntry(name=col) for col in self._enz_providers_up
                             if col.lower() in {h.lower() for h in
                                                getattr(self, '_enz_providers_up', set())}]
            # rebuild properly from ctx_data keys that are ENZ providers
            _prov_names = [k for k in self.ctx_data          # list, not set: the same order in every run
                           if k.upper() in self._enz_providers_up]
            self._enz_vec = [EnzEntry(name=n) for n in _prov_names]
            # Store the providers dict for update_enz_vec
            self._enz_providers = {n: self.ctx_data[n] for n in _prov_names}

            # s_vec: all entries from mech.s_entries (populated by easy_parser)
            self._s_vec = [SEntry(name=e.name, definition=e.definition,
                                  is_synthetic=getattr(e, 'is_synthetic', False))
                           for e in self.mechanism.s_entries]

            # function_entries from mechanism
            self._function_entries = list(self.mechanism.function_entries)

            # Pre-compute evaluation order once (avoid topological_sort at every ODE call)
            from juice.core.evaluator import topological_sort as _tsort, precompile_s_vec as _pcs
            self._s_vec_ordered = _tsort(self._s_vec, self._function_entries)
            _pcs(self._s_vec_ordered, self._function_entries)  # pre-compile code objects

            # Build a single precompiled batch function for s_vec evaluation.
            # Replaces N eval() calls in update_s_vec with one Python function call.
            # Same principle as _compute_rates for reaction rates.
            _svec_fn_lines = ["def _eval_s_vec_batch(_ctx):"]
            _svec_fn_lines.append("    _c = _ctx  # shorthand")
            for _e in self._s_vec_ordered:
                _n = _e.name
                if getattr(_e, '_input_col', None) is not None:
                    _col = _e._input_col
                    _svec_fn_lines.append(
                        f"    {_n} = _c.get('{_col}', _c.get('{_col.lower()}', 0.0)); _c['{_n}'] = {_n}")
                elif getattr(_e, '_expr_str', None) is not None:
                    _svec_fn_lines.append(
                        f"    try:\n"
                        f"        {_n} = float({_e._expr_str}); _c['{_n}'] = {_n}\n"
                        f"    except: pass")
            if len(_svec_fn_lines) == 2:
                _svec_fn_lines.append("    pass")
            _svec_src = "\n".join(_svec_fn_lines)
            _svec_ns = {
                '__builtins__': {'abs': abs, 'max': max, 'min': min,
                                 'float': float, 'int': int},
                'exp': np.exp, 'EXP': np.exp, 'log': np.log, 'LOG': np.log,
                'log10': np.log10, 'LOG10': np.log10,
                'cos': np.cos, 'sin': np.sin, 'sqrt': np.sqrt, 'SQRT': np.sqrt,
                'np': np,
            }
            try:
                exec(_svec_src, _svec_ns)
                self._eval_s_vec_batch = _svec_ns['_eval_s_vec_batch']
            except Exception as _exc:
                self._eval_s_vec_batch = None

            # ── @njit version of the s_vec batch (array-based, no dict) ──────
            # Build index map: name → position in a float64 vals array.
            # vals[0..N_enz-1] = ENZ column values (filled by caller before call).
            # vals[N_enz..]    = s_vec computed values (written by @njit).
            self._eval_s_vec_njit = None
            self._svec_enz_names  = []   # ENZ column names in vals order
            self._svec_s_names    = []   # s_vec output names in vals order
            # Only the continuous mode (perstep_snap = false) calls this function; in the per-row modes its
            # preparation is skipped (it cost ~55 s of regex work on a GECKO-A mechanism for nothing).
            _nj_needed = not _as_bool(self.cfg.get('perstep_snap', False))
            if not _nj_needed:
                _nj_label = "batch only (compiled form not needed in per-row mode)"
            elif _NUMBA_AVAILABLE and self._eval_s_vec_batch is not None:
                import re as _re2
                _MATH_WORDS = {'EXP','LOG','LOG10','SQRT','SIN','COS','TAN','ABS',
                               'AMAX','AMIN','MAX','MIN','NP','FLOAT','INT'}
                _enz_names_ord = [_e.name.upper() for _e in self._enz_vec]
                _svec_names_ord = []
                _seen_n = set(_enz_names_ord)
                for _e in self._s_vec_ordered:
                    nm = _e.name.upper()
                    if nm not in _seen_n:
                        _svec_names_ord.append(nm)
                        _seen_n.add(nm)
                _all_names = _enz_names_ord + _svec_names_ord
                _n2i = {nm: i for i, nm in enumerate(_all_names)}
                _N_enz = len(_enz_names_ord)
                self._svec_enz_names = _enz_names_ord
                self._svec_s_names   = _svec_names_ord
                self._svec_n2i       = _n2i
                self._svec_N_enz     = _N_enz

                def _replace_vars(expr_s):
                    out = expr_s
                    for _nm, _idx in sorted(_n2i.items(), key=lambda x: -len(x[0])):
                        if _nm in _MATH_WORDS: continue
                        out = _re2.sub(rf'\b{_re2.escape(_nm)}\b',
                                       f'_v[{_idx}]', out)
                    return out

                _nj_lines = ["def _s_vec_njit_fn(_v):"]
                _nj_lines.append("    import math as _m")
                for _e in self._s_vec_ordered:
                    _nm  = _e.name.upper()
                    _idx = _n2i.get(_nm, -1)
                    if _idx < 0: continue
                    _ic  = getattr(_e, '_input_col', None)
                    _es  = getattr(_e, '_expr_str', None)
                    if _ic is not None:
                        _col_idx = _n2i.get(_ic.upper(), -1)
                        if _col_idx >= 0:
                            _nj_lines.append(f"    _v[{_idx}] = _v[{_col_idx}]")
                    elif _es is not None:
                        _expr_r = _replace_vars(_es)
                        _expr_r = _re2.sub(r'\bEXP\b',   '_m.exp',   _expr_r)
                        _expr_r = _re2.sub(r'\bLOG10\b', '_m.log10', _expr_r)
                        _expr_r = _re2.sub(r'\bLOG\b',   '_m.log',   _expr_r)
                        _expr_r = _re2.sub(r'\bSQRT\b',  '_m.sqrt',  _expr_r)
                        _expr_r = _re2.sub(r'\bCOS\b',   '_m.cos',   _expr_r)
                        _expr_r = _re2.sub(r'\bSIN\b',   '_m.sin',   _expr_r)
                        _expr_r = _re2.sub(r'\bAMAX\b\s*\(', 'max(', _expr_r)
                        _expr_r = _re2.sub(r'\bAMIN\b\s*\(', 'min(', _expr_r)
                        _nj_lines.append(
                            f"    try: _v[{_idx}] = float({_expr_r})\n    except: pass")
                if len(_nj_lines) == 2: _nj_lines.append("    pass")
                _nj_src = "\n".join(_nj_lines)
                _nj_ns = {'__builtins__': {'abs': abs, 'max': max, 'min': min,
                                           'float': float, 'int': int}}
                try:
                    exec(_nj_src, _nj_ns)
                    _py_fn = _nj_ns['_s_vec_njit_fn']
                    self._eval_s_vec_njit = _numba.njit(cache=True)(_py_fn)
                    # Warm up JIT with a dummy call
                    _dummy = np.zeros(len(_all_names), dtype=np.float64)
                    self._eval_s_vec_njit(_dummy)
                    _nj_label = "njit+batch"
                except Exception as _exc2:
                    self._eval_s_vec_njit = None
                    _nj_label = f"batch only (njit failed: {_exc2})"
            else:
                _nj_label = "batch only (numba unavailable)"

            _batch_ok = "OK" if self._eval_s_vec_batch else "FAILED"
            print(f"  [Phase3] enz_vec: {len(self._enz_vec)}  "
                  f"s_vec: {len(self._s_vec)}  "
                  f"function_entries: {len(self._function_entries)}  "
                  f"(batch={_batch_ok}, {_nj_label})")
        else:
            self._enz_vec = []
            self._s_vec = []
            self._function_entries = []

        self._add_artifacts()

    def _add_artifacts(self):
        # When loading from an EASY/ELOG file, all chamber chemistry (Y+OH,
        # HONO wall source, HCHO source, …) must be defined in the EASY script
        # itself.  Adding extra reactions here would silently override or
        # duplicate what the EASY script specifies.  If a reaction is missing,
        # fix the EASY script — not JUICE.
        if self.cfg.get('elog_path'):
            return   # EASY/ELOG mode: no artifact backdoors

        if not self.cfg.get('artifacts') or not self.cfg['artifacts'].get('active', False):
            return
        if self.cfg['artifacts']['active']:
            scale = eval(str(self.cfg['artifacts']['scale']))
            if self.cfg['artifacts'].get('hono_active', True):
                self.mechanism.reactions.append(Reaction([], ["HONO"], f"({self.cfg['artifacts']['hono_eqn']}) * {scale}"))
            if self.cfg['artifacts'].get('hcho_active', True):
                self.mechanism.reactions.append(Reaction([], ["HCHO"], f"{self.cfg['artifacts']['hcho_eqn']}"))
            if self.cfg['artifacts'].get('y_active', True):
                y_rate = f"({self.cfg['artifacts']['y_eqn']}) * 1e-9 * M * 2.4e-13"
                self.mechanism.reactions.append(Reaction(['OH'], ["HO2"], y_rate))
            if self.cfg['artifacts'].get('wall_active', True):
                self.mechanism.reactions.append(Reaction([], ["HONO"], str(self.cfg['artifacts']['dark_hono'])))

    def _solve(self):
        self.solver = MechanismSolver(self.mechanism, self.cfg['env_map'])
        y0 = np.zeros(self.solver.num_species)
        # Species held to a measurement (idl_parser 'held_species': X = CONST(<expression of an
        # INPUT>)).  Only ODE species count; the value is set from the settings snapshot at the
        # start of every ENZ row and kept constant within the row, as FACSIMILE does for a
        # species that is also a parameter.  {species index: (name, compiled expression)}
        self._held = {}
        self._held_text = {}            # species index -> the expression as written (messages)
        self._held_reported = False     # the first values are printed once
        self._held_log = {}             # model time of a settings snapshot -> held values used from then on
        _upper_idx = {s.upper(): i for s, i in self.solver.species_to_idx.items()}
        for _hn, _hx in (self.cfg.get('held_species') or {}).items():
            if _hn.upper() in _upper_idx:
                self._held[_upper_idx[_hn.upper()]] = (self.solver.species[_upper_idx[_hn.upper()]],
                                                       compile(str(_hx), '<held>', 'eval'))
                self._held_text[_upper_idx[_hn.upper()]] = str(_hx)
        if self._held:
            print(f"  [HELD] {len(self._held)} species held to the ENZ: "
                  + ", ".join(n for n, _c in self._held.values()))

        saphir_base_date = pd.Timestamp("2000-01-01 00:00:00")

        M0 = self.get_M(self.t_span[0])
        _temp_fn = self.ctx_data.get('TEMP') or self.ctx_data.get('T')
        T0 = float(_temp_fn(self.t_span[0])) if _temp_fn else 298.15

        _using_elog = bool(self.cfg.get('elog_path', ''))
        if _using_elog and hasattr(self, '_elog_initial_conditions'):
            # Evaluate INITIAL[spec] = CONST(expr) directly from elog parse.
            # Expressions are already in molec/cm³ (e.g. M*1e-9*10 = 10 ppb).
            _elog_ctx = {'M': M0, 'T': T0, 'EXP': np.exp, 'LOG': np.log,
                         'LOG10': np.log10, 'SQRT': np.sqrt}
            elog_ics = self._elog_initial_conditions

            floor_expr = elog_ics.get('*', '0.')
            try:
                floor_val = float(eval(floor_expr.replace('@', '**'), {}, _elog_ctx))
            except Exception:
                floor_val = 0.0
            if floor_val > 0:
                for idx in range(self.solver.num_species):
                    y0[idx] = floor_val
                print(f"  [INIT] INITIAL[*] = {floor_val:.2e} molec/cm³ applied to all {self.solver.num_species} species")

            # EASY evaluates ALL settings before INITIAL[] (an INITIAL may use a
            # setting defined further down the file, e.g. SOA_seed_initial).
            # Settings at t0 = s_vec batch on ENZ(t0) + species(y0); a second
            # pass re-evaluates them with the new initials (species-dependent
            # settings), as EASY's parset sequence does.
            def _settings_ctx(y_vec):
                base = dict(_elog_ctx)
                if not (getattr(self, '_s_vec', None)
                        and getattr(self, '_eval_s_vec_batch', None)):
                    return base
                sc = SafeDict(base)
                sc.update({'np': np, 'EXP': np.exp, 'LOG': np.log, 'LOG10': np.log10,
                           'AMAX': np.maximum, 'AMIN': np.minimum, 'ABS': np.abs,
                           'SQRT': np.sqrt, 'COS': np.cos, 'SIN': np.sin, 'TAN': np.tan})
                try:
                    from juice.core.evaluator import update_enz_vec as _uenz0
                    _uenz0(self._enz_vec, self._enz_providers, self.t_span[0])
                    for _e in self._enz_vec:
                        sc[_e.name.upper()] = _e.value
                        sc[_e.name.lower()] = _e.value
                except Exception:
                    pass
                sc.update(zip([s.upper() for s in self.solver.species], y_vec.tolist()))
                try:
                    self._eval_s_vec_batch(sc)
                except Exception:
                    return base
                for _k, _v in sc.items():
                    if isinstance(_v, (int, float, np.floating)) and not isinstance(_v, bool):
                        base.setdefault(_k.upper(), float(_v))
                return base

            _ic_items = [(s, e) for s, e in elog_ics.items()
                         if s != '*' and s.upper() in self.solver.species_to_idx]
            _ic_err = {}
            for _pass in range(2):
                _ctx0 = _settings_ctx(y0)
                _ic_err = {}
                for spec, expr in _ic_items:
                    try:
                        val = float(eval(expr.replace('@', '**'), {}, _ctx0))
                        y0[self.solver.species_to_idx[spec.upper()]] = val
                    except Exception as e:
                        _ic_err[spec] = (expr, e)
            for spec, expr in _ic_items:
                if spec in _ic_err:
                    print(f"[WARNING] Could not evaluate INITIAL[{spec}] = {expr}: {_ic_err[spec][1]}")
                else:
                    val = y0[self.solver.species_to_idx[spec.upper()]]
                    print(f"  [INIT] {spec.upper()} = {val:.3e} molec/cm³  ({val/M0*1e9:.4g} ppb)")
        else:
            initials = self.cfg.get('initials', {})
            floor_ppb = float(initials.get('*', 0.0))
            if floor_ppb > 0:
                for idx in range(self.solver.num_species):
                    y0[idx] = floor_ppb * 1e-9 * M0
                print(f"  [INIT] INITIAL[*] floor applied: {floor_ppb:.2e} ppb to all {self.solver.num_species} species")
            for spec, ppb in initials.items():
                if spec == '*' or not ppb: continue
                spec_up = spec.upper()
                if spec_up in self.solver.species_to_idx:
                    y0[self.solver.species_to_idx[spec_up]] = (float(ppb) * 1e-9) * M0

        print("\n>>> [DIAGNOSTICS] Testing chemical mechanism evaluation...")
        
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            
            test_ctx = SafeDict()
            test_ctx.update({
                "T": 298.15, "TEMP": 298.15, "M": 2.5e19, "RH": 50.0, 
                "O2": 0.2095 * 2.5e19, "N2": 0.7809 * 2.5e19,
                "np": np, "exp": np.exp, "EXP": np.exp, 
                "LOG10": np.log10, "log10": np.log10,
                "LOG": np.log, "log": np.log,
                "COS": np.cos, "SIN": np.sin, "TAN": np.tan, "SQRT": np.sqrt
            })
            
            # KMT/COMPRC are now inline-expanded parameters — no mcm_kinetics injection

            _test_cosx = max(np.cos(45.0 * 0.0174533), 0.01)
            test_ctx['COSX']     = _test_cosx
            test_ctx['LNO2']     = 1.165e-2
            test_ctx['MNO2']     = 0.244
            test_ctx['NNO2']     = -0.267
            test_ctx['AMAX']     = np.maximum
            test_ctx['AMIN']     = np.minimum

            for k in self.ctx_data.keys(): test_ctx[k.upper()] = 1.0
            for s in self.solver.species: test_ctx[s] = 1.0

            failed_vars = []
            for _ in range(2):
                for var_name, comp_expr in self.var_assignments:
                    try:
                        test_ctx[var_name] = eval(comp_expr, globals(), test_ctx)
                    except Exception as e:
                        if var_name not in [v[0] for v in failed_vars]:
                            # an arithmetic error here says nothing about the run: this test sets every ENZ column
                            # and every species to 1, so 'jno2/J4' or '1/(1-ROOF)' can divide by zero
                            failed_vars.append((var_name, str(e), isinstance(e, ArithmeticError)
                                                or (isinstance(e, ValueError) and "math domain" in str(e))))
            _real = [f for f in failed_vars if not f[2]]
            _trial = [f for f in failed_vars if f[2]]
            if _real:
                print(f"[WARNING] {len(_real)} variables failed to evaluate and will default to 0.0!")
                for vn, err, _t in _real[:10]:
                    print(f"  {vn}: {err[:80]}")
            if _trial:
                print(f"[NOTE] {len(_trial)} setting(s) could not be tried with the placeholder inputs of this set-up test "
                      "(every ENZ column and every species = 1). This is not an error of the run: they are evaluated "
                      "with the real inputs at every step.")
                for vn, err, _t in _trial[:10]:
                    print(f"  {vn}: {err[:80]} (with the placeholders)")

            failed_rxns = []
            mapped_keys_upper = [k.upper() for k in self.cfg['env_map'].keys()]
            bulk_gases = ['O2', 'N2', 'M', 'RH', 'H2O'] + list(getattr(self, '_pss_species', set()))
            
            # Each distinct rate text is normalised, compiled and test-evaluated once (large mechanisms repeat
            # the same text for thousands of reactions); code objects are immutable and can be shared.
            _rate_memo = {}      # raw text -> (code, clean text, error or None)
            _zero_code = compile('0.0', '<string>', 'eval')
            for rxn in self.mechanism.reactions:
                _raw = getattr(rxn, 'rate_expression', getattr(rxn, 'rate_str', '0.0'))
                _hit = _rate_memo.get(_raw)
                if _hit is None:
                    expr = _raw.upper()
                    expr = expr.replace('@', '**')
                    expr = fortran_d_to_e(expr)
                    expr = re.sub(r'J\((\d+)\)', r'J\1', expr)
                    try:
                        _code = compile(expr, '<string>', 'eval')
                        eval(_code, globals(), test_ctx)
                        _hit = (_code, expr, None)
                    except Exception as e:
                        _hit = (_zero_code, '0.0', (expr, str(e)))
                    _rate_memo[_raw] = _hit
                rxn.safe_expr, rxn.rate_str_clean = _hit[0], _hit[1]
                if _hit[2] is not None:
                    failed_rxns.append(_hit[2])

                rxn.reactants_parsed = []
                rxn.reactants_env = []  
                for r in rxn.reactants:
                    coeff, name = 1.0, r.strip().upper()
                    if '*' in name: 
                        coeff, name = float(name.split('*', 1)[0]), name.split('*', 1)[1]
                        
                    if name in self.solver.species_to_idx:
                        rxn.reactants_parsed.append({'idx': self.solver.species_to_idx[name], 'coeff': coeff})
                    else:
                        # All non-ODE reactants (DIL, HV, Q, env vars, …) go to
                        # reactants_env so their ctx value multiplies the rate.
                        # ctx.get(name, 0.0) ensures missing names contribute 0.
                        rxn.reactants_env.append({'name': name, 'coeff': coeff})
                        
                rxn.products_parsed = []
                for p in rxn.products:
                    coeff, name = 1.0, p.strip().upper()
                    if '*' in name: 
                        coeff, name = float(name.split('*', 1)[0]), name.split('*', 1)[1]
                    if name in self.solver.species_to_idx:
                        rxn.products_parsed.append({'idx': self.solver.species_to_idx[name], 'coeff': coeff})

            if failed_rxns:
                print(f"[WARNING] {len(failed_rxns)} reactions failed to evaluate and will be DEAD!")
            else:
                print(">>> [DIAGNOSTICS] All chemical equations evaluated successfully!")

        # ── ODE HOT-PATH PRECOMPILATION ──────────────────────────────────────────────
        # All rate functions (KMT01–16, COMPRC, PHTFKT, …) are inline-expanded at parse
        # time by easy_parser.expand_macros.  No separate KMT callable injection needed.

        # Cache species name list for fast ctx update (avoids repeated attribute lookup)
        _species_names = list(self.solver.species)

        # Generate a single compiled function that evaluates all reaction rate constants
        # in one call.  Unique names are unpacked from ctx into locals once (one dict
        # lookup per name, not per reaction), then all expressions run as plain Python
        # bytecode — eliminates N_reactions × eval() dispatch overhead per ODE step.
        _rate_co_names = set()
        for rxn in self.mechanism.reactions:
            _rate_co_names.update(rxn.safe_expr.co_names)

        _fn_lines = ["def _compute_rates(_ctx, _k):"]
        for name in sorted(_rate_co_names):
            _fn_lines.append(f"    {name} = _ctx['{name}']")
        # Distinct rate expressions (2026-11-14): large mechanisms repeat the same expression text for
        # thousands of reactions (GECKO-A: RO2 + NO, RO2 + HO2 ...).  Each distinct text is evaluated once
        # into _u and copied to its reactions (_k[:] = _u[_inv]) - the same value, computed the same way.
        _ku_inv, _ku_buf, _ku_n = None, None, 0
        _snap_fast_cfg = _as_bool(self.cfg.get('snapshot_fast', 'true'), True)
        _ku_txt = {}
        _ku_idx = [_ku_txt.setdefault(rxn.rate_str_clean.strip(), len(_ku_txt)) for rxn in self.mechanism.reactions]
        if _snap_fast_cfg and len(_ku_txt) <= 0.7 * len(_ku_idx):
            _ku_n = len(_ku_txt)
            _ku_inv = np.array(_ku_idx, dtype=np.int64)
            _ku_buf = np.zeros(_ku_n)
            _fn_lines.append("    _u = _KU_BUF")
            for _txt, _j in _ku_txt.items():
                _fn_lines.append(f"    _u[{_j}] = {_txt}")
            _fn_lines.append("    _k[:] = _u[_KU_INV]")
        else:
            for i, rxn in enumerate(self.mechanism.reactions):
                _fn_lines.append(f"    _k[{i}] = {rxn.rate_str_clean}")
        del _ku_txt, _ku_idx
        if len(_fn_lines) == 1:   # no reactions — guard against empty function body
            _fn_lines.append("    pass")
        _fn_src = "\n".join(_fn_lines)

        _batch_ns = {
            '__builtins__': {'abs': abs, 'max': max, 'min': min, 'float': float},
            'exp': np.exp, 'EXP': np.exp,
            'log': np.log,  'LOG': np.log,
            'log10': np.log10, 'LOG10': np.log10,
            'cos': np.cos,  'sin': np.sin,
            'sqrt': np.sqrt, 'SQRT': np.sqrt,
            'np': np,
            '_KU_BUF': _ku_buf, '_KU_INV': _ku_inv,
        }
        exec(_fn_src, _batch_ns)
        _compute_rates = _batch_ns['_compute_rates']
        if _ku_n:
            print(f">>> [ODE] rate constants: {_ku_n} distinct expressions for {len(self.mechanism.reactions)} reactions "
                  f"(each evaluated once per call)")
        _k_buf = np.zeros(len(self.mechanism.reactions))
        _v_buf = np.zeros(len(self.mechanism.reactions))  # reaction velocity buffer for Jacobian
        print(f">>> [ODE] Precompiled batch rate function: {len(self.mechanism.reactions)} reactions, "
              f"{len(_rate_co_names)} unique rate vars")

        # Store compiled rate function for use in _export_kinetics
        self._compute_rates_fn = _compute_rates

        # ── VECTORISED STOICHIOMETRY ENGINE ─────────────────────────────────────────
        # Pre-build flat index arrays so the per-reaction Python loop in system_ode
        # becomes a handful of NumPy operations. For 17,000 reactions this cuts each
        # RHS call from ~5ms to ~0.5ms.
        #
        # For each reaction we need:
        #   v[i] = k[i] * prod(y[r_idx]^r_coeff) * prod(ctx[r_name]^r_coeff)
        #   dydt[r_idx] -= v[i] * r_coeff   (for each ODE reactant)
        #   dydt[p_idx] += v[i] * p_coeff   (for each ODE product)
        #
        # We pre-compute:
        #   _ode_reactant arrays: (rxn_idx, species_idx, coeff) for ODE species in reactants
        #   _env_reactant arrays: (rxn_idx, env_name, coeff) for env variables in reactants
        #   _stoich arrays: (rxn_idx, species_idx, signed_coeff) for all dydt contributions

        _ode_r_rxn, _ode_r_sp, _ode_r_coeff = [], [], []
        _env_r_rxn, _env_r_names, _env_r_coeff = [], [], []
        _stoich_rxn, _stoich_sp, _stoich_sign_coeff = [], [], []

        for i, rxn in enumerate(self.mechanism.reactions):
            for r in rxn.reactants_parsed:
                _ode_r_rxn.append(i)
                _ode_r_sp.append(r['idx'])
                _ode_r_coeff.append(r['coeff'])
            for r in rxn.reactants_env:
                _env_r_rxn.append(i)
                _env_r_names.append(r['name'])
                _env_r_coeff.append(r['coeff'])
            # Stoichiometry: reactants consumed (negative), products produced (positive)
            for r in rxn.reactants_parsed:
                _stoich_rxn.append(i)
                _stoich_sp.append(r['idx'])
                _stoich_sign_coeff.append(-r['coeff'])
            for p in rxn.products_parsed:
                _stoich_rxn.append(i)
                _stoich_sp.append(p['idx'])
                _stoich_sign_coeff.append(p['coeff'])

        _ode_r_rxn   = np.array(_ode_r_rxn, dtype=np.int32)
        _ode_r_sp    = np.array(_ode_r_sp, dtype=np.int32)
        _ode_r_coeff = np.array(_ode_r_coeff, dtype=np.float64)
        _env_r_rxn   = np.array(_env_r_rxn, dtype=np.int32)
        _env_r_coeff = np.array(_env_r_coeff, dtype=np.float64)
        _stoich_rxn  = np.array(_stoich_rxn, dtype=np.int32)
        _stoich_sp   = np.array(_stoich_sp, dtype=np.int32)
        _stoich_sc   = np.array(_stoich_sign_coeff, dtype=np.float64)
        # Pre-group env reactants by unique name for batch lookup
        _env_r_unique_names = list(dict.fromkeys(_env_r_names))  # preserve order, dedup
        _env_r_name_idx = np.array([_env_r_unique_names.index(n) for n in _env_r_names], dtype=np.int32)
        n_rxn = len(self.mechanism.reactions)

        print(f">>> [ODE] Vectorised stoichiometry: {len(_ode_r_rxn)} ODE reactant terms, "
              f"{len(_env_r_rxn)} env reactant terms, {len(_stoich_rxn)} stoichiometry terms")

        # PSS species set — captured in system_ode closure for O1D (and future additions)
        _pss_species_set = getattr(self, '_pss_species', set())

        # Identify O1D production/loss reactions now that reactants_parsed/env are set.
        # Use raw rxn.products (not products_parsed) since PSS species are not in ODE.
        if 'O1D' in _pss_species_set and hasattr(self, '_o1d_prod_rxns'):
            for rxn in self.mechanism.reactions:
                prods_up = {p.split('*')[-1].strip().upper() for p in rxn.products}
                reacts_env_up = {r['name'].upper() for r in rxn.reactants_env}
                if 'O1D' in prods_up:
                    self._o1d_prod_rxns.append(rxn)
                elif 'O1D' in reacts_env_up:
                    self._o1d_loss_rxns.append(rxn)
            print(f"  [PSS] O1D: {len(self._o1d_prod_rxns)} production, "
                  f"{len(self._o1d_loss_rxns)} loss reactions")

        # ── Dynamic PSS helper ─────────────────────────────────────────────────
        # Store index→name map on self so _pss_o1d (bound method) can use it.
        self._sp_by_idx = {idx: sp for sp, idx in self.solver.species_to_idx.items()}
        _pss_o1d = self._pss_o1d   # alias for closures inside _solve

        cont_sources = []
        for s in self.cfg.get('continuous_sources', []):
            if not s.get('target') or not s.get('rate'): continue
            target = s['target'].upper()
            if target in self.solver.species_to_idx:
                cont_sources.append({'idx': self.solver.species_to_idx[target], 'code': compile(s['rate'], '<string>', 'eval')})

        burst_eval = []
        min_dur = 3600.0
        for b_idx, b in enumerate(self.cfg.get('burst_injections', [])):
            if not b.get('target') or not b.get('ppb') or b['ppb'] == "": continue
            # IDL bursts are informational summaries — the [QSIG]→TARGET chain
            # in injection_reactions is the actual delivery. Skip to avoid 2x.
            if b.get('source') == 'IDL':
                continue
            target  = b['target'].upper()
            profile = b.get('profile', 'Gaussian')

            if profile == 'TwoReaction':
                # Source term feeds _INJ1 and _INJ2 during the valve-open window.
                # Decay reactions (_INJ1→_INJA→TARGET) are already in mechanism.
                tr = self._tr_specs.get(b_idx)
                if tr is None: continue
                sp1, sp2 = tr['sp1'], tr['sp2']
                if sp1 not in self.solver.species_to_idx: continue
                target_utc  = pd.to_datetime(b['start_utc'], dayfirst=True)
                start_s     = (target_utc - saphir_base_date).total_seconds()
                dur         = float(eval(str(b.get('duration_s', 60))))
                min_dur     = min(min_dur, dur)
                total_conc  = float(b['ppb']) * 1e-9 * self.get_M(start_s)
                fast_frac   = tr['fast_frac']
                rate_per_s  = total_conc / max(dur, 1.0)
                burst_eval.append({
                    'profile': 'tworeaction',
                    'idx1': self.solver.species_to_idx[sp1],
                    'idx2': self.solver.species_to_idx[sp2],
                    'start_s': start_s, 'dur': dur,
                    'rate1': rate_per_s * fast_frac,
                    'rate2': rate_per_s * (1.0 - fast_frac),
                })
            elif target in self.solver.species_to_idx:
                target_utc = pd.to_datetime(b['start_utc'], dayfirst=True)
                start_s = (target_utc - saphir_base_date).total_seconds()
                dur = float(eval(str(b.get('duration_s', 60))))
                min_dur = min(min_dur, dur)
                total_conc = float(b['ppb']) * 1e-9 * self.get_M(start_s)  # molec/cm³
                try:
                    t90_frac = max(0.01, min(0.99, float(b.get('t90_frac', 0.5))))
                except (ValueError, TypeError):
                    t90_frac = 0.5
                # Optional byproduct (e.g. NO2 from NO injection)
                byp_t = b.get('byproduct_target', '').strip().upper()
                byp_f = 0.0
                if byp_t and b.get('byproduct_frac'):
                    try:
                        byp_f = float(eval(str(b['byproduct_frac'])))
                    except Exception:
                        pass
                byp_idx = self.solver.species_to_idx.get(byp_t) if byp_t and byp_f > 0 else None
                if profile == 'Saturating':
                    lam = np.log(10.0) / (t90_frac * dur)
                    norm = (1.0 - np.exp(-lam * dur)) / lam
                    coeff = total_conc / norm
                    burst_eval.append({'profile': 'saturating', 'idx': self.solver.species_to_idx[target],
                                       'start_s': start_s, 'dur': dur, 'lam': lam, 'coeff': coeff,
                                       'byp_idx': byp_idx, 'byp_frac': byp_f})
                else:  # Gaussian (default)
                    # t90_frac > 0.5: use it to set σ (z₉₀ = 1.2816); otherwise fall back to dur/6
                    if t90_frac > 0.5:
                        sigma = dur * (t90_frac - 0.5) / 1.2816
                    else:
                        sigma = dur / 6.0
                    mu = start_s + (dur / 2.0)
                    coeff = total_conc / (sigma * np.sqrt(2 * np.pi))
                    burst_eval.append({'profile': 'gaussian', 'idx': self.solver.species_to_idx[target],
                                       'mu': mu, 'sigma': sigma, 'coeff': coeff,
                                       'byp_idx': byp_idx, 'byp_frac': byp_f})

        # --- H2O injection impurities (CO, NO2, …) tied to H2O injection window ---
        h2o_imps = []
        h2o_imp_defs = self.cfg.get('h2o_injection_impurities', [])
        if h2o_imp_defs:
            h2o_inj = next(
                (b for b in self.cfg.get('burst_injections', [])
                 if b.get('target', '').upper() == 'H2O'
                 or b.get('name', '').upper() in ('H2O', 'WATER')),
                None
            )
            if h2o_inj and h2o_inj.get('start_utc'):
                h2o_start = (pd.to_datetime(h2o_inj['start_utc'], dayfirst=True)
                             - saphir_base_date).total_seconds()
                h2o_dur   = float(eval(str(h2o_inj.get('duration_s', 600))))
                M_h2o     = self.get_M(h2o_start)
                for imp in h2o_imp_defs:
                    tgt = imp.get('target', '').upper()
                    if not tgt or tgt not in self.solver.species_to_idx:
                        continue
                    try:
                        rate_ppb_per_min = float(eval(str(imp.get('rate_ppb_per_min', '0'))))
                    except Exception:
                        continue
                    if rate_ppb_per_min <= 0:
                        continue
                    h2o_imps.append({
                        'idx':     self.solver.species_to_idx[tgt],
                        'start_s': h2o_start,
                        'dur':     h2o_dur,
                        'rate':    rate_ppb_per_min * 1e-9 * M_h2o / 60.0,
                    })
                    print(f"  [H2O Impurity] {tgt}: {rate_ppb_per_min} ppb/min during H2O injection")

        # ── FACSIMILE architecture: compute all settings once per output step ──────
        # s-values (KMT rates, J-values, DILUTE, COSX, …) are computed ONCE at the
        # start of each output step from the current c-vector (ODE state) and the
        # current s-vector (ENZ inputs).  They remain fixed while the ODE integrates
        # that step — exactly as FACSIMILE does.  Only c-species (H2O, OH, …) are
        # updated at every RHS call from the ODE state vector y.
        _s_snap: dict = {}          # settings snapshot, rebuilt before each step
        _snap_active: set = set()   # active_constraints for the current snapshot

        # Settings that reference a PSS species (O1D) need a second pass in the snapshot.
        _svec_uses_pss = bool(_pss_species_set) and any(
            re.search(r'(?<![\w])O1D(?![\w])', str(getattr(e, 'definition', '')), re.I)
            for e in (self._s_vec or []))
        if _svec_uses_pss:
            print("  [PSS] settings use O1D -> second settings pass with the PSS value per snapshot")

        def _M_row_end(y_end, t0, t1, M_snap_step):
            """(M_new, M_old) for the density rescaling y *= M_new/M_old at a row end.

            1. M of the settings equals get_M (T, P from the ENZ or constants): get_M(t1)
               against the M of the row, as before.
            2. The EASY file defines T/P/M by an expression get_M does not see: the new M
               is taken from the settings evaluated at t1, as EASY/FACSIMILE does in parset
               (before, the ratio mixed both sources and every row changed all
               concentrations by M_getM/M_settings).
            3. M is live (depends on the model time or on a species, EASY 7.05): the
               concentrations already follow M inside the row (density term in the RHS),
               so only the jump caused by the new ENZ row is applied: M_old = live M at
               the row end with the inputs of the old row, M_new = M of the new row."""
            if _M_live:
                M_old = _M_of(SafeDict(_s_snap), t1, np.maximum(y_end, 0.0))
                _make_snap(y_end, t1)
                return float(_s_snap.get('M', M_old)), M_old
            M_get0 = self.get_M(t0)
            if M_snap_step > 0 and M_get0 > 0 and abs(M_snap_step / M_get0 - 1.0) < 1e-9:
                return self.get_M(t1), M_snap_step
            _make_snap(y_end, t1)
            return float(_s_snap.get('M', self.get_M(t1))), M_snap_step

        # Fast row snapshot (2026-11-14): needs setting names that are already upper case (then the context of
        # the settings pass equals the context build_ctx would return).  `snapshot_fast = false` = old code.
        from juice.core.evaluator import build_ctx_fast as _bctx_fast
        _species_names_up = [_n.upper() for _n in _species_names]
        _sp_all_upper = all(_n == _n.upper() for _n in _species_names)
        _snap_dot = {}                  # setting name -> f(ctx): dot-product form, filled by the live block
        _snap_y = [None]                # state vector of the snapshot being built (read by the dot forms)
        _snap_keys = {'small': None, 'pairs': None}    # keys of the settings context that are not plain species;
        #                                                species whose context value can differ from the state vector
        _snap_fast = (_snap_fast_cfg and bool(self._s_vec)
                      and all(_e.name == _e.name.upper() for _e in self._s_vec))

        def _make_snap(y_state, t_abs):
            """Build a settings snapshot from the current ODE state y_state and ENZ at t_abs."""
            M_s = self.get_M(t_abs)
            T_fn_s = self.ctx_data.get('TEMP') or self.ctx_data.get('T')
            T_s = float(T_fn_s(t_abs))
            ctx_s = SafeDict()
            active_s = set()
            _env_map_up  = {k.upper() for k in self.cfg['env_map']}
            for k, v_func in self.ctx_data.items():
                try:
                    ctx_s[k.upper()] = float(v_func(t_abs))
                    if k.upper() in _env_map_up or k.upper() in self._ctx_data_protected:
                        active_s.add(k.upper())
                except Exception:
                    pass
            for a, b in (('TEMP','T'),('T','TEMP'),('PRESS','P'),('P','PRESS')):
                if a in active_s and b in ctx_s:
                    active_s.add(b)
            ctx_s.update({"T": T_s, "TEMP": T_s, "M": M_s,
                          "np": np, "exp": np.exp, "EXP": np.exp,
                          "LOG10": np.log10, "log10": np.log10,
                          "LOG": np.log, "log": np.log,
                          "COS": np.cos, "SIN": np.sin, "TAN": np.tan,
                          "SQRT": np.sqrt, "AMAX": np.maximum, "AMIN": np.minimum})
            # Load current ODE state (c-values feed into settings like KMT06=f(H2O))
            _snap_pre_keys = set(ctx_s)          # keys written before the species (ENZ data, T, M, math names)
            _y_list = [float(_v) for _v in y_state] if not _snap_fast else np.asarray(y_state, dtype=np.float64).tolist()
            ctx_s.update(zip(_species_names, _y_list))
            # Held species: their value for this row.  An expression that names only what is known here (ENZ
            # columns, T, M, species) is evaluated now, as before.  One that names a setting
            # (NO_in = INPUT(M_NO); GNO = CONST(NO_in*1e-9*M)) is evaluated after the settings pass below: until
            # 2026-12-03 such a name was not found here, counted as 0, and the species was held at 0 without a
            # message while the output showed the value of the setting.
            _held_late = []
            for _hi, (_hname, _hcode) in self._held.items():
                if not all(dict.__contains__(ctx_s, _n) for _n in _hcode.co_names):
                    _held_late.append(_hi)
                    continue
                try:
                    _hv = max(float(eval(_hcode, globals(), ctx_s)), 0.0)
                except Exception:
                    continue
                y_state[_hi] = _hv
                ctx_s[_hname] = _hv
            # Re-apply constrained species
            for k in active_s:
                try:
                    ctx_s[k] = float(self.ctx_data[k.lower() if k.lower() in self.ctx_data else k](t_abs))
                except Exception:
                    pass
            # Evaluate settings via new vector system (ELOG) or old 3-pass (non-ELOG)
            if self._s_vec:
                from juice.core.evaluator import update_enz_vec as _uenz, update_s_vec as _us, build_ctx as _bctx
                from juice.core.mechanism import CEntry
                _uenz(self._enz_vec, self._enz_providers, t_abs)
                if _snap_fast:
                    # no object per species: context from the name / value lists (evaluator.build_ctx_fast);
                    # the context of the settings pass is reused after the final values are written into it
                    _c_vec = None
                    _mk_cvec = lambda: [CEntry(name=_n, value=_v) for _n, _v in zip(_species_names, _y_list)]
                    _snap_y[0] = np.asarray(y_state, dtype=np.float64)
                    _dot = _snap_dot if (_live_on and _snap_dot) else None
                    _cx = _us(self._s_vec, self._function_entries, None, self._enz_vec, _ordered=self._s_vec_ordered,
                              _ctx=_bctx_fast(self._s_vec, _species_names_up, _y_list, self._enz_vec), _c_vec_fn=_mk_cvec,
                              _fast=_dot)
                    for _e in self._s_vec:
                        _cx[_e.name.upper()] = _e.value
                    if _sp_all_upper:
                        # the species are in ctx_s already (same names, same values): merge only the other keys
                        # (math names, ENZ columns, settings - a setting named like a species wins, as before)
                        if _snap_keys['small'] is None:
                            _spset = set(_species_names_up)
                            _snm = {_e.name.upper() for _e in self._s_vec} | {_e.name.upper() for _e in self._enz_vec}
                            _snap_keys['small'] = [k for k in _cx if (k not in _spset) or (k in _snm) or (k in _snap_pre_keys)]
                            _nonplain = _snap_pre_keys | _snm | set(_snap_keys['small']) | {'O1D', 'H2O'}
                            _snap_keys['pairs'] = [(n, i) for i, n in enumerate(_species_names) if n in _nonplain]
                        for k in _snap_keys['small']:
                            ctx_s[k] = _cx[k]
                    else:
                        ctx_s.update(_cx)
                else:
                    _c_vec = [CEntry(name=sp, value=float(y_state[i]))
                              for i, sp in enumerate(_species_names)]
                    _us(self._s_vec, self._function_entries, _c_vec, self._enz_vec,
                        _ordered=self._s_vec_ordered)
                    ctx_s.update(_bctx(self._s_vec, _c_vec, self._enz_vec))
            else:
                _snap_env_guard = active_s - self._idl_params_upper if not self.cfg.get('elog_path') else set()
                for _p in range(3):
                    for vn, ce in self.var_assignments:
                        if vn in self._ctx_data_protected:
                            continue
                        if vn in _snap_env_guard:
                            continue
                        try: ctx_s[vn] = eval(ce, globals(), ctx_s)
                        except:
                            if _p == 0: ctx_s[vn] = 0.0
            # O1D PSS — dynamic from mechanism reactions
            if 'O1D' in _pss_species_set:
                ctx_s['O1D'] = float(_pss_o1d(ctx_s))
                if self._s_vec and _svec_uses_pss:
                    # A setting uses O1D (e.g. DO3 = CONST(2.2e-10*O1D*H2O + ...)):
                    # second settings pass with the PSS value, like FACSIMILE where
                    # O1D is an ordinary species when parset runs.
                    if _snap_fast:
                        _o1d_x = {'O1D': ctx_s['O1D']}
                        _mk_cvec = lambda: ([CEntry(name=_n, value=_v) for _n, _v in zip(_species_names, _y_list)]
                                            + [CEntry(name='O1D', value=_o1d_x['O1D'])])
                        _cx = _us(self._s_vec, self._function_entries, None, self._enz_vec, _ordered=self._s_vec_ordered,
                                  _ctx=_bctx_fast(self._s_vec, _species_names_up, _y_list, self._enz_vec, _o1d_x),
                                  _c_vec_fn=_mk_cvec, _fast=(_snap_dot if (_live_on and _snap_dot) else None))
                        for _e in self._s_vec:
                            _cx[_e.name.upper()] = _e.value
                        if _sp_all_upper and _snap_keys['small'] is not None:
                            for k in _snap_keys['small']:
                                ctx_s[k] = _cx[k]
                            ctx_s['O1D'] = _cx['O1D']
                        else:
                            ctx_s.update(_cx)
                    else:
                        _c_vec.append(CEntry(name='O1D', value=ctx_s['O1D']))
                        _us(self._s_vec, self._function_entries, _c_vec, self._enz_vec,
                            _ordered=self._s_vec_ordered)
                        ctx_s.update(_bctx(self._s_vec, _c_vec, self._enz_vec))
                    ctx_s['O1D'] = float(_pss_o1d(ctx_s))
            # Held species whose expression names a setting: now that the settings of this row are known.  A name
            # is looked up as written and in upper case (the settings are kept in upper case); a name that is
            # nowhere, or a value that is not a number, stops the run.
            for _hi in _held_late:
                _hname, _hcode = self._held[_hi]
                _hloc = {}
                for _n in _hcode.co_names:
                    if dict.__contains__(ctx_s, _n):
                        _hloc[_n] = ctx_s[_n]
                    elif dict.__contains__(ctx_s, _n.upper()):
                        _hloc[_n] = ctx_s[_n.upper()]
                    else:
                        raise RuntimeError(
                            f"{_hname} = CONST({self._held_text[_hi]}) holds the species {_hname} to a value, but "
                            f"'{_n}' in it is neither a setting, a column of the ENZ file nor a species.  The run "
                            f"is stopped: the species would be calculated with 0.")
                _hv = float(eval(_hcode, {"__builtins__": {}}, _hloc))
                if not np.isfinite(_hv):
                    raise RuntimeError(
                        f"{_hname} = CONST({self._held_text[_hi]}) is not a number ({_hv}) at model time "
                        f"{t_abs:.1f} s.  The run is stopped.")
                _hv = max(_hv, 0.0)
                y_state[_hi] = _hv
                ctx_s[_hname] = _hv
            if self._held:                       # what the calculation uses from this time on (read at the export)
                self._held_log[float(t_abs)] = [float(y_state[_hi]) for _hi in self._held]
            if self._held and not self._held_reported:
                self._held_reported = True
                for _hi, (_hname, _hcode) in self._held.items():
                    print(f"  [HELD] {_hname} = CONST({self._held_text[_hi]}): first value used in the calculation "
                          f"{float(y_state[_hi]):.6e} cm-3")
            _s_snap.clear()
            _s_snap.update(ctx_s)
            _snap_active.clear()
            _snap_active.update(active_s)
            if _k_row_cacheable:
                # ctx_s holds the frozen settings + species at row start; since no
                # rate expression references a species, the result is row-constant.
                try:
                    _compute_rates(ctx_s, _k_row_buf)
                    _rate_check(_k_row_buf, t_abs)            # before non-finite values are set to 0
                    np.nan_to_num(_k_row_buf, nan=0.0, posinf=0.0, neginf=0.0, copy=False)
                    _k_row_valid[0] = True
                    if _live_k_n:
                        _lv_row_prepare(ctx_s)
                except Exception:
                    _k_row_valid[0] = False
            else:                                             # rates depend on species: checked at the row start
                try:
                    with np.errstate(all='ignore'):
                        _compute_rates(ctx_s, _rate_chk_buf)
                    _rate_check(_rate_chk_buf, t_abs)
                except Exception:
                    pass
            # Optional observer (f0am_export.py): sees every settings snapshot exactly as the
            # solver uses it.  Never set during normal runs.
            _hook = getattr(self, 'snap_hook', None)
            if _hook is not None:
                _hook(t_abs, ctx_s, y_state, active_s)

        # Set of actual ODE species (c-values) — these update from y during ODE;
        # everything else (settings: T, HV, KMT*, J-values, …) stays frozen from snap.
        _species_set_upper = {s.upper() for s in _species_names}


        # ODE backend — read from scenario JSON (set by GUI dropdown).
        _ode_backend = self.cfg.get('ode_backend', 'python')
        _use_numba   = ('numba' in _ode_backend) and _NUMBA_AVAILABLE
        _numba_missing = ('numba' in _ode_backend) and not _NUMBA_AVAILABLE
        self._ode_backend = _ode_backend if not _numba_missing else \
                            _ode_backend.replace('numba', 'python')
        if _numba_missing:
            print(">>> [ODE] WARNING: numba not installed — kernel falls back to python")
        _backend_label = _ode_backend + (" (python kernel)" if _numba_missing else "")
        print(f">>> [ODE] Backend: {_backend_label}")

        # Pre-allocated buffers — avoids array allocation on every ODE call.
        _env_vals_buf    = np.zeros(len(_env_r_unique_names), dtype=np.float64)
        _v_buf_stoich    = np.zeros(len(self.mechanism.reactions), dtype=np.float64)
        _dydt_stoich_buf = np.zeros(self.solver.num_species, dtype=np.float64)
        # vals buffer for @njit s_vec evaluation
        _svec_njit_fn  = getattr(self, '_eval_s_vec_njit', None)
        _svec_n2i      = getattr(self, '_svec_n2i', {})
        _svec_enz_nms  = getattr(self, '_svec_enz_names', [])
        _svec_s_nms    = getattr(self, '_svec_s_names', [])
        _svec_N_enz    = getattr(self, '_svec_N_enz', 0)
        _n_svals       = len(_svec_enz_nms) + len(_svec_s_nms)
        _svals_buf     = np.zeros(_n_svals, dtype=np.float64) if _n_svals > 0 else None

        # Profiling accumulators — time (s) spent in each section of system_ode.
        _prof = {'snap_read': 0.0, 'ctx_data': 0.0, 'elog': 0.0,
                 'rates': 0.0, 'stoich': 0.0, 'other': 0.0, 'calls': 0}

        # Cache for t-dependent environment (perstep_snap=False only).
        # T, HV, ENZ columns and k-values depend only on t, not on y.
        # Newton iterations within one solver step share the same t → reuse.
        _env_cache_t = [float('nan')]  # mutable container for closure
        _env_cache    = {}             # cached environment dict (t-dependent only)

        # Vectorised ENZ evaluator: replace 28 individual scipy calls with one
        # numpy searchsorted + fancy-index operation per cache miss.
        _venz_names  = []   # column names (uppercase)
        _venz_x      = []   # breakpoint arrays
        _venz_y      = []   # value arrays
        _venz_kind   = []   # 'prev' or 'lin'
        _venz_scalar = []   # fallback callables for non-standard providers
        for _k, _fn in self.ctx_data.items():
            if hasattr(_fn, 'x') and hasattr(_fn, 'y'):
                _venz_names.append(_k.upper())
                _venz_x.append(np.asarray(_fn.x, dtype=np.float64))
                _venz_y.append(np.asarray(_fn.y, dtype=np.float64))
                _venz_kind.append('prev' if getattr(_fn, '_kind', '') == 'previous' else 'lin')
                _venz_scalar.append(None)
            else:
                _venz_names.append(_k.upper())
                _venz_x.append(None)
                _venz_y.append(None)
                _venz_kind.append('call')
                _venz_scalar.append(_fn)

        def _eval_ctx_data_fast(t_q):
            """Evaluate all ctx_data providers at t_q using vectorised numpy."""
            result = {}
            for _i, _name in enumerate(_venz_names):
                if _venz_kind[_i] == 'call':
                    try: result[_name] = float(_venz_scalar[_i](t_q))
                    except: pass
                else:
                    _xs = _venz_x[_i]
                    _ys = _venz_y[_i]
                    _idx = np.searchsorted(_xs, t_q, side='right') - 1
                    _idx = max(0, min(_idx, len(_ys) - 1))
                    if _venz_kind[_i] == 'prev':
                        result[_name] = float(_ys[_idx])
                    else:
                        if _idx < len(_xs) - 1:
                            _frac = (t_q - _xs[_idx]) / (_xs[_idx+1] - _xs[_idx])
                            result[_name] = float(_ys[_idx] + _frac * (_ys[_idx+1] - _ys[_idx]))
                        else:
                            result[_name] = float(_ys[_idx])
            return result

        # ── Terms outside the reaction list, shared by system_ode (BDF) and TWOSTEP ──────
        def _dilution_rate(t_abs, ctx):
            """Analytical first-order dilution (s-1) when no explicit +DIL reactions handle it; 0 otherwise.
            TWOSTEP's loss term; system_ode applies the same numbers in its own (bit-stable) order."""
            if self.cfg.get('analytical_dilution', True) and not self._has_explicit_dil:
                _dil_switch = float(ctx.get('DIL', 1.0))   # DIL=0 disables dilution
                if _dil_switch != 0.0:
                    _flow = self.ctx_data['FLOW'](t_abs) if 'FLOW' in self.ctx_data else 0.0
                    return (_flow + 0.6) / (self.cfg['chamber_vol'] * 3600) * _dil_switch
            return 0.0

        def _extra_sources(t_abs, ctx, out):
            """Continuous sources, burst injections and H2O impurities (molec cm-3 s-1) added to `out`
            (dydt for the BDF path, the production vector P for TWOSTEP)."""
            for s in cont_sources:
                out[s['idx']] += eval(s['code'], globals(), ctx)
            for b in burst_eval:
                if b['profile'] == 'tworeaction':
                    if b['start_s'] <= t_abs <= b['start_s'] + b['dur']:
                        out[b['idx1']] += b['rate1']
                        out[b['idx2']] += b['rate2']
                elif b['profile'] == 'saturating':
                    dt = t_abs - b['start_s']
                    if 0.0 <= dt <= b['dur']:
                        rate = b['coeff'] * np.exp(-b['lam'] * dt)
                        out[b['idx']] += rate
                        if b['byp_idx'] is not None:
                            out[b['byp_idx']] += rate * b['byp_frac']
                else:  # gaussian
                    rate = b['coeff'] * np.exp(-0.5 * ((t_abs - b['mu']) / b['sigma'])**2)
                    out[b['idx']] += rate
                    if b['byp_idx'] is not None:
                        out[b['byp_idx']] += rate * b['byp_frac']
            for imp in h2o_imps:
                if imp['start_s'] <= t_abs <= imp['start_s'] + imp['dur']:
                    out[imp['idx']] += imp['rate']

        def system_ode(t, y):
            _t0 = time.perf_counter()
            y = np.maximum(y, 0.0)
            t_abs = t + _t_offset
            dydt = np.zeros(self.solver.num_species)
            _prof['calls'] += 1

            ctx = SafeDict()
            if _perstep_snap:
                # FACSIMILE-exact: ALL settings frozen from step start (snap).
                # Only c-species update from ODE y.
                _t1 = time.perf_counter()
                ctx.update(_s_snap)
                ctx.update(zip(_species_names, y.tolist()))
                for k in _snap_active:
                    if k.upper() not in _species_set_upper:
                        continue
                    try:
                        ctx[k] = float(self.ctx_data[k.lower() if k.lower() in self.ctx_data else k](t_abs))
                    except Exception:
                        pass
                if _live_on:
                    _live_settings(ctx, t_abs, y)
                _prof['snap_read'] += time.perf_counter() - _t1
            else:
                # Hybrid: settings evaluated live. Cache t-dependent env so Newton
                # iterations at the same t reuse it without recomputing.
                if t_abs != _env_cache_t[0]:
                    _t1 = time.perf_counter()
                    M_now = self.get_M(t_abs)
                    _ec = _eval_ctx_data_fast(t_abs)
                    _temp_val = _ec.get('TEMP', _ec.get('T', 298.15))
                    T_now = float(_temp_val) if _temp_val else 298.15
                    _ec.update({"T": T_now, "TEMP": T_now, "M": M_now,
                                "np": np, "EXP": np.exp, "LOG": np.log,
                                "LOG10": np.log10, "AMAX": np.maximum, "AMIN": np.minimum,
                                "ABS": np.abs, "SQRT": np.sqrt,
                                "COS": np.cos, "SIN": np.sin, "TAN": np.tan})
                    _prof['ctx_data'] += time.perf_counter() - _t1
                    _t1 = time.perf_counter()
                    if self._s_vec:
                        from juice.core.evaluator import update_enz_vec as _uenz, build_ctx as _bctx
                        from juice.core.mechanism import CEntry
                        _uenz(self._enz_vec, self._enz_providers, t_abs)
                        if _svec_njit_fn is not None and _svals_buf is not None:
                            # @njit path: fill ENZ values, call compiled fn, read back
                            for _si, _sn in enumerate(_svec_enz_nms):
                                for _ev in self._enz_vec:
                                    if _ev.name.upper() == _sn:
                                        _svals_buf[_si] = _ev.value
                                        break
                                else:
                                    _svals_buf[_si] = _ec.get(_sn, 0.0)
                            _svec_njit_fn(_svals_buf)
                            for _si, _sn in enumerate(_svec_s_nms):
                                _ec[_sn] = _svals_buf[_svec_N_enz + _si]
                        elif getattr(self, '_eval_s_vec_batch', None) is not None:
                            _ctx_batch = SafeDict(_ec)
                            for _e in self._enz_vec:
                                _ctx_batch[_e.name.upper()] = _e.value
                                _ctx_batch[_e.name.lower()] = _e.value
                            self._eval_s_vec_batch(_ctx_batch)
                            _ec.update(_ctx_batch)
                        else:
                            from juice.core.evaluator import update_s_vec as _us
                            _c_vec_h = [CEntry(name=sp, value=0.0)
                                        for sp in self.solver.species]
                            _us(self._s_vec, self._function_entries, _c_vec_h, self._enz_vec)
                            _ec.update(_bctx(self._s_vec, _c_vec_h, self._enz_vec))
                    else:
                        _ctx_tmp = SafeDict(_ec)
                        for _p in range(3):
                            for vn, ce in self.var_assignments:
                                if vn in self._ctx_data_protected:
                                    continue
                                try: _ec[vn] = eval(ce, globals(), _ctx_tmp)
                                except:
                                    if _p == 0: _ec[vn] = 0.0
                    _prof['elog'] += time.perf_counter() - _t1
                    _env_cache.clear()
                    _env_cache.update(_ec)
                    _env_cache_t[0] = t_abs
                ctx.update(_env_cache)
                ctx.update(zip(_species_names, y.tolist()))

            if 'H2O' in _snap_active and 'H2O' in _species_set_upper:
                h2o_vmr = ctx['H2O']
                M_now_s = float(_s_snap.get('M', self.get_M(t_abs)))
                T_now_s = float(_s_snap.get('T', _s_snap.get('TEMP', 298.15)))
                ctx['H2O'] = h2o_vmr * M_now_s
                if h2o_vmr > 0:
                    p_sat = np.exp(21.36469 - 5339.66 / T_now_s)
                    press = float(_s_snap.get('PRESS', _s_snap.get('P', 1013.25)))
                    ctx['RH'] = h2o_vmr * press / p_sat * 100.0
                else:
                    ctx['RH'] = 0.0

            # O1D PSS: use measured JO1D (k[O3+HV→O1D]) not theoretical J1.
            if 'O1D' in _pss_species_set:
                ctx['O1D'] = float(_pss_o1d(ctx))
                if _live_on and _live_uses_pss and _perstep_snap:
                    _live_settings(ctx, t_abs, y)       # settings that use the PSS value
                    ctx['O1D'] = float(_pss_o1d(ctx))

            _t1 = time.perf_counter()
            if _k_row_cacheable and _k_row_valid[0]:
                np.copyto(_k_buf, _k_row_buf)
                if _live_k_n:
                    _live_rates(ctx, _k_buf)
            else:
                _eval_rates_full(_compute_rates, self.mechanism.reactions, ctx, _k_buf)
            _prof['rates'] += time.perf_counter() - _t1

            _t1 = time.perf_counter()
            if _use_numba:
                for _ni, _nn in enumerate(_env_r_unique_names):
                    _env_vals_buf[_ni] = ctx[_nn]
                if _par_rhs is not None:
                    _par_rhs[0](_k_buf, np.ascontiguousarray(y, dtype=np.float64), _env_vals_buf, *_par_rhs[1],
                                _v_buf_stoich, _dydt_stoich_buf)
                else:
                    _dydt_stoich_buf[:] = 0.0
                    _stoich_eval_numba(
                        _k_buf, y, _env_vals_buf,
                        _ode_r_rxn, _ode_r_sp, _ode_r_coeff,
                        _env_r_rxn, _env_r_name_idx, _env_r_coeff,
                        _stoich_rxn, _stoich_sp, _stoich_sc,
                        _v_buf_stoich, _dydt_stoich_buf,
                    )
                dydt += _dydt_stoich_buf
            else:
                for i, rxn in enumerate(self.mechanism.reactions):
                    k = float(_k_buf[i])
                    if k != 0.0:
                        v = k
                        for r in rxn.reactants_parsed: v *= (y[r['idx']] ** r['coeff'])
                        for r in rxn.reactants_env: v *= (ctx.get(r['name'], 0.0) ** r['coeff'])
                        for r in rxn.reactants_parsed: dydt[r['idx']] -= (v * r['coeff'])
                        for p in rxn.products_parsed: dydt[p['idx']] += (v * p['coeff'])
            _prof['stoich'] += time.perf_counter() - _t1
            _t1 = time.perf_counter()   # checkpoint: start of "other" section

            # Analytical dilution: applied only when explicit +DIL reactions are
            # NOT already handling it. We detect this at setup via _has_explicit_dil.
            if self.cfg.get('analytical_dilution', True) and not self._has_explicit_dil:
                _dil_switch = float(ctx.get('DIL', 1.0))   # DIL=0 disables dilution
                if _dil_switch != 0.0:
                    _flow = self.ctx_data['FLOW'](t_abs) if 'FLOW' in self.ctx_data else 0.0
                    k_dil = (_flow + 0.6) / (self.cfg['chamber_vol'] * 3600)
                    dydt -= y * k_dil * _dil_switch

            # Thermal expansion is handled by instantaneous y rescaling at
            # segment boundaries (see below), not as a continuous ODE term.
            # With piecewise-constant T, dM/dt is zero within each segment
            # and a delta function at the boundary — a continuous correction
            # cannot capture this correctly.

            _extra_sources(t_abs, ctx, dydt)

            # Density term (EASY 7.05): M changes inside the row (depends on the model
            # time or on a species) -> every species gets c*(dM/dt)/M.
            if _M_live and _perstep_snap:
                _dl = _density_dlnm(ctx, t_abs, y, dydt)
                _dlnm_last[0] = _dl
                dydt += y * _dl

            if _held_idx.size:
                dydt[_held_idx] = 0.0

            _prof['other'] += time.perf_counter() - _t1

            self.eval_count += 1
            if self.eval_count % 500 == 0 or t > self.last_progress_print_time + 300:
                progress = max(0.0, min(t / _t_duration, 1.0))

                eta_str = ""
                if progress > 0:
                    elapsed = time.time() - self.real_start_time
                    total_est = elapsed / progress
                    rem_secs = int(total_est - elapsed)
                    eta_str = f" | ETA: {rem_secs // 60}m {rem_secs % 60}s"

                _n = max(_prof['calls'], 1)
                _pt = (_prof['snap_read'] + _prof['ctx_data'] + _prof['elog']
                       + _prof['rates'] + _prof['stoich'] + _prof['other'])
                _prof_str = (f" | snap={_prof['snap_read']/_n*1e3:.2f} "
                             f"ctx={_prof['ctx_data']/_n*1e3:.2f} "
                             f"elog={_prof['elog']/_n*1e3:.2f} "
                             f"rates={_prof['rates']/_n*1e3:.2f} "
                             f"stoich={_prof['stoich']/_n*1e3:.2f} ms/call")
                print(f"  ... ODE Eval Step: {self.eval_count} | Sim Time: {t:.1f}s / {_t_duration:.1f}s | Fraction Done: {progress:.3f} ({progress*100:.1f}%){eta_str}{_prof_str}", flush=True)
                if t > self.last_progress_print_time + 300:
                    self.last_progress_print_time = t

            return dydt

        # Solver method and Jacobian mode from scenario JSON (set by GUI dropdowns).
        solver_method = solver_method_cont = self.cfg.get('solver_method', 'BDF')
        _jac_mode = self.cfg.get('jac_mode', 'analytic')
        # Solver settings: FACS[HMAX] from EASY takes precedence over TOML defaults
        _hmax_easy = self.cfg.get('hmax', None)
        try:
            import tomllib as _tl
            _tp = getattr(self, '_toml_path', None) or \
                  os.path.join(_JUICE_ROOT, "settings.toml")
            with open(_tp, 'rb') as _fh:
                _solver_toml = dict(_tl.load(_fh).get('solver', {}))
        except Exception:
            _solver_toml = {}
        # Solver profile (fast | precise): a JSON written by scenario_prep carries rtol, perstep_warm and
        # solver_profile.  An older JSON without perstep_warm gets the TOML's profile, so rtol and the
        # restart mode always come as a validated pair (rtol 1e-6 with warm continuation diverges).
        if 'perstep_warm' not in self.cfg:
            try:
                from juice.core.scenario_prep import resolve_profile as _resolve_profile
                _prof = _resolve_profile(_solver_toml)
                if 'rtol' in self.cfg and float(self.cfg['rtol']) != _prof['rtol']:
                    _prof['perstep_warm'] = float(self.cfg['rtol']) > 1e-5    # keep the JSON's rtol, pair it safely
                    _prof['solver_profile'] = 'custom'
                    _prof['rtol'] = float(self.cfg['rtol'])
                self.cfg.update(_prof)
            except Exception as _e:
                print(f"  [SOLVER] could not resolve the solver profile: {_e}")
        print(f"  [SOLVER] profile={self.cfg.get('solver_profile', '?')}")
        step_limit = float(_hmax_easy) if _hmax_easy is not None \
                     else float(_solver_toml.get('hmax', 60.0))
        # Multi-core reaction kernels (parallel_kernels.py, 2026-11-14) for mechanisms with at least
        # `ode_threads_min_reactions` reactions (default 20000; below that the thread start costs more than it
        # saves).  Results are bit-identical.  The number of cores (juice.core.cores): `ode_threads` of the scenario
        # or the command line, else the choice of the user (box "Cores" of the start window and the run windows),
        # else `ode_threads` of the settings file, else 4; never more than this computer has; 1 = the serial kernels.
        _par_rhs = _par_vel = _par_pl = None
        self._cores_used = 1
        if _use_numba:
            try:
                from juice.core import cores as _cores
                _nt, _nt_why = _cores.resolve(self.cfg.get('ode_threads'), _solver_toml.get('ode_threads'))
                _nt_min = int(float(self.cfg.get('ode_threads_min_reactions', _solver_toml.get('ode_threads_min_reactions', 20000))))
                if _nt > 1 and len(self.mechanism.reactions) >= _nt_min:
                    import juice.core.parallel_kernels as _pk
                    _nt = _pk.set_threads(_nt)
                    _lay = _pk.build_layout(self.solver.num_species, len(self.mechanism.reactions),
                                            _ode_r_rxn, _ode_r_sp, _ode_r_coeff, _env_r_rxn, _env_r_name_idx, _env_r_coeff,
                                            _stoich_rxn, _stoich_sp, _stoich_sc, n_threads=_nt)
                    if _lay is not None:
                        _par_rhs = (_pk.rhs_par, _lay['v'] + _lay['s'])
                        _par_vel = (_pk.vel_par, _lay['v'])
                        _par_pl = (_pk.pl_par, _lay['v'] + _lay['p'] + _lay['l'])
                        self._cores_used = _nt
                        print(f">>> [ODE] reaction kernels on {_nt} cores of {_cores.available()} ({_nt_why}; "
                              "species dealt out by work)")
                    else:
                        print(">>> [ODE] reaction kernels on 1 core (reactant arrays not in reaction order)")
                else:
                    print(">>> [ODE] reaction kernels on 1 core" + (f" ({_nt_why})" if _nt <= 1 else
                          f" ({len(self.mechanism.reactions)} reactions < ode_threads_min_reactions {_nt_min}; "
                          f"a mechanism of that size would use {_nt}: {_nt_why})"))
            except Exception as _e_par:
                _par_rhs = _par_vel = _par_pl = None
                print(f">>> [ODE] multi-core kernels not available ({_e_par}); serial kernels used")
        # rtol from JSON (set by GUI) takes precedence over TOML default
        _rtol_json = self.cfg.get('rtol', None)
        if _rtol_json is not None:
            _rtol = float(_rtol_json)
        else:
            _rc = _solver_toml.get('rtol_choices', [1e-2])
            if isinstance(_rc, str):
                import ast as _ast
                try: _rc = _ast.literal_eval(_rc)
                except Exception: _rc = [1e-2]
            _rtol = float(_rc[0]) if _rc else 1e-2
        # perstep_snap: False → FACSIMILE-konform (default): BDF restarts only at ENZ
        #                       boundaries where settings actually change (~7 restarts).
        #                       Matches FACSIMILE's architecture: k-values updated only at
        #                       ENZ boundaries, not within a segment. ~15s for scene_03.
        #               True  → Sub-step mode: settings frozen + BDF restart at EVERY
        #                       10-s output step (2520 restarts). Not what FACSIMILE does.
        _tobool = _as_bool
        _perstep_snap = _as_bool(self.cfg.get('perstep_snap',
                                _solver_toml.get('perstep_snap', False)))
        # perstep_warm: True → per-ENZ-row WITHOUT cold restarts.  One scipy BDF
        #               instance is driven row by row (t_bound moved to the next
        #               ENZ boundary); the step-size/order history is kept across
        #               boundaries exactly like GEAR in FACSIMILE.  Settings are
        #               still frozen per row via _make_snap; the Jacobian is
        #               refreshed once at every boundary.  Avoids the ~13 LU
        #               refactorisations per row caused by ramping h from
        #               first_step on every cold restart.
        _perstep_warm = _as_bool(self.cfg.get('perstep_warm',
                                _solver_toml.get('perstep_warm', False)))
        _mode_lbl = ('per-ENZ-row (warm)' if (_perstep_snap and _perstep_warm)
                     else 'per-ENZ-row' if _perstep_snap else 'continuous')
        print(f"  [SOLVER] mode={_mode_lbl}  "
              f"solver={solver_method}  jac={_jac_mode}")

        # ── TWOSTEP (Verwer 1994, the GECKO-A box-model solver) as alternative backend ──
        # dy/dt = P - L*y, BDF2 whose implicit stage is approximated by a fixed number of
        # Jacobi iterations: no Jacobian, no LU.  Works per ENZ row only (settings and k
        # frozen by the snapshot, implicit-Euler restart at every row start).  Module
        # twostep_solver.py (F. Rohrer); profile 'twostep' in scenario_prep.
        _use_twostep = str(solver_method).strip().upper() == 'TWOSTEP'
        if _use_twostep:
            if not _perstep_snap:
                print("  [SOLVER] TWOSTEP needs the per-ENZ-row mode -> perstep_snap forced ON")
                _perstep_snap = True
            _ts_numit = int(float(self.cfg.get('twostep_numit', _solver_toml.get('twostep_numit', 3))))
            _ts_dtmin = float(self.cfg.get('twostep_dtmin', _solver_toml.get('twostep_dtmin', 1e-4)))
            # adaptive iteration (F. Rohrer, 279df43): at least numit sweeps, more (up to numit_max) until the iterate
            # has converged to conv x tolerance -- an unconverged Jacobi iterate pollutes the BDF2 error estimate
            # (isoprene RO2 forced 208 steps per row in scene_08 with a fixed numit of 3; adaptive: 22 instead of 211 k)
            _ts_numit_max = int(float(self.cfg.get('twostep_numit_max', _solver_toml.get('twostep_numit_max', 10))))
            _ts_conv = float(self.cfg.get('twostep_conv', _solver_toml.get('twostep_conv', 0.1)))
            print(f"  [SOLVER] TWOSTEP: numit={_ts_numit} (adaptive up to {_ts_numit_max}, conv {_ts_conv:g} x tol)  "
                  f"dtmin={_ts_dtmin:g}s  dtmax=hmax  (no Jacobian; jac_mode/perstep_warm/first_step ignored)")

        # ── Per-row rate-constant cache (per-ENZ-row modes only) ─────────────────
        # Inside a row every setting is frozen by the snapshot, so k depends on y
        # only if a rate expression references an ODE species by name (or a PSS
        # species such as O1D).  If none does, k is evaluated ONCE per row in
        # _make_snap and copied into _k_buf on every RHS / Jacobian call.
        _k_row_dep = (set(_rate_co_names) & _species_set_upper) |                      (set(_rate_co_names) & {s.upper() for s in getattr(self, '_pss_species', set())})
        _k_row_cacheable = (bool(_perstep_snap) and not _k_row_dep
                            and _as_bool(self.cfg.get('k_row_cache', True), True))
        _k_row_buf   = np.zeros(len(self.mechanism.reactions))
        _k_row_valid = [False]

        # ── Rate sanity check (25 Nov 2026) ───────────────────────────────────────
        # Once per row, on the rate constants as evaluated and before non-finite values are set to 0: a rate that is
        # infinite or not a number, or far beyond any physical value for its order, is named in a warning once per
        # reaction.  First order: 1e13 /s (a molecular vibration; nothing unimolecular is faster); second order:
        # 1e-8 cm3/s (about 30 x the gas-kinetic collision limit).  Order 0 (sources) and 3: non-finite values only.
        # The order counts the reactants the solver integrates (settings such as DIL, H2O or a switch are not).
        # The run itself is not changed.
        _rate_order = np.array([sum(float(_r['coeff']) for _r in getattr(_rx, 'reactants_parsed', []))
                                for _rx in self.mechanism.reactions], dtype=float)
        # A transfer between phases written with a counter species (GECKO-A: 'GTE3000 + AIN --> ATE3000', rate 1) is
        # not a bimolecular reaction: the counter is not a number density, and the rate constant is a first-order
        # rate.  Recognised by its form: two reactants, one product, and one reactant is the product in another
        # phase (the same name behind another first letter).  Judged as first order; without this every GECKO-A
        # run with its own partitioning ended with 200 warnings (F. Rohrer, 2 Dec 2026).
        def _phase_transfer(_rx):
            _re = [str(_r).split('*')[-1].strip().upper() for _r in _rx.reactants]
            _pr = [str(_p).split('*')[-1].strip().upper() for _p in _rx.products]
            if len(_re) != 2 or len(_pr) != 1 or len(_pr[0]) < 3:
                return False
            return any(len(_r) == len(_pr[0]) and _r[1:] == _pr[0][1:] and _r[0] != _pr[0][0] for _r in _re)
        _transfer = np.array([_phase_transfer(_rx) for _rx in self.mechanism.reactions], dtype=bool)
        _rate_order = np.where(_transfer & np.isclose(_rate_order, 2.0), 1.0, _rate_order)
        if _transfer.any():
            print(f"[SOLVER] rate check: {int(_transfer.sum())} transfer(s) between phases written with a counter species "
                  "(X + counter --> X in another phase) are judged as first-order rates")
        _rate_limit = np.where(np.isclose(_rate_order, 1.0), 1e13, np.where(np.isclose(_rate_order, 2.0), 1e-8, np.inf))
        _rate_chk_buf = np.zeros(len(self.mechanism.reactions))
        self._rate_warnings = []

        def _rate_check(kraw, t_abs):
            bad = ~np.isfinite(kraw)
            big = np.abs(np.where(bad, 0.0, kraw)) > _rate_limit
            if not (bad.any() or big.any()):
                return
            seen = {w[0] for w in self._rate_warnings}
            hhmm = f"{int(t_abs % 86400 // 3600):02d}:{int(t_abs % 3600 // 60):02d}"
            for i in np.flatnonzero(bad | big):
                if i in seen or len(self._rate_warnings) >= 200:
                    continue
                rx = self.mechanism.reactions[i]
                lbl = ' + '.join(rx.reactants) + ' --> ' + ' + '.join(rx.products)
                expr = str(getattr(rx, 'rate_expression', ''))[:80]
                if bad[i]:
                    why = f"is {kraw[i]} (not a finite number) and is set to 0"
                else:
                    unit = "/s" if _rate_order[i] == 1 else "cm3/s"
                    why = (f"is {kraw[i]:.3g} {unit}, beyond any physical value for a reaction of order "
                           f"{_rate_order[i]:g} (limit {_rate_limit[i]:g} {unit})")
                self._rate_warnings.append((i, lbl))
                if len(self._rate_warnings) <= 20:
                    print(f"  [WARNING] the rate of {lbl} ({expr}) {why}, first at {hhmm} UTC")
        # (the '[SOLVER] per-row k cache' line is printed after the live block, where the split is decided)

        # ── Live settings (FR 2026-11-14; same rules as EASY 7.01 - 7.05) ─────────────────
        # A setting that depends on an integrated species, on a PSS species or on the
        # model time -- directly or through other settings -- changes inside an ENZ row.
        # Such settings, and the rate constants that use them, are evaluated in every
        # RHS / Jacobian call (dependency order); everything else stays frozen in the row
        # snapshot and in the per-row k cache.  If M is such a setting, the species get
        # the density term c*(dM/dt)/M.  live_settings = false ([solver] in the TOML or
        # the scenario JSON) restores the frozen-per-row behaviour (EASY <= 7.00).
        _live_on = (bool(_perstep_snap) and bool(self._s_vec)
                    and _as_bool(self.cfg.get('live_settings', _solver_toml.get('live_settings', True)), True))
        _live_entries, _live_names = [], set()
        _live_plan, _live_fb_names, _lk_names, _ctx_sp_pairs = [], set(), set(), []
        _live_k_idx = []
        _lv_form, _lv_groups, _lv_fb_idx = {}, [], []
        _lv_fn = {'fac': None, 'fb': None}
        _lv_state = {'valid': False, 'checked': False}
        _lv_fac_buf = np.zeros(len(self.mechanism.reactions))

        import juice.core.live_forms as _lf            # the two pure expression analysers, moved to live_forms.py (2026-11-15)
        _monomial_form = _lf.monomial_form

        def _lv_build():
            """(re)build the exponent groups and the two generated functions from _lv_form"""
            _lv_groups.clear()
            _lv_fb_idx.clear()
            _byexp = {}
            for i in _live_k_idx:
                if i in _lv_form:
                    _byexp.setdefault(_lv_form[i], []).append(i)
                else:
                    _lv_fb_idx.append(i)
            for _ex, _ii in _byexp.items():
                _lv_groups.append({'idx': np.array(_ii, dtype=np.int64), 'exp': list(_ex), 'fac': None})

            def gen(fname, idx):
                if not idx:
                    return None
                nms = set()
                for i in idx:
                    nms.update(self.mechanism.reactions[i].safe_expr.co_names)
                ln = [f"def {fname}(_ctx, _k):"] + [f"    {n} = _ctx['{n}']" for n in sorted(nms)]
                ln += [f"    _k[{i}] = {self.mechanism.reactions[i].rate_str_clean}" for i in idx]
                exec(chr(10).join(ln), _batch_ns)
                return _batch_ns[fname]
            _lv_fn['fac'] = gen('_live_fac_raw', [i for i in _live_k_idx if i in _lv_form])
            _lv_fn['fb'] = gen('_live_fb_raw', list(_lv_fb_idx))
            _lv_state['valid'] = False

        def _lv_apply(ctx, kbuf):
            with np.errstate(all='ignore'):
                for g in _lv_groups:
                    v = g['fac']
                    for nme, e in g['exp']:
                        L = float(ctx[nme])
                        v = v * L if e == 1.0 else (v / L if e == -1.0 else v * L ** e)
                    kbuf[g['idx']] = v

        def _lv_row_prepare(ctx_s):
            """once per row (from _make_snap): the fixed factors = the expressions with the live settings = 1.
            At the first row the array form is checked against the line-by-line form at test values;
            a rate constant that disagrees goes back to the line-by-line path."""
            if not _lv_groups:
                return
            _lvn = sorted({n for g in _lv_groups for n, _ in g['exp']})
            try:
                if not _lv_state['checked']:
                    c2 = SafeDict(ctx_s)
                    for j, n in enumerate(_lvn):
                        c2[n] = 1.7 + 0.9 * j
                    ref = np.zeros(len(_lv_fac_buf)); tst = np.zeros(len(_lv_fac_buf))
                    _live_rates_raw(c2, ref)
                    c1 = SafeDict(ctx_s)
                    for n in _lvn:
                        c1[n] = 1.0
                    _lv_fn['fac'](c1, _lv_fac_buf)
                    for g in _lv_groups:
                        g['fac'] = _lv_fac_buf[g['idx']].copy()
                    _lv_apply(c2, tst)
                    ii = np.array([i for i in _live_k_idx if i in _lv_form], dtype=np.int64)
                    with np.errstate(all='ignore'):
                        bad = ~(np.abs(tst[ii] - ref[ii]) <= 1e-10 * np.abs(ref[ii]))
                    if np.any(bad):
                        for i in ii[bad].tolist():
                            _lv_form.pop(i, None)
                        _lv_build()
                        print(f"  [LIVE] {int(bad.sum())} rate constants failed the array-form check -> line by line")
                    print(f"  [LIVE] rate constants in array form: {sum(len(g['idx']) for g in _lv_groups)} in "
                          f"{len(_lv_groups)} groups ("
                          + "; ".join(" ".join(f"{n}^{e:g}" for n, e in g['exp']) + f": {len(g['idx'])}" for g in _lv_groups[:6])
                          + f"), line by line: {len(_lv_fb_idx)}")
                    _lv_state['checked'] = True          # only now: the comparison has run to its end
                    if not _lv_groups:
                        return
                # live names = 1 for the factor evaluation: set in place and restored (no copy of the context)
                _keep = [(n, ctx_s[n]) for n in _lvn]
                try:
                    for n in _lvn:
                        ctx_s[n] = 1.0
                    _lv_fn['fac'](ctx_s, _lv_fac_buf)
                finally:
                    for n, v in _keep:
                        ctx_s[n] = v
                for g in _lv_groups:
                    g['fac'] = _lv_fac_buf[g['idx']].copy()
                _lv_state['valid'] = True
            except Exception as _e_lv:
                _lv_state['valid'] = False          # this row: line by line; the check is repeated at the next row
                if not _lv_state.get('warned'):
                    _lv_state['warned'] = True
                    print(f"  [LIVE] array form of the rate constants not usable in this row ({_e_lv}); line by line")

        _affine_form = _lf.affine_form
        _live_k_n = 0
        _live_uses_pss = False
        _M_live = False
        _dlnm_last = [0.0]
        _t_first = float(getattr(self, '_t_first', self.t_span[0]))
        _LIVE_G = {"__builtins__": {}}
        if _live_on:
            _s_names_up = {e.name.upper() for e in self._s_vec_ordered}
            _pss_up = {p.upper() for p in _pss_species_set}
            _trig = {sp for sp in _species_set_upper if sp not in _s_names_up} | _pss_up | {_MODEL_TIME}
            for _e in self._s_vec_ordered:
                _c = getattr(_e, '_code', None)
                if _c is None:
                    continue
                _deps = {n.upper() for n in _c.co_names}
                if (_deps & _trig) or (_deps & _live_names):
                    _live_entries.append((_e.name.upper(), _c))
                    _live_names.add(_e.name.upper())
                    if _deps & _pss_up:
                        _live_uses_pss = True
            _M_live = 'M' in _live_names
            # Rate constants that change inside a row: they use a live setting or -- when rate
            # expressions reference species / PSS species directly (_k_row_dep) -- the state
            # itself.  Only these are re-evaluated in every call; all others come from the
            # per-row cache (before 2026-11-14 a single species-dependent expression switched
            # the cache off and all rate constants were recomputed in every call).
            _k_split = (bool(_k_row_dep) and bool(_perstep_snap)
                        and _as_bool(self.cfg.get('k_row_cache', True), True))
            _kdep_names = _live_names | ((_species_set_upper | _pss_up) if _k_split else set())
            _live_k_idx = [i for i, rxn in enumerate(self.mechanism.reactions)
                           if {n.upper() for n in rxn.safe_expr.co_names} & _kdep_names]
            if _k_split:
                _k_row_cacheable = True
            if _live_k_idx and _k_row_cacheable:
                for i in _live_k_idx:
                    _lk_names.update(self.mechanism.reactions[i].safe_expr.co_names)
                _lk_lines = ["def _live_rates_raw(_ctx, _k):"]
                for name in sorted(_lk_names):
                    _lk_lines.append(f"    {name} = _ctx['{name}']")
                for i in _live_k_idx:
                    _lk_lines.append(f"    _k[{i}] = {self.mechanism.reactions[i].rate_str_clean}")
                exec(chr(10).join(_lk_lines), _batch_ns)
                _live_rates_raw = _batch_ns['_live_rates_raw']
                _live_k_arr = np.array(_live_k_idx, dtype=np.int64)
                _live_k_n = len(_live_k_idx)
                # -- vectorised form: a rate constant that is (factor fixed in the row) x product of
                #    live settings ^ exponent (KCOND*C/COA, K*RO2 ...) is computed as an array
                #    statement per exponent set.  The factor = the expression with the live settings
                #    set to 1, evaluated once per row.  Everything else stays line by line.
                if _as_bool(self.cfg.get('live_k_vector', _solver_toml.get('live_k_vector', True)), True):
                    _other_dep = _kdep_names - _live_names
                    for i in _live_k_idx:
                        _mf = _monomial_form(self.mechanism.reactions[i].rate_str_clean, _live_names, _other_dep)
                        if _mf:
                            _lv_form[i] = tuple(sorted(_mf.items()))
                    _lv_build()
            # -- settings needed inside the integration: those a rate constant, an env reactant,
            #    a continuous source or the density uses (directly or through other settings).
            #    The remaining live settings are diagnostics, evaluated at the outputs only.
            _need = ({n.upper() for n in _rate_co_names} | {str(n).upper() for n in _env_r_unique_names}
                     | {'M', 'T', 'TEMP', 'P', 'PRESS', 'H2O', 'RH', 'DIL'})
            for _s in cont_sources:
                _need.update(n.upper() for n in _s['code'].co_names)
            _live_rhs = []
            for _nm, _c in reversed(_live_entries):
                if _nm in _need:
                    _live_rhs.append((_nm, _c))
                    _need.update(n.upper() for n in _c.co_names)
            _live_rhs.reverse()
            # -- settings that are linear in the species with numerical coefficients (RO2, COA,
            #    sums) are evaluated as a dot product with the state vector; any other form
            #    keeps the eval path.  A species that is also a setting / ENZ column / PSS
            #    species is never taken from the state vector (the context value wins).
            _sp_up_idx = {sp.upper(): i for i, sp in enumerate(_species_names)}
            _fast_ok = all(sp == sp.upper() for sp in _species_names)
            _no_fast = _s_names_up | {str(k).upper() for k in self.ctx_data} | _pss_up | {'H2O', 'RH'}
            _src_of = {id(e._code): getattr(e, '_expr_str', None) for e in self._s_vec_ordered
                       if getattr(e, '_code', None) is not None}
            def _dot_form(_c):
                _af = _affine_form(_src_of.get(id(_c))) if _fast_ok else None
                if _af is None:
                    return None
                _ix, _cf, _oth = [], [], []
                for _n, _v in _af[0].items():
                    if _n in _sp_up_idx:
                        if _n in _no_fast or _n in _live_names:
                            return None
                        _ix.append(_sp_up_idx[_n]); _cf.append(_v)
                    else:
                        _oth.append((_n, _v))
                return (np.array(_ix, dtype=np.int64), np.array(_cf, dtype=float), float(_af[1]), _oth)

            _plan_fast = {}
            for _nm, _c in _live_rhs:
                _fast = _dot_form(_c)
                if _fast is None:
                    _live_fb_names.update(n.upper() for n in _c.co_names)
                _live_plan.append((_nm, _c, _fast))
                _plan_fast[_nm] = _fast
            # The row snapshot evaluates every live setting of this form with the same dot product
            # (_live_settings: c0 + coef @ y[idx] + sum(other * ctx value)); settings with at least 8 species
            # terms only - short expressions are as fast as written.
            _entry_name = {id(e._code): e.name for e in self._s_vec_ordered if getattr(e, '_code', None) is not None}
            for _nm, _c in _live_entries:
                _f = _plan_fast[_nm] if _nm in _plan_fast else _dot_form(_c)
                if _f is not None and len(_f[0]) >= 8 and id(_c) in _entry_name and _nm != 'M':
                    def _mk(_f=_f):
                        _ix, _cf, _c0, _oth = _f
                        def _g(ctx):
                            v = _c0 + float(_cf @ _snap_y[0][_ix])
                            for _n, _w in _oth:
                                v += _w * float(ctx[_n])
                            return v
                        return _g
                    _snap_dot[_entry_name[id(_c)]] = _mk()
            if not _live_entries and not _live_k_n:
                _live_on = False
            elif _live_entries:
                _nf = sum(1 for p in _live_plan if p[2] is not None)
                print(f"  [LIVE] {len(_live_entries)} settings depend on species / model time "
                      f"({', '.join(n for n, _ in _live_entries[:8])}{' ...' if len(_live_entries) > 8 else ''}); "
                      f"{len(_live_plan)} of them are needed inside the integration "
                      f"({', '.join(p[0] for p in _live_plan[:6])}{' ...' if len(_live_plan) > 6 else ''}; "
                      f"{_nf} as dot product), the others at the outputs only; "
                      f"{len(_live_k_idx)} of {len(self.mechanism.reactions)} rate constants are evaluated in every call"
                      + ("; M is live -> density term c*(dM/dt)/M in the RHS" if _M_live else ""))
            # -- species the context must hold with their current value (TWOSTEP writes only these)
            _cn = set(_live_fb_names) | {n.upper() for n in _lk_names} | {'H2O'}
            for _s in cont_sources:
                _cn.update(n.upper() for n in _s['code'].co_names)
            for _rx in list(getattr(self, '_o1d_prod_rxns', [])) + list(getattr(self, '_o1d_loss_rxns', [])):
                _cn.update(n.upper() for n in _rx.safe_expr.co_names)
                for _r in getattr(_rx, 'reactants_parsed', []):
                    _cn.add(str(self._sp_by_idx.get(_r['idx'], '')).upper())
            _ctx_sp_pairs = [(_species_names[i], i) for n, i in _sp_up_idx.items() if n in _cn]
        self._live_on = _live_on
        # -- without live settings: the species TWOSTEP's per-call refresh must write into the context (those that
        #    O1D, a species-dependent rate constant, a source or an env reactant reads); writing all species
        #    cost more than the reaction kernel on large mechanisms (92 341 species: 18 ms per call)
        _ctx_sp_frozen = None
        if not _live_on:
            _cnf = {'H2O'} | {str(n).upper() for n in _k_row_dep} | {str(n).upper() for n in _env_r_unique_names}
            for _s in cont_sources:
                _cnf.update(n.upper() for n in _s['code'].co_names)
            for _rx in list(getattr(self, '_o1d_prod_rxns', [])) + list(getattr(self, '_o1d_loss_rxns', [])):
                _cnf.update(n.upper() for n in _rx.safe_expr.co_names)
                for _r in getattr(_rx, 'reactants_parsed', []):
                    _cnf.add(str(self._sp_by_idx.get(_r['idx'], '')).upper())
                for _r in getattr(_rx, 'reactants_env', []):
                    _cnf.add(str(_r.get('name', '')).upper())
            _ctx_sp_frozen = [(sp, i) for i, sp in enumerate(_species_names) if sp.upper() in _cnf]
        self._svec_uses_pss = _svec_uses_pss
        if _perstep_snap:
            if _k_row_cacheable and _live_k_n:
                print(f"  [SOLVER] per-row k cache: ON for {len(self.mechanism.reactions) - _live_k_n} rate constants; "
                      f"{_live_k_n} evaluated in every call"
                      + (f" (rate expressions depend on {sorted(_k_row_dep)[:6]})" if _k_row_dep else ""))
            elif _k_row_cacheable:
                print("  [SOLVER] per-row k cache: ON")
            else:
                print("  [SOLVER] per-row k cache: OFF"
                      + (f" (rate expressions depend on {sorted(_k_row_dep)[:6]}; live settings off)" if _k_row_dep
                         else " (k_row_cache = false)"))

        def _live_settings(ctx, t_abs, y=None):
            """re-evaluate the live settings needed in the integration (dependency order) in ctx.
            With the state vector y the linear ones are dot products; the others (and all of them
            when y is None) are evaluated from ctx, which must then hold the current species."""
            ctx[_MODEL_TIME] = t_abs - _t_first
            for _nm, _code, _fast in _live_plan:
                try:
                    if _fast is not None and y is not None:
                        _v = _fast[2]
                        if len(_fast[0]):
                            _v += float(_fast[1] @ y[_fast[0]])
                        for _on, _oc in _fast[3]:
                            _v += _oc * float(ctx[_on])
                        ctx[_nm] = _v
                    else:
                        ctx[_nm] = float(eval(_code, _LIVE_G, ctx))
                except Exception:
                    pass

        def _live_rates(ctx, kbuf):
            """overwrite the rate constants that use live settings (the rest comes from the row cache)"""
            try:
                if _lv_groups and _lv_state['valid']:
                    _lv_apply(ctx, kbuf)
                    if _lv_fb_idx:
                        _lv_fn['fb'](ctx, kbuf)
                else:
                    _live_rates_raw(ctx, kbuf)
            except Exception:
                for i in _live_k_idx:
                    try: kbuf[i] = eval(self.mechanism.reactions[i].safe_expr, globals(), ctx)
                    except Exception: kbuf[i] = 0.0
            _v = kbuf[_live_k_arr]
            if not np.all(np.isfinite(_v)):
                kbuf[_live_k_arr] = np.nan_to_num(_v, nan=0.0, posinf=0.0, neginf=0.0)

        def _M_of(ctx_base, t_abs, yv):
            """M of the live settings for the state yv at t_abs (frozen inputs from ctx_base)"""
            ctx_base.update(zip(_species_names, yv.tolist()))
            _live_settings(ctx_base, t_abs, yv)
            return float(ctx_base['M'])

        def _density_dlnm(ctx, t_abs, y, f0):
            """(dM/dt)/M along the solution.  dM/dt contains c' and c' contains the density term
            itself: with A = dM/dt for f0 (RHS without the density term, incl. the explicit time
            dependence) and B = change of M for a uniform scaling of all species,
            dlnM/dt = A/(M - B)  (as in EASY 7.05; finite differences tau = 1e-3 s, eps = 1e-6)."""
            M0 = float(ctx['M'])
            if not M0 > 0.0:
                return 0.0
            A = (_M_of(SafeDict(ctx), t_abs + 1e-3, y + 1e-3 * f0) - M0) / 1e-3
            B = (_M_of(SafeDict(ctx), t_abs, y * (1.0 + 1e-6)) - M0) / 1e-6
            den = M0 - B
            return A / den if den != 0.0 else 0.0

        _atol = float(_solver_toml.get('atol', 1e4))
        # Newton iteration control for the per-row modes.  scipy's defaults
        # (newton_tol = max(10*eps/rtol, min(0.03, sqrt(rtol))), 4 iterations)
        # judge convergence by an RMS norm over all species, which lets trace
        # species near atol through under-converged once the Jacobian is exact
        # (verified on scene_05: HCOCO3H 200x off, OH -0.2 %).  1e-6 / 10
        # reproduces a fully converged reference to <1e-4 at no runtime cost.
        _newton_tol   = float(_solver_toml.get('newton_tol', 1e-6))
        _newton_maxit = int(float(_solver_toml.get('newton_maxiter', 10)))
        import scipy.integrate._ivp.bdf as _bdf_mod
        from scipy.integrate import BDF as _BDFBase
        _bdf_mod.NEWTON_MAXITER = _newton_maxit      # module constant in scipy

        class _BDFNewton(_BDFBase):
            """scipy BDF with a configurable Newton tolerance."""
            def __init__(self, *a, **k):
                super().__init__(*a, **k)
                self.newton_tol = _newton_tol
        if _perstep_snap:
            print(f"  [SOLVER] Newton: tol={_newton_tol:g}  max_iter={_newton_maxit}")
        # Absolute tolerance floor for species-specific atol (option 2).
        # Per step: atol_i = max(_atol_floor, rtol * y_i).
        # This gives O(rtol) relative accuracy for every species regardless of
        # concentration, while the floor prevents pathological step-size reduction
        # for near-zero species.  Default floor = atol/100 (100 molec/cm³ for
        # atol=1e4), configurable via [solver] atol_floor in settings.toml.
        _atol_floor = float(_solver_toml.get('atol_floor', _atol * 1e-2))
        print(f"  [SOLVER] max_step={step_limit}s  rtol={_rtol}  "
              f"atol_floor={_atol_floor:.0e}  (species-specific: max(floor, rtol·y))  "
              f"({'FACS[HMAX]' if _hmax_easy else 'TOML default'})")
        N = self.solver.num_species
        _held_idx = np.array(sorted(self._held), dtype=np.int64)
        if _held_idx.size and not _perstep_snap:
            print("  [HELD] WARNING: held species need the per-row settings snapshot (perstep_snap); "
                  "they are only frozen at segment starts in this mode")

        # --- PRE-COMPUTE ANALYTICAL JACOBIAN STRUCTURE ---
        # For each reaction i with ODE reactants r1..rN and affected species a1..aM:
        #   J[aj, rj] += (sign_aj * coeff_rj) * v_i / y[rj]
        # where v_i = k_i * prod(y_ode^c) * prod(env^c)  and  dv/dy[rj] = coeff_rj * v_i / y[rj]
        # Replaces expensive finite-difference (~200 ODE evals/Jacobian → 1 algebraic pass).
        _jac_rows_l, _jac_cols_l, _jac_factors_l, _jac_rxn_idxs_l = [], [], [], []
        for rxn_idx, rxn in enumerate(self.mechanism.reactions):
            if not rxn.reactants_parsed:
                continue  # zero-order or env-only reactants: dv/dy = 0
            # affected[i] = (species_idx, signed_stoich): reactants lose, products gain
            affected = [(r['idx'], -r['coeff']) for r in rxn.reactants_parsed] + \
                       [(p['idx'], +p['coeff']) for p in rxn.products_parsed]
            for rj in rxn.reactants_parsed:
                for ai, sign_ca in affected:
                    _jac_rows_l.append(ai)
                    _jac_cols_l.append(rj['idx'])
                    _jac_factors_l.append(sign_ca * rj['coeff'])
                    _jac_rxn_idxs_l.append(rxn_idx)
        _jac_rows     = np.array(_jac_rows_l,      dtype=np.int32)
        _jac_cols     = np.array(_jac_cols_l,      dtype=np.int32)
        _jac_factors  = np.array(_jac_factors_l,   dtype=np.float64)
        _jac_rxn_idxs = np.array(_jac_rxn_idxs_l, dtype=np.int32)
        if _held_idx.size:                     # d(held)/dt = 0: no Jacobian row for a held species
            _keep = ~np.isin(_jac_rows, _held_idx)
            _jac_rows, _jac_cols = _jac_rows[_keep], _jac_cols[_keep]
            _jac_factors, _jac_rxn_idxs = _jac_factors[_keep], _jac_rxn_idxs[_keep]
        _dil_idx_all = (np.setdiff1d(np.arange(N, dtype=np.int32), _held_idx.astype(np.int32))
                        if _held_idx.size else np.arange(N, dtype=np.int32))
        print(f">>> [JAC] Analytical Jacobian: {N}×{N}, {len(_jac_rows)} terms "
              f"({'passed to solver' if _jac_mode == 'analytic' else 'built but not used — FD active'})")

        def analytical_jac(t, y_raw):
            """Analytical Jacobian using the pre-computed settings snapshot."""
            y = np.maximum(y_raw, 0.0)
            t_abs = t + _t_offset
            ctx_j = SafeDict()
            # Same fully-frozen approach as system_ode: all settings from snap
            ctx_j.update(_s_snap)
            ctx_j.update(zip(_species_names, y.tolist()))
            # ENZ-constrained ODE species only
            for k in _snap_active:
                if k.upper() not in _species_set_upper:
                    continue
                try: ctx_j[k] = float(self.ctx_data[k.lower() if k.lower() in self.ctx_data else k](t_abs))
                except: pass
            if _live_on and _perstep_snap:
                _live_settings(ctx_j, t_abs, y)     # same live settings as system_ode
            if 'H2O' in _snap_active and 'H2O' in _species_set_upper:
                h2o_vmr = ctx_j['H2O']
                M_now = float(_s_snap.get('M', self.get_M(t_abs)))
                ctx_j['H2O'] = h2o_vmr * M_now
            # O1D PSS — dynamic from mechanism reactions
            if 'O1D' in _pss_species_set:
                ctx_j['O1D'] = float(_pss_o1d(ctx_j))
            ctx_j['AMAX'] = np.maximum
            ctx_j['AMIN'] = np.minimum
            # 8. Pass 2: J-value var_assignments (INPUT variables protected)
            for var_name, comp_expr in self.var_assignments:
                if var_name in self._ctx_data_protected:
                    continue
                try:
                    ctx_j[var_name] = eval(comp_expr, globals(), ctx_j)
                except Exception:
                    ctx_j[var_name] = 0.0
            # 9b. Recompute O1D PSS (Jacobian must match system_ode)
            if 'O1D' in _pss_species_set:
                ctx_j['O1D'] = float(_pss_o1d(ctx_j))

            # 9c. O atom is kept in the ODE state (not PSS) — see note in _build_mechanism.

            # 10. Rate constants: per-row cache when available, else batch function
            if _k_row_cacheable and _k_row_valid[0]:
                np.copyto(_k_buf, _k_row_buf)
                if _live_k_n:
                    _live_rates(ctx_j, _k_buf)
            else:
                _eval_rates_full(_compute_rates, self.mechanism.reactions, ctx_j, _k_buf)
            # 11. Reaction velocities: v[i] = k[i] * prod(y_ode^c) * prod(env^c)
            if _use_numba:
                # Same kernel as the RHS; dydt scratch output is discarded.
                for _ni, _nn in enumerate(_env_r_unique_names):
                    _env_vals_buf[_ni] = ctx_j[_nn]
                if _par_vel is not None:
                    _par_vel[0](_k_buf, np.ascontiguousarray(y, dtype=np.float64), _env_vals_buf, *_par_vel[1], _v_buf)
                else:
                    _dydt_stoich_buf[:] = 0.0
                    _stoich_eval_numba(
                        _k_buf, y, _env_vals_buf,
                        _ode_r_rxn, _ode_r_sp, _ode_r_coeff,
                        _env_r_rxn, _env_r_name_idx, _env_r_coeff,
                        _stoich_rxn, _stoich_sp, _stoich_sc,
                        _v_buf, _dydt_stoich_buf,
                    )
            else:
                np.copyto(_v_buf, _k_buf)
                for i, rxn in enumerate(self.mechanism.reactions):
                    if _v_buf[i] == 0.0: continue
                    for r in rxn.reactants_parsed:
                        _v_buf[i] *= y[r['idx']] ** r['coeff']
                    for r in rxn.reactants_env:
                        env_v = float(ctx_j.get(r['name'], 0.0))
                        _v_buf[i] *= env_v ** r['coeff']
            # 12. Assemble sparse Jacobian
            # J[ai, rj] += factor * v[rxn] / y[rj]
            # where factor = sign_affected * coeff_reactant_rj (precomputed)
            y_col    = np.maximum(y[_jac_cols], 1e-40)
            jac_data = _jac_factors * _v_buf[_jac_rxn_idxs] / y_col
            # Dilution diagonal: d(dydt[i])/d(y[i]) -= k_dil (only in analytical mode)
            diag_rate = 0.0
            if self.cfg.get('analytical_dilution', True) and not self._has_explicit_dil:
                _flow    = self.ctx_data['FLOW'](t_abs) if 'FLOW' in self.ctx_data else 0.0
                diag_rate -= (_flow + 0.6) / (self.cfg['chamber_vol'] * 3600)
            if _M_live and _perstep_snap:
                diag_rate += _dlnm_last[0]          # density term c*(dM/dt)/M (value of the last RHS call)
            if diag_rate != 0.0:
                dil_idx  = _dil_idx_all
                dil_data = np.full(len(dil_idx), diag_rate)
                rows = np.concatenate([_jac_rows, dil_idx])
                cols = np.concatenate([_jac_cols, dil_idx])
                d    = np.concatenate([jac_data, dil_data])
            else:
                rows, cols, d = _jac_rows, _jac_cols, jac_data
            # coo_matrix sums duplicate (row,col) entries — correct for multi-reaction contributions
            return coo_matrix((d, (rows, cols)), shape=(N, N)).tocsc()

        self.t_start = self.t_span[0]
        self.t_end = self.t_span[-1]
        _t_offset   = self.t_start          # solver works in relative time (t_rel = t_abs - offset)
        _t_duration = self.t_end - self.t_start  # total integration span in seconds
        self.last_progress_print_time = 0.0  # relative-time tracking
        self.eval_count = 0
        self.real_start_time = time.time()

        # --- FILTER step_change_times WITH EFFECTIVE VALUES ---
        # load_saphir_environment computed step_change_times from raw ENZ values.
        # After CONST overrides (e.g. HV=CONST(1)), some of those "changes" are
        # no longer real — the effective value stays constant.  Filter them out now
        # using ctx_data, which already incorporates the CONST overrides.
        # Only keep a time t if at least one ENZ-sourced control variable actually
        # changes its effective value at t (checked via ctx_data interpolators).
        # Which ctx_data keys to check for effective value changes:
        # T/P (k-values + thermal expansion) and all step-pattern columns (HV, Q*).
        import fnmatch as _fnm
        _step_pats = _load_step_col_patterns()
        # T/P only need BDF restarts when they are FIXED CONSTANT overrides (an override
        # creates a genuine step change at ENZ boundaries relative to a measured ENZ T/P).
        # When T or P comes from the ENZ (SAPHIR File), it varies smoothly row-to-row;
        # the BDF handles that without restarts.  Including ENZ-sourced T here would
        # generate 1000+ spurious restarts (one per 60 s ENZ row), turning scene_04 into
        # 1078 short segments where the HV-on phase immediately stalls.
        _em = self.cfg.get('env_map', {})
        _t_type = _em.get('TEMP', _em.get('T', {})).get('type', '')
        _p_type = _em.get('PRESS', _em.get('P', {})).get('type', '')
        # T/P trigger restarts only when NOT from ENZ and NOT Fixed Constant.
        # Fixed Constant: k-values don't change at ENZ boundaries → no restart needed.
        # SAPHIR File: T varies smoothly row-to-row → BDF handles without restart.
        _t_no_restart = _t_type in ('SAPHIR File', 'Fixed Constant')
        _p_no_restart = _p_type in ('SAPHIR File', 'Fixed Constant')
        _RESTART_KEYS = {
            k for k in self.ctx_data
            if (k.upper() in {'T', 'TEMP'} and not _t_no_restart)
            or (k.upper() in {'P', 'PRESS'} and not _p_no_restart)
            or any(_fnm.fnmatch(k.upper(), p.upper()) for p in _step_pats)
        }
        # ENZ breakpoints are not shifted (load_saphir_environment, since 2026-11-17): at
        # the boundary time t the interpolator returns the NEW line.
        # ENZ timestamps are usually absolute (seconds since 1.1.2000, ~7.74e8).
        # At that scale, float64 ULP ≈ 119 ns, so a query offset of 1 ns rounds to zero and
        # both queries land on the same float64 value → the filter would see no change.
        # Use 1e-4 (100 µs) >> 119 ns ULP, and << 60 s ENZ row spacing.
        _eff_eps   = 1e-4   # left-hand query offset (must exceed float64 ULP at ENZ scale)
        _rh_offset = 1e-4   # right-hand query offset (same reasoning)
        raw_sct = getattr(self, '_step_change_times', [])
        filtered_sct = []
        _sct_triggers = []   # which key triggered each boundary (for diagnostic print)
        for _t in raw_sct:
            for _k in _RESTART_KEYS:
                _vfn = self.ctx_data.get(_k)
                if _vfn is None:
                    continue
                try:
                    _v_before = float(_vfn(_t - _eff_eps))
                    _v_after  = float(_vfn(_t + _rh_offset))
                    _scale    = max(abs(_v_before), abs(_v_after), 1e-30)
                    if abs(_v_after - _v_before) / _scale > 1e-8:
                        filtered_sct.append(_t)
                        _sct_triggers.append(_k)
                        break
                except Exception:
                    pass
        if len(filtered_sct) != len(raw_sct) and not _perstep_snap:
            print(f"  [SOLVER] step_change_times: {len(raw_sct)} raw "
                  f"-> {len(filtered_sct)} effective "
                  f"({len(raw_sct)-len(filtered_sct)} suppressed by CONST overrides)")
        if filtered_sct and not _perstep_snap:
            import datetime as _dt
            _epoch = _dt.datetime(2000, 1, 1)
            _show = min(len(filtered_sct), 50)
            print(f"  [SOLVER] Restart boundaries ({len(filtered_sct)}"
                  f"{f', showing first {_show}' if len(filtered_sct) > _show else ''}):")
            for _t, _k in zip(filtered_sct[:_show], _sct_triggers[:_show]):
                _ts = (_epoch + _dt.timedelta(seconds=_t)).strftime("%Y-%m-%d %H:%M")
                print(f"           {_ts}  trigger={_k}")
        self._step_change_times = filtered_sct

        _eps = 1e-6
        event_times = [float(t) - _eps for t in self._step_change_times
                       if self.t_start < t < self.t_end]

        if not _perstep_snap:
            if event_times:
                print(f">>> [SOLVER] {len(event_times)} segment boundary/ies "
                      f"detected — integration split at step changes.")
            else:
                print(f">>> [SOLVER] No step changes detected — single continuous segment.")

        # Build list of (t0, t1) segment boundaries
        boundaries = sorted(set([self.t_start] + event_times + [self.t_end]))
        # Remove duplicate / too-close boundaries
        boundaries = [boundaries[0]] + [b for i, b in enumerate(boundaries[1:], 1)
                                         if b - boundaries[i - 1] > 1.0]

        _n_segs = len(self.t_span)-1 if _perstep_snap else len(boundaries)-1
        print(f">>> [SOLVER] {len(self.mechanism.species)} species  "
              f"solver={solver_method}  segments={_n_segs}  max_step={step_limit}s")

        # ── Integration loop ──────────────────────────────────────────────────────
        seg_t_list = [np.array([self.t_span[0]])]
        seg_y_list = [y0[:, np.newaxis]]
        y_seg = y0.copy()

        # Rates of every output row taken during the run (option rates_in_run, default on): in the row-by-row
        # modes TWOSTEP and warm BDF of a scenario with settings from an elog file.  After each output row the
        # rate evaluation of the solver is called once more at the state that is written (_RowRates).  Every other
        # mode, and a run in which such a call fails, calculates the rates after the run (_kinetics_compute).
        _rr = None
        _rr_tables, _rr_npz, _rr_koh = self._rate_output()
        if ((_rr_tables or _rr_npz or _rr_koh) and _perstep_snap and bool(self._s_vec)
                and (_use_twostep or (_perstep_warm and _use_numba))
                and _as_bool(self._solver_setting('rates_in_run', True), True)):
            try:
                _rr = _RowRates(len(self.t_span), len(self.mechanism.reactions), _env_r_unique_names,
                                None if (_rr_tables or _rr_npz) else self._oh_reactions()[2])
            except MemoryError:
                print("  [RATES] not enough memory to keep the rates of every row during the run: "
                      "they are calculated after the run")
                _rr = None
        self._row_rates = _rr

        def _rr_take_ode(t_abs, y):
            """Row of the rate tables (BDF): one more right-hand-side call at the state written.  What the call
            leaves behind for the solver (density term of the Jacobian, counters) is put back."""
            _c0 = time.perf_counter()
            _keep = (_dlnm_last[0], self.eval_count, self.last_progress_print_time, dict(_prof))
            try:
                system_ode(t_abs - _t_offset, y)
                _rr.add(_k_buf, _v_buf_stoich, np.maximum(_env_vals_buf, 0.0), time.perf_counter() - _c0)
            except Exception as _e_rr:
                _rr.fail(f"{type(_e_rr).__name__}: {_e_rr}")
            finally:
                _dlnm_last[0], self.eval_count, self.last_progress_print_time = _keep[:3]
                _prof.update(_keep[3])

        # first_step: JSON (GUI combo) takes precedence over TOML default.
        _fs_json = self.cfg.get('first_step', None)
        if _fs_json is not None:
            _fs_val = float(_fs_json)
        else:
            _fs_val = float(_solver_toml.get('first_step', 0.0))
        _fs_kw  = {'first_step': _fs_val} if _fs_val > 0 else {}
        if _fs_kw:
            if _perstep_snap:
                print(f"  [SOLVER] first_step={_fs_val:.2e}s (from TOML, applied per restart)")
            else:
                print(f"  [SOLVER] first_step={_fs_val:.2e}s (from TOML, ignored in continuous mode)")

        if _perstep_snap and _use_twostep:
            # ── Per-ENZ-row mode, TWOSTEP (Verwer 1994 / GECKO-A box model) ──────
            # Every ENZ row is integrated with twostep_solver.twostep on the P/L form of
            # the same stoichiometry arrays the numba kernel uses.  Per row: settings
            # snapshot (_make_snap, which also sets the held species), k from the per-row
            # cache (or frozen at the row start when a rate expression references a
            # species), env reactants (HV, DIL, Q*, O1D ...) from the snapshot,
            # implicit-Euler restart at the row start (cheap: no Jacobian), output at
            # t1, thermal expansion as in the BDF branches.  Continuous sources, bursts
            # and the analytical dilution enter through _extra_sources / _dilution_rate;
            # held species get P = L = 0, which keeps them at the row-start value exactly.
            from juice.core.twostep_solver import PLSystem as _PLSystem, twostep as _twostep
            _ts_ctx = SafeDict()            # row context: frozen settings + row-start species
            _ts_kd  = [0.0]                 # analytical dilution rate of the row

            def _ts_extra_P(t_abs, y, P):
                _extra_sources(t_abs, _ts_ctx, P)
                if _held_idx.size:
                    P[_held_idx] = 0.0

            def _ts_extra_L(t_abs, y, L):
                if _ts_kd[0] != 0.0:
                    L += _ts_kd[0]
                if _held_idx.size:
                    L[_held_idx] = 0.0
                if _M_live:
                    # density term c*(dM/dt)/M: a loss when M falls, a production when it rises
                    _dl = _density_dlnm(_ts_ctx, t_abs, y, _ts_pl.P - L * y)
                    if _dl < 0.0:
                        L -= _dl
                    else:
                        _ts_pl.P += y * _dl

            def _ts_pre(t_abs, y):
                # current state -> live settings -> the rate constants / env reactants that depend on them.
                # Only the species some expression reads are written into the row context.
                # (_ctx_sp_pairs: with live settings; _ctx_sp_frozen: without them - the species that O1D,
                #  species-dependent k, the sources and env reactants read, so that these see the current state
                #  as they do in system_ode.)
                _kc = _k_row_cacheable and _k_row_valid[0]
                if _kc and _live_on:
                    for _n, _i in _ctx_sp_pairs:
                        _ts_ctx[_n] = float(y[_i])
                elif _ctx_sp_frozen is not None:
                    for _n, _i in _ctx_sp_frozen:
                        _ts_ctx[_n] = float(y[_i])
                else:
                    _ts_ctx.update(zip(_species_names, y.tolist()))
                if _live_on:
                    _live_settings(_ts_ctx, t_abs, y)
                if 'H2O' in _snap_active and 'H2O' in _species_set_upper:
                    _ts_ctx['H2O'] = float(_ts_ctx['H2O']) * float(_s_snap.get('M', self.get_M(t_abs)))
                if 'O1D' in _pss_species_set:
                    _ts_ctx['O1D'] = float(_pss_o1d(_ts_ctx))
                    if _live_on and _live_uses_pss:          # a live setting uses O1D: second pass, as in system_ode
                        _live_settings(_ts_ctx, t_abs, y)
                        _ts_ctx['O1D'] = float(_pss_o1d(_ts_ctx))
                if _kc:
                    if _live_k_n:
                        _live_rates(_ts_ctx, _k_buf)
                else:
                    try:
                        _compute_rates(_ts_ctx, _k_buf)
                    except Exception:
                        for i, rxn in enumerate(self.mechanism.reactions):
                            try: _k_buf[i] = eval(rxn.safe_expr, globals(), _ts_ctx)
                            except Exception: _k_buf[i] = 0.0
                    np.nan_to_num(_k_buf, nan=0.0, posinf=0.0, neginf=0.0, copy=False)
                for _ni, _nn in enumerate(_env_r_unique_names):
                    _env_vals_buf[_ni] = float(_ts_ctx.get(_nn, 0.0))

            _ts_pl = _PLSystem(self.solver.num_species, _k_buf, _env_vals_buf,
                               (_ode_r_rxn, _ode_r_sp, _ode_r_coeff,
                                _env_r_rxn, _env_r_name_idx, _env_r_coeff,
                                _stoich_rxn, _stoich_sp, _stoich_sc),
                               extra_P=_ts_extra_P, extra_L=_ts_extra_L,
                               pre=_ts_pre if (_live_on or _k_row_dep or 'O1D' in _pss_species_set
                                               or bool(cont_sources)) else None, par=_par_pl)
            def _rr_take_ts(t_abs, y):
                """Row of the rate tables (TWOSTEP): one more production/loss call at the state written."""
                _c0 = time.perf_counter()
                try:
                    _ts_pl(t_abs, np.maximum(y, 0.0))
                    _ts_pl.ncall -= 1
                    _rr.add(_k_buf, _ts_pl.v_buf, np.maximum(_env_vals_buf, 0.0), time.perf_counter() - _c0)
                except Exception as _e_rr:
                    _rr.fail(f"{type(_e_rr).__name__}: {_e_rr}")

            n_out_steps = len(self.t_span) - 1
            _ts_stats = dict(nfcn=0, naccpt=0, nrejec=0, nstart=0)
            _ts_warned = False
            _ts_check = _as_bool(self.cfg.get('twostep_check', os.environ.get('JUICE_TS_CHECK', '')))
            _ts_check_rows = {int(r) for r in str(os.environ.get('JUICE_TS_ROWS', '')).split(',') if r.strip().isdigit()}
            if _ts_check:
                print("  [SOLVER] TWOSTEP: P/L vs system_ode consistency check ON (every row start)"
                      + (f", row-level BDF comparison for rows {sorted(_ts_check_rows)}" if _ts_check_rows else ""))
            for step_idx in range(n_out_steps):
                t0 = self.t_span[step_idx]
                t1 = self.t_span[step_idx + 1]
                _make_snap(y_seg, t0)
                _ts_ctx.clear()
                _ts_ctx.update(_s_snap)
                if _snap_fast and _snap_keys['pairs'] is not None:
                    # the snapshot was built from y_seg: a plain species has its state value already; only the
                    # species that a setting / ENZ column / constraint may have overwritten are reset to the state
                    for _n, _i in _snap_keys['pairs']:
                        _ts_ctx[_n] = float(y_seg[_i])
                else:
                    _ts_ctx.update(zip(_species_names, y_seg.tolist()))
                if 'H2O' in _snap_active and 'H2O' in _species_set_upper:
                    _ts_ctx['H2O'] = float(_ts_ctx['H2O']) * float(_s_snap.get('M', self.get_M(t0)))
                if 'O1D' in _pss_species_set:
                    _ts_ctx['O1D'] = float(_pss_o1d(_ts_ctx))      # PSS at the row-start state
                if _k_row_cacheable and _k_row_valid[0]:
                    np.copyto(_k_buf, _k_row_buf)
                else:
                    if not _ts_warned and not _live_on:
                        print("\n  [SOLVER] TWOSTEP: " + ("all rate constants are re-evaluated in every P/L call (live settings off)"
                                                         if _ts_pl.pre is not None else "k fixed at the row-start state"))
                        _ts_warned = True
                    _eval_rates_full(_compute_rates, self.mechanism.reactions, _ts_ctx, _k_buf)
                for _ni, _nn in enumerate(_env_r_unique_names):
                    _env_vals_buf[_ni] = float(_ts_ctx.get(_nn, 0.0))
                _ts_kd[0] = _dilution_rate(t0, _ts_ctx)
                if _ts_check:
                    # consistency check: the P/L split must reproduce system_ode's dydt at the row start
                    _yc = np.maximum(y_seg, 1e-30)
                    _Pc, _Lc = _ts_pl(t0, _yc)
                    _f_pl = _Pc - _Lc * _yc
                    _f_ode = system_ode(t0 - _t_offset, _yc)
                    _sc = np.maximum(np.abs(_f_ode), 1e-12 * np.max(np.abs(_f_ode)) + 1e-30)
                    _bad = np.abs(_f_pl - _f_ode) / _sc
                    if np.max(_bad) > 1e-6:
                        _ib = int(np.argmax(_bad))
                        print(f"\n  [TS-CHECK] row {step_idx} t0={t0:.0f}: max |dP/L - dODE|/|dODE| = {np.max(_bad):.3e} "
                              f"at {_species_names[_ib]} (P-L*y {_f_pl[_ib]:.4e} vs ode {_f_ode[_ib]:.4e}); "
                              f"{int(np.sum(_bad > 1e-6))} species differ")
                if _rr is not None and step_idx == 0:
                    _rr_take_ts(t0, y_seg)            # the first output row: the state at the start of the run
                _st = {}
                _y_row0 = y_seg.copy() if _ts_check else None
                _y_held = y_seg[_held_idx] if _held_idx.size else None
                y_seg = _twostep(_ts_pl, y_seg, t0, t1, dtmin=_ts_dtmin, dtmax=min(step_limit, t1 - t0),
                                 atol=_atol_floor, rtol=_rtol, numit=_ts_numit, stats=_st,
                                 numit_max=_ts_numit_max, conv=_ts_conv)
                if _held_idx.size:
                    y_seg[_held_idx] = _y_held        # P = L = 0 keeps them to rounding; make it exact
                for _k_ in _ts_stats:
                    _ts_stats[_k_] += _st.get(_k_, 0)
                if _ts_check and step_idx in _ts_check_rows:
                    # row-level comparison with scipy BDF on system_ode from the same start state
                    _ref = solve_ivp(system_ode, [t0 - _t_offset, t1 - _t_offset], _y_row0, method='BDF',
                                     rtol=1e-8, atol=np.maximum(1.0, 1e-8 * _y_row0), max_step=step_limit,
                                     jac=analytical_jac if _jac_mode == 'analytic' else None)
                    _yr = np.maximum(_ref.y[:, -1], 0.0)
                    _m = _yr > 1e7
                    _dev = np.abs(y_seg[_m] / _yr[_m] - 1.0) * 100.0
                    _order = np.argsort(_dev)[::-1][:6]
                    _names = np.array(_species_names)[_m][_order]
                    print(f"\n  [TS-CHECK] row {step_idx} ({t0:.0f}-{t1:.0f}s): TWOSTEP {_st['naccpt']} steps, {_st['nrejec']} rej; "
                          f"vs scipy BDF rtol 1e-8: worst " + ", ".join(f"{n} {d:.3f}%" for n, d in zip(_names, _dev[_order])))
                if not np.all(np.isfinite(y_seg)):
                    y_seg = np.where(np.isfinite(y_seg), y_seg, 0.0)
                seg_t_list.append(np.array([t1]))
                seg_y_list.append(y_seg[:, np.newaxis])
                if _rr is not None:
                    _rr_take_ts(t1, y_seg)            # with the settings of this row, before those of the next
                M_snap_step = float(_s_snap.get('M', self.get_M(t0)))
                M_end, M_snap_step = _M_row_end(y_seg, t0, t1, M_snap_step)
                if M_snap_step > 0 and abs(M_end / M_snap_step - 1.0) > 1e-10:
                    y_seg = y_seg * (M_end / M_snap_step)
                if step_idx % 200 == 0 or step_idx == n_out_steps - 1:
                    pct = (step_idx + 1) / n_out_steps * 100
                    elapsed = time.time() - self.real_start_time
                    print(f"  ... {pct:.0f}% ({step_idx+1}/{n_out_steps} steps, "
                          f"{elapsed:.1f}s elapsed)", end='\r')
            print(f"\n  [SOLVER] TWOSTEP: {_ts_stats['naccpt']} steps, {_ts_stats['nrejec']} rejected, "
                  f"{_ts_stats['nstart']} restarts, {_ts_stats['nfcn']} P/L evaluations "
                  f"({_ts_stats['nfcn'] / max(_ts_stats['naccpt'], 1):.2f} per step), numit={_ts_numit}..{_ts_numit_max}")
            self._ode_backend = f"{self._ode_backend}  Solver: TWOSTEP numit={_ts_numit}..{_ts_numit_max}"
        elif _perstep_snap and _perstep_warm:
            # ── Per-ENZ-row mode, warm continuation (GEAR-like) ─────────────────
            # One BDF instance for the whole run.  At every ENZ row boundary:
            #   1. output y(t1)                     (pre-expansion, FACSIMILE convention)
            #   2. thermal expansion y *= M_new/M_old, also applied to the BDF
            #      difference array D (pure rescaling keeps the history consistent)
            #   3. new settings snapshot (_make_snap) at t1
            #   4. Jacobian refreshed, LU invalidated, t_bound moved to the next row
            # Step size and BDF order are NOT reset → no order-1 ramp, no LU churn.
            _BDFSolver = _BDFNewton
            n_out_steps = len(self.t_span) - 1
            _wsolver = None
            _n_warm_fallback = 0
            _n_soft_restart  = 0
            # Real discontinuities (HV / Q* / overridden T,P changes, as filtered
            # above): at these rows the RHS jumps and the BDF history is invalid,
            # so a cold restart (first_step, order 1) is done IN PLACE — exactly
            # what the cold mode does at every row, but only here (~7 times).
            _sct_arr = np.array(sorted(self._step_change_times), dtype=float)
            def _is_discontinuity(t_abs):
                if _sct_arr.size == 0: return False
                _i = np.searchsorted(_sct_arr, t_abs)
                for _j in (_i - 1, _i):
                    if 0 <= _j < _sct_arr.size and abs(_sct_arr[_j] - t_abs) < 0.5:
                        return True
                return False
            for step_idx in range(n_out_steps):
                t0 = self.t_span[step_idx]
                t1 = self.t_span[step_idx + 1]
                _make_snap(y_seg, t0)
                if _held_idx.size and _wsolver is not None:
                    _wsolver.y[_held_idx] = y_seg[_held_idx]
                    _wsolver.D[0, _held_idx] = y_seg[_held_idx]
                    _wsolver.D[1:, _held_idx] = 0.0
                _atol_vec = np.maximum(_atol_floor, _rtol * np.maximum(y_seg, 0.0))
                if _rr is not None and step_idx == 0:
                    _rr_take_ode(t0, y_seg)           # the first output row: the state at the start of the run
                if _wsolver is not None and _is_discontinuity(t0):
                    # Soft (in-place) cold restart: same state as a fresh BDF().
                    _h0 = _fs_val if _fs_val > 0 else min(_wsolver.h_abs, 1e-3)
                    _f0 = system_ode(_wsolver.t, _wsolver.y)
                    _wsolver.D[:] = 0.0
                    _wsolver.D[0] = _wsolver.y
                    _wsolver.D[1] = _f0 * _h0 * _wsolver.direction
                    _wsolver.h_abs = _h0
                    _wsolver.order = 1
                    _wsolver.n_equal_steps = 0
                    _n_soft_restart += 1
                if _wsolver is None:
                    _wsolver = _BDFSolver(
                        system_ode, t0 - _t_offset, y_seg,
                        t_bound=t1 - _t_offset, max_step=step_limit,
                        rtol=_rtol, atol=_atol_vec,
                        jac=analytical_jac if _jac_mode == 'analytic' else None,
                        **_fs_kw)
                else:
                    _wsolver.t_bound = t1 - _t_offset
                    _wsolver.status  = 'running'
                    _wsolver.atol    = _atol_vec
                    # Settings changed at the boundary → Jacobian/LU are stale.
                    _wsolver.J  = _wsolver.jac(_wsolver.t, _wsolver.y)
                    _wsolver.LU = None
                while _wsolver.status == 'running':
                    _msg = _wsolver.step()
                if _wsolver.status == 'failed':
                    # Fallback: finish this row with a cold solve_ivp, then
                    # re-create the warm solver at t1 on the next iteration.
                    _n_warm_fallback += 1
                    print(f"\n[WARNING] Warm step {step_idx+1}/{n_out_steps} "
                          f"({t0:.0f}-{t1:.0f}s) failed: {_msg} — cold fallback")
                    _fb = solve_ivp(
                        system_ode, [_wsolver.t, t1 - _t_offset], _wsolver.y,
                        method=solver_method, t_eval=[t1 - _t_offset],
                        max_step=step_limit, rtol=_rtol, atol=_atol_vec,
                        jac=analytical_jac if _jac_mode == 'analytic' else None,
                        **_fs_kw)
                    _fby = _fb.y                      # a failed solve_ivp may hand back a list
                    if isinstance(_fby, list):
                        _fby = np.column_stack(_fby) if _fby else np.empty((len(y_seg), 0))
                    if not _fb.success:
                        print(f"[WARNING] cold fallback failed too: {_fb.message} — the row's end state is "
                              f"{'the last point reached' if _fby.shape[1] > 0 else 'the row start'}")
                    y_seg = _fby[:, -1] if _fby.shape[1] > 0 else _wsolver.y.copy()
                    _wsolver = None
                else:
                    y_seg = _wsolver.y.copy()
                if not np.all(np.isfinite(y_seg)):
                    y_seg = np.where(np.isfinite(y_seg), y_seg, 0.0)
                    if _wsolver is not None:
                        _wsolver.y = y_seg.copy()
                        _wsolver.D[0] = y_seg
                seg_t_list.append(np.array([t1]))
                seg_y_list.append(y_seg[:, np.newaxis])
                if _rr is not None:
                    _rr_take_ode(t1, y_seg)           # with the settings of this row, before those of the next
                M_snap_step = float(_s_snap.get('M', self.get_M(t0)))
                M_end, M_snap_step = _M_row_end(y_seg, t0, t1, M_snap_step)
                if M_snap_step > 0 and abs(M_end / M_snap_step - 1.0) > 1e-10:
                    _xf = M_end / M_snap_step
                    y_seg = y_seg * _xf
                    if _wsolver is not None:
                        _wsolver.y = y_seg.copy()
                        _wsolver.D *= _xf          # D[0] == y, higher rows scale alike
                if step_idx % 200 == 0 or step_idx == n_out_steps - 1:
                    pct = (step_idx + 1) / n_out_steps * 100
                    elapsed = time.time() - self.real_start_time
                    print(f"  ... {pct:.0f}% ({step_idx+1}/{n_out_steps} steps, "
                          f"{elapsed:.1f}s elapsed)", end='\r')
            if _wsolver is not None:
                print(f"\n  [SOLVER] warm mode: {_wsolver.nfev} RHS evals, "
                      f"{_wsolver.njev} Jacobians, {_wsolver.nlu} LU factorisations, "
                      f"{_n_soft_restart} soft restarts at discontinuities, "
                      f"{_n_warm_fallback} cold fallbacks")
        elif _perstep_snap:
            # ── Per-ENZ-row mode: one solve_ivp per output step ──────────────────
            # Settings frozen from snap at each step start.
            n_out_steps = len(self.t_span) - 1
            for step_idx in range(n_out_steps):
                t0 = self.t_span[step_idx]
                t1 = self.t_span[step_idx + 1]
                _make_snap(y_seg, t0)
                _atol_vec = np.maximum(_atol_floor, _rtol * np.maximum(y_seg, 0.0))
                seg_sol = solve_ivp(
                    system_ode, [t0 - _t_offset, t1 - _t_offset], y_seg,
                    method=_BDFNewton if solver_method == 'BDF' else solver_method,
                    t_eval=[t0-_t_offset, t1-_t_offset],
                    max_step=step_limit, rtol=_rtol, atol=_atol_vec,
                    jac=analytical_jac if _jac_mode == 'analytic' else None,
                    **_fs_kw)
                if not seg_sol.success:
                    print(f"\n[WARNING] Step {step_idx+1}/{n_out_steps} "
                          f"({t0:.0f}-{t1:.0f}s): {seg_sol.message}")
                _sol_y = seg_sol.y
                if isinstance(_sol_y, list):
                    _sol_y = np.column_stack(_sol_y) if _sol_y else np.empty((len(y_seg), 1))
                y_seg = _sol_y[:, -1] if _sol_y.shape[1] > 0 else y_seg
                if not np.all(np.isfinite(y_seg)):
                    y_seg = np.where(np.isfinite(y_seg), y_seg, 0.0)
                seg_t_list.append(np.array([t1]))
                seg_y_list.append(y_seg[:, np.newaxis])
                M_snap_step = float(_s_snap.get('M', self.get_M(t0)))
                M_end, M_snap_step = _M_row_end(y_seg, t0, t1, M_snap_step)
                if M_snap_step > 0 and abs(M_end / M_snap_step - 1.0) > 1e-10:
                    y_seg = y_seg * (M_end / M_snap_step)
                if step_idx % 200 == 0 or step_idx == n_out_steps - 1:
                    pct = (step_idx + 1) / n_out_steps * 100
                    elapsed = time.time() - self.real_start_time
                    print(f"  ... {pct:.0f}% ({step_idx+1}/{n_out_steps} steps, "
                          f"{elapsed:.1f}s elapsed)", end='\r')
        else:
            # ── Hybrid mode: one solve_ivp per ENZ segment (~7 restarts) ────────
            # Settings re-evaluated live within each segment; snap used only for
            # thermal expansion at segment boundaries and for the -1ns export shift.
            n_segs = len(boundaries) - 1
            for seg_idx in range(n_segs):
                t_seg0 = boundaries[seg_idx]
                t_seg1 = boundaries[seg_idx + 1]
                # Snapshot at segment start so analytical_jac has valid k-values.
                # The ODE itself evaluates settings live; the snap is only used by
                # analytical_jac as an approximation (correct at t_seg0, slightly
                # stale within the segment — still far better than an empty snap).
                if _jac_mode == 'analytic':
                    _make_snap(y_seg, t_seg0)
                _M_seg_start = self.get_M(t_seg0)
                t_eval_seg = self.t_span[(self.t_span >= t_seg0) & (self.t_span <= t_seg1)]
                if len(t_eval_seg) < 2 or t_eval_seg[-1] < t_seg1 - 0.5:
                    t_eval_seg = np.union1d(t_eval_seg, [t_seg1])
                _atol_vec = np.maximum(_atol_floor, _rtol * np.maximum(y_seg, 0.0))
                seg_sol = solve_ivp(
                    system_ode,
                    [t_seg0 - _t_offset, t_seg1 - _t_offset], y_seg,
                    method=solver_method_cont,
                    t_eval=t_eval_seg - _t_offset,
                    max_step=step_limit, rtol=_rtol, atol=_atol_vec,
                    jac=analytical_jac if _jac_mode == 'analytic' else None)
                if not seg_sol.success:
                    print(f"\n[WARNING] Segment {seg_idx+1}/{n_segs} "
                          f"({t_seg0:.0f}-{t_seg1:.0f}s): {seg_sol.message}")
                # Skip first point of every segment: the initialization already
                # provides t=t_span[0] for seg_idx=0, and the previous segment's
                # last point is the boundary for seg_idx>0.  Without this skip,
                # t=t_span[0] appears twice (once from init, once from sol.t[0]),
                # the second occurrence with k=0 in the kv export — a spurious artefact.
                # Defensive: if solver returns y as a plain list (can happen when atol
                # contains NaN from a prior stalled segment), convert to numpy array.
                _sol_y = seg_sol.y
                if isinstance(_sol_y, list):
                    _sol_y = np.column_stack(_sol_y) if _sol_y else np.empty((len(y_seg), 0))
                seg_t_list.append(seg_sol.t[1:] + _t_offset)
                seg_y_list.append(_sol_y[:, 1:])
                y_seg = _sol_y[:, -1] if _sol_y.shape[1] > 0 else y_seg
                # Sanitize: replace NaN/Inf from a stalled solver with 0 to prevent
                # cascading failures in subsequent segments.
                if not np.all(np.isfinite(y_seg)):
                    print(f"\n[WARNING] Segment {seg_idx+1}: non-finite concentrations "
                          f"after solver failure — clamping to 0 for next segment.")
                    y_seg = np.where(np.isfinite(y_seg), y_seg, 0.0)

                # Thermal expansion at segment boundary.
                # When T or P jumps discontinuously (piecewise ENZ), all concentrations
                # must be rescaled to preserve mixing ratios immediately after the jump:
                #   y_new = y_old × M(T_new) / M(T_old)
                # The ODE works in molec/cm³ and cannot apply this automatically.
                # Correct check: compare M just BEFORE the boundary (= at t_seg1) with
                # M just AFTER (= at t_seg1 + epsilon). The boundary is at t_seg1 so the
                # NEXT segment starts at T_new. Record output BEFORE expanding (matches
                # FACSIMILE convention: output uses pre-transition concentrations).
                _M_at_end   = self.get_M(t_seg1)
                # Use t_seg1 + 1e-3 (not 1e-6) to avoid floating-point cancellation:
                # t_seg1 = t_boundary - 1e-6, so (t_seg1 + 1e-6) == t_boundary exactly,
                # which is still BEFORE the +1ns-shifted ENZ breakpoint.
                _M_after    = self.get_M(t_seg1 + 1e-3)
                if _M_at_end > 0 and abs(_M_after / _M_at_end - 1.0) > 1e-10:
                    y_seg = y_seg * (_M_after / _M_at_end)

                elapsed = time.time() - self.real_start_time
                print(f"  ... segment {seg_idx+1}/{n_segs} done  "
                      f"({t_seg0:.0f}–{t_seg1:.0f}s, {elapsed:.1f}s elapsed)", end='\r')
        print()

        # ── Profiling summary ─────────────────────────────────────────────────
        _n = max(_prof['calls'], 1)
        _total = (_prof['snap_read'] + _prof['ctx_data'] + _prof['elog']
                  + _prof['rates'] + _prof['stoich'] + _prof['other'])
        print(f"  [PROF] system_ode called {_n}x  total={_total:.2f}s  per_call={_total/_n*1000:.3f}ms")
        for _k, _lbl in [('snap_read','snap/ctx_data'), ('ctx_data','ctx_data(live)'),
                          ('elog','ELOG-evaluator'), ('rates','_compute_rates'),
                          ('stoich','stoichiometry'), ('other','other')]:
            _s = _prof[_k]
            if _s > 0.001:
                print(f"         {_lbl:20s}  {_s:7.3f}s  {_s/_total*100:5.1f}%  {_s/_n*1000:.3f}ms/call")

        # Stitch segments into a single solution object
        all_t = np.concatenate(seg_t_list)
        all_y = np.concatenate(seg_y_list, axis=1)

        # Wrap in a namespace that _export_results expects (sol.t and sol.y)
        class _SolResult:
            pass
        self.sol = _SolResult()
        self.sol.t = all_t
        self.sol.y = all_y
        self.sol.success = True

    def _export_results(self):
        print("\n>>> [DATA] Exporting results to CSV...")

        # Transpose sol.y so rows are time steps and columns are species.
        # Clip negatives here (solver internal arithmetic can produce small negatives near 0).
        df = pd.DataFrame(np.maximum(self.sol.y, 0.0).T, columns=self.solver.species, index=self.sol.t)
        df.index.name = "TIME_s"

        # Settings reporting convention (matches FACSIMILE):
        # At output time t_i the c-values reflect the step [t_{i-1}, t_i] which was
        # computed using settings from ENZ row i-1 (read at t_{i-1}).  The s-values
        # in the output row should therefore also come from t_{i-1}, so they describe
        # exactly the settings that produced the accompanying c-values.
        # Implementation: evaluate ctx_data at sol.t[k-1] for output row k (k≥1).
        # This is robust at any timestamp scale (no float64 precision issue).
        _s_eval_t = np.concatenate([[self.sol.t[0]], self.sol.t[:-1]])

        # Calculate Air Density (M) at the (shifted) settings time
        df['M'] = [self.get_M(t) for t in _s_eval_t]

        # Build evaluation context: ODE species + M + ENZ inputs under EASY names.
        # Output mirrors the FACSIMILE .cs structure: all c (concentrations) and
        # s (settings) under their plain EASY-script names — no SAPHIR_ prefix.
        _eval_ctx = {col.upper(): df[col].values.astype(float) for col in df.columns}
        _eval_ctx.update({'np': np, 'EXP': np.exp, 'LOG': np.log,
                          'LOG10': np.log10, 'AMAX': np.maximum, 'AMIN': np.minimum,
                          'ABS': np.abs, 'SQRT': np.sqrt,
                          'COS': np.cos, 'SIN': np.sin, 'TAN': np.tan})

        # Only output columns that are defined in the EASY script (c or s entries).
        # Extra ENZ columns (TEMP, PRESS, Q_* switches) are NOT in the EASY script
        # and should not appear in the cs output — keep the output clean and
        # consistent with what FACSIMILE outputs.
        # _mechanism_s_names: s_entry names collected from mechanism_files parsing
        # (in elog mode these are already in self.mechanism.s_entries).
        _easy_names_upper = ({e.name.upper() for e in self.mechanism.s_entries
                               if not getattr(e, 'is_synthetic', False)}
                             | {s.upper() for s in self.solver.species}
                             | getattr(self, '_mechanism_s_names', set()))

        # Add ctx_data (ENZ inputs) under their EASY names (T, HV, JNO2, etc.)
        # Evaluated at _s_eval_t (shifted) so reported values match the step-start snap.
        for k, v_func in self.ctx_data.items():
            k_up = k.upper()
            if k_up in ('TIME', _MODEL_TIME):
                continue
            if callable(v_func):
                try:
                    vals = v_func(_s_eval_t)
                    if isinstance(vals, (float, int)):
                        vals = np.full(len(df), float(vals))
                    if k_up not in _eval_ctx:    # don't overwrite ODE species
                        _eval_ctx[k_up] = vals
                    if k_up not in df.columns and k_up in _easy_names_upper:
                        df[k_up] = vals          # only if in EASY script
                except Exception:
                    pass

        # Build export active_constraints: same alias logic as system_ode.
        # ENZ-sourced env_map variables (and their T/TEMP P/PRESS aliases) must not
        # be overwritten by CONST entries from idl_parameters in var_assignments.
        # _ctx_data_protected raw aliases (e.g. H2O_IN) are also protected.
        # Non-ELOG mode: protect env_map SAPHIR File variables from being overwritten.
        # In ELOG mode these aren't in ctx_data (no renaming), so nothing to protect.
        _export_env_guard = set()
        if not self.cfg.get('elog_path'):
            for _ek, _em in self.cfg.get('env_map', {}).items():
                if _em.get('type') == 'SAPHIR File' and _ek.upper() in _eval_ctx:
                    _export_env_guard.add(_ek.upper())
            for _a, _b in (('TEMP', 'T'), ('T', 'TEMP'), ('PRESS', 'P'), ('P', 'PRESS')):
                if _a in _export_env_guard and _b.upper() in _eval_ctx:
                    _export_env_guard.add(_b.upper())

        _ode_species_upper = {s.upper() for s in self.solver.species}

        if self._s_vec:
            # ELOG mode: evaluate s_vec in topological order using pre-compiled code.
            # Build vectorized ENZ arrays over _s_eval_t.
            for _e in self._enz_vec:
                _fn = self._enz_providers.get(_e.name)
                if _fn:
                    try:
                        _arr = _fn(_s_eval_t)
                        _e.value = _arr if isinstance(_arr, np.ndarray) else np.full(len(df), float(_arr))
                    except Exception:
                        _e.value = np.zeros(len(df))
                if _e.name.upper() not in _eval_ctx:   # don't overwrite ODE species
                    _eval_ctx[_e.name.upper()] = _e.value

            # Build a name→value map from the ENZ vec for O(1) INPUT() lookup.
            # This mirrors update_s_vec() in the ODE: INPUT entries always read
            # from the raw ENZ column, never from _eval_ctx (which can be
            # overwritten by a CONST() definition for the same name).
            _enz_export_map = {_e.name.upper(): _e.value for _e in self._enz_vec}
            if getattr(self, '_live_on', False):
                # live settings: the model time of the output row itself (the ENZ inputs
                # keep the convention above: those of the interval that ends at the row)
                _eval_ctx[_MODEL_TIME] = self.sol.t - float(getattr(self, '_t_first', self.sol.t[0]))

            _held_warned = set()

            def _held_columns():
                """A held species is written with the value the calculation used.  The setting of the same name,
                evaluated again for the output, is what the loop above put into the column; it is compared with
                the values recorded at every settings snapshot (self._held_log).  Where they agree (1e-6) the
                column stays as it is; where not, the recorded values replace it and a warning names the species:
                the output never shows a value the calculation did not use."""
                _log = getattr(self, '_held_log', None)
                if not _log or not getattr(self, '_held', None):
                    return
                _ts = np.array(sorted(_log), dtype=np.float64)
                _vals = np.array([_log[_t] for _t in _ts], dtype=np.float64)
                _t_out = np.asarray(self.sol.t, dtype=np.float64)
                if len(_t_out) != len(df):
                    return
                # the value of an output row is the one in force during the interval that ends at the row:
                # the last snapshot before the output time (the first snapshot for the first row)
                _ix = np.maximum(np.searchsorted(_ts, _t_out, side='left') - 1, 0)
                for _j, (_hi, (_hname, _hc)) in enumerate(self._held.items()):
                    if _hname not in df.columns:
                        continue
                    _used = _vals[_ix, _j]
                    _shown = np.asarray(df[_hname], dtype=np.float64)
                    if _shown.shape == _used.shape and np.allclose(_shown, _used, rtol=1e-6, atol=0.0):
                        continue
                    df[_hname] = _used
                    _eval_ctx[_hname] = _used
                    if _hname not in _held_warned:
                        _held_warned.add(_hname)
                        with np.errstate(all='ignore'):
                            _rel = np.abs(_shown - _used) / np.maximum(np.abs(_used), np.abs(_shown))
                        _rel = np.where(np.isfinite(_rel), _rel, 0.0)
                        _w = int(np.argmax(_rel))
                        print(f"  [HELD] WARNING: {_hname} = CONST({self._held_text[_hi]}) evaluated for the output "
                              f"differs from the value the calculation used (row {_w}: {_shown[_w]:.6e} against "
                              f"{_used[_w]:.6e} cm-3).  The output shows the value that was used.")

            def _eval_svec_export():
                for _entry in self._s_vec_ordered:
                    _input_col = getattr(_entry, '_input_col', None)
                    _code      = getattr(_entry, '_code', None)
                    try:
                        if _input_col is not None:
                            # Always resolve INPUT from ENZ vec (consistent with ODE)
                            _raw = _enz_export_map.get(_input_col)
                            _result = (_raw if isinstance(_raw, np.ndarray) and _raw.shape == (len(df),)
                                       else np.zeros(len(df)))
                        elif _code is not None:
                            _result = eval(_code, {"__builtins__": {}}, _eval_ctx)
                        else:
                            continue
                        if isinstance(_result, (int, float)):
                            _result = np.full(len(df), float(_result))
                        if isinstance(_result, np.ndarray) and _result.shape == (len(df),):
                            _eval_ctx[_entry.name] = _result
                            if not getattr(_entry, 'is_synthetic', False):
                                df[_entry.name] = _result   # synthetic entries: ODE only, not in cs
                    except Exception:
                        pass
                _held_columns()
            _eval_svec_export()
        else:
            # Non-ELOG mode: old 3-pass var_assignments loop.
            for _pass in range(3):
                for _prot in self._ctx_data_protected:
                    if _prot in self.ctx_data:
                        try:
                            _eval_ctx[_prot] = self.ctx_data[_prot](_s_eval_t)
                        except Exception:
                            pass
                for var_name, compiled_expr in self.var_assignments:
                    if var_name in self._ctx_data_protected:
                        continue
                    if var_name in _export_env_guard and var_name not in self._idl_params_upper:
                        continue
                    if var_name in _ode_species_upper:
                        continue
                    try:
                        result = eval(compiled_expr, globals(), _eval_ctx)
                        if isinstance(result, (int, float)):
                            result = np.full(len(df), float(result))
                        if isinstance(result, np.ndarray) and result.shape == (len(df),):
                            _eval_ctx[var_name] = result
                            df[var_name] = result
                    except Exception:
                        pass

        # --- O1D pseudo-steady-state correction ------------------------------------
        # O1D has a lifetime of ~1 ns (quenched mainly by N2 and O2).  The ODE
        # solver (atol=1e4) cannot resolve it accurately — atol is ~10⁶× the
        # actual PSS value (~0.01 molec/cm³), so the integrated column carries
        # numerical noise / an initial-condition spike.  Replace with the
        # analytical PSS:  [O1D]_pss = J1·[O3] / (k_N2·[N2] + k_O2·[O2] + k_H2O·[H2O])
        # O1D: always export as PSS — either replacing an ODE column (legacy path where
        # O1D was kept in the ODE) or adding it fresh (current path where O1D is PSS-only).
        if 'O1D' in df.columns or 'O1D' in getattr(self, '_pss_species', set()):
            # Dynamic O1D PSS from mechanism reactions (vectorised over all time steps).
            _o1d_pss = self._pss_o1d(_eval_ctx)
            if isinstance(_o1d_pss, np.ndarray) and _o1d_pss.shape == (len(df),):
                pass
            else:
                _o1d_pss = np.full(len(df), float(_o1d_pss))
            df['O1D'] = _o1d_pss
            _eval_ctx['O1D'] = _o1d_pss
            if self._s_vec and any('O1D' in getattr(_e, '_code', None).co_names
                                   for _e in self._s_vec_ordered if getattr(_e, '_code', None) is not None):
                # settings that use the PSS value (e.g. DO3 = CONST(2.2e-10*O1D*H2O + ...)): second
                # settings pass, as in the row snapshot (FR 2026-11-14; before: NaN in the .cs)
                _eval_svec_export()
                _o1d_pss = self._pss_o1d(_eval_ctx)
                if not (isinstance(_o1d_pss, np.ndarray) and _o1d_pss.shape == (len(df),)):
                    _o1d_pss = np.full(len(df), float(_o1d_pss))
                df['O1D'] = _o1d_pss
                _eval_ctx['O1D'] = _o1d_pss
            print("  [O1D] PSS concentration written to output (dynamic from mechanism reactions)")

        # --- O atom export: disabled (was post-process PSS overwrite) ---------------
        # FACSIMILE keeps O in the ODE state and reports values O(~10²) molec/cm³,
        # which is ~100× smaller than the analytical PSS J4·NO2/k_O+O2+M (~10⁴).
        # The PSS overwrite produced spurious +10880% bias in the diagnostic.
        # Per commit 5da582f, JUICE keeps O in the ODE — leave the raw ODE state in
        # the export so comparisons reflect what the solver actually computes.
        if False and 'O' in df.columns:
            _T   = (df['TEMP'].values if 'TEMP' in df.columns else
                    df['T'].values    if 'T'    in df.columns else
                    np.full(len(df), 298.15))
            _M   = df['M'].values
            _HV  = df['HV'].values  if 'HV'  in df.columns else np.ones(len(df))
            _no2 = df['NO2'].values if 'NO2' in df.columns else np.zeros(len(df))
            _o3  = df['O3'].values  if 'O3'  in df.columns else np.zeros(len(df))
            _no3 = df['NO3'].values if 'NO3' in df.columns else np.zeros(len(df))
            _j4  = df['J4'].values  if 'J4'  in df.columns else np.zeros(len(df))
            _j2  = df['J2'].values if 'J2' in df.columns else np.zeros(len(df))   # O3 + hv → O
            _j6  = df['J6'].values if 'J6' in df.columns else np.zeros(len(df))   # NO3 + hv → NO2 + O
            # J4/J2/J6 are already scaled by HV from the ODE evaluation.
            # No threshold: HV=0.5 must give J*0.5, not J*0.
            _N2  = 0.7809 * _M
            _O2  = 0.2095 * _M
            _ks  = (5.6e-34 * _N2 + 6.0e-34 * _O2) * ((_T / 300.0) ** -2.6) * _O2
            _o_prod = (np.maximum(_j4, 0.0) * np.maximum(_no2, 0.0) +
                       np.maximum(_j2, 0.0) * np.maximum(_o3,  0.0) +
                       np.maximum(_j6, 0.0) * np.maximum(_no3, 0.0))
            df['O'] = np.where(_ks > 0, _o_prod / np.maximum(_ks, 1e-30), 0.0)
            print("  [O]   Replaced ODE output with pseudo-steady-state (J4·NO2+J2·O3+J6·NO3)/k_O+O2+M")

        # Y background: diagnostic column showing background VOC concentration (molec/cm³)
        if self.cfg.get('artifacts', {}).get('y_active', False):
            try:
                y_eqn = str(self.cfg['artifacts']['y_eqn'])
                df['Y'] = eval(y_eqn, {"__builtins__": None}, {"M": df['M'].values}) * 1e-9 * df['M'].values
            except Exception:
                pass

        # OH reactivity [s-1] as a column of the .cs (option koh_column): the sum over the reactions that consume OH
        # of k x the other reactants, from the same rate constants as the rate files, so the same numbers as the
        # column kOH of the .pd.  It needs no .kv / .pd: without the rate files only the rate constants of the
        # reactions of OH are kept.  The rate constants are then evaluated before the .cs is written.
        # The rate output has two parts that can be chosen apart: the tables .kv / .pd (option rate_tables) and the
        # viewer's rate files <stem>_kinetics.npz + <stem>_reactions.csv (option rate_npz).  Without these options
        # both follow export_kv_pd -- but for the rate files of a run whose compact file holds the rate tables: the
        # viewer reads the rates from the table kv of <stem>.cs.h5 (run_rates), so the two files would only repeat
        # it (a GECKO-A nonanal run: 0.3 GB and 20 to 60 s).  rate_npz = true writes them all the same.
        _want_tables, _want_npz, _want_koh = self._rate_output()
        _rates_in_h5 = _want_tables and self._out_fmt() in ('h5', 'both')
        _want_rates = _want_tables or _want_npz
        self._stage_begin(len(df), len(df.columns) + 1, _want_tables, _want_npz)
        _kin = None
        if _want_koh:
            try:
                _t0_koh = time.time()
                _kin = self._kinetics_compute(df, koh_only=not _want_rates)
                if _kin.get('koh') is not None:
                    import warnings as _w
                    with _w.catch_warnings():              # one more column on a table of many: no advice needed
                        _w.simplefilter('ignore')
                        df['KOH'] = _kin['koh']
                    print(f"  [KOH] OH reactivity of {_kin['oh_name']} ({_kin['n_oh']} reactions) written as column KOH "
                          f"of the results ({time.time() - _t0_koh:.0f} s)")
                else:
                    print("  [KOH] not written: neither OH nor GHO is a species of this mechanism "
                          "(option koh_species names the OH radical of the script)")
            except Exception as _e_koh:
                print(f"  [KOH] not written: {type(_e_koh).__name__}: {_e_koh}")
                _kin = None

        out_path = os.path.join(self._outdir(), f"{self._stem}.cs")
        if self._out_fmt() in ('h5', 'both'):
            self._h5_write('cs', df, fresh=True)
        if self._out_fmt() != 'h5':
            _write_csv(out_path, df, _juice_header(self._stem, getattr(self, '_ode_backend', 'python')), file_type='cs')
            print(f"  ... Saved to {out_path}")
        else:
            out_path = os.path.join(self._outdir(), f"{self._stem}.cs.h5")
            print("  ... text .cs not written (output_format = h5)")

        # Export kv/pd only when requested ("export_kv_pd" in the scenario JSON: the Run step's
        # "Also write the reaction rates and production/loss budgets" box, run_benchmark.py --kv-pd)
        if _want_rates:
            if _kin is None or _kin.get('koh_only'):
                _kin = self._kinetics_compute(df)
            self._kinetics_write(df, _kin, tables=_want_tables, npz=_want_npz)
            _kin = None
            self._row_rates = None                    # the arrays of the rates are no longer needed
            if not _want_tables:
                print("  (.kv / .pd tables not written: option rate_tables is off)")
            if not _want_npz and _rates_in_h5:
                print(f"  (_kinetics.npz and _reactions.csv not written: the viewer reads the rates from the table kv "
                      f"of {self._stem}.cs.h5; option rate_npz = true writes them too)")
            elif not _want_npz:
                print("  (rate files of the viewer, _kinetics.npz and _reactions.csv, not written: option rate_npz is "
                      "off; Process Analysis, Reactivity and Pathways need them)")
        else:
            print("  (kv/pd export skipped — tick 'Also write the reaction rates and production/loss "
                  "budgets' on the Run step, or set \"export_kv_pd\": true in the scenario JSON)")

        return self._stage_finish(out_path)

    # ── the result files on this computer first, then to the run folder (option local_write) ──────────────────
    def _outdir(self):
        """The folder the result files are written into: the run folder, or the local folder of _stage_begin."""
        return getattr(self, '_stage_dir', '') or self.root

    def _solver_setting(self, key, default=None):
        """A run option: the scenario file, else [solver] of the settings file, else `default`."""
        if self.cfg.get(key) is not None:
            return self.cfg.get(key)
        try:
            import tomllib as _tl
            _tp = getattr(self, '_toml_path', None) or os.path.join(_JUICE_ROOT, "settings.toml")
            with open(_tp, 'rb') as _fh:
                _v = _tl.load(_fh).get('solver', {}).get(key)
            return default if _v is None else _v
        except Exception:
            return default

    def _output_bytes(self, n_t, n_cs, want_tables, want_npz):
        """Size of the result files of this run, estimated before they are written [bytes]: text 14 characters a
        value, the compact file 4 (float32) or 8 bytes, the npz file at most its two float32 arrays."""
        n_rxn = len(self.mechanism.reactions) if self.mechanism is not None else 0
        n_sp = len(getattr(self.solver, 'species', []) or [])
        cols = n_cs + ((2 * n_rxn + 2 * n_sp + 2) if want_tables else 0)
        fmt = self._out_fmt()
        total = 0.0
        if fmt != 'h5':
            total += n_t * cols * 14.0 + cols * 100.0
        if fmt in ('h5', 'both'):
            total += n_t * cols * (8.0 if str(self.cfg.get('h5_dtype', 'float32')).lower() == 'float64' else 4.0)
        if want_npz:
            total += n_t * 2.0 * n_rxn * 4.0 + n_rxn * 200.0
        return total

    def _stage_begin(self, n_t, n_cs, want_tables, want_npz):
        """Decide where the result files are written.  Option local_write:
          auto (default)  a run folder on a network drive: the files are written into a folder on this computer and
                          moved to the run folder at the end, one piece each, when this computer has the space for
                          them; a run folder on a disk of this computer is written directly, as before
          true            the local folder first whatever the run folder is;   false   always directly.
        Option local_write_dir names the local folder (default: the temporary folder of the system).
        Why: the compact file and the rate tables are written in many small pieces; over a network that takes
        minutes (a GECKO-A nonanal run: 231 s on a network drive, about 40 s on the local disk), one copy of the
        finished file is much faster.  Until the move the run folder holds no result file of this run."""
        self._stage_dir = ''
        mode = str(self._solver_setting('local_write', 'auto')).strip().lower()
        if mode in ('0', 'false', 'no', 'off'):
            return
        forced = mode in ('1', 'true', 'yes', 'on')
        if not forced and not _is_network_path(self.root):
            return
        import shutil
        import tempfile
        need = self._output_bytes(n_t, n_cs, want_tables, want_npz)
        base = str(self._solver_setting('local_write_dir', '') or '').strip() or tempfile.gettempdir()
        try:
            if _is_network_path(base):
                print(f"  [OUTPUT] written straight into the run folder: the folder for local writing, {base}, is on a "
                      "network drive itself (option local_write_dir)")
                return
            os.makedirs(base, exist_ok=True)
            free = shutil.disk_usage(base).free
            if free < need * 1.2 + 1.0e9:
                print(f"  [OUTPUT] written straight into the run folder: the result files need about {need / 1e9:.1f} GB "
                      f"and {base} has {free / 1e9:.1f} GB free (option local_write; local_write_dir names another folder)")
                return
            self._stage_dir = tempfile.mkdtemp(prefix=f"juice_{self._stem}_", dir=base)
        except OSError as _e:
            print(f"  [OUTPUT] written straight into the run folder: no local folder ({type(_e).__name__}: {_e})")
            self._stage_dir = ''
            return
        print(f"  [OUTPUT] the result files are written on this computer first ({self._stage_dir}; about "
              f"{need / 1e9:.1f} GB, {free / 1e9:.0f} GB free) and moved to {self.root} at the end "
              "(option local_write; false: straight into the run folder)")

    def _stage_finish(self, out_path):
        """Move the result files from the local folder to the run folder: each is copied under the name
        <file>.part and gets its name when it is complete, so a file with the name of a result is always a whole
        one; the time of the file is kept.  Returns the path of the results in the run folder."""
        stage = getattr(self, '_stage_dir', '')
        if not stage:
            return out_path
        import shutil
        names = sorted(os.listdir(stage))
        print(f"  [OUTPUT] moving {len(names)} result file(s) to {self.root} ...")
        _t0 = time.time(); _total = 0
        try:
            os.makedirs(self.root, exist_ok=True)
            for name in names:
                src, dst = os.path.join(stage, name), os.path.join(self.root, name)
                _st = os.stat(src); _t1 = time.time()
                shutil.copyfile(src, dst + '.part')
                os.replace(dst + '.part', dst)
                os.utime(dst, (_st.st_atime, _st.st_mtime))
                os.remove(src)
                _dt = max(time.time() - _t1, 1e-3); _total += _st.st_size
                print(f"  ... {name}: {_st.st_size / 1e6:.0f} MB in {_dt:.0f} s ({_st.st_size / 1e6 / _dt:.0f} MB/s)")
            os.rmdir(stage)
        except OSError as _e:
            self._stage_keep = True
            raise RuntimeError(f"the result files could not be moved to the run folder {self.root} "
                               f"({type(_e).__name__}: {_e}).  The run itself is complete: the files that are not in "
                               f"the run folder yet are in {stage}; copy them from there.")
        self._stage_dir = ''
        print(f"  [OUTPUT] moved: {_total / 1e6:.0f} MB in {time.time() - _t0:.0f} s")
        return os.path.join(self.root, os.path.basename(out_path))

    def _stage_abandon(self):
        """A run that failed before its result files were complete: the local folder with the pieces is removed
        (after a failed move the complete files stay there, and the error names the folder)."""
        stage = getattr(self, '_stage_dir', '')
        if not stage or getattr(self, '_stage_keep', False) or not os.path.isdir(stage):
            return
        try:
            import shutil
            shutil.rmtree(stage)
            print(f"  [OUTPUT] the unfinished result files in {stage} were removed")
        except OSError as _e:
            print(f"  [OUTPUT] unfinished result files are left in {stage} ({type(_e).__name__}: {_e})")

    def _out_fmt(self):
        """output_format: cs = text .cs/.kv/.pd (default), h5 = <stem>.cs.h5 only, both"""
        v = str(self.cfg.get('output_format', 'cs')).strip().lower()
        return v if v in ('cs', 'h5', 'both') else 'cs'

    def _h5_write(self, group, frame=None, fresh=False, names=None, block=None):
        """One table of the run into <stem>.cs.h5 (juice_h5.py: one block per column, float32 unless h5_dtype = float64,
        zlib only with h5_compress).  Group cs gets kind / nC / formula per column from the species tables.
        The table is a DataFrame (index = time), or `names` with a function block(a, b) that returns the columns
        a..b-1 as an (n_t, b - a) array: the rate tables of a large mechanism (hundreds of thousands of columns)
        are then written from the arrays, without a DataFrame of that width."""
        import glob as _glob
        from juice.core import juice_h5 as _h5
        path = os.path.join(self._outdir(), f"{self._stem}.cs.h5")
        if frame is not None:
            names = [str(c) for c in frame.columns]
            block = lambda a, b: frame.iloc[:, a:b].values
            _time = frame.index.values
        else:
            names = [str(c) for c in names]
            _time = np.asarray(self.sol.t, dtype=np.float64)
        kind = nC = formula = None
        _tsvs = []
        if group == 'cs':
            _dirs = {self.root, os.path.dirname(str(self.cfg.get('elog_path') or '')) or self.root}
            _tsvs = [os.path.join(self.root, f"{self._stem}.species.tsv")] + sorted(
                p for d in _dirs for p in _glob.glob(os.path.join(d, '*species*.tsv')))
            try:
                kind, nC, formula = _h5.species_arrays(names, getattr(self.solver, 'species', []), _tsvs)
            except Exception as _e_sp:
                print(f"  [h5] formulas not stored: {type(_e_sp).__name__}: {_e_sp}")
                kind = nC = formula = None
        _dt = 'float64' if str(self.cfg.get('h5_dtype', 'float32')).lower() == 'float64' else 'float32'
        _opts = {k: self.cfg.get(k) for k in ('solver_method', 'rtol', 'ode_backend', 'ode_threads', 'live_settings',
                                               'koh_column', 'output_format', 'h5_dtype', 'h5_compress')
                 if self.cfg.get(k) is not None}
        _opts['cores_used'] = int(getattr(self, '_cores_used', 1))
        _t0 = time.time()
        _h5.write_table(path, group, _time, names, block, dtype=_dt,
                        compress=_as_bool(self.cfg.get('h5_compress'), False), kind=kind, nC=nC, formula=formula,
                        attrs={'scenario': self._stem},
                        root_attrs=({'header': _juice_header(self._stem, getattr(self, '_ode_backend', 'python')),
                                     'options': _opts} if group == 'cs' else None),
                        fresh=fresh, log=print)
        print(f"  ... h5 {group}: {len(names)} columns -> {path} ({time.time() - _t0:.0f} s, {_dt})")
        if group == 'cs':                      # the complete species tables the run used (juice_h5.add_species_table)
            try:
                _h5.add_species_table(path, _tsvs, names, log=print)
            except Exception as _e_sp:
                print(f"  [h5] species table not stored: {type(_e_sp).__name__}: {_e_sp}")

    def _rate_output(self):
        """What rate output this run writes: (tables .kv / .pd, rate files of the viewer, column KOH).
        Without the options rate_tables / rate_npz both follow export_kv_pd -- but for the rate files of a run
        whose compact file holds the rate tables (the viewer reads the rates from there)."""
        base = _as_bool(self.cfg.get('export_kv_pd'), False)
        tables = _as_bool(self.cfg.get('rate_tables'), base)
        in_h5 = tables and self._out_fmt() in ('h5', 'both')
        npz = _as_bool(self.cfg.get('rate_npz'), base and not in_h5)
        return tables, npz, _as_bool(self.cfg.get('koh_column'), False)

    def _oh_reactions(self):
        """(name of the OH radical or None, its index or -1, indices of the reactions that consume it)."""
        name = self._oh_species()
        idx = list(self.solver.species).index(name) if name else -1
        rx = [i for i, rxn in enumerate(self.mechanism.reactions)
              if idx >= 0 and any(r['idx'] == idx for r in getattr(rxn, 'reactants_parsed', []))]
        return name, idx, rx

    def _oh_species(self):
        """Name of the OH radical among the integrated species: option koh_species, else OH, else GHO (GECKO-A
        names carry the phase letter: gas-phase HO).  None when the mechanism has none of them."""
        names = set(self.solver.species)
        want = str(self.cfg.get('koh_species') or '').strip().upper()
        for n in ([want] if want else ['OH', 'GHO']):
            if n in names:
                return n
        return None

    def _export_kinetics(self, df):
        """The rate files of a run: rate constants and turnovers at every output time (_kinetics_compute), written
        as <stem>_kinetics.npz, <stem>_reactions.csv, .kv and .pd (_kinetics_write)."""
        self._kinetics_write(df, self._kinetics_compute(df))

    def _kinetics_compute(self, df, koh_only=False):
        """Re-evaluate all reaction rate constants and turnovers at every output timestep.

        koh_only: only the OH reactivity is wanted (option koh_column without the rate files).  The rate constants
        are evaluated in the same way, but only those of the reactions that consume OH are kept and no turnovers
        are calculated.  Returns a dict for _kinetics_write; 'koh' = OH reactivity [s-1] or None.

        Design for speed:
        - All env time series pre-extracted as numpy arrays (one vectorized call each).
        - Species matrix pre-extracted as numpy (n_t × n_species) — no pandas per-step.
        - Rate-constant loop: only unavoidable per-timestep work (scalar ctx + compiled eval).
        - Turnover computation: fully vectorized in numpy AFTER the k loop — no Python
          loop over (timestep × reaction).

        Saves:
        - simulation_kinetics.npz  : compressed float32 arrays (n_t × n_rxn)
            keys: 'time_s', 'k_values', 'turnovers' (molec/cm³/s)
        - simulation_reactions.csv : human-readable reaction manifest
        M is already in simulation_results.csv.
        """
        n_t   = len(self.sol.t)
        n_rxn = len(self.mechanism.reactions)

        _species_names = list(self.solver.species)
        _compute_rates = self._compute_rates_fn
        # reactions that consume OH (for the OH reactivity)
        _oh_name, _oh_idx, _oh_rx = self._oh_reactions()
        _oh_rx_arr = np.array(_oh_rx, dtype=np.int64)

        # The rows taken during the run (_RowRates, option rates_in_run), when every output row has one: the
        # rate constants and turnovers the calculation worked with.  Otherwise they are evaluated here again.
        _rr = getattr(self, '_row_rates', None)
        if _rr is not None and not _rr.complete(n_t):
            print("  [RATES] the rows taken during the run are not used ("
                  + (_rr.error or f"{_rr.n} rows for {n_t} output times") + "): the rates are calculated again")
            _rr = None
        if _rr is not None and not koh_only and _rr.oh is not None:
            _rr = None                                  # only the reactions of OH were kept
        if _rr is not None and koh_only and _rr.oh is not None and not np.array_equal(_rr.oh, _oh_rx_arr):
            _rr = None
        if _rr is not None:
            print(f"\n>>> [DATA] Reaction kinetics: rate constants{'' if koh_only else ' and turnovers'} of the "
                  f"{n_t} output rows were taken during the run ({_rr.seconds:.1f} s; option rates_in_run)")
        else:
            print("\n>>> [DATA] Computing reaction kinetics (k-values + turnovers)..." if not koh_only else
                  "\n>>> [DATA] Computing the rate constants of the reactions of OH (OH reactivity)...")

        # ── PRE-EXTRACT: species concentrations as contiguous numpy matrix ─────────
        # df[col].iloc[t_i] in a loop is ~100× slower than numpy indexing.
        # Only keep species that are actually ODE columns in df.
        _sp_cols    = [s for s in _species_names if s in df.columns]
        _sp_missing = [s for s in _species_names if s not in df.columns]
        y_matrix = np.maximum(df[_sp_cols].values.astype(np.float64), 0.0)  # (n_t, len(_sp_cols))
        _sp_idx_map = {s: i for i, s in enumerate(_sp_cols)}  # species → column in y_matrix

        # ── PRE-EXTRACT: env time series by calling interpolators vectorized ───────
        # Same 1-ns shift as _export_results: s-values reflect settings from the
        # Same FACSIMILE convention as _export_results: k-values at t_i reflect
        # the ENZ settings from t_{i-1} (the settings that produced the c-values at t_i).
        _kv_eval_t = np.concatenate([[self.sol.t[0]], self.sol.t[:-1]])
        # Non-ELOG mode: env_map SAPHIR File variables must not be overwritten.
        # In ELOG mode _ctx_data_protected already covers all ENZ aliases.
        _kv_env_guard = set()
        if not self.cfg.get('elog_path'):
            for _ke, _em in self.cfg.get('env_map', {}).items():
                if _em.get('type') == 'SAPHIR File':
                    _kv_env_guard.add(_ke.upper())

        env_arrs = {}   # key.upper() → numpy array shape (n_t,)
        for k_env, v_func in self.ctx_data.items():
            try:
                arr = v_func(_kv_eval_t)
                if not isinstance(arr, np.ndarray):
                    arr = np.full(n_t, float(arr))
                env_arrs[k_env.upper()] = arr.astype(np.float64)
            except Exception:
                pass

        # Pre-extract M and T arrays (used every step)
        M_arr = df['M'].values.astype(np.float64) if 'M' in df.columns else \
                np.array([self.get_M(t) for t in _kv_eval_t])
        T_arr = env_arrs.get('TEMP', np.full(n_t, 298.15))

        # O1D PSS array — populated during the k-loop below and injected into
        # env_arrs so the vectorised turnover loop can use it as a reactant array.
        _o1d_pss_arr = np.zeros(n_t) if 'O1D' in getattr(self, '_pss_species', set()) else None

        # Effective env-reactant arrays — filled during the k-loop from the FULL
        # evaluated ctx (after var_assignments / CONST overrides).  This guarantees
        # v = k × [A] × [B] always uses the same context as k, regardless of whether
        # a reactant is driven by ENZ, env_map, CONST override, or PSS formula.
        _all_env_reactant_names = {
            r['name']
            for rxn in self.mechanism.reactions
            for r in rxn.reactants_env
        }
        _eff_env_arrs = {name: np.zeros(n_t) for name in _all_env_reactant_names}

        # H2O array — no automatic unit conversion; EASY script defines units.
        # A scenario without H2O (neither species nor setting) is allowed (FR 2026-11-14).
        h2o_arr = df['H2O'].values.astype(np.float64) if 'H2O' in df.columns else None
        if getattr(self, '_live_on', False) and _MODEL_TIME in env_arrs:
            env_arrs[_MODEL_TIME] = self.sol.t - float(getattr(self, '_t_first', self.sol.t[0]))

        # ── RATE-CONSTANT LOOP (per-timestep, scalar ctx) ─────────────────────────
        # This cannot be fully vectorized because the compiled rate expressions
        # contain scalar math (exp, KMT functions, etc.).  Everything else is
        # optimised: numpy indexing instead of pandas, pre-extracted arrays instead
        # of repeated interpolation calls.
        if _rr is not None:
            k_arr = _rr.k if (_rr.oh is None) == (not koh_only) else _rr.k[:, _oh_rx_arr]
            for _ni, _nn in enumerate(_rr.env_names):
                if _nn in _eff_env_arrs:
                    _eff_env_arrs[_nn] = _rr.env[:, _ni]
        else:
            k_arr  = np.zeros((n_t, len(_oh_rx) if koh_only else n_rxn), dtype=np.float64)
        _k_loc = np.zeros(n_rxn)

        for t_i in range(n_t if _rr is None else 0):      # not with the rows of the run
            t_abs = self.sol.t[t_i]
            M_now = M_arr[t_i]
            T_now = T_arr[t_i]

            ctx = SafeDict()
            # Load env from pre-extracted arrays (fast numpy scalar)
            for k_up, arr in env_arrs.items():
                ctx[k_up] = float(arr[t_i])
            # H2O already converted
            if h2o_arr is not None:
                ctx['H2O'] = float(h2o_arr[t_i])
            ctx.update({"T": T_now, "TEMP": T_now, "M": M_now,
                        "np": np, "exp": np.exp, "EXP": np.exp,
                        "LOG10": np.log10, "log10": np.log10,
                        "LOG": np.log, "log": np.log, "SQRT": np.sqrt,
                        "COS": np.cos, "SIN": np.sin, "TAN": np.tan,
                        "AMAX": np.maximum, "AMIN": np.minimum})
            # Species from numpy (no pandas .iloc)
            for j, s in enumerate(_sp_cols):
                ctx[s] = float(y_matrix[t_i, j])
            # Evaluate settings via new vector system (ELOG) or old 3-pass (non-ELOG)
            if self._s_vec:
                from juice.core.evaluator import update_s_vec as _us, build_ctx as _bctx
                from juice.core.mechanism import CEntry
                _uenz_kv = getattr(self, '_enz_vec', [])
                for _e in _uenz_kv:
                    _e.value = float(env_arrs.get(_e.name.upper(), [0]*n_t)[t_i]
                                     if _e.name.upper() in env_arrs
                                     else env_arrs.get(_e.name, [0]*n_t)[t_i]
                                     if _e.name in env_arrs else 0.0)
                _c_kv = [CEntry(name=s, value=float(y_matrix[t_i, j]))
                         for j, s in enumerate(_sp_cols)]
                _us(self._s_vec, self._function_entries, _c_kv, _uenz_kv,
                    _ordered=self._s_vec_ordered)
                ctx.update(_bctx(self._s_vec, _c_kv, _uenz_kv))
            else:
                for _kv_pass in range(3):
                    for _prot in self._ctx_data_protected:
                        if _prot in env_arrs:
                            ctx[_prot] = float(env_arrs[_prot][t_i])
                    for var_name, comp_expr in self.var_assignments:
                        if var_name in self._ctx_data_protected:
                            continue
                        if var_name in _kv_env_guard and var_name not in self._idl_params_upper:
                            continue
                        try: ctx[var_name] = eval(comp_expr, globals(), ctx)
                        except:
                            if _kv_pass == 0: ctx[var_name] = 0.0

            # O1D PSS — dynamic from mechanism reactions
            if 'O1D' in getattr(self, '_pss_species', set()):
                ctx['O1D'] = float(self._pss_o1d(ctx))
                if self._s_vec and getattr(self, '_svec_uses_pss', False):
                    # a setting uses O1D: second settings pass with the PSS value (as _make_snap and the .cs export)
                    _c_kv.append(CEntry(name='O1D', value=ctx['O1D']))
                    _us(self._s_vec, self._function_entries, _c_kv, _uenz_kv,
                        _ordered=self._s_vec_ordered)
                    ctx.update(_bctx(self._s_vec, _c_kv, _uenz_kv))
                    ctx['O1D'] = float(self._pss_o1d(ctx))
                if _o1d_pss_arr is not None:
                    _o1d_pss_arr[t_i] = ctx['O1D']

            _eval_rates_full(_compute_rates, self.mechanism.reactions, ctx, _k_loc)
            k_arr[t_i] = _k_loc[_oh_rx_arr] if koh_only else _k_loc

            # Collect effective env-reactant values from the fully-evaluated ctx.
            # This is the same context used for k, so v = k × reactants is always
            # consistent — CONST overrides, PSS, and ENZ-driven values all correct.
            for _ename in _all_env_reactant_names:
                _eff_env_arrs[_ename][t_i] = max(float(ctx.get(_ename, 0.0)), 0.0)

            if (t_i + 1) % 400 == 0 or t_i == n_t - 1:
                print(f"  ... k-values {t_i + 1}/{n_t}")

        # ── OH REACTIVITY ─────────────────────────────────────────────────────────
        # kOH = Σ k_i × [non-OH ODE reactants] × [env reactants]  (s⁻¹)
        # Computed without [OH] in the product → valid even when [OH] = 0 (dark phase).
        _kOH_arr = np.zeros(n_t, dtype=np.float64) if _oh_idx >= 0 else None
        for _n, i in enumerate(_oh_rx):
            rxn = self.mechanism.reactions[i]
            _ki = k_arr[:, _n if koh_only else i].copy()
            _valid = True
            for r in getattr(rxn, 'reactants_parsed', []):
                if r['idx'] == _oh_idx:
                    continue  # skip OH itself
                _ci = _sp_idx_map.get(_species_names[r['idx']])
                if _ci is None:
                    _valid = False; break
                _yc = y_matrix[:, _ci]
                _ki *= _yc if r['coeff'] == 1.0 else _yc ** r['coeff']
            if _valid:
                for r in getattr(rxn, 'reactants_env', []):
                    _ec = _eff_env_arrs.get(r['name'])
                    if _ec is None:
                        if r['name'] == 'M':
                            _ec = M_arr
                        else:
                            _valid = False; break
                    _ecv = np.maximum(_ec, 0.0)
                    _ki *= _ecv if r['coeff'] == 1.0 else _ecv ** r['coeff']
            if _valid:
                _kOH_arr += _ki
        if koh_only:
            return {'koh': _kOH_arr, 'koh_only': True, 'oh_name': _oh_name, 'n_oh': len(_oh_rx)}

        # ── VECTORISED TURNOVER COMPUTATION ───────────────────────────────────────
        # v[t,i] = k[t,i] * prod_j( y[t,j]^c_j ) * prod_e( env[t,e]^c_e )
        # All env reactants (HV, DIL, Q*, O1D, …) come from _eff_env_arrs — filled
        # during the k-loop from the fully-evaluated ctx.  No special-casing needed.

        if _rr is not None:
            v_arr = _rr.v
        else:
            print("  ... computing turnovers (vectorised)...")
            v_arr = k_arr.copy()   # shape (n_t, n_rxn), start with k

        for i, rxn in enumerate(self.mechanism.reactions if _rr is None else ()):
            # ODE species reactants
            for r in rxn.reactants_parsed:
                col_i = _sp_idx_map.get(_species_names[r['idx']])
                if col_i is None:
                    v_arr[:, i] = 0.0
                    break
                y_col = y_matrix[:, col_i]           # shape (n_t,)
                if r['coeff'] == 1.0:
                    v_arr[:, i] *= y_col
                else:
                    v_arr[:, i] *= y_col ** r['coeff']
            # Env reactants: always use _eff_env_arrs — collected from the fully
            # evaluated ctx during the k-loop (same var_assignments / CONST overrides).
            # v = k × [A] × [B] is therefore always consistent with how k was computed.
            for r in rxn.reactants_env:
                r_name = r['name']
                env_col = _eff_env_arrs.get(r_name)
                if env_col is None:
                    if r_name == 'M':
                        env_col = M_arr
                    elif r_name == 'H2O':
                        env_col = h2o_arr
                    else:
                        v_arr[:, i] = 0.0
                        break
                if r['coeff'] == 1.0:
                    v_arr[:, i] *= np.maximum(env_col, 0.0)
                else:
                    v_arr[:, i] *= np.maximum(env_col, 0.0) ** r['coeff']

        np.nan_to_num(v_arr, nan=0.0, posinf=0.0, neginf=0.0, copy=False)
        return {'koh': _kOH_arr, 'koh_only': False, 'oh_name': _oh_name, 'n_oh': len(_oh_rx),
                'k_arr': k_arr, 'v_arr': v_arr}

    def _kinetics_write(self, df, kin, tables=True, npz=True):
        """Write the rate files from the arrays of _kinetics_compute: <stem>_kinetics.npz and <stem>_reactions.csv
        (what the viewer reads; `npz`), and the .kv / .pd tables (text, or groups of the .cs.h5 with output_format
        h5; `tables`)."""
        k_arr, v_arr = kin['k_arr'], kin['v_arr']
        n_t, n_rxn = k_arr.shape
        _kOH_arr = kin.get('koh')

        # ── BUILD REACTION MANIFEST ───────────────────────────────────────────────
        rxn_labels    = []
        rows_manifest = []
        for i, rxn in enumerate(self.mechanism.reactions):
            r_str  = ' + '.join(rxn.reactants) if rxn.reactants else '(none)'
            p_str  = ' + '.join(rxn.products)  if rxn.products  else '(none)'
            rate_e = getattr(rxn, 'rate_expression', getattr(rxn, 'rate_str', '?'))
            label  = f"R{i:05d}"
            rxn_labels.append(label)
            rows_manifest.append({"index": i, "label": label,
                                   "reactants": r_str, "products": p_str,
                                   "rate_expression": rate_e[:120]})

        # ── SAVE NPZ (internal format) ────────────────────────────────────────────
        if npz:
            npz_path = os.path.join(self._outdir(), f"{self._stem}_kinetics.npz")
            np.savez_compressed(npz_path,
                                time_s=self.sol.t.astype(np.float64),
                                k_values=k_arr.astype(np.float32),
                                turnovers=v_arr.astype(np.float32),
                                reaction_labels=np.array(rxn_labels))
            print(f"  ... Kinetics saved to {npz_path}  "
                  f"({n_rxn} reactions × {n_t} timesteps, float32)")

            man_path = os.path.join(self._outdir(), f"{self._stem}_reactions.csv")
            man_df = pd.DataFrame(rows_manifest)
            with open(man_path, 'w', newline='', encoding='utf-8') as _mfh:
                _mfh.write(f"# {_juice_header(self._stem, getattr(self, '_ode_backend', 'python'))}\n")
                man_df.to_csv(_mfh, index=False)
            print(f"  ... Reaction manifest saved to {man_path}")
        if not tables:
            return

        # ── KV: rate constants and turnover rates per reaction ────────────────────
        print("  ... writing kv (k-values + turnovers per reaction)...")
        kv_cols = {'TIME_s': self.sol.t}
        for i, lbl in enumerate(rxn_labels):
            r_str = rows_manifest[i]['reactants']
            p_str = rows_manifest[i]['products']
            hdr   = f"{lbl}:{r_str}-->{p_str}"[:60]
            kv_cols[f"k_{hdr}"] = k_arr[:, i]
            kv_cols[f"v_{hdr}"] = v_arr[:, i]
        kv_path = os.path.join(self._outdir(), f"{self._stem}.kv")
        if self._out_fmt() in ('h5', 'both'):
            # columns k_R00000, v_R00000, k_R00001, ... straight from the two arrays
            def _kv_block(a, b):
                _j = np.arange(a, b)
                _o = np.empty((n_t, b - a), dtype=np.float64)
                _ev = (_j % 2) == 0
                _o[:, _ev] = k_arr[:, _j[_ev] // 2]
                _o[:, ~_ev] = v_arr[:, _j[~_ev] // 2]
                return _o
            self._h5_write('kv', names=[c for c in kv_cols if c != 'TIME_s'], block=_kv_block)
            # the list of the reactions into the same file: with it the file alone gives the viewer the rates
            try:
                from juice.core import juice_h5 as _h5m
                _man_text = (f"# {_juice_header(self._stem, getattr(self, '_ode_backend', 'python'))}\n"
                             + pd.DataFrame(rows_manifest).to_csv(index=False, lineterminator="\n"))
                _h5m.write_reactions(os.path.join(self._outdir(), f"{self._stem}.cs.h5"), _man_text, n_rxn)
                print(f"  ... h5 reactions: the list of the {n_rxn} reactions (the viewer reads the rates from this file)")
            except Exception as _e_man:
                print(f"  [h5] list of the reactions not stored: {type(_e_man).__name__}: {_e_man}")
        if self._out_fmt() != 'h5':
            _write_csv(kv_path, pd.DataFrame(kv_cols).set_index('TIME_s'),
                       _juice_header(self._stem, getattr(self, '_ode_backend', 'python')), file_type='kv')
            print(f"  ... kv saved to {kv_path}")
        del kv_cols

        # ── PD: production and destruction rates per species ──────────────────────
        print("  ... computing pd (production + destruction per species)...")
        _species_list = list(self.solver.species)
        n_sp = len(_species_list)
        P_arr = np.zeros((n_t, n_sp), dtype=np.float64)
        D_arr = np.zeros((n_t, n_sp), dtype=np.float64)

        # the OH reactivity (kin['koh']) comes from _kinetics_compute: the same sum as before, also for a mechanism
        # whose OH radical has another name (GECKO-A: GHO)
        for i, rxn in enumerate(self.mechanism.reactions):
            v_i = v_arr[:, i]
            for prod in getattr(rxn, 'products_parsed', []):
                P_arr[:, prod['idx']] += v_i * prod['coeff']
            for react in getattr(rxn, 'reactants_parsed', []):
                D_arr[:, react['idx']] += v_i * react['coeff']

        pd_cols = {'TIME_s': self.sol.t}
        for j, sp in enumerate(_species_list):
            pd_cols[f"P_{sp}"] = P_arr[:, j]
            pd_cols[f"D_{sp}"] = D_arr[:, j]
        if _kOH_arr is not None:
            pd_cols['kOH'] = _kOH_arr  # Σ k_i × [X_i] s⁻¹, ohne [OH]
        pd_path = os.path.join(self._outdir(), f"{self._stem}.pd")
        if self._out_fmt() in ('h5', 'both'):
            _pd_names = [c for c in pd_cols if c != 'TIME_s']
            self._h5_write('pd', names=_pd_names,
                           block=lambda a, b: np.column_stack([pd_cols[c] for c in _pd_names[a:b]]))
        if self._out_fmt() != 'h5':
            _write_csv(pd_path, pd.DataFrame(pd_cols).set_index('TIME_s'),
                       _juice_header(self._stem, getattr(self, '_ode_backend', 'python')), file_type='pd')
            print(f"  ... pd saved to {pd_path}")

    def _show_results(self, out_path):
        # Launch viewer only when explicitly requested (--gui flag from FR_GUI).
        # Headless / command-line runs never open a GUI.
        if not getattr(self, '_show_viewer', False):
            return
        import subprocess
        viewer = ["-m", "juice.gui.results_viewer"]
        _toml_args = ["--toml", self._toml_path] if getattr(self, '_toml_path', '') else []
        subprocess.Popen([sys.executable] + viewer + [out_path] + _toml_args)

if __name__ == "__main__":
    import argparse as _ap
    _parser = _ap.ArgumentParser(description="Run a JUICE scenario simulation.")
    _parser.add_argument("config", help="Path to scenario_config.json")
    _parser.add_argument("--gui", action="store_true",
                         help="Show the results viewer after the simulation")
    _parser.add_argument("--toml", default="",
                         help="Path to active TOML config (threads to viewer and solver)")
    _parser.add_argument("--solver", choices=["fast", "precise", "twostep"], default=None,
                         help="solver profile, overriding the one written into the JSON: fast = rtol 1e-4 with "
                              "warm continuation (~2x faster); precise = rtol 1e-6 with a cold restart per ENZ row "
                              "(tightest agreement with FACSIMILE); twostep = Verwer's TWOSTEP without a Jacobian "
                              "(large mechanisms). See settings.toml [solver]")
    # Run options on the command line: they override the scenario JSON and settings.toml for this run
    _parser.add_argument("--rtol", default=None, help="relative tolerance")
    _parser.add_argument("--threads", default=None,
                         help="ode_threads: cores for the reaction kernels of this run (default: the number chosen "
                              "in JUICE, box 'Cores'; python -m juice.core.cores shows and sets it)")
    _parser.add_argument("--hmax", default=None, help="largest step [s]")
    _parser.add_argument("--first-step", dest="first_step", default=None, help="first step after a restart [s]")
    _parser.add_argument("--kvpd", dest="kvpd", action="store_true", default=None, help="write .kv/.pd")
    _parser.add_argument("--no-kvpd", dest="kvpd", action="store_false", help="do not write .kv/.pd")
    _parser.add_argument("--set", dest="sets", action="append", default=[], metavar="KEY=VALUE",
                         help="any [solver] option, e.g. --set live_settings=false (repeatable)")
    _args = _parser.parse_args()

    # Run options on the command line (--set key=value): written into the scenario's options for this run only
    _cli = {}
    for _p in _args.sets:
        if "=" not in _p:
            _parser.error(f"--set expects key=value, got '{_p}'")
        _k, _v = _p.split("=", 1)
        _cli[_k.strip()] = _v.strip()
    for _a, _k in (("rtol", "rtol"), ("threads", "ode_threads"), ("hmax", "hmax"), ("first_step", "first_step")):
        if getattr(_args, _a) is not None:
            _cli[_k] = getattr(_args, _a)
    if _args.kvpd is not None:
        _cli["export_kv_pd"] = _args.kvpd

    runner = ScenarioRunner(_args.config)
    if _args.solver:
        from juice.core.scenario_prep import resolve_profile
        _sec = {}
        try:
            import tomllib as _tl
            with open(_args.toml or os.path.join(_JUICE_ROOT, "settings.toml"), "rb") as _fh:
                _sec = _tl.load(_fh).get("solver", {})
        except Exception:
            pass
        _prof = resolve_profile(_sec, _args.solver)
        if 'solver_method' not in _prof:          # a BDF profile asked for on a TWOSTEP JSON: back to the TOML's method
            _prof['solver_method'] = str(_sec.get('solver_method', 'BDF'))
        runner.cfg.update(_prof)
    runner._show_viewer = _args.gui
    runner._toml_path   = _args.toml
    runner.cfg.update(_cli)
    runner.run()
    # a failed run ends with exit code 1: the windows, studies and juice.solve judge a run by its exit code and its
    # .cs, and the .cs of an earlier run of the same experiment would otherwise pass for this one (25 Nov 2026)
    sys.exit(1 if getattr(runner, 'failed', False) else 0)