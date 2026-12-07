"""juice_h5.py -- JUICE run output as ONE HDF5 file (written with netCDF4, format NETCDF4 = HDF5), fast column access.

Why: the text .cs is row-major (all species of one output time in one line), so reading ONE column means parsing the whole
file (1.8 GB for 132 000 species, 3.5 GB for 253 000).  Here every species is one contiguous block over time: a column or
a range of columns is one seek + one read, the header is read without touching the data.  (The same idea as an IDL
ASSOC array on a file with one record per column.)

File layout  <stem>.cs.h5   (read with h5py / IDL H5_* or NCDF_* / MATLAB h5read / this module):

    root attributes   format = "JUICE-H5 1", header (the '# Calculated by JUICE ...' line), source, created
    variable  time               (n_t)  float64   seconds since 2000-01-01 00:00:00 UTC (= TIME column of the .cs)
    group  cs    concentrations [number density] and settings -- the content of <stem>.cs
    group  kv    k_... / v_... per reaction                      -- the content of <stem>.kv   (only when exported)
    group  pd    P_<species> / D_<species>                       -- the content of <stem>.pd   (only when exported)
        variable  data     (n_columns, n_t)  float32 (production) or float64, chunked (16 columns x all times), optional zlib
        variable  name     (n_columns)  string   column name as load_column_file() gives it (cs: species names upper case)
        variable  kind     (n_columns)  int8     0 = state species, 1 = setting / other   (group cs only)
        variable  nC       (n_columns)  int16    carbon atoms, -1 unknown               (group cs; optional)
        variable  formula  (n_columns)  string   empty if unknown                       (group cs; optional)
        group attributes   precision (float32|float64), compressed, plus the options of the run when given
    group  reactions   the list of the reactions in the order of group kv (written with kv): variable csv = the text
                       of <stem>_reactions.csv (index, label, reactants, products, rate expression; zlib), attribute
                       count.  With it the file alone gives the viewer the rates (run_rates.RunRates).

Read:
    r = H5Run("run.h5");  r.groups;  r.header;  r.names("cs");  y = r.col("OH");  d = r.cols(["OH", "HO2"]);  r.time
    df = r.frame("cs")        # lazy DataFrame-like: .columns, ["OH"] -> Series, .index = time; nothing is read until asked
    t, d = read_columns("run.h5", ["O3", "M"])        # same call as experiment_plots.read_columns for .cs files

Write (used by scenario_runner with the option output_format = h5 | both):
    write_table(path, "cs", time, names, data_or_block_fn, dtype="float32", compress=False, kind=..., nC=..., formula=..., fresh=True)
Convert an existing run (streaming, any size, verified):   python -m juice.core.juice_h5 convert <stem>.cs [--float64] [--compress] [--delete-cs]
"""
from __future__ import annotations

import json
import os
import re
import sys
import time as _time

import numpy as np

FORMAT = "JUICE-H5 1"
EXT = ".cs.h5"                  # <stem>.cs.h5 : the file replaces <stem>.cs (and holds .kv / .pd as groups)
CHUNK_COLS = 16                 # columns per chunk (one column read touches one chunk)
BLOCK_COLS = 2048               # columns per write block


# --------------------------------------------------------------------------------------------- writing
def _nc4():
    import netCDF4
    return netCDF4


def n_carbon(formula: str) -> int:
    return sum(int(n) if n else 1 for n in re.findall(r"C(?![a-z])(\d*)", formula or ""))


def write_table(path, group, time, names, data, dtype="float32", compress=False, kind=None, nC=None, formula=None,
                attrs=None, root_attrs=None, fresh=False, log=None):
    """Write one table (columns x time).  data = (n_t, n_cols) array / DataFrame values, or a function block(a, b) that
    returns the (n_t, b - a) values of columns a..b (so a huge table never has to exist twice in memory).
    fresh=True creates a new file; otherwise the group is added to the existing file (a group is written once)."""
    nc4 = _nc4()
    time = np.asarray(time, dtype=np.float64)
    n_t, n_c = len(time), len(names)
    block = data if callable(data) else (lambda a, b: np.asarray(data[:, a:b]))
    ds = nc4.Dataset(path, "w" if fresh or not os.path.isfile(path) else "a", format="NETCDF4")
    try:
        if "time" not in ds.variables:
            ds.format = FORMAT
            ds.created = _time.strftime("%Y-%m-%d %H:%M:%S")
            ds.createDimension("time", n_t)
            v = ds.createVariable("time", "f8", ("time",))
            v.units = "seconds since 2000-01-01 00:00:00 UTC"
            v[:] = time
        elif len(ds.dimensions["time"]) != n_t:
            raise ValueError(f"{path}: group {group} has {n_t} times, the file has {len(ds.dimensions['time'])}")
        for k, val in (root_attrs or {}).items():
            ds.setncattr(k, val if isinstance(val, (str, int, float)) else json.dumps(val))
        g = ds.createGroup(group)
        g.createDimension("col", n_c)
        g.setncattr('precision', dtype)
        g.setncattr('compressed', int(bool(compress)))
        for k, val in (attrs or {}).items():
            g.setncattr(k, val if isinstance(val, (str, int, float)) else json.dumps(val))
        code = "f4" if dtype == "float32" else "f8"
        kw = dict(chunksizes=(min(CHUNK_COLS, max(n_c, 1)), max(n_t, 1)))
        if compress:
            kw.update(zlib=True, complevel=1, shuffle=True)
        var = g.createVariable("data", code, ("col", "time"), **kw)
        nm = g.createVariable("name", str, ("col",))
        nm[:] = np.array([str(x).strip() for x in names], dtype=object)
        if kind is not None:
            g.createVariable("kind", "i1", ("col",))[:] = np.asarray(kind, dtype=np.int8)
        if nC is not None:
            g.createVariable("nC", "i2", ("col",))[:] = np.asarray(nC, dtype=np.int16)
        if formula is not None:
            g.createVariable("formula", str, ("col",))[:] = np.array(list(formula), dtype=object)
        step = max(CHUNK_COLS, BLOCK_COLS // CHUNK_COLS * CHUNK_COLS)
        for a in range(0, n_c, step):
            b = min(n_c, a + step)
            arr = np.ascontiguousarray(np.asarray(block(a, b)).T, dtype=np.float32 if dtype == "float32" else np.float64)
            var[a:b, :] = arr
            if log and n_c > 20000:
                log(f"  [h5] {group}: {b}/{n_c} columns")
    finally:
        ds.close()


def species_arrays(names, state_species, tsv_paths):
    """kind / nC / formula arrays for the names of group cs (state species = kind 0).  The data come from species_db (the ONE
    reader of species tables): the run's tables are added to the registry; a species without a row gets formula '' and nC -1,
    which the run-start check (species_db.check) reports before a run gets this far."""
    from juice.chemistry import species_db
    db = species_db.load_species_db(extra_paths=[p for p in tsv_paths if os.path.isfile(p)])
    st = {str(s).upper() for s in state_species}
    kind = np.array([0 if str(n).upper() in st else 1 for n in names], dtype=np.int8)
    f, nc = [], []
    for n in names:
        sp = db.get(str(n))
        if sp is not None and sp.formula:
            f.append(sp.formula); nc.append(int(sp.nC))
        else:
            f.append(""); nc.append(-1)
    return kind, np.array(nc, dtype=np.int16), f


def write_reactions(path, csv_text, count):
    """The list of the reactions of the run inside the file (group 'reactions'): the text of <stem>_reactions.csv, in
    the order of the columns k_R00000, v_R00000, k_R00001, ... of group kv.  With it the file alone holds what
    Process Analysis, Reactivity and Pathways need: no <stem>_kinetics.npz, no <stem>_reactions.csv."""
    raw = str(csv_text).encode("utf-8")
    ds = _nc4().Dataset(path, "a")
    try:
        if "reactions" in ds.groups:
            return False
        g = ds.createGroup("reactions")
        g.createDimension("n", len(raw))
        g.createVariable("csv", "u1", ("n",), zlib=True, complevel=4)[:] = np.frombuffer(raw, dtype=np.uint8)
        g.setncattr("count", int(count))
    finally:
        ds.close()
    return True


# --------------------------------------------------------------------------------------------- reading
class LazyFrame:
    """Just enough of a pandas DataFrame for the plot / analysis code: .columns, .index, ["name"] -> Series, `in`,
    .values for the whole table (reads everything).  Columns are read from the file when asked and cached."""

    def __init__(self, run, group, upper=False):
        self._run, self._group, self._upper = run, group, upper
        import pandas as pd
        self.index = pd.Index(run.time, name="TIME_s")
        raw = run.names(group)
        self._raw = raw
        self.columns = pd.Index([n.upper() for n in raw] if upper else list(raw))
        self._pos = {}
        for i, n in enumerate(self.columns):
            self._pos.setdefault(n, i)
        self._cache = {}

    def __contains__(self, name):
        return name in self._pos

    def __len__(self):
        return len(self.index)

    @property
    def empty(self):
        return len(self.index) == 0

    def __getitem__(self, name):
        import pandas as pd
        if isinstance(name, (list, tuple)):
            return pd.DataFrame({n: self[n].values for n in name}, index=self.index)
        if name not in self._cache:
            if name not in self._pos:
                raise KeyError(name)
            self._cache[name] = self._run.col_at(self._group, self._pos[name])
        return pd.Series(self._cache[name], index=self.index, name=name)

    def to_frame(self):
        import pandas as pd
        return pd.DataFrame({n: self[n].values for n in self.columns}, index=self.index)

    @property
    def values(self):
        return self.to_frame().values


class H5Run:
    """Lazy reader of a JUICE-H5 file; the file stays open until close() (or use it as a context manager)."""

    def __init__(self, path):
        self.path = path
        self._ds = _nc4().Dataset(path, "r")
        self.header = getattr(self._ds, "header", "")
        self.groups = list(self._ds.groups)
        self.time = np.asarray(self._ds.variables["time"][:], dtype=np.float64)
        self._names = {}
        self._index = {}

    def close(self):
        self._ds.close()

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()

    def attrs(self, group=None):
        o = self._ds.groups[group] if group else self._ds
        return {k: o.getncattr(k) for k in o.ncattrs()}

    def names(self, group="cs"):
        if group not in self._names:
            self._names[group] = [str(x) for x in self._ds.groups[group].variables["name"][:]]
        return self._names[group]

    def index(self, group="cs"):
        if group not in self._index:
            d = {}
            for i, n in enumerate(self.names(group)):
                d.setdefault(n, i)
            self._index[group] = d
        return self._index[group]

    def col_at(self, group, i):
        return np.asarray(self._ds.groups[group].variables["data"][i, :], dtype=np.float64)

    def n_cols(self, group="cs"):
        """number of columns of a group, without reading their names"""
        return len(self._ds.groups[group].dimensions["col"])

    def data(self, group="cs"):
        """the netCDF variable data (columns x times) of a group, for readers that take blocks of their own"""
        return self._ds.groups[group].variables["data"]

    def reactions_csv(self):
        """the stored list of the reactions (text of <stem>_reactions.csv), or None for a file without it"""
        if "reactions" not in self._ds.groups:
            return None
        return self._ds.groups["reactions"].variables["csv"][:].tobytes().decode("utf-8")

    def col(self, name, group="cs"):
        return self.col_at(group, self.index(group)[name])

    def cols(self, names, group="cs"):
        ix = self.index(group)
        return {n: self.col_at(group, ix[n]) for n in names if n in ix}

    def rng(self, a, b, group="cs"):
        """columns a..b-1 as (b - a, n_t) float64"""
        return np.asarray(self._ds.groups[group].variables["data"][a:b, :], dtype=np.float64)

    def species_table(self, group="cs"):
        """(names, kind, nC, formula) when stored, else None for the missing parts"""
        g = self._ds.groups[group]
        get = lambda k: (g.variables[k][:] if k in g.variables else None)
        return self.names(group), get("kind"), get("nC"), get("formula")

    def frame(self, group="cs", upper=False):
        return LazyFrame(self, group, upper)

    def species_full(self):
        """the stored species table(s) as a pandas DataFrame: all columns of the tables as text (header names as in the first
        table, columns of other tables appended), column `source` = index of the table file; None when the file has none.
        Parsed from the stored raw files (they are the record; a 253 000-row table parses in about 2 s)."""
        if "species" not in self._ds.groups:
            return None
        import pandas as pd
        n = len(self.species_files())
        headers, rows = _parse_species_raws([self.species_raw(i) for i in range(n)])[:2]
        table = np.full((len(rows), len(headers)), "", dtype=object)
        ix = {h: j for j, h in enumerate(headers)}
        for r, (i, head, row) in enumerate(rows):
            for j, h in enumerate(head):
                if j < len(row):
                    table[r, ix[h]] = row[j]
        df = pd.DataFrame(table, columns=headers)
        df["source"] = np.array([i for i, _, _ in rows], dtype=np.int16)
        return df

    def species_of_cs(self):
        """for every column of group cs its row in species_full() (-1 = none)"""
        return np.asarray(self._ds.groups["species"].variables["cs_row"][:])

    def species_files(self):
        return json.loads(self._ds.groups["species"].getncattr("files"))

    def species_raw(self, i=0):
        """original bytes of the i-th table file"""
        return self._ds.groups["species"].groups["raw"].variables[f"file{i}"][:].tobytes()


def read_columns(path, names, group="cs"):
    """(time, {name: values}) of the named columns of a .h5 run (names as stored; missing names are left out)."""
    with H5Run(path) as r:
        return r.time.copy(), r.cols(names, group)


def load_frame(path, group="cs"):
    """whole group as a pandas DataFrame (index = TIME_s) -- for small files / legacy code"""
    with H5Run(path) as r:
        return r.frame(group).to_frame()


def _parse_species_raws(raws, names=None):
    """raw bytes of species table files -> (headers, rows [(file index, header of that file, fields)], info per file)"""
    import csv, hashlib, io
    headers, rows, info = [], [], []
    for i, raw in enumerate(raws):
        nm = names[i] if names else f"file{i}"
        rd = csv.reader(io.StringIO(raw.decode("latin-1"), newline=""), delimiter="	")
        try:
            head = [h.strip() for h in next(rd)]
        except StopIteration:
            info.append(dict(name=nm, sha256=hashlib.sha256(raw).hexdigest(), rows=0, aligned=False, n_ok=0, n_form=0))
            continue
        for h in head:
            if h not in headers:
                headers.append(h)
        n_ok = n_form = n_rows = 0
        fcol = next((j for j, h in enumerate(head) if h.lower() == "formula"), None)
        for row in rd:
            if not row or not row[0].strip():
                continue
            n_rows += 1
            n_ok += len(row) == len(head)
            if fcol is not None and fcol < len(row) and re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", row[fcol].strip() or "x"):
                n_form += 1
            rows.append((i, head, row))
        info.append(dict(name=nm, sha256=hashlib.sha256(raw).hexdigest(), rows=n_rows, n_ok=n_ok, n_form=n_form,
                         aligned=bool(n_rows and n_ok == n_rows and (fcol is None or n_form >= 0.99 * n_rows))))
    return headers, rows, info


def rewrite_without(path, drop=("species",)):
    """copy a .h5 without the named groups (HDF5 does not give the space of a deleted group back) and replace the file"""
    nc4 = _nc4()
    tmp = path + ".tmp"
    src = nc4.Dataset(path, "r")
    dst = nc4.Dataset(tmp, "w", format="NETCDF4")
    try:
        def copy_group(sg, dg):
            for k in sg.ncattrs():
                dg.setncattr(k, sg.getncattr(k))
            for name, d in sg.dimensions.items():
                dg.createDimension(name, None if d.isunlimited() else len(d))
            for name, v in sg.variables.items():
                kw = {}
                if v.chunking() not in (None, "contiguous"):
                    kw["chunksizes"] = v.chunking()
                flt = v.filters() or {}
                if flt.get("zlib"):
                    kw.update(zlib=True, complevel=flt.get("complevel", 1), shuffle=flt.get("shuffle", False))
                nv = dg.createVariable(name, v.dtype, v.dimensions, **kw)
                for k in v.ncattrs():
                    nv.setncattr(k, v.getncattr(k))
                if v.ndim == 2 and v.dtype != str and v.shape[0] > 64:
                    for a in range(0, v.shape[0], 512):
                        nv[a:a + 512, :] = v[a:a + 512, :]
                else:
                    nv[:] = v[:]
            for name, g in sg.groups.items():
                if sg is src and name in drop:
                    continue
                copy_group(g, dg.createGroup(name))
        copy_group(src, dst)
    finally:
        src.close()
        dst.close()
    os.replace(tmp, path)


def add_species_table(path, tsv_paths, cs_names, log=print, registry=True):
    r"""The complete species table file(s) the run used, inside the file (group 'species'), so that nothing of the tables is lost
    (mass, SMILES, InChI, PAN / peroxy / excited flags, synonyms, any column a table has) and later tools need no TSV lookup:

        raw/fileN   the table files byte for byte (zlib; a 34 MB GECKO-A table takes about 4.5 MB), attribute `filename`
        cs_row      (cs_col) row of the combined table for every column of group cs (first table wins; -1 = no row)
        attribute `files`  JSON list: name, path, sha256, rows, aligned

    H5Run.species_full() parses the stored files into a DataFrame with every column.  aligned = false when rows have another
    number of fields than the header or the Formula column does not hold formulas (shifted-column tables): the problem is
    stored with the file and visible, not hidden.  Tables = those of the run folder (tsv_paths), plus -- for species they do
    not cover -- the registry tables of species_db that supply them (whole files)."""
    nc4 = _nc4()
    files, seen = [], set()
    for p in tsv_paths:
        rp = os.path.realpath(p)
        if os.path.isfile(p) and rp not in seen:
            seen.add(rp)
            files.append(p)
    if not files and not registry:
        return None
    raws = [open(p, "rb").read() for p in files]
    headers, rows, info = _parse_species_raws(raws, [os.path.basename(p) for p in files])
    for p, inf in zip(files, info):
        inf["path"] = p
        if not inf["aligned"] and log:
            log(f"  [h5] WARNING species table {inf['name']}: columns are not aligned with the header "
                f"({inf['n_ok']}/{inf['rows']} rows have the header's field count, {inf['n_form']} formulas in column Formula)")
    if registry:                       # species the run tables do not cover: the registry tables (species_db) that supply them
        have = {row[0].strip().upper() for _, _, row in rows}
        missing = [n for n in cs_names if str(n).strip().upper() not in have]
        if missing:
            try:
                from juice.chemistry import species_db as _sdb
                db = _sdb.load_species_db(extra_paths=files)
                bypath = {}
                for pth, _m in _sdb.DEFAULT_SOURCES:
                    bypath[os.path.basename(pth)] = pth
                want = {}
                for n in missing:
                    rec = db.get(str(n).strip().upper())
                    if rec is not None and getattr(rec, "source", ""):
                        want[rec.source] = bypath.get(rec.source)
                extra = []
                for _bn, pth in want.items():                 # one lookup per table, not per species
                    if pth and os.path.isfile(pth) and os.path.realpath(pth) not in seen:
                        seen.add(os.path.realpath(pth))
                        extra.append(pth)
                if extra:
                    raws += [open(p, "rb").read() for p in extra]
                    files += extra
                    headers, rows, info2 = _parse_species_raws(raws, [os.path.basename(p) for p in files])
                    for p, inf in zip(files, info2):
                        inf["path"] = p
                    info = info2
            except Exception as e:
                if log:
                    log(f"  [h5] registry tables not added: {type(e).__name__}: {e}")
    first = {}
    for r, (i, head, row) in enumerate(rows):
        first.setdefault(row[0].strip().upper(), r)
    cs_row = np.array([first.get(str(n).strip().upper(), -1) for n in cs_names], dtype=np.int32)
    ds = nc4.Dataset(path, "a")
    try:
        if "species" in ds.groups:
            return None
        g = ds.createGroup("species")
        g.createDimension("cs_col", len(cs_names))
        g.createVariable("cs_row", "i4", ("cs_col",))[:] = cs_row
        g.setncattr("files", json.dumps(info))
        g.setncattr("n_cs_without_row", int((cs_row < 0).sum()))
        rg = g.createGroup("raw")
        for i, raw in enumerate(raws):
            rg.createDimension(f"n{i}", len(raw))
            v = rg.createVariable(f"file{i}", "u1", (f"n{i}",), zlib=True, complevel=4)
            v[:] = np.frombuffer(raw, dtype=np.uint8)
            v.setncattr("filename", os.path.basename(files[i]))
    finally:
        ds.close()
    if log:
        log(f"  [h5] species table: {len(rows)} rows from {len(files)} file(s); "
            f"{int((cs_row < 0).sum())} of {len(cs_names)} cs columns have no row")
    return info


# --------------------------------------------------------------------------------------------- converter (.cs/.kv/.pd -> .h5)
def _header_names(path):
    """(normalised column names without TIME, header comment line) of a text column file, reading only the header"""
    from juice.core.column_file_reader import _normalize_col_name
    cols = {}
    head = ""
    with open(path, encoding="latin-1") as fh:
        for ln in fh:
            if ln.startswith("#") and not head:
                head = ln.lstrip("# ").rstrip()
            m = re.match(r"^COLUMN\s+(\d+)\s*=\s*(.+)$", ln.strip(), re.I)
            if m:
                cols[int(m.group(1)) - 1] = _normalize_col_name(m.group(2).strip(), int(m.group(1)) - 1)
            elif ln.startswith("&&&") or (ln[:1].isdigit() or ln[:1] in " -+") and cols:
                break
    n = max(cols) + 1 if cols else 0
    return [cols[i] for i in range(n)], head


_FIX = re.compile(r"(\d)([-+])(\d)")


def _rows(path, n_cols):
    """stream the numeric rows of a text column file as float arrays of length n_cols"""
    with open(path, encoding="latin-1") as fh:
        for ln in fh:
            if not ln or ln[0] in "#C&N":
                continue
            s = ln.strip()
            if not s or not (s[0].isdigit() or s[0] in "-+."):
                continue
            a = np.fromstring(s, sep=" ") if "," not in s else np.fromstring(s, sep=",")
            if a.size != n_cols:
                s2 = _FIX.sub(r"\1E\2\3", s)                    # FACSIMILE: 9.7-100 = 9.7E-100
                a = np.fromstring(s2, sep=" ") if "," not in s2 else np.fromstring(s2, sep=",")
            if a.size != n_cols:
                raise ValueError(f"{path}: a row has {a.size} values, the header {n_cols}")
            yield a


def convert_text(src, dst, group, dtype="float32", compress=False, mem_gb=2.0, fresh=False, tsvs=(), source_note="", log=print,
                 carbon_sums=True):
    """Stream a text .cs/.kv/.pd into group `group` of dst.  Columns are processed in as many passes over the text as the
    memory budget needs (the text is row-major, the h5 column-major); one pass for up to ~250 000 columns."""
    names_all, head = _header_names(src)
    n_all = len(names_all)
    if n_all < 2:
        raise ValueError(f"{src}: no COLUMN header")
    n_t = sum(1 for _ in _rows_count(src))
    names = names_all[1:]
    n_c = len(names)
    item = 4 if dtype == "float32" else 8
    per_pass = max(1, int(mem_gb * 1e9 / (item * n_t)))
    t0 = _time.time()
    time_arr = np.empty(n_t)
    first = True
    state = {}
    kind = nC = formula = db = None
    if group == "cs":
        from juice.chemistry import species_db                                    # the ONE reader of species tables
        db = species_db.load_species_db(extra_paths=[p for p in tsvs if os.path.isfile(p)])
        formula, nC = _formula_nc(names, db)
        kind = np.array([0 if db.get(str(n)) is not None else 1 for n in names], dtype=np.int8)
    # read all passes into a single temporary memmap-free structure: pass k fills buf for its column range
    # (time is taken in the first pass).  write_table gets a block function that serves the columns from the passes.
    passes = [(a, min(n_c, a + per_pass)) for a in range(0, n_c, per_pass)]
    cache = {"range": None, "buf": None}

    def load_pass(a, b):
        buf = np.empty((n_t, b - a), dtype=np.float32 if dtype == "float32" else np.float64)
        for i, row in enumerate(_rows(src, n_all)):
            if a == 0:
                time_arr[i] = row[0]
            buf[i, :] = row[1 + a:1 + b]
        cache["range"], cache["buf"] = (a, b), buf
        log(f"  [h5] {group}: pass columns {a}..{b} of {n_c} ({_time.time() - t0:.0f} s)")

    # first pass also gives the time axis, so it must run before write_table is called
    load_pass(*passes[0])

    def block(a, b):
        r = cache["range"]
        if r is None or not (r[0] <= a and b <= r[1]):
            pa = next(p for p in passes if p[0] <= a < p[1])
            load_pass(*pa)
            r = cache["range"]
        return cache["buf"][:, a - r[0]:b - r[0]]

    attrs = dict(source=f"converted from {os.path.basename(src)} {source_note}".strip(), header_line=head)
    if group == "cs" and carbon_sums and not any(x in names for x in ("GASC", "SOAC")):
        # carbon sums as extra columns (what make_gasc.py makes the run write itself): the weights per column, applied in every pass
        wt = _carbon_weights(names, nC, db)
        sums = {k: np.zeros(n_t) for k in wt}
        base_load = load_pass

        def accumulate(a, b):
            for k, (ix, w) in wt.items():
                m = (ix >= a) & (ix < b)
                if m.any():
                    sums[k] += cache["buf"][:, ix[m] - a].astype(np.float64) @ w[m]

        def load_pass(a, b, _base=base_load):
            _base(a, b)
            accumulate(a, b)

        accumulate(*cache["range"])                      # the first pass was loaded before this point
        extra = [k for k in wt]
        if extra:
            names = names + extra
            kind = np.concatenate([kind, np.ones(len(extra), dtype=np.int8)])
            nC = np.concatenate([nC, -np.ones(len(extra), dtype=np.int16)])
            formula = formula + [""] * len(extra)
            n_c0 = n_c
            inner = block

            def block(a, b, _inner=inner):
                if b <= n_c0:
                    return _inner(a, b)
                if a >= n_c0:
                    return np.column_stack([sums[extra[i]] for i in range(a - n_c0, b - n_c0)])
                return np.column_stack([_inner(a, n_c0)] + [sums[e] for e in extra[:b - n_c0]])
            attrs["derived_columns"] = ",".join(extra) + " (carbon sums from the formulas, added by the converter)"
    write_table(dst, group, time_arr, names, block, dtype=dtype, compress=compress, kind=kind, nC=nC, formula=formula,
                attrs=attrs, root_attrs={"header": head} if group == "cs" else None, fresh=fresh, log=log)
    log(f"  [h5] {group}: {n_c} columns x {n_t} rows written to {dst} ({_time.time() - t0:.0f} s)")


def _formula_nc(names, db):
    """(formula list, nC array) of names from species_db; '' / -1 for a species without a row (the run-start check reports those)"""
    f, nc = [], []
    for n in names:
        sp = db.get(str(n))
        if sp is not None and sp.formula:
            f.append(sp.formula); nc.append(int(sp.nC))
        else:
            f.append(""); nc.append(-1)
    return f, np.array(nc, dtype=np.int16)


def _carbon_weights(names, nC, db):
    """{'GASC': (column indices, nC), 'SOAC': ..., ...}: gas organic carbon (CO, CO2, CH4 excluded) and the carbon in the
    SOA_ / WALL_ / WALL_PL_ species, as make_gasc.py defines them"""
    groups = {"GASC": ([], []), "SOAC": ([], []), "WALLC": ([], []), "WALLPLC": ([], [])}
    pre = (("WALL_PL_", "WALLPLC"), ("SOA_", "SOAC"), ("WALL_", "WALLC"))
    for i, n in enumerate(names):
        u = str(n).upper()
        if u in ("CO", "CO2", "CH4"):
            continue
        key, base = "GASC", u
        for p, k in pre:
            if u.startswith(p):
                key, base = k, u[len(p):]
                break
        if key == "GASC":
            c = int(nC[i])
        else:
            c = int(_formula_nc([base], db)[1][0])
        if c > 0 and (key != "GASC" or db.get(u) is not None):
            groups[key][0].append(i); groups[key][1].append(c)
    return {k: (np.array(v[0], dtype=np.int64), np.array(v[1], dtype=np.float64)) for k, v in groups.items() if v[0]}


def _rows_count(path):
    """one item per numeric data row (counted without parsing the numbers)"""
    with open(path, encoding="latin-1") as fh:
        for ln in fh:
            if ln and ln[0] not in "#C&N" and ln.strip() and (ln.lstrip()[0].isdigit() or ln.lstrip()[0] in "-+."):
                yield 1


def _has_group(h5path, group):
    try:
        ds = _nc4().Dataset(h5path, "r")
        try:
            return group in ds.groups
        finally:
            ds.close()
    except Exception:
        return False


def redirect(path):
    """(file, group) to read for a path: a text <stem>.cs / .kv / .pd whose <stem>.cs.h5 exists (and is not older than the text)
    is read from the h5, so old commands keep working after the text files are deleted.  Anything else: (path, None)."""
    p = str(path)
    low = p.lower()
    if low.endswith(".cs.h5") or "::" in p:
        return p.partition("::")[0], (p.partition("::")[2] or None)
    for ext, grp in ((".cs", "cs"), (".kv", "kv"), (".pd", "pd")):
        if low.endswith(ext):
            h = p[:-len(ext)] + EXT
            if os.path.isfile(h) and (not os.path.isfile(p) or os.path.getmtime(h) >= os.path.getmtime(p)):
                if grp == "cs" or _has_group(h, grp):          # .kv / .pd only when the h5 really holds that group
                    return h, grp
            break
    return p, None


def text_path(path):
    """The name a run file is handled with: x.cs.h5 -> x.cs (the text file need not exist; the readers find the
    table in the h5 through redirect()).  Anything else is returned unchanged."""
    p = str(path)
    return p[:-3] if p.lower().endswith(EXT) else p


def available(path):
    """True when the file exists, or, for a <stem>.cs / .kv / .pd, when <stem>.cs.h5 holds that table."""
    p = str(path)
    if os.path.isfile(p):
        return True
    return redirect(p)[1] is not None


def stem_of(path):
    """<stem> of a run file: x.cs.h5 / x.cs / x.kv / x.pd -> x"""
    p = str(path)
    for ext in (".cs.h5", ".cs", ".kv", ".pd"):
        if p.lower().endswith(ext):
            return p[:-len(ext)]
    return os.path.splitext(p)[0]


def verify(src, h5path, group, rows=(0.0, 0.33, 0.66, 1.0), tol=2e-6):
    """Check a converted table against its text: same column names, same time axis (exact), and the complete rows at a few
    positions (every column) within float tolerance.  Returns (ok, message)."""
    names_all, _ = _header_names(src)
    names = [n.strip() for n in names_all[1:]]
    with H5Run(h5path) as r:
        hn = r.names(group)
        if hn[:len(names)] != names:
            return False, f"column names differ ({len(hn)} in h5, {len(names)} in the text)"
        n_t = len(r.time)
        want = sorted({min(n_t - 1, int(round(x * (n_t - 1)))) for x in rows})
        got, tt = {}, np.empty(n_t)
        k = 0
        for row in _rows(src, len(names_all)):
            if k >= n_t:
                return False, "more rows in the text than in the h5"
            tt[k] = row[0]
            if k in want:
                got[k] = row[1:]
            k += 1
        if k != n_t or not np.array_equal(tt, r.time):
            return False, f"time axis differs ({k} rows in the text, {n_t} in the h5)"
        worst = 0.0
        ds = r._ds.groups[group].variables["data"]
        for k, v in got.items():
            col = np.asarray(ds[:len(names), k], dtype=np.float64)
            small = 1e-29                                   # float32 flushes values below ~1e-38 to 0 (1e-134 molec cm-3 is nothing)
            m = np.abs(v) > small
            d = float(np.max(np.abs(col[m] / v[m] - 1))) if m.any() else 0.0
            lo, a, b = ~m, v[~m], col[~m]
            ok_lo = np.all((np.isnan(a) & np.isnan(b)) | (np.abs(np.nan_to_num(a)) <= small) & (np.abs(np.nan_to_num(b)) <= small)
                           | (a == b))
            if not ok_lo:                                   # NaN must be NaN, tiny must stay tiny
                d = max(d, 1.0)
            worst = max(worst, d)
    return worst <= tol, f"{len(names)} columns, {n_t} rows, rows {want} compared: max relative difference {worst:.1e}"


def convert_run(cs_path, dtype="float32", compress=False, mem_gb=2.0, out=None, log=print, delete_text=False):
    """<stem>.cs (+ <stem>.kv, <stem>.pd when present) -> <stem>.cs.h5, verified against the text.  delete_text removes the
    <stem>.cs (only that) after the check passed; the .kv / .pd stay."""
    stem = stem_of(cs_path)
    dst = out or stem + EXT
    folder = os.path.dirname(os.path.abspath(cs_path))
    tsvs = [stem + ".species.tsv"] + sorted(p for p in (os.path.join(folder, f) for f in os.listdir(folder))
                                            if "species" in os.path.basename(p).lower() and p.endswith(".tsv"))
    convert_text(cs_path, dst, "cs", dtype, compress, mem_gb, fresh=True, tsvs=tsvs, log=log)
    for ext, grp in ((".kv", "kv"), (".pd", "pd")):
        if os.path.isfile(stem + ext):
            convert_text(stem + ext, dst, grp, dtype, compress, mem_gb, fresh=False, log=log)
    opt = stem + ".options.json"
    if os.path.isfile(opt):                                          # options of the run, kept with the data
        ds = _nc4().Dataset(dst, "a")
        ds.options = open(opt, encoding="utf-8").read()
        ds.close()
    try:
        add_species_table(dst, tsvs, [n for n in _header_names(cs_path)[0][1:]], log=log)
    except Exception as e:
        log(f"  [h5] species table not stored: {type(e).__name__}: {e}")
    ok, msg = verify(cs_path, dst, "cs", tol=2e-6 if dtype == "float32" else 1e-12)
    log(f"  [h5] verify cs: {'OK' if ok else 'FAILED'} -- {msg}")
    if delete_text and ok:
        os.remove(cs_path)
        log(f"  [h5] {os.path.basename(cs_path)} deleted (the .cs.h5 replaces it)")
    elif delete_text:
        log("  [h5] NOT deleted: verification failed")
    return dst, ok


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    c = sub.add_parser("convert", help="<stem>.cs (+ .kv, .pd) -> <stem>.h5")
    c.add_argument("cs"); c.add_argument("--float64", action="store_true"); c.add_argument("--compress", action="store_true")
    c.add_argument("--delete-cs", action="store_true", help="delete the text .cs after the h5 is verified (.kv/.pd stay)")
    c.add_argument("--mem-gb", type=float, default=2.0); c.add_argument("--out")
    sp = sub.add_parser("species", help="add the complete species table(s) to a .h5 that has none (tables of the run folder + registry tables)")
    sp.add_argument("--replace", action="store_true", help="drop an existing species group first (rewrites the file)")
    sp.add_argument("h5"); sp.add_argument("--tsv", action="append", default=[], help="extra species table (default: *species*.tsv next to the .h5)")
    i = sub.add_parser("info", help="print the header and the groups of a .h5")
    i.add_argument("h5")
    a = ap.parse_args()
    if a.cmd == "convert":
        print(convert_run(a.cs, "float64" if a.float64 else "float32", a.compress, a.mem_gb, a.out, delete_text=a.delete_cs))
    elif a.cmd == "species":
        import glob as _glob
        folder = os.path.dirname(os.path.abspath(a.h5))
        with H5Run(a.h5) as r:
            nm = r.names("cs")
        tsvs = list(a.tsv) or sorted(_glob.glob(os.path.join(folder, "*species*.tsv")))
        if a.replace:
            rewrite_without(a.h5, ("species",))
        _i = add_species_table(a.h5, tsvs, nm)
        print("already has a species table (or no table found)" if _i is None else f"stored {len(_i)} table(s): " + ", ".join(f"{x['name']} ({x['rows']} rows)" for x in _i))
    elif a.cmd == "info":
        with H5Run(a.h5) as r:
            print(r.header)
            for g in r.groups:
                if "name" not in r._ds.groups[g].variables:        # group species: raw table files, no columns
                    print(g, "raw species table(s):", ", ".join(r._ds.groups[g].variables.keys()) or "-")
                    continue
                print(g, len(r.names(g)), "columns,", len(r.time), "times;", r.attrs(g).get("precision"), "compressed" if r.attrs(g).get("compressed") else "")
    else:
        ap.print_help()
