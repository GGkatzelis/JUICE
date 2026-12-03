"""
elog_generator.py
-----------------
JUICE preprocessor: expands all #include directives recursively
(like FACSIMILE preprocessor) and produces two output files:

  <scenario>_juice.elog           — raw expanded file, FACSIMILE-compatible
                                    annotation format, all comments preserved
  <scenario>_juice.canonical.elog — deduplicated canonical form:
                                    for every parameter, rate-constant, initial
                                    condition and ALIAS definition, only the
                                    LAST occurrence is kept ("last wins").
                                    This is the authoritative input for JUICE.

Raw elog annotation format (mirrors FACSIMILE):
    ;#include filename ! /path/to/containing/dir/   <- opening
    ... lines from that file ...
    ;#include filename                              <- closing

"""

import os
import re
import datetime


# ---------------------------------------------------------------------------
# Step 1: expand includes → raw elog
# ---------------------------------------------------------------------------

def generate_juice_elog(easy_path: str,
                        search_dirs: list = None,
                        output_path: str = None) -> str:
    """Expand all #include directives recursively and save as _juice.elog.

    Annotation format mirrors FACSIMILE:
      ;#include name ! /containing/dir/
      ... content ...
      ;#include name

    All comment lines from source files are preserved.
    $ line-continuation is resolved before output.
    Returns the path to the generated .elog file.
    """
    search_dirs = [d for d in (search_dirs or []) if d and os.path.isdir(d)]

    def find_file(name: str, base_dir: str) -> str:
        candidate = os.path.join(base_dir, name)
        if os.path.isfile(candidate):
            return candidate
        basename = os.path.basename(name)
        basename_lower = basename.lower()
        for d in search_dirs:
            for root, _, files in os.walk(d):
                # Case-insensitive match so that #include methan.fac.mech
                # finds Methan.fac.mech on case-preserving filesystems (Windows).
                for f in files:
                    if f.lower() == basename_lower:
                        return os.path.join(root, f)
        return None

    def expand(file_path: str, visited: set = None) -> list:
        if visited is None:
            visited = set()
        real = os.path.realpath(file_path)
        if real in visited:
            return [f";#include {os.path.basename(file_path)} ! CIRCULAR INCLUDE SKIPPED\n"]
        visited.add(real)

        base_dir = os.path.dirname(os.path.abspath(file_path))
        lines_out = []

        with open(file_path, encoding='latin-1') as fh:
            raw = fh.read()

        # Resolve $ line-continuation (FACSIMILE convention)
        raw = re.sub(r'\$\s*\n', ' ', raw)

        for line in raw.splitlines(keepends=True):
            stripped = line.strip()
            is_commented = stripped.startswith((';', '*'))

            if not is_commented:
                # the name runs to the end of the line or a ';' comment and may contain spaces
                # ('#include 2024-07-15.VOC input.incl')
                m = re.match(r'^[^;]*#include\s+["\']?([^;"\'\r\n]+?)["\']?\s*(?:;.*)?$',
                             line, re.I)
                if m:
                    inc_name = m.group(1).strip()
                    inc_path = find_file(inc_name, base_dir)
                    if inc_path:
                        inc_dir = os.path.dirname(os.path.abspath(inc_path))
                        # FACSIMILE-compatible opening annotation
                        lines_out.append(
                            f";#include {inc_name} ! {inc_dir}{os.sep}\n")
                        lines_out.extend(expand(inc_path, visited))
                        # FACSIMILE-compatible closing annotation
                        lines_out.append(f";#include {inc_name}\n")
                    else:
                        lines_out.append(
                            f";#include {inc_name} ! NOT FOUND\n")
                        lines_out.append(line)
                    continue

            # All other lines (content and comments) are kept verbatim
            lines_out.append(line)

        return lines_out

    all_lines = expand(easy_path)

    if output_path is None:
        stem = os.path.splitext(easy_path)[0]
        output_path = stem + '_juice.elog'

    ts = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    with open(output_path, 'w', encoding='utf-8') as fh:
        fh.write(f"; JUICE elog generated from: {easy_path}\n")
        fh.write(f"; Date: {ts}\n")
        fh.write(f";\n")
        fh.writelines(all_lines)

    return output_path


# ---------------------------------------------------------------------------
# Step 2: deduplicate → canonical elog  ("last definition wins")
# ---------------------------------------------------------------------------

def _definition_key(line: str):
    """Return a hashable key if the line is a definition, else None.

    Definitions whose key can appear more than once and must be deduplicated:
      PARAM:X      for  X = anything
      INITIAL:X    for  INITIAL[X] = anything
      ALIAS:X      for  ALIAS[X] = anything
      RATE:raw     for  k[reaction] = anything
      FACS:param   for  FACS[param] = anything

    Comments, blank lines and bare reaction lines (A+B-->C without k[])
    are not definitions — they return None and are always kept.
    """
    stripped = line.strip()

    # Skip blank lines and comment lines
    if not stripped or stripped.startswith((';', '*', '#')):
        return None

    # Skip lines that are purely a reaction equation (contain --> but NOT k[...]=)
    if '-->' in stripped and not re.match(r'^k\s*\[', stripped, re.I):
        return None

    # k[reaction] = rate
    m = re.match(r'^k\s*\[(.+?)\]\s*=', stripped, re.I)
    if m:
        return ('RATE', m.group(1).strip().upper())

    # INITIAL[X] = value
    m = re.match(r'^INITIAL\s*\[([^\]]+)\]\s*=', stripped, re.I)
    if m:
        return ('INITIAL', m.group(1).strip().upper())

    # ALIAS[X] = ...
    m = re.match(r'^ALIAS\s*\[([^\]]+)\]\s*=', stripped, re.I)
    if m:
        return ('ALIAS', m.group(1).strip().upper())

    # FACS[param] = value
    m = re.match(r'^FACS\s*\[([^\]]+)\]\s*=', stripped, re.I)
    if m:
        return ('FACS', m.group(1).strip().upper())

    # X = FUNCTION[...]: a text macro.  EASY 6.00 lets the LAST definition apply everywhere (it is
    # deduplicated like a parameter); EASY 5.96b expands a macro where it is USED, so there every
    # definition stays in place (see FUNCTION_SCOPE_*).
    if re.match(r'^[A-Za-z_]\w*\s*=\s*FUNCTION\s*\[', stripped, re.I):
        return ('FUNCTION', re.match(r'^([A-Za-z_]\w*)', stripped).group(1).upper())

    # X = anything  (parameter / constant assignment)
    m = re.match(r'^([A-Za-z_]\w*)\s*=', stripped)
    if m:
        return ('PARAM', m.group(1).strip().upper())

    return None


# How a FUNCTION macro that is defined more than once applies — this differs between EASY
# versions, and a FACSIMILE run is only reproduced with the rule of the EASY that made it:
#   'last' (EASY 6.00, and JUICE's own experiments): the last definition applies everywhere.
#   'use'  (EASY 5.96b): a definition applies from its own line on.  Example (SAPHIR scenarios):
#          PHTFKT is defined clear-sky in <mech>.fac.saphir.incl, where J1..J61 use it, and
#          redefined jNO2-scaled in j_clear_sky.incl and saphir.jmeasured_02.incl — EASY 5.96b
#          gives clear-sky J values, EASY 6.00 jNO2-scaled ones (~40 % apart).
FUNCTION_SCOPE_LAST = "last"
FUNCTION_SCOPE_USE = "use"


def easy_version(*folders, stem: str = "") -> str:
    """The EASY version that wrote a FACSIMILE run ('6.00', '5.96b', …) read from the
    '* Facsimile-Script / EASY Ver. X' header of a .fac / .out in the given folders
    (<stem>.fac / <stem>.out first), else from the '* Facsimile-Output / EASY Ver. X' header
    of a .cs result (a reference that comes without its script), or '' when there is none."""
    rx = re.compile(r'EASY\s+Ver\.\s*([0-9][0-9.]*[a-z]?)', re.I)
    for d in folders:
        if not d or not os.path.isdir(d):
            continue
        names = sorted(os.listdir(d))
        cands = ([f"{stem}.fac", f"{stem}.out", f"{stem}.cs"] if stem else []) + \
                [n for n in names if n.lower().endswith(('.fac', '.out'))] + \
                [n for n in names if n.lower().endswith('.cs')]
        for n in cands:
            p = os.path.join(d, n)
            if not os.path.isfile(p):
                continue
            try:
                with open(p, encoding='latin-1') as fh:
                    for _ in range(60):
                        line = fh.readline()
                        if not line:
                            break
                        m = rx.search(line)
                        if m:
                            return m.group(1)
            except OSError:
                continue
    return ""


def function_scope_for(version: str) -> str:
    """'use' for EASY before 6 (5.96b), else 'last' (6.00, or no FACSIMILE run known)."""
    m = re.match(r'(\d+)', version or "")
    return FUNCTION_SCOPE_USE if m and int(m.group(1)) < 6 else FUNCTION_SCOPE_LAST


def make_canonical_elog(raw_elog_path: str,
                         output_path: str = None,
                         function_scope: str = FUNCTION_SCOPE_LAST) -> str:
    """Deduplicate the raw elog so every definition key appears only once.

    Algorithm:
      Forward pass  — collect {key → last line-index} for all definitions.
      Backward pass — write only lines where this is the last occurrence of
                      their key (all non-definition lines are always written).

    The result is the canonical elog:
      - Parameter X defined N times → only the LAST definition is kept.
      - Comment and blank lines are preserved unchanged.
      - Bare reaction equations (A+B-->C) are always kept.

    Returns the path to the written .canonical.elog file.
    """
    with open(raw_elog_path, encoding='utf-8', errors='replace') as fh:
        lines = fh.readlines()

    def _key(line):
        k = _definition_key(line)
        if k is not None and k[0] == 'FUNCTION' and function_scope == FUNCTION_SCOPE_USE:
            return None          # EASY 5.96b: every FUNCTION definition stays where it is
        return k

    # Forward pass: key → index of last occurrence
    key_last: dict = {}
    for i, line in enumerate(lines):
        k = _key(line)
        if k is not None:
            key_last[k] = i   # overwrite → last index wins

    # Filter: keep line if it has no definition key, or if it IS the last occurrence
    kept = []
    removed = 0
    for i, line in enumerate(lines):
        k = _key(line)
        if k is None or key_last[k] == i:
            kept.append(line)
        else:
            removed += 1

    if output_path is None:
        stem = os.path.splitext(raw_elog_path)[0]
        # Remove _juice suffix if present so we get <scenario>_juice.canonical.elog
        output_path = stem + '.canonical.elog'

    ts = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    with open(output_path, 'w', encoding='utf-8') as fh:
        fh.write(f"; JUICE canonical elog — last definition wins\n")
        fh.write(f"; Erzeugt aus: {raw_elog_path}\n")
        fh.write(f"; Datum: {ts}\n")
        fh.write(f"; Entfernte Mehrfach-Definitionen: {removed}\n")
        fh.write(f"; FUNCTION scope: {function_scope}"
                 f" ({'EASY 5.96b: a definition applies from its line on' if function_scope == FUNCTION_SCOPE_USE else 'EASY 6.00: the last definition applies everywhere'})\n")
        fh.write(f";\n")
        fh.writelines(kept)

    return output_path


def case_variants(elog_path: str) -> dict:
    """Names written in more than one case in the reactions and assignments of an elog,
    {NAME: ['XNOY', 'XNOy']}.  FACSIMILE is case-sensitive and keeps these as different species;
    JUICE is not and merges them — worth a warning when reproducing a FACSIMILE run."""
    seen: dict = {}
    rx_tok = re.compile(r'[A-Za-z][A-Za-z0-9_]*')
    with open(elog_path, encoding='latin-1') as fh:
        for line in fh:
            s = line.split(';')[0].strip()
            if not s or s.startswith(('*', '#')):
                continue
            if '-->' in s and not re.match(r'^k\s*\[', s, re.I):
                names = rx_tok.findall(s.replace('-/->', '-->'))
            else:
                m = re.match(r'^([A-Za-z][A-Za-z0-9_]*)\s*=', s)
                names = [m.group(1)] if m else []
            for n in names:
                if n.upper() not in ('HV', 'DIL', 'CONST', 'INPUT', 'FUNCTION'):
                    seen.setdefault(n.upper(), set()).add(n)
    return {k: sorted(v) for k, v in seen.items() if len(v) > 1}


def _case_safe(name: str) -> str:
    """A lower-case letter x becomes '_X' (the rule of gecko_to_easy.py: G2T700k -> G2T700_K); a name that starts
    with a lower-case letter gets it as 'X_'.  Upper-case letters and digits stay."""
    head = name[0].upper() + "_" if name[0].islower() else name[0]
    return head + "".join("_" + ch.upper() if ch.islower() else ch for ch in name[1:])


def species_case_map(elog_path: str) -> dict:
    """{name as written: name for JUICE} for the species of an elog that differ only in case from another name
    (GECKO-A codes written as they are: 'GDK901o' and 'GDK901O' are two molecules).  EASY keeps such names apart;
    JUICE reads names without regard to case, so the spellings with a lower-case letter get a name of their own
    ('GDK901o' -> 'GDK901_O').  Only groups with a member in a reaction are taken (species); a pair of settings
    such as 'p' and 'P' is left to physical_case_names().  {} for a script without such names."""
    groups = case_variants(elog_path)
    if not groups:
        return {}
    in_reaction: set = set(); every: set = set()
    with open(elog_path, encoding="latin-1") as fh:
        for line in fh:
            s = line.split(";")[0].strip()
            if not s or s.startswith(("*", "#")):
                continue
            names = _NAME_TOK.findall(s)
            every.update(n.upper() for n in names)
            if "-->" in s and not re.match(r"^k\s*\[", s, re.I):
                in_reaction.update(names)
    out: dict = {}
    for spellings in groups.values():
        if not in_reaction & set(spellings):
            continue
        for n in spellings:
            if n == n.upper():
                continue
            new = _case_safe(n)
            while new.upper() in every:                    # a name of the script already reads like this one
                new += "_"
            every.add(new.upper())
            out[n] = new
    return out


def apply_case_map(elog_path: str, names: dict) -> int:
    """Rewrite one of JUICE's own elog files (never the user's script) with the names of species_case_map().
    Comments and the column names inside INPUT(...) are left as they are.  Returns the number of names replaced."""
    if not names:
        return 0
    count = 0
    out = []
    with open(elog_path, encoding="latin-1", newline="") as fh:
        for line in fh:
            body, sep, comment = line.partition(";")
            if not body.strip():
                out.append(line); continue
            kept: list = []

            def hold(mo):                                  # INPUT(col): an ENZ column, not a name of the model
                kept.append(mo.group(0)); return f"\x00{len(kept) - 1}\x00"

            def swap(mo):
                nonlocal count
                new = names.get(mo.group(0))
                if new is None:
                    return mo.group(0)
                count += 1
                return new
            text = _NAME_TOK.sub(swap, _INPUT_ARG.sub(hold, body))
            out.append(re.sub(r"\x00(\d+)\x00", lambda mo: kept[int(mo.group(1))], text) + sep + comment)
    with open(elog_path, "w", encoding="latin-1", newline="") as fh:
        fh.writelines(out)
    return count


PHYSICAL = ("P", "M", "T")        # pressure, air density, temperature: the settings every rate constant may use
_NAME_TOK = re.compile(r"(?<![A-Za-z0-9_.])[A-Za-z][A-Za-z0-9_]*")
_INPUT_ARG = re.compile(r"\bINPUT\s*\([^)]*\)", re.I)


def physical_case_names(elog_path: str) -> dict:
    """The names p, m and t (lower case) of a script: {'p': {'defined': ['p = INPUT(p)'], 'used': ['X = CONST(p*2)']}}.
    EASY keeps 'p' and 'P' apart: with `P = CONST(1013.)`, `M = DENSITY(P,T)` and `p = INPUT(p)` the density is made
    from 1013 hPa and 'p' is a setting nothing uses.  JUICE reads names without regard to case, takes 'p' for a
    second definition of P (the last one wins) and makes M from the measured pressure: another model, without a
    word (nonanal script of a colleague, 2 Dec 2026: M 0.9 - 1.1 % lower than in EASY).  The name of an ENZ column
    inside INPUT(...) is not a setting and is not counted.  At most five lines are kept per name and kind."""
    low = {n.lower() for n in PHYSICAL}
    found: dict = {}

    def note(name, kind, text):
        lines = found.setdefault(name, {"defined": [], "used": []})[kind]
        if len(lines) < 5:
            lines.append(text[:100])

    with open(elog_path, encoding="latin-1") as fh:
        for line in fh:
            s = line.split(";")[0].strip()
            if not s or s.startswith(("*", "#")) or re.match(r"^(FILES|FACS)\s*\[", s, re.I):
                continue
            if not low & set(s):                              # most of the lines of a large mechanism
                continue
            m = re.match(r"^([A-Za-z][A-Za-z0-9_]*)\s*=(.*)$", s)
            rk = re.match(r"^k\s*\[.*?\]\s*=(.*)$", s, re.I)
            if m and m.group(1) in low:
                note(m.group(1), "defined", s)
            rhs = m.group(2) if m else (rk.group(1) if rk else s.replace("-/->", "-->"))
            for tok in _NAME_TOK.findall(_INPUT_ARG.sub(" ", rhs)):
                if tok in low:
                    note(tok, "used", s)
    return found


def physical_case_warnings(elog_path: str) -> list:
    """The lines to print for physical_case_names(): one per name, in plain words."""
    out = []
    for name, f in sorted(physical_case_names(elog_path).items()):
        up = name.upper()
        what = {"P": "the pressure", "M": "the air density", "T": "the temperature"}[up]
        where = []
        if f["defined"]:
            where.append("defined in '" + "', '".join(f["defined"]) + "'")
        if f["used"]:
            where.append("used in '" + "', '".join(f["used"]) + "'")
        out.append(f"P, M, T: the script writes '{name}' in lower case ({'; '.join(where)}). EASY keeps '{name}' and "
                   f"'{up}' apart, and '{up}' is {what} of the rate constants; JUICE reads names without regard to "
                   f"case and takes '{name}' for '{up}' (the last definition wins), so the run is not the model EASY "
                   f"makes from this script. Check the script: write '{up}', or another name for what is meant.")
    return out


_OPEN = re.compile(r"^;#include\s+(.+?)\s*!\s*(.*?)\s*$")


def split_elog(elog_path: str, out_dir: str, stem: str = "") -> tuple:
    """Rebuild the master EASY file and its include files from an elog (IDL's or JUICE's): every block between
    ';#include NAME ! <folder>' and its closing ';#include NAME' becomes the file NAME in out_dir, and an
    '#include NAME' line in the file that contained it.  The elog carries the text of every include, so this
    works when the folders it names (E:/..., S:/...) do not exist here.  Returns (easy path, include files).
    A NOT FOUND or CIRCULAR marker keeps its original #include line, as the generator wrote it."""
    os.makedirs(out_dir, exist_ok=True)
    stem = stem or os.path.splitext(os.path.basename(elog_path))[0].replace("_juice", "").replace(".canonical", "")
    stack = [("", [])]                                   # (include name, lines of that file)
    written = []
    with open(elog_path, encoding="latin-1") as fh:
        lines = fh.read().splitlines()
    if lines and lines[0].startswith("\xef\xbb\xbf"):          # a UTF-8 byte-order mark read as latin-1 (scene_08)
        lines[0] = lines[0][3:]
    i = 0
    if lines and lines[0].startswith("; JUICE elog generated from:"):   # JUICE's own header, not the master file's
        while i < len(lines) and lines[i].startswith(";") and not lines[i].startswith(";TITLE") and lines[i].strip() != ";":
            i += 1
        if i < len(lines) and lines[i].strip() == ";":
            i += 1
    for line in lines[i:]:
        m = _OPEN.match(line)
        if m and m.group(2).upper() not in ("NOT FOUND", "CIRCULAR INCLUDE SKIPPED"):
            stack.append((m.group(1), []))
            continue
        if m:                                            # unresolved: the next line is the original #include
            continue
        name = stack[-1][0]
        if name:
            close = re.search(r";#include\s+" + re.escape(name) + r"\s*$", line)
            if close:
                before = line[:close.start()]
                if before.strip():
                    stack[-1][1].append(before)
                inc, body = stack.pop()
                path = os.path.join(out_dir, inc)
                with open(path, "w", encoding="latin-1", newline="\n") as out:
                    out.write("\n".join(body) + "\n")
                written.append(path)
                stack[-1][1].append(f"#include {inc}")
                continue
        stack[-1][1].append(line)
    if len(stack) != 1:
        raise ValueError(f"{os.path.basename(elog_path)}: the include block of {stack[-1][0]} is not closed")
    easy = os.path.join(out_dir, stem + ".easy")
    with open(easy, "w", encoding="latin-1", newline="\n") as out:
        out.write("\n".join(stack[0][1]) + "\n")
    return easy, written


# ---------------------------------------------------------------------------
# Combined entry point: generate both files
# ---------------------------------------------------------------------------

def generate_both(easy_path: str,
                  search_dirs: list = None,
                  output_dir: str = None,
                  function_scope: str = FUNCTION_SCOPE_LAST) -> tuple:
    """Generate raw elog and canonical elog from an EASY file.

    output_dir: directory for the output files (default: same dir as easy_path).
                Set to the JUICE scenario folder so the elogs land there.
    function_scope: 'last' (EASY 6.00) or 'use' (EASY 5.96b) — see FUNCTION_SCOPE_*.

    Returns (raw_elog_path, canonical_elog_path).
    """
    stem = os.path.splitext(os.path.basename(easy_path))[0]
    if output_dir and os.path.isdir(output_dir):
        raw_path   = os.path.join(output_dir, stem + '_juice.elog')
        canon_path = os.path.join(output_dir, stem + '_juice.canonical.elog')
    else:
        raw_path   = None   # default: next to easy_path
        canon_path = None

    raw_path   = generate_juice_elog(easy_path,
                                     search_dirs=search_dirs,
                                     output_path=raw_path)
    canon_path = make_canonical_elog(raw_path, output_path=canon_path, function_scope=function_scope)

    # Remove stale copies next to the .easy file (from runs before output_dir was set).
    if output_dir and os.path.isdir(output_dir):
        _easy_stem = os.path.splitext(easy_path)[0]
        for _old in (_easy_stem + '_juice.elog',
                     _easy_stem + '_juice.canonical.elog'):
            if os.path.isfile(_old) and os.path.abspath(_old) not in (
                    os.path.abspath(raw_path), os.path.abspath(canon_path)):
                try:
                    os.remove(_old)
                except OSError:
                    pass  # ignore if locked or already gone

    return raw_path, canon_path


if __name__ == "__main__":
    import sys, argparse
    ap = argparse.ArgumentParser(
        description="Generate JUICE elog from an EASY file.")
    ap.add_argument("easy", help="Path to the .easy file")
    ap.add_argument("search_dirs", nargs="*",
                    help="Additional #include search directories")
    ap.add_argument("--output-dir", default=None,
                    help="Directory for output elogs (default: same dir as .easy file). "
                         "Set to the JUICE scenario folder to keep EASY directory clean.")
    args = ap.parse_args()
    raw, canon = generate_both(args.easy,
                               search_dirs=args.search_dirs,
                               output_dir=args.output_dir)
    print(f"Raw elog:       {raw}")
    print(f"Canonical elog: {canon}")
