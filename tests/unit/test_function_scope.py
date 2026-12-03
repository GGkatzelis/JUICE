"""A FUNCTION macro defined more than once: EASY 6.00 applies the last definition everywhere,
EASY 5.96b applies a definition from its own line on.  JUICE follows the EASY that made the run."""
import os

import pytest

from juice.core import elog_generator as eg


def test_easy_version_is_read_from_the_fac_header(tmp_path):
    (tmp_path / "x.fac").write_text("* Facsimile-Script / EASY Ver. 5.96b 2010-5-19;\n* Sun Jul 27 15:51:15 2025;\n", encoding="latin-1")
    assert eg.easy_version(str(tmp_path), stem="x") == "5.96b"
    assert eg.easy_version(str(tmp_path / "nothing")) == ""


@pytest.mark.parametrize("version,scope", [("5.96b", "use"), ("6.00", "last"), ("", "last"), ("7.1", "last")])
def test_function_scope_for(version, scope):
    assert eg.function_scope_for(version) == scope


RAW = ("F = FUNCTION[(%1)*2]\n"
       "A = F(1)\n"
       "F = FUNCTION[(%1)*3]\n"
       "B = F(1)\n"
       "X = CONST(1)\n"
       "X = CONST(2)\n")


def _canonical(tmp_path, scope):
    raw = tmp_path / "t_juice.elog"; raw.write_text(RAW, encoding="utf-8")
    out = eg.make_canonical_elog(str(raw), function_scope=scope)
    return [l.strip() for l in open(out, encoding="utf-8") if l.strip() and not l.startswith(";")]


def test_canonical_last_keeps_only_the_last_function(tmp_path):
    lines = _canonical(tmp_path, eg.FUNCTION_SCOPE_LAST)
    assert lines == ["A = F(1)", "F = FUNCTION[(%1)*3]", "B = F(1)", "X = CONST(2)"]


def test_canonical_use_keeps_every_function_definition(tmp_path):
    lines = _canonical(tmp_path, eg.FUNCTION_SCOPE_USE)
    assert lines == ["F = FUNCTION[(%1)*2]", "A = F(1)", "F = FUNCTION[(%1)*3]", "B = F(1)", "X = CONST(2)"]


def test_case_variants_are_reported(tmp_path):
    p = tmp_path / "x_juice.elog"
    p.write_text("qNO-->NO+XNOY\nk[qNO-->NO+XNOY]=CONST(1)\nXNOy+DIL-->\nSHONO = CONST(1)\nshono = CONST(2)\nNO2 + HV --> NO + O\n", encoding="latin-1")
    assert eg.case_variants(str(p)) == {"XNOY": ["XNOY", "XNOy"], "SHONO": ["SHONO", "shono"]}


def test_species_that_differ_only_in_case_get_a_name_of_their_own(tmp_path):
    """GECKO-A codes written as they are: 'GDK901o' and 'GDK901O' are two molecules and EASY keeps them apart.
    JUICE's own elog gets 'GDK901_O' for the first (the rule of gecko_to_easy.py); settings, comments and the ENZ
    column inside INPUT(...) stay (F. Rohrer, 3 Dec 2026)."""
    text = ("GDK901o + GHO --> GDK901B   ; GDK901o is not GDK901O\n"
            "k[GDK901o + GHO --> GDK901B] = CONST(1e-11)\n"
            "GDK901O + GHO --> GDK901B + GHO2\n"
            "k[GDK901O + GHO --> GDK901B + GHO2] = CONST(2e-11)\n"
            "PERO1 = CONST(GDK901o + 2.5e-3*GDK901O)\n"
            "QNO = INPUT(qNO)\nQNO --> GNO\nP = CONST(1013.)\np = INPUT(p)\nG2D900s + GHO --> GDK901B\n")
    raw = tmp_path / "x_juice.elog"; raw.write_text(text, encoding="latin-1")
    names = eg.species_case_map(str(raw))
    assert names == {"GDK901o": "GDK901_O"}                     # not p/P (settings), not G2D900s (no twin), not qNO (a column)
    assert eg.apply_case_map(str(raw), names) == 3
    new = raw.read_text(encoding="latin-1")
    assert new == text.replace("GDK901o + GHO", "GDK901_O + GHO").replace("CONST(GDK901o", "CONST(GDK901_O")
    assert "; GDK901o is not GDK901O" in new and "INPUT(qNO)" in new
    assert eg.species_case_map(str(raw)) == {} and set(eg.case_variants(str(raw))) == {"P"}
    canon = eg.make_canonical_elog(str(raw))
    kept = open(canon, encoding="utf-8").read()
    assert "k[GDK901_O + GHO --> GDK901B] = CONST(1e-11)" in kept and "k[GDK901O + GHO --> GDK901B + GHO2] = CONST(2e-11)" in kept
    # a name that already reads like the new one: the new one moves on
    clash = tmp_path / "y_juice.elog"; clash.write_text("Ab --> C\nAB --> C\nA_B --> C\n", encoding="latin-1")
    assert eg.species_case_map(str(clash)) == {"Ab": "A_B_"}
    assert eg._case_safe("G2T700k") == "G2T700_K" and eg._case_safe("qNO") == "Q_NO"
    plain = tmp_path / "z_juice.elog"; plain.write_text("NO2 + HV --> NO + O\nk[NO2 + HV --> NO + O] = CONST(jno2)\n", encoding="latin-1")
    assert eg.species_case_map(str(plain)) == {} and eg.apply_case_map(str(plain), {}) == 0


def test_p_m_t_in_lower_case_are_named(tmp_path):
    """EASY keeps 'p' and 'P' apart; JUICE takes 'p = INPUT(p)' for a second definition of P, and M = DENSITY(P,T)
    then comes from the measured pressure instead of the constant (a colleague's script, F. Rohrer, 3 Dec 2026)."""
    p = tmp_path / "x_juice.elog"
    p.write_text("P =CONST(1013.)\nM =DENSITY(P,T)\nT = INPUT(T)\np = INPUT(p)   ; measured\n"
                 "A --> B\nk[A --> B] = CONST(1.2e-12*exp(-500./t))\nQ = CONST(2.5e-9 * M)\nFILES[ENZ] = p.enz\n"
                 "X = CONST(top + m_1 + 3.e5)\n", encoding="latin-1")
    f = eg.physical_case_names(str(p))
    assert f == {"p": {"defined": ["p = INPUT(p)"], "used": []},
                 "t": {"defined": [], "used": ["k[A --> B] = CONST(1.2e-12*exp(-500./t))"]}}
    w = eg.physical_case_warnings(str(p))
    assert len(w) == 2 and w[0].startswith("P, M, T: the script writes 'p' in lower case (defined in 'p = INPUT(p)')")
    assert "takes 'p' for 'P'" in w[0] and "the temperature" in w[1]
    clean = tmp_path / "clean_juice.elog"
    clean.write_text("P =CONST(1013.)\nM =DENSITY(P,T)\nT = INPUT(T)\npress = INPUT(p)\nA + M --> B\n", encoding="latin-1")
    assert eg.physical_case_names(str(clean)) == {} and eg.physical_case_warnings(str(clean)) == []


def test_parser_versions_a_redefined_function(tmp_path):
    """With both definitions present, A uses the first body and B the second — in the inline
    expansion and in the evaluator's entries."""
    from juice.core.easy_parser import EasyParser
    from juice.core.evaluator import precompile_s_vec, topological_sort, update_s_vec
    p = tmp_path / "t.canonical.elog"; p.write_text(RAW, encoding="utf-8")
    parser = EasyParser(); mech = parser.parse(str(p))
    assert "*2" in mech.parameters["A"].replace(" ", "") and "*3" in mech.parameters["B"].replace(" ", "")
    defs = {e.name: e.definition for e in mech.s_entries}
    assert defs["A"] == "F(1)" and defs["B"] == "F__2(1)"
    assert {e.name for e in mech.function_entries} >= {"F", "F__2"}
    ordered = topological_sort(mech.s_entries, mech.function_entries)
    precompile_s_vec(ordered, mech.function_entries)
    update_s_vec(mech.s_entries, mech.function_entries, {}, {}, _ordered=ordered)
    vals = {e.name: e.value for e in mech.s_entries}
    assert vals["A"] == pytest.approx(2.0) and vals["B"] == pytest.approx(3.0)
