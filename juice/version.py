# Between releases the branch dev carries the number of the NEXT release with ".dev0" ("1.0.3.dev0": after 1.0.2,
# before 1.0.3), so that a result file says which code wrote it.  At a release: the plain number here and in
# CITATION.cff; right after it, on dev: the next number with ".dev0".
__version__ = "1.0.3.dev0"
__date__    = "2026-12-04"
__authors__ = [
    "Georgios Gkatzelis and Franz Rohrer",
    "ICE-3, Forschungszentrum Jülich",
]


def describe(timeout: float = 2.0, short: bool = False) -> str:
    """What is running, in one line: 'version 1.0.1 of 2026-12-01', and for a git checkout that is not the release
    itself what it is: ' · dev, 5 commits after v1.0.1 (6b84218 of 2026-12-03), with uncommitted changes'; with
    `short`: ' · dev 6b84218 of 2026-12-03 + changes'.  Without git, or outside a checkout, only the first part."""
    import os
    import subprocess
    base = f"version {__version__} of {__date__}"
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if not os.path.exists(os.path.join(here, ".git")):
        return base

    def git(*args):
        try:
            flags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
            r = subprocess.run(["git", "-C", here] + list(args), capture_output=True, text=True, timeout=timeout,
                               creationflags=flags)
            return r.stdout.strip() if r.returncode == 0 else ""
        except Exception:
            return ""

    d = git("describe", "--tags", "--long", "--dirty", "--match", "v[0-9]*")     # v1.0.1-5-g6b84218-dirty
    if not d:
        return base
    dirty = d.endswith("-dirty")
    parts = (d[:-len("-dirty")] if dirty else d).rsplit("-", 2)
    if len(parts) != 3:
        return base
    tag, n, sha = parts[0], parts[1], parts[2].lstrip("g")
    if n == "0" and not dirty:
        return base
    branch = git("rev-parse", "--abbrev-ref", "HEAD")
    date = git("log", "-1", "--format=%cs")
    if short:
        return (base + " · " + (branch if branch and branch != "HEAD" else "checkout") + (f" {sha} of {date}" if n != "0" else "")
                + (" + changes" if dirty else ""))
    out = base + " · " + (branch if branch and branch != "HEAD" else "a checkout")
    if n != "0":
        out += f", {n} commit{'s' if n != '1' else ''} after {tag} ({sha} of {date})"
    if dirty:
        out += ", with uncommitted changes"
    return out
