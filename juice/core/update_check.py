"""Is there a newer JUICE than the one that is running?

    python -m juice.core.update_check [--toml FILE]      # asks now and prints the answer

The start window asks once a day, in the background, and says what came out in one line: that the check worked
and this is the newest release, that an update is available (and how to get it), or that the check did not work
(and why).  JUICE never updates itself: the line is advice.

Where it asks: at the repository site (GitHub), not in the local copy.  A local copy only knows the releases that
existed when it was last pulled, so it cannot tell that there is a newer one.

  - the release: `juice/version.py` of the branch `main`, which always holds the latest release (read over https;
    when that does not work, the tag that `main` points to is asked from git).  NOT the highest tag: the
    repository has tags that are no releases.
  - a working copy on another branch (dev): whether the newest commit of that branch at its remote is in the copy
    (`git ls-remote`, then a look into the local history).  Nothing is fetched.

Switch and repository: `[updates]` in settings.toml (check = true | false, repository, interval_hours).  The
environment variable JUICE_UPDATE_CHECK=off switches it off as well (the test suite does).  The answer of the last
check is kept in ~/.juice/update_check.json.  No Qt here: gui/juice_hub.py shows the line.
"""
from __future__ import annotations

import datetime
import json
import os
import re
import subprocess
import sys
import urllib.request
from typing import Dict, Optional, Tuple

REPOSITORY = "https://github.com/GGkatzelis/JUICE"
RELEASE_BRANCH = "main"
INTERVAL_HOURS = 24.0
HERE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))      # the JUICE folder
CACHE = os.path.join(os.path.expanduser("~"), ".juice", "update_check.json")


class CheckFailed(Exception):
    pass


# ── settings ──
def settings(toml: str = "") -> Dict:
    """{'check', 'repository', 'interval_hours'} from [updates] of the settings file(s); JUICE_UPDATE_CHECK=off wins."""
    out = {"check": True, "repository": REPOSITORY, "interval_hours": INTERVAL_HOURS}
    try:
        import tomllib
        from juice.core.scenario_prep import pick_toml, toml_layers
        for p in toml_layers(toml or pick_toml([])):
            if p and os.path.isfile(p):
                with open(p, "rb") as fh:
                    sec = tomllib.load(fh).get("updates", {})
                for k in out:
                    if k in sec:
                        out[k] = sec[k]
    except Exception:
        pass
    if isinstance(out["check"], str):
        out["check"] = out["check"].strip().lower() not in ("false", "0", "no", "off", "")
    try:
        out["interval_hours"] = float(out["interval_hours"])
    except (TypeError, ValueError):
        out["interval_hours"] = INTERVAL_HOURS
    out["repository"] = str(out["repository"] or REPOSITORY).rstrip("/")
    if out["repository"].endswith(".git"):
        out["repository"] = out["repository"][:-4]
    if os.environ.get("JUICE_UPDATE_CHECK", "").strip().lower() in ("off", "0", "false", "no"):
        out["check"] = False
    return out


# ── what is installed ──
def _git(*args, timeout: float = 8.0) -> Tuple[int, str]:
    """(exit code, output) of a git command in the JUICE folder; never a console window, never a login prompt."""
    env = dict(os.environ, GIT_TERMINAL_PROMPT="0", GCM_INTERACTIVE="never")
    try:
        r = subprocess.run(["git", "-C", HERE] + list(args), capture_output=True, text=True, timeout=timeout, env=env,
                           creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        return r.returncode, r.stdout.strip()
    except Exception:
        return 127, ""


def _vtuple(v: str) -> Tuple[int, ...]:
    """A version as numbers to compare: '1.0.10' is after '1.0.9', '1.0' is '1.0.0'.  A version between releases,
    '1.0.3.dev0' (what the branch dev carries until 1.0.3 is released), is after 1.0.2 and before 1.0.3."""
    s = str(v).strip().lower().lstrip("v")
    m = re.match(r"\d+(?:\.\d+)*", s)
    nums = [int(x) for x in m.group(0).split(".")][:4] if m else []
    nums += [0] * (4 - len(nums))
    dev = re.search(r"dev(\d*)", s[m.end():] if m else s)
    return tuple(nums) + ((0, int(dev.group(1) or 0)) if dev else (1, 0))


def installed() -> Dict:
    """Version and date of this JUICE, and for a git copy its branch, commit and the remote branch it follows."""
    from juice import version as v
    out = {"version": v.__version__, "date": v.__date__, "git": False, "branch": "", "sha": "", "remote": "",
           "remote_branch": "", "remote_url": ""}
    if not os.path.exists(os.path.join(HERE, ".git")):
        return out
    rc, branch = _git("rev-parse", "--abbrev-ref", "HEAD")
    if rc != 0:
        return out
    out.update(git=True, branch="" if branch == "HEAD" else branch, sha=_git("rev-parse", "--short", "HEAD")[1])
    rc, up = _git("rev-parse", "--abbrev-ref", "--symbolic-full-name", "@{u}")
    if rc == 0 and "/" in up:
        out["remote"], out["remote_branch"] = up.split("/", 1)
        out["remote_url"] = _git("remote", "get-url", out["remote"])[1]
    return out


# ── what the repository has ──
def _raw_url(repository: str, branch: str, path: str) -> str:
    m = re.match(r"https?://github\.com/([^/]+)/([^/]+?)(?:\.git)?/?$", repository)
    return f"https://raw.githubusercontent.com/{m.group(1)}/{m.group(2)}/{branch}/{path}" if m else ""


def release_at(repository: str, timeout: float = 6.0) -> Dict:
    """{'version', 'date'} of the latest release: juice/version.py of the release branch at the repository."""
    why = ""
    url = _raw_url(repository, RELEASE_BRANCH, "juice/version.py")
    if url:
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "JUICE-update-check"})
            with urllib.request.urlopen(req, timeout=timeout) as fh:
                text = fh.read(20000).decode("utf-8", errors="replace")
            ver = re.search(r"__version__\s*=\s*[\"']([^\"']+)[\"']", text)
            date = re.search(r"__date__\s*=\s*[\"']([^\"']+)[\"']", text)
            if ver:
                return {"version": ver.group(1), "date": date.group(1) if date else ""}
            why = "the version file of the repository could not be read"
        except Exception as e:
            why = f"{type(e).__name__}: {getattr(e, 'reason', e)}"
    # over git: the tag that the release branch points to (a version without its date)
    rc, out = _git("ls-remote", repository + ".git", f"refs/heads/{RELEASE_BRANCH}", "refs/tags/v*", timeout=timeout + 4)
    if rc == 0 and out:
        head, tags = "", {}
        for line in out.splitlines():
            sha, _, ref = line.partition("\t")
            if ref == f"refs/heads/{RELEASE_BRANCH}":
                head = sha
            elif ref.startswith("refs/tags/"):
                tags[sha] = ref[len("refs/tags/"):].replace("^{}", "")       # the peeled line is the commit
        if head and head in tags:
            return {"version": tags[head].lstrip("v"), "date": ""}
        why = why or "the release branch of the repository carries no version tag"
    raise CheckFailed(why or "the repository did not answer (no network, or it is not reachable from here)")


def branch_state(inst: Dict, timeout: float = 8.0) -> Optional[Dict]:
    """For a working copy that follows a branch other than the release branch: {'name', 'remote', 'newest',
    'contained'}: the newest commit of that branch at its remote and whether this copy has it.  None when the copy
    follows no such branch or the remote did not answer."""
    if not (inst.get("git") and inst.get("remote_url") and inst.get("remote_branch")):
        return None
    if inst["remote_branch"] == RELEASE_BRANCH and inst.get("branch") == RELEASE_BRANCH:
        return None
    rc, out = _git("ls-remote", inst["remote_url"], f"refs/heads/{inst['remote_branch']}", timeout=timeout)
    if rc != 0 or not out:
        return None
    sha = out.split()[0]
    rc, _ = _git("merge-base", "--is-ancestor", sha, "HEAD")           # 0: in this copy; 1 or 128 (unknown commit): not
    return {"name": inst["remote_branch"], "remote": inst["remote"], "newest": sha[:7], "contained": rc == 0}


# ── the check ──
def check(toml: str = "", timeout: float = 6.0) -> Dict:
    """Ask the repository now.  Returns {'state': 'newest' | 'update' | 'ahead' | 'failed', 'when', 'installed',
    'release', 'branch', 'reason', 'repository'}; never raises."""
    cfg = settings(toml)
    inst = installed()
    res = {"state": "failed", "when": datetime.datetime.now().isoformat(timespec="minutes"), "installed": inst,
           "release": None, "branch": None, "reason": "", "repository": cfg["repository"]}
    try:
        rel = release_at(cfg["repository"], timeout)
    except CheckFailed as e:
        res["reason"] = str(e)
        return res
    res["release"] = rel
    a, b = _vtuple(inst["version"]), _vtuple(rel["version"])
    res["state"] = "update" if b > a else "ahead" if b < a else "newest"
    res["branch"] = branch_state(inst)
    return res


def check_cached(toml: str = "", force: bool = False) -> Dict:
    """check(), at most once per [updates] interval_hours: a younger answer for the same installed state is returned
    with 'cached': True.  With the check switched off (and not `force`): {'state': 'off', ...}."""
    cfg = settings(toml)
    if not cfg["check"] and not force:
        return {"state": "off", "installed": installed(), "release": None, "branch": None, "reason": "", "when": "",
                "repository": cfg["repository"]}
    if not force:
        old = _load()
        if old and old.get("state") in ("newest", "update", "ahead") and old.get("repository") == cfg["repository"]:
            inst = installed()
            same = all(old.get("installed", {}).get(k) == inst.get(k) for k in ("version", "sha", "branch"))
            try:
                age = (datetime.datetime.now() - datetime.datetime.fromisoformat(old["when"])).total_seconds() / 3600.0
            except Exception:
                age = 1e9
            if same and 0 <= age < cfg["interval_hours"]:
                return dict(old, cached=True)
    res = check(toml)
    if res["state"] != "failed":
        _save(res)
    else:
        old = _load()
        res["last_ok"] = (old or {}).get("when", "")
    return res


def _load() -> Optional[Dict]:
    try:
        with open(CACHE, encoding="utf-8") as fh:
            return json.load(fh)
    except Exception:
        return None


def _save(res: Dict) -> None:
    try:
        os.makedirs(os.path.dirname(CACHE), exist_ok=True)
        with open(CACHE, "w", encoding="utf-8") as fh:
            json.dump(res, fh, indent=1)
    except Exception:
        pass


# ── what to tell the user ──
def _v(d: Dict) -> str:
    return f"version {d['version']}" + (f" of {d['date']}" if d.get("date") else "")


def message(res: Dict) -> Tuple[str, str]:
    """(sentence(s) for the user, level): level = 'update' (act), 'ok', 'failed' or 'off'."""
    inst = res.get("installed") or {}
    site = re.sub(r"^https?://", "", res.get("repository", REPOSITORY))
    when = str(res.get("when", "")).replace("T", " ")
    state = res.get("state")
    if state == "off":
        return (f"The check for a new version is switched off ([updates] in settings.toml). Installed: {_v(inst)}.", "off")
    if state == "failed":
        last = f" The last check that worked: {str(res['last_ok']).replace('T', ' ')}." if res.get("last_ok") else ""
        return (f"The check for a new version did not work: {res.get('reason') or 'no answer'}. "
                f"Installed: {_v(inst)}.{last}", "failed")
    rel = res["release"]
    how = ("run 'git pull' in the JUICE folder" if inst.get("git") else f"get it from {site}")
    if state == "update":
        text, level = (f"An update is available: {_v(rel)}. Installed: {_v(inst)}. To update, {how}; "
                       "what changed is in CHANGELOG.md."), "update"
    elif state == "ahead":
        text, level = f"Checked at {site}, {when}: the newest release is {_v(rel)}; this copy ({_v(inst)}) is ahead of it.", "ok"
    else:
        text, level = f"Checked at {site}, {when}: {_v(inst)} is the newest release.", "ok"
    br = res.get("branch")
    if br:
        if br["contained"]:
            text += f" This copy follows the branch {br['name']} and has its newest state ({br['newest']})."
        else:
            text += (f" The branch {br['name']} has commits that are not in this copy (newest {br['newest']}): "
                     f"'git fetch {br['remote']}', then 'git merge {br['remote']}/{br['name']}'.")
            level = "update"
    return text, level


def main(argv=None) -> int:
    import argparse
    if sys.platform == "win32" and hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser(description="Ask the repository whether there is a newer JUICE (advice only).")
    ap.add_argument("-t", "--toml", default="")
    a = ap.parse_args(argv)
    res = check_cached(a.toml, force=True)
    print(message(res)[0])
    return 0 if res["state"] != "failed" else 1


if __name__ == "__main__":
    sys.exit(main())
