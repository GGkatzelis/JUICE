"""Folder checks that do not wait for a network drive that does not answer.

The SAPHIR archive is a network drive (Z:).  When it is mapped but not reachable (no VPN, a sleeping connection),
os.path.isdir on it does not return False: it waits, for a minute or for good.  The experiment window asks for the
archive folder of the day whenever an experiment is loaded, so the window froze, and so did every test that opens it
(seen 2 Dec 2026).  isdir() here asks in a thread, gives up after `timeout` seconds and then answers False for that
drive for the next `remember` seconds without asking again.
"""
from __future__ import annotations

import os
import threading
import time
from typing import Dict, Tuple

_silent: Dict[str, float] = {}          # drive -> when it last failed to answer


def _drive(path: str) -> str:
    d = os.path.splitdrive(path)[0]
    return d.upper() if d else "/"


def isdir(path: str, timeout: float = 2.0, remember: float = 60.0) -> bool:
    """os.path.isdir(path); False when the drive does not answer within `timeout` seconds."""
    if not path:
        return False
    drive = _drive(path)
    failed = _silent.get(drive)
    if failed is not None and time.monotonic() - failed < remember:
        return False
    answer = []
    t = threading.Thread(target=lambda: answer.append(os.path.isdir(path)), daemon=True)
    t.start(); t.join(timeout)
    if not answer:
        _silent[drive] = time.monotonic()
        print(f"[reachable] {drive} does not answer: {path} is taken as not there (asked again in {remember:g} s)")
        return False
    _silent.pop(drive, None)
    return bool(answer[0])


def silent_drives() -> Tuple[str, ...]:
    """The drives that did not answer lately (for a message to the user)."""
    now = time.monotonic()
    return tuple(d for d, t in _silent.items() if now - t < 60.0)
