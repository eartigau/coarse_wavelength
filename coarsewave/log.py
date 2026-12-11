"""Timestamped, colour-coded messages.

Every line reads ``YYMMDD HH:MM:SS.SS | message``. Levels: ``info`` (green,
progress), ``value`` (blue, a number worth reading), ``warn`` (orange,
something skipped, the run goes on) and ``error`` (red, why the run stops).
The terminal gets ANSI colours; listeners (the GUI) get the bare line and
its level.
"""
from __future__ import annotations

import sys
import threading
from datetime import datetime
from typing import Callable, List

COLOURS = {
    "info": "\033[32m",
    "value": "\033[34m",
    "warn": "\033[38;5;208m",
    "error": "\033[31m",
}
RESET = "\033[0m"

_listeners: List[Callable[[str, str], None]] = []
_lock = threading.Lock()
#: set to False to keep the terminal quiet (the GUI still gets every line)
ECHO = True


def stamp() -> str:
    now = datetime.now()
    return now.strftime("%y%m%d %H:%M:%S.") + f"{now.microsecond // 10000:02d}"


def log(message: str, level: str = "info") -> None:
    """Print one timestamped line and pass it on to the listeners."""
    if level not in COLOURS:
        level = "info"
    line = f"{stamp()} | {message}"
    if ECHO:
        if sys.stdout.isatty():
            print(f"{COLOURS[level]}{line}{RESET}", flush=True)
        else:
            print(line, flush=True)
    with _lock:
        listeners = list(_listeners)
    for listener in listeners:
        try:
            listener(line, level)
        except Exception:  # a broken listener must not stop a run
            pass


def add_listener(func: Callable[[str, str], None]) -> None:
    with _lock:
        _listeners.append(func)


def remove_listener(func: Callable[[str, str], None]) -> None:
    with _lock:
        if func in _listeners:
            _listeners.remove(func)
