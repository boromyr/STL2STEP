# 0. LOGGER
# =============================================================================

import os
import sys


class _C:
    RESET = "\033[0m"
    DIM = "\033[2m"
    BOLD = "\033[1m"
    GREY = "\033[90m"
    RED = "\033[91m"
    GREEN = "\033[92m"
    YELLOW = "\033[93m"
    BLUE = "\033[94m"
    MAGENTA = "\033[95m"
    CYAN = "\033[96m"


def _enable_vt_windows() -> None:
    if os.name != "nt":
        return
    try:
        import ctypes

        k = ctypes.windll.kernel32
        for handle_id in (-11, -12):
            h = k.GetStdHandle(handle_id)
            mode = ctypes.c_uint32()
            if k.GetConsoleMode(h, ctypes.byref(mode)):
                k.SetConsoleMode(h, mode.value | 0x0004)
    except Exception:
        pass


_LEVELS = {"DEBUG": 10, "INFO": 20, "OK": 25, "WARN": 30, "ERROR": 40}
_STYLE = {
    "DEBUG": (_C.GREY, "···"),
    "INFO": (_C.CYAN, " i "),
    "OK": (_C.GREEN, " ✓ "),
    "WARN": (_C.YELLOW, " ! "),
    "ERROR": (_C.RED, " ✗ "),
}


def _out(text: str) -> None:
    """print() that doesn't die on consoles without UTF-8 (cp1252, pipes)."""
    try:
        print(text, flush=True)
    except UnicodeEncodeError:
        enc = getattr(sys.stdout, "encoding", None) or "ascii"
        print(text.encode(enc, "replace").decode(enc, "replace"), flush=True)


class Log:
    level = 20
    no_color = False
    _sink: List[str] = []

    @classmethod
    def _emit(cls, lvl: str, msg: str) -> None:
        cls._sink.append(f"[{lvl:<5}] {msg}")
        if _LEVELS[lvl] < cls.level:
            return
        col, tag = _STYLE[lvl]
        if cls.no_color:
            _out(f"[{tag.strip()}] {msg}")
        else:
            _out(f"{col}{tag}{_C.RESET} {msg}")

    @classmethod
    def debug(cls, m):
        cls._emit("DEBUG", m)

    @classmethod
    def info(cls, m):
        cls._emit("INFO", m)

    @classmethod
    def ok(cls, m):
        cls._emit("OK", m)

    @classmethod
    def warn(cls, m):
        cls._emit("WARN", m)

    @classmethod
    def error(cls, m):
        cls._emit("ERROR", m)

    @classmethod
    def banner(cls, title: str) -> None:
        line = "─" * max(10, 74 - len(title))
        if cls.no_color:
            _out(f"\n== {title} {line}")
        else:
            _out(f"\n{_C.BOLD}{_C.MAGENTA}══ {title} {line}{_C.RESET}")
        cls._sink.append(f"\n=== {title} ===")

    @classmethod
    def dump(cls, path: str) -> None:
        with open(path, "w", encoding="utf-8") as f:
            f.write("\n".join(cls._sink))

