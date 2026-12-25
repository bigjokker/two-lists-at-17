"""Run one module program on a platform other than Windows (standard library only).

Usage: python -I -B run/run_kernel.py SCRIPT [ARGS ...]
Thirty module programs call ctypes.windll.kernel32.GetConsoleWindow() to record a console handle in their output; the
value decides nothing. On a platform without ctypes.windll this launcher installs a stand-in that returns 0, then runs
SCRIPT unchanged with runpy, with sys.argv = [SCRIPT, ARGS ...] and __file__ = SCRIPT. Like a plain `python -I -B SCRIPT`,
it does not add the folder of SCRIPT to sys.path (the programs add their own folders). On Windows the run wrapper starts
the programs directly and does not use this launcher.
"""
import ctypes
import runpy
import sys
import types

if not __debug__:
    raise SystemExit("Assertions are required; run Python without -O or -OO.")
if len(sys.argv) < 2:
    raise SystemExit("usage: run_kernel.py SCRIPT [ARGS ...]")
if not hasattr(ctypes, "windll"):
    ctypes.windll = types.SimpleNamespace(kernel32=types.SimpleNamespace(GetConsoleWindow=lambda: 0))
script = sys.argv[1]
sys.argv = sys.argv[1:]
runpy.run_path(script, run_name="__main__")
