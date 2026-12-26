"""Run all reproducibility checks from a clean interpreter per check."""
from pathlib import Path
import subprocess
import sys

if sys.flags.optimize:
    raise SystemExit("Run with assertions enabled")

root = Path(__file__).resolve().parents[1]
for args in [
    ["verification/verify_square.py"],
    ["verification/verify_tilt.py"],
    ["verification/verify_loss.py"],
    ["-m", "unittest", "discover", "-s", "code", "-p", "test_residue.py", "-v"],
    ["code/residue.py"],
]:
    subprocess.run([sys.executable, "-B", *args], cwd=root, check=True)
