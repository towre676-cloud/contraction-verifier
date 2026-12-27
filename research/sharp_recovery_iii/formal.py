"""Compile and recheck all three proof files in a clean temporary directory."""

import tempfile, shutil, subprocess
from pathlib import Path
from emit import generate

root = Path(__file__).resolve().parent
import os

os.chdir(root)
if generate() != (root / "Supports.v").read_text():
    raise ValueError("Supports.v no longer corresponds to mixed.json")
with tempfile.TemporaryDirectory() as td:
    modules = ["Sharp", "Remainder", "Supports"]
    for m in modules:
        shutil.copyfile(root / (m + ".v"), Path(td) / (m + ".v"))
        subprocess.run(["coqc", m + ".v"], cwd=td, check=True)
    subprocess.run(["coqchk", "-silent", *modules], cwd=td, check=True)
print("coqchk passed Sharp, Remainder and Supports")
