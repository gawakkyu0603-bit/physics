# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import os
import runpy

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
runpy.run_path(str(Path(__file__).resolve().parent / "submission" / "verify.py"), run_name="__main__")
