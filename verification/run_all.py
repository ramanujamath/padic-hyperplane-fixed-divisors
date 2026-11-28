"""Run every verification script.  Usage: python3 run_all.py [--quick]"""

import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

quick = ["--quick"] if "--quick" in sys.argv else []
jobs = [["check_examples.py"] + quick]
jobs += [["check_general.py", str(seed)] + quick for seed in (1, 2, 3)]
bad = 0
for job in jobs:
    print("=" * 70)
    print("python3", " ".join(job))
    print("=" * 70, flush=True)
    bad += subprocess.call([sys.executable] + job, cwd=HERE) != 0
print()
print("ALL VERIFICATIONS PASSED" if bad == 0 else f"{bad} SCRIPT(S) FAILED")
sys.exit(1 if bad else 0)
