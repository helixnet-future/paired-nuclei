"""Run a fresh R worker and report its measured high-water mark on Linux or macOS."""
import json
from pathlib import Path
import resource
import subprocess
import sys
import time

root = Path(__file__).resolve().parents[1]
start = time.monotonic()
result = subprocess.run(["Rscript", "--vanilla", "benchmarks/verify.R"], cwd=root,
                        stdout=subprocess.PIPE, text=True, check=True, timeout=60)
seconds = time.monotonic() - start
rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
metrics = {}
for line in result.stdout.splitlines():
    key, val = line.split()
    metrics[key] = float(val) if "." in val or "e" in val.lower() else int(val)
metrics["wall_seconds"] = round(seconds, 4)
metrics["peak_rss_mib"] = round(rss / (1048576 if sys.platform == "darwin" else 1024), 2)
if seconds >= 60 or not (rss > 0 and metrics["max_abs_error"] <= metrics["tolerance"]):
    raise SystemExit("Benchmark contract failed")
print(json.dumps(metrics, indent=2, sort_keys=True, allow_nan=False))
