#!/usr/bin/env python3
"""ST-S3 work package S3-0, row D4: sums the forecast column of the work-package table of PROGRESS-S3.md and applies the calibration of the campaign.

The table rows start with `| S3.<n> [` and their forecast cell has the form `h (low - high) / verification h / M tokens` (the range is optional), as in PROGRESS-S2.md.
Calibration (PROGRESS-S2.md and the verification records of S2.9 - S2.18): an agent package ran about 1.5 - 2x its forecast hours and verification 2 - 3x; S2 was
planned as 3 cost units and ran as 18 packages. The script prints the raw sums, the calibrated ranges and the number of packages.

usage: python3 forecast_sum.py [path to PROGRESS-S3.md]      (default: PROGRESS-S3.md two levels above this directory's parent)
"""
import re
import sys
from pathlib import Path

default = Path(__file__).resolve().parents[3] / "PROGRESS-S3.md"
path = Path(sys.argv[1]) if len(sys.argv) > 1 else default
rows = []
for line in path.read_text(encoding="utf-8").splitlines():
    if not re.match(r"\|\s*S3\.\d+[a-z]?\s*(\(O\)\s*)?\[", line):
        continue
    cells = [c.strip() for c in line.strip().strip("|").split("|")]
    # the forecast is the cell that matches "h [(a - b)] / v / t"
    for cell in cells:
        m = re.fullmatch(r"([0-9.]+)\s*(?:\(([0-9.]+)\s*-\s*([0-9.]+)\))?\s*/\s*([0-9.]+)\s*/\s*([0-9.]+)", cell)
        if m:
            rows.append((cells[0], float(m.group(1)), float(m.group(4)), float(m.group(5))))
            break
    else:
        print("no forecast cell in:", cells[0], file=sys.stderr)
        sys.exit(1)

impl = sum(r[1] for r in rows)
verif = sum(r[2] for r in rows)
tok = sum(r[3] for r in rows)
print(f"packages in the table: {len(rows)}")
for r in rows:
    print(f"  {r[0]:<10} implementer {r[1]:5.1f} h   verification {r[2]:4.1f} h   {r[3]:3.1f} M tokens")
print(f"raw sum: implementer {impl:.1f} h, verification {verif:.1f} h, {tok:.1f} M tokens")
print(f"calibrated (x1.5 - x2 implementer, x2 - x3 verification, tokens x1.5 - x2): implementer {impl * 1.5:.0f} - {impl * 2:.0f} h, verification {verif * 2:.0f} - {verif * 3:.0f} h, {tok * 1.5:.0f} - {tok * 2:.0f} M tokens")
