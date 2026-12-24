#!/usr/bin/env python3
import sys
import numpy as np

if len(sys.argv) != 2:
    print("Usage: python calc_pi_ratio_95pct.py ratios.tsv")
    sys.exit(1)

infile = sys.argv[1]
values = []

with open(infile) as f:
    for line in f:
        if line.strip() == "":
            continue
        parts = line.strip().split()
        try:
            val = float(parts[3])
            values.append(val)
        except (ValueError, IndexError):
            continue

values = np.array(values)

total_rows = len(values)

# 95% percentile
threshold = np.percentile(values, 95)

# top 5% rows
top5_count = np.sum(values >= threshold)

logfile = infile + ".log"

with open(logfile, "w") as out:
    out.write(f"Input file: {infile}\n")
    out.write(f"Total rows: {total_rows}\n")
    out.write(f"PI_RATIO 95% percentile threshold: {threshold:.6f}\n")
    out.write(f"Rows in top 5%: {top5_count}\n")

print(f"PI_RATIO 95% percentile threshold: {threshold:.6f}")
print(f"Rows in top 5%: {top5_count}")
print(f"Log written to: {logfile}")
