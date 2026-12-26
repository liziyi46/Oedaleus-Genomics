"""Summarize ADMIXTURE replicates in the current working directory."""

import csv
import math
import re
import shutil
import statistics as st
import sys
from pathlib import Path


def last_value(pattern, log, tag):
    hits = re.findall(pattern, log, flags=re.I)
    if not hits or not math.isfinite(float(hits[-1])):
        raise ValueError(f"Missing or invalid value in {tag}.log: {pattern}")
    return float(hits[-1])


def write_table(name, columns, rows):
    with open(name, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(columns.split())
        writer.writerows(rows)


def summarize(panel):
    kmax = {"eurasia": 5, "cnmn": 8}[panel]
    rows, details = [], []
    for k in range(1, kmax + 1):
        runs = []
        for rep in range(1, 101):
            tag = f"K{k}.rep{rep}"
            log = Path(tag + ".log").read_text()
            cv = last_value(rf"CV error\s*\(K={k}\):\s*(\S+)", log, tag)
            ll = None
            if panel == "cnmn":
                ll = last_value(r"Log[- ]?likelihood\s*[:=]\s*(\S+)", log, tag)
            runs.append((cv, rep, ll))
            details.append((k, rep, cv, ll))

        values = [cv for cv, rep, ll in runs]
        mean = st.mean(values)
        sd = st.stdev(values)
        se = sd / math.sqrt(len(values))
        if panel == "eurasia":
            best_cv, best_rep, best_ll = min(runs, key=lambda r: (r[0], r[1]))
        else:
            best_cv, best_rep, best_ll = min(runs, key=lambda r: (-r[2], r[1]))
        for ext in ("Q", "P"):
            src = f"K{k}.rep{best_rep}.{ext}"
            shutil.copyfile(src, f"K{k}.best.{ext}")
        rows.append([k, len(values), mean, sd, se, mean - 1.96*se,
                     mean + 1.96*se, best_rep, best_cv, best_ll])

    write_table("CV_replicates.tsv", "K replicate CV_error log_likelihood", details)
    write_table("CV_summary.tsv", "K n mean sd se low high best_rep best_cv best_ll", rows)
    best_k = min(rows, key=lambda row: (row[2], row[0]))[0]
    Path("best_K.txt").write_text(f"{best_k}\n")


if __name__ == "__main__":
    if sys.argv[1:] not in (["eurasia"], ["cnmn"]):
        sys.exit("Usage: python3 summarize.py eurasia|cnmn")
    summarize(sys.argv[1])
