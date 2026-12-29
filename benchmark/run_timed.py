#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
"""Run one command and record wall time and peak memory, the same way for every tool.

Usage: run_timed.py --tool NAME --trait TRAIT --out run.json --log run.log -- <command ...>

Peak memory is the largest resident set size of the command or any of its
child processes (getrusage RUSAGE_CHILDREN), so R, Java and wrapper scripts
are measured alike. The command's output goes to --log.
"""
import argparse
import json
import platform
import resource
import subprocess
import sys
import time
from datetime import datetime


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tool", required=True)
    ap.add_argument("--trait", required=True)
    ap.add_argument("--out", required=True, help="JSON file with the measurements")
    ap.add_argument("--log", required=True, help="file for the command's output")
    ap.add_argument("cmd", nargs=argparse.REMAINDER)
    a = ap.parse_args()
    cmd = a.cmd[1:] if a.cmd and a.cmd[0] == "--" else a.cmd
    if not cmd:
        ap.error("no command given after --")

    start = datetime.now().isoformat(timespec="seconds")
    t0 = time.perf_counter()
    with open(a.log, "w") as log:
        rc = subprocess.call(cmd, stdout=log, stderr=subprocess.STDOUT)
    wall = time.perf_counter() - t0
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)
    rec = {
        "tool": a.tool, "trait": a.trait, "command": cmd, "exit_code": rc,
        "started": start, "wall_seconds": round(wall, 2),
        "cpu_seconds": round(ru.ru_utime + ru.ru_stime, 2),
        "peak_rss_mb": round(ru.ru_maxrss / 1024, 1),  # Linux reports KiB
        "host": platform.node(), "platform": platform.platform(),
    }
    with open(a.out, "w") as fh:
        json.dump(rec, fh, indent=2)
    print(f"{a.tool} {a.trait}: exit {rc}, {wall:.1f} s, peak {rec['peak_rss_mb']} MB")
    sys.exit(rc)


if __name__ == "__main__":
    main()