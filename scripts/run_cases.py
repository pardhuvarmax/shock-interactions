#!/usr/bin/env python3
"""Run cases from cases/cases.txt with the solver.

    python3 scripts/run_cases.py --list
    python3 scripts/run_cases.py --group dmr --jobs 2
    python3 scripts/run_cases.py --name dmr_teno_60 --check     rerun and compare with the stored field
    python3 scripts/run_cases.py --all --jobs 4 --check

Fields go to data/rerun/. The stored fields in data/fields/ are never overwritten, and a case that already
has output there is skipped. A case that continues another one runs that one first. --check needs the same
compiler flags as the Makefile and compares the field byte for byte.
"""

import argparse
import collections
import glob
import lzma
import os
import subprocess
import sys
import threading
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SOLVER = os.path.join(ROOT, "bin", "hoss")


def read_cases():
    cases = {}
    for line in open(os.path.join(ROOT, "cases", "cases.txt")):
        if line.strip() and line[0] != "#":
            name, group, args, start = (s.strip() for s in line.split("|"))
            cases[name] = (group, args.split(), None if start == "-" else start)
    return cases


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--group", action="append", default=[])
    a.add_argument("--name", action="append", default=[])
    a.add_argument("--all", action="store_true")
    a.add_argument("--list", action="store_true")
    a.add_argument("--check", action="store_true")
    a.add_argument("--jobs", type=int, default=1, help="cases at a time, each on one thread")
    a.add_argument("--out", default=os.path.join(ROOT, "data", "rerun"))
    o = a.parse_args()
    cases = read_cases()
    if o.list:
        for g, n in collections.Counter(c[0] for c in cases.values()).items():
            print(f"{g:12s} {n}")
        return 0
    todo = [n for n, c in cases.items() if o.all or n in o.name or c[0] in o.group]
    if not todo:
        a.error("no cases selected; use --all, --group or --name (see --list)")
    if not os.path.exists(SOLVER):
        a.error("solver not built; run make first")
    os.makedirs(o.out, exist_ok=True)
    locks = collections.defaultdict(threading.Lock)
    env = dict(os.environ, OMP_NUM_THREADS="1")
    bad = []

    def run(name):
        group, args, start = cases[name]
        if start:
            run(start)
        with locks[name]:
            stem = os.path.join(o.out, name)
            if os.path.exists(stem + ".txt"):
                return
            extra = [f"out={stem}"] + ([f"restart={os.path.join(o.out, start)}.bin"] if start else [])
            solver = SOLVER + (
                "_eps" if any(x.startswith("eps=") for x in args) else "_cyl" if "case=cyl" in args else ""
            )
            r = subprocess.run([solver] + args + extra, env=env, capture_output=True, text=True)
            text = r.stdout.replace(stem, name)
            note = ""
            if r.returncode or "NaN" in text:
                bad.append(name)
                note = "  FAILED"
            elif o.check:
                same = compare(name, stem, text)
                if same is False:
                    bad.append(name)
                note = {True: "  identical", False: "  DIFFERS", None: "  no stored result"}[same]
            with open(stem + ".txt", "w") as f:  # last, so that an interrupted run is repeated
                f.write(text)
            print(text.strip().splitlines()[-1] + note, flush=True)

    def compare(name, stem, text):
        if name.startswith("vortex"):
            ref = os.path.join(ROOT, "data", "logs", name + ".txt")
            return open(ref).read() == text if os.path.exists(ref) else None
        done = []
        for f in [stem + ".bin"] + sorted(glob.glob(stem + "_s?.bin")):  # final field and intermediate ones
            ref = os.path.join(ROOT, "data", "fields", os.path.basename(f) + ".xz")
            if os.path.exists(ref):
                done.append(lzma.open(ref).read() == open(f, "rb").read())
        return all(done) if done else None

    with ThreadPoolExecutor(o.jobs) as pool:
        list(pool.map(run, todo))
    if bad:
        print("problems:", *bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
