"""Run the HW9 build on the ten official Matrix Market inputs."""

import argparse
import csv
import os
from pathlib import Path
import subprocess


MATRICES = (
    "mhd4800a", "LeGresley_4908", "mhd4800b",
    "GT01R", "nopss_11k", "lowThrust_13", "LF10000",
    "Goodwin_054", "SiO", "bbmat",
)
ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", type=Path, help="folder containing the .mtx files")
    parser.add_argument("computer", choices=("laptop", "lab"))
    parser.add_argument("--seq-only", action="store_true")
    parser.add_argument("--matrix", choices=MATRICES, help="run only this matrix")
    parser.add_argument("--trials", default=3, type=int)
    parser.add_argument("--reps", default=50, type=int)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.trials < 1 or args.reps < 1:
        parser.error("trials and reps must be positive")

    suffix = ".exe" if os.name == "nt" else ""
    seq = ROOT / f"bench-seq{suffix}"
    par = ROOT / f"bench-par{suffix}"
    variants = [("sequential", 1, seq, 0)]
    if not args.seq_only:
        variants.extend(("parallel", n, par, n) for n in (1, 2, 4, 8, 16))
    names = [args.matrix] if args.matrix else MATRICES
    paths = [args.datasets.resolve() / f"{name}.mtx" for name in names]
    for path in [seq, *([] if args.seq_only else [par]), *paths]:
        if not path.is_file():
            parser.error(f"file not found: {path}")
    if args.output.exists():
        parser.error(f"choose a new output file: {args.output} already exists")

    with args.output.open("x", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow([
            "computer", "matrix", "rows", "columns", "nonzeros",
            "version", "threads", "trial", "repetitions", "seconds_per_spmv",
        ])
        for path in paths:
            for trial in range(1, args.trials + 1):
                for version, threads, executable, thread_arg in variants:
                    run = subprocess.run(
                        [str(executable), str(path), str(thread_arg), str(args.reps)],
                        check=True, text=True, stdout=subprocess.PIPE,
                    )
                    rows, cols, nonzeros, seconds = run.stdout.strip().split(",")
                    writer.writerow([
                        args.computer, path.stem, rows, cols, nonzeros,
                        version, threads, trial, args.reps, seconds,
                    ])
                    file.flush()
            print(f"{path.stem}: passed ({args.trials} trials per version)", flush=True)


if __name__ == "__main__":
    main()
