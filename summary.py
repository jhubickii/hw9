"""Turn the two completed benchmark CSVs into a speedup table and charts."""

import argparse
from collections import defaultdict
import csv
from pathlib import Path
from statistics import median

from benchmark import MATRICES


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("laptop", type=Path)
    parser.add_argument("lab", type=Path)
    parser.add_argument("--second-label", choices=("lab", "second-pc"), default="lab")
    parser.add_argument("--charts", action="store_true", help="also save PNGs (requires matplotlib)")
    args = parser.parse_args()

    if args.charts:
        try:
            import matplotlib.pyplot as plt
        except ImportError:
            parser.error("--charts requires Matplotlib. Run without --charts to create the CSV.")

    samples = defaultdict(dict)
    computers = ("laptop", args.second_label)
    for computer, path in zip(computers, (args.laptop, args.lab)):
        with path.open(newline="", encoding="utf-8") as file:
            for row in csv.DictReader(file):
                if row["computer"] != computer:
                    parser.error(f"wrong computer label in {path}")
                key = computer, row["matrix"], row["version"], int(row["threads"])
                trial = int(row["trial"])
                seconds = float(row["seconds_per_spmv"])
                if trial in samples[key] or not 0 < seconds < float("inf"):
                    parser.error(f"invalid or duplicate timing in {path}: {key}, trial {trial}")
                samples[key][trial] = seconds

    threads = (1, 2, 4, 8, 16)
    results = []
    for computer in computers:
        for matrix in MATRICES:
            seq = samples[computer, matrix, "sequential", 1]
            for n in threads:
                par = samples[computer, matrix, "parallel", n]
                if set(seq) != {1, 2, 3} or set(par) != {1, 2, 3}:
                    parser.error(f"expected 3 trials for {computer}, {matrix}, {n} thread(s)")
                seq_seconds = median(seq.values())
                par_seconds = median(par.values())
                results.append((computer, matrix, n, seq_seconds, par_seconds, seq_seconds / par_seconds))

    folder = args.laptop.resolve().parent
    with (folder / "speedup.csv").open("x", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(["computer", "matrix", "threads", "median_seq_s", "median_par_s", "speedup"])
        writer.writerows(results)

    if args.charts:
        for computer in computers:
            fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True, layout="constrained")
            groups = (("Small", MATRICES[:3]), ("Medium", MATRICES[3:7]), ("Large", MATRICES[7:]))
            for ax, (size, names) in zip(axes, groups):
                for matrix in names:
                    speedups = [row[-1] for row in results if row[:2] == (computer, matrix)]
                    ax.plot(threads, speedups, marker="o", label=matrix)
                ax.axhline(1, color="gray", linestyle="--", linewidth=1)
                ax.set_xticks(threads)
                ax.set_title(size)
                ax.set_xlabel("Parallel threads")
                ax.legend(fontsize="small")
            axes[0].set_ylabel("Speedup vs. sequential")
            fig.suptitle(f"CSR5 SpMV | {computer.capitalize()}")
            fig.savefig(folder / f"speedup-{computer}.png", dpi=200)
            plt.close(fig)


if __name__ == "__main__":
    main()
