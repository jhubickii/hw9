# Running the HW9 benchmarks

Run these commands from the repository root in Linux or WSL. Use this same checkout or Git commit on both machines.

## Build and verify

1. Build the available sequential code with `make`.
2. Build the parallel driver when the parallel function arrives. If it lives in its own file and uses the prototype in `bench_spmv.c`, use `make parallel PARALLEL_SRC=spmv_parallel.c`, substituting the actual filename. If it lives in `mmul_sparse.c`, use `make parallel`. If the prototype differs, update the call in `bench_spmv.c` to match before building.
3. Set the dataset folder. On Jesse's laptop in WSL use:

   ```sh
   DATASETS='/mnt/c/Users/jhubi/OneDrive/Documents/CS/CSE 3100/hw9/datasets'
   ```

   On the lab machine copy the ten extracted `.mtx` files into `datasets` inside the checkout, then run `DATASETS="$PWD/datasets"`.
4. Create the results folder with `mkdir -p results`.
5. Run a quick check on one matrix at all worker counts. Replace `laptop` and the output file name with `lab` when you are on the lab machine:

   ```sh
   python3 benchmark.py "$DATASETS" laptop --matrix mhd4800a --trials 5 --reps 1 --output results/laptop-check.csv
   ```

   A row mismatch stops the run and prints the mismatched row. Fix the mismatch before collecting speedup results.

## Collect timings

Run on the laptop:

```sh
python3 benchmark.py "$DATASETS" laptop --output results/laptop.csv
```

Run on the lab computer:

```sh
python3 benchmark.py "$DATASETS" lab --output results/lab.csv
```

Each file should contain 180 data rows. If a run stops partway, keep the partial file for diagnosis and choose a new output name for the rerun.

Save the following from the lab terminal with the results:

```sh
git rev-parse HEAD
gcc --version | head -n 1
lscpu
free -h
cat /etc/os-release
```

Once both CSV files are on the same computer, compute medians and speedups:

```sh
python3 summary.py results/laptop.csv results/lab.csv
```

This writes `results/speedup.csv`, which you can open in Excel. If Python has
Matplotlib installed, pass `--charts` on the first run to save two PNG charts
alongside the table.
