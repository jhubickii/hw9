# Running the HW9 benchmarks

Use the same benchmark source on both machines.

## Windows

From MSYS2 MinGW-w64, build with `mingw32-make parallel LDFLAGS=-static`.
From Command Prompt in the project folder, run:

```cmd
bench-par.exe --suite datasets laptop > laptop.csv
```

On the second computer, use `second-pc` instead of `laptop`, or extract the
Windows benchmark bundle and double-click `Run-Windows-Benchmark.cmd`.
Each run checks all ten matrices and writes 180 measurements.

## Linux or WSL

## Build and verify

1. Build the sequential executable with `make`.
2. Build the parallel executable with `make parallel`. It links the team's parallel function from `mmul_sparse.c`.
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
python3 summary.py results/laptop.csv results/second-pc.csv --second-label second-pc
```

This writes `results/speedup.csv`, which you can open in Excel. If Python has
Matplotlib installed, pass `--charts` on the first run to save two PNG charts
alongside the table.
