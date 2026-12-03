# HW9 | CSR5 sparse matrix–vector multiplication

## Goal

Measure how CSR5 sparse matrix–vector multiplication changes with thread count. Compare the sequential CSR5 code with the parallel version on a personal laptop and a university lab computer.

## Dataset

All ten matrices come from the SuiteSparse Matrix Collection. Nonzero counts below include mirrored entries for symmetric matrices. [Sources and downloads](stuff.txt)

| Size | Matrix | Rows × columns | Nonzeros |
|---|---|---:|---:|
| Small | mhd4800a | 4,800 × 4,800 | 102,252 |
| Small | LeGresley_4908 | 4,908 × 4,908 | 30,482 |
| Small | mhd4800b | 4,800 × 4,800 | 27,520 |
| Medium | GT01R | 7,980 × 7,980 | 430,909 |
| Medium | nopss_11k | 11,685 × 11,685 | 44,941 |
| Medium | lowThrust_13 | 18,476 × 18,476 | 224,897 |
| Medium | LF10000 | 19,998 × 19,998 | 99,982 |
| Large | Goodwin_054 | 32,510 × 32,510 | 1,030,878 |
| Large | SiO | 33,401 × 33,401 | 1,317,655 |
| Large | bbmat | 38,744 × 38,744 | 1,771,722 |

## Hardware

| Property | Personal laptop | University lab computer |
|---|---|---|
| CPU | Intel Core i7-1160G7 | Intel Core i7-14700 (2.10 GHz base) |
| Physical cores | 4 | 20 |
| Logical processors | 8 | 28 |
| RAM | 15.73 GiB visible to Windows | 16.0 GB installed (15.7 GB usable) |
| OS | Windows 11 Pro, build 26300.10075 | Windows 11 Enterprise 26H2, build 26300.9974 |
| Benchmark runtime and compiler | Record the runtime and compiler used for final runs | To record |

## Method

Load each Matrix Market file, convert COO data to CSR5, and use the same input vector for every version. The driver checks each output row against a direct COO calculation with an absolute tolerance of 1e-7 before and after timing. The timed interval covers SpMV calls and output initialization. File loading, CSR5 conversion, and correctness checks occur outside the timed interval.

Use one warm-up call and three trials per matrix and version. Each trial averages 50 calls. Run the sequential version and the parallel version at 1, 2, 4, 8, and 16 threads on each machine. For each matrix and machine, divide the median sequential time by the median parallel time for that thread count. Record the Git commit and compiler version on each computer.

## Results

Pending final sequential and parallel measurements on both computers. Add the timing table and speedup charts here. Use thread count on the horizontal axis and speedup on the vertical axis. A speedup of 1 means equal execution times.

## Discussion

After the runs, identify where parallel execution becomes faster, what happens at 16 threads, and which matrices behave differently across the two computers. Describe the parallel workload split and how it handles rows that span CSR5 tiles.
