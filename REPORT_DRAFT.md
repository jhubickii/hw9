# HW9 | CSR5 sparse matrix–vector multiplication

## Goal

Measure how CSR5 sparse matrix–vector multiplication changes with thread count on two Windows PCs.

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

| Property | Personal laptop | Second Windows PC |
|---|---|---|
| CPU | Intel Core i7-1160G7 | AMD Ryzen 7 PRO 7840U (3.30 GHz base) |
| Physical cores | 4 | 8 |
| Logical processors | 8 | 16 |
| RAM | 15.73 GiB visible to Windows | 64 GB installed (59.7 GB usable) |
| OS | Windows 11 Pro, build 26300.10075 | Windows 11 26H2, build 26300.10075 |

The Windows benchmark executable uses GCC 15.2.0 (MSYS2 MinGW-w64), C99, optimization level `-O2`, and POSIX threads. The parallel routine is from the team's merge at `5b612e3`.

## Method

Load each Matrix Market file once, convert COO data to CSR5, and use the same input vector for every version. The driver checks each output row against a direct COO calculation before and after timing. It records rows exceeding an absolute difference of 1e-7 separately. The failure threshold also allows for the rounding error from regrouping sums, using the number of terms and the sum of absolute products in each row. The timed interval includes SpMV calls and output initialization. File loading, CSR5 conversion, and correctness checks occur outside the timed interval.

Each machine ran one sequential configuration and five parallel configurations (1, 2, 4, 8, and 16 threads) per matrix. Each of the three trials per configuration used one warm-up call and 50 timed calls. Speedup is the median sequential time divided by the median parallel time for that thread count.

## Results

Each computer completed all 180 trials. The laptop peaked at 2.01x on SiO at four threads, while the second PC peaked at 1.79x on bbmat at 16 threads. The parallel implementation beat the sequential baseline in 13 of 50 configurations on the laptop and 14 of 50 on the second PC.

All tested results met the roundoff-aware check. On both computers LF10000 exceeded the strict 1e-7 absolute threshold, with a maximum absolute difference of 0.015625.

[Final report and charts](report.pdf) · [Raw and summarized measurements](measurements/)

## Discussion

Workers take turns owning whole CSR5 tiles and each writes to a private output vector. After joining the workers, the caller adds the private vectors together. A row can span multiple tiles, and the final reduction combines the contributions from all workers that processed that row. The parallel timing includes allocation, thread creation, joins, and the reduction.

On each computer, 11 of 15 large-matrix configurations were faster in parallel. None of the small-matrix configurations were faster in parallel. At 16 threads, SiO and bbmat beat the sequential baseline on both computers.
