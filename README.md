# MGGangSTR

Short tandem repeat genotyping based on GangSTR 2.5.0. Accelerates read pairing, alignment and likelihood calculations on CPUs.

This repository builds on [gymreklab/GangSTR](https://github.com/gymreklab/GangSTR). See the [baseline documentation](https://github.com/MikeGong1/MGGangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/README.md) and the [MG source revision](https://github.com/MikeGong1/MGGangSTR/tree/c6af074069dd38d722267ee5e6ea0d31def5d944) for the two code snapshots.

## What changed

- [src/read_extractor.cpp](src/read_extractor.cpp) — Locates read pairs by name and restores the required traversal order for rescue and evidence collection.
- [src/cpu_kernels.cpp](src/cpu_kernels.cpp) — Dispatches CPU-specific routines for sequence decoding and likelihood calculations. The build disables floating-point contraction and fast math for these computations.
- [src/vcf_writer.cpp](src/vcf_writer.cpp) — Checks write, flush and close failures so a truncated result can be distinguished from a completed call set.

## Performance and memory

GangSTR 2.5.0 versus an optimized build, one logical CPU. The first row reports the median of eight runs across four inputs with 4,096 catalog entries each, two opposite-order pairs per input on Xeon Platinum 8358. The second uses four pairs on Xeon Gold 6330. The measured real-input build included tuned allocation and decompression libraries. Output checks ran outside the timing window. The later writer error checks were added after this comparison.

These measurements come from development builds. Unless specified otherwise, elapsed time and peak RSS are medians across runs. A fresh build can differ with the compiler, linked libraries and input. Times are wall-clock seconds. Speedup is baseline time divided by MG time. Peak RSS is in MiB. Negative RSS changes indicate savings.

| Workload | Baseline (s) | MG (s) | Speedup | Baseline RSS | MG RSS | RSS change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Four regional inputs | 120.49 | 11.945 | 10.09× | 40.16 | 48.55 | +20.9% |
| Synthetic CRAM, 512 loci | 42.232 | 1.058 | 39.92× | 15.31 | 13.74 | -10.3% |

## Result agreement and limits

Complete VCF content matched, including headers. Sample statistics, insert-size tables and the read-information and bootstrap outputs requested in the corresponding runs also matched. The regional workload used more peak memory despite its shorter runtime. The synthetic test has a different locus density.

## Quick start

Run these commands in an environment with the [upstream prerequisites](https://github.com/MikeGong1/MGGangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/README.md). Replace example paths with your own.

```bash
git clone --branch mg-optimized https://github.com/MikeGong1/MGGangSTR.git
cd MGGangSTR
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target GangSTR
build/GangSTR --help
```

[Build and usage notes](MG.md) · [Source changes](https://github.com/MikeGong1/MGGangSTR/compare/e368b9f4dbf7ab7585036a5ff2e68480d0623c80...c6af074069dd38d722267ee5e6ea0d31def5d944)

## License

The program and its derivative code remain under the [GNU GPL v2](LICENSE). The separate MITNC terms cover only the independently written MG documentation and benchmark commentary. They impose no additional condition on the GPL program. See [MIT + NO CLAUDE (MITNC-1.0)](LICENSE-MG.txt) for the exclusion and its scope.

## Citation

Please cite the original method and identify the software revision used in your analysis. For this MG source snapshot, cite [MikeGong1, MGGangSTR (2026), c6af074069dd](https://github.com/MikeGong1/MGGangSTR/tree/c6af074069dd38d722267ee5e6ea0d31def5d944). [CITATION.cff](CITATION.cff) contains the software citation.

- [Mousavi et al. Profiling the genome-wide landscape of tandem repeat expansions. Nucleic Acids Research, 2019](https://doi.org/10.1093/nar/gkz501)
