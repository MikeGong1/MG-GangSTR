# MG-GangSTR

Single-core comparison with GangSTR 2.5.0.

| Workload | Speedup | Peak RSS vs. baseline |
| --- | ---: | ---: |
| Four regional inputs | 10.09× | 20.9% higher |
| Synthetic CRAM, 512 loci | 39.92× | 10.3% lower |

Complete VCFs and the associated statistics matched.

## Quick start

Download the Linux x86-64 archive and its SHA-256 file from [v1.0.0](https://github.com/MikeGong1/MG-GangSTR/releases/tag/v1.0.0). Run these commands in the download directory, replacing the example inputs with your own.

```bash
sha256sum -c MG-GangSTR-v1.0.0-linux-x86_64.tar.gz.sha256
tar -xzf MG-GangSTR-v1.0.0-linux-x86_64.tar.gz
export PATH="$PWD/MG-GangSTR-v1.0.0-linux-x86_64/bin:$PATH"
GangSTR --bam input.bam --ref ref.fa --regions regions.bed --out calls
```

Use indexed reads, an indexed FASTA and a GangSTR region table. [Upstream documentation](https://github.com/gymreklab/GangSTR).

## Citation and license

Cite [MikeGong1, MG-GangSTR v1.0.0](https://github.com/MikeGong1/MG-GangSTR/releases/tag/v1.0.0) and the original research listed in [CITATION.cff](CITATION.cff).

[MIT + NO CLAUDE (MITNC-1.0)](LICENSE-MG.txt) covers the independent MG documentation and benchmark commentary. Program code remains under [GPL v2](LICENSE).
