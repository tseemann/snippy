# Snippy Benchmarking Harness

Self-contained benchmark suite to evaluate Snippy's `--mincov` and `--minfrac` thresholds, candidate auto-selection formulas, and `bcftools call` baseline across simulated bacterial genomes.

## Setup

Create and activate the benchmark conda environment:

```bash
conda env create -n snippy-bench -f environment.yml
conda activate snippy-bench
```

## Quick Smoke Test

Run a fast sweep on Snippy's bundled `../test/example.fna`:

```bash
make smoke CPUS=4
```

## Full Benchmark

1. Place one or more complete reference genome FASTAs in `benchmark/refs/*.fa` (e.g. spanning low/mid/high GC% and plasmid-bearing genomes).
2. Run the full depth × noise sweep:

```bash
make all CPUS=8
```

### Customizable `make` Variables

| Variable | Default | Description |
|---|---|---|
| `CPUS` | `4` | CPU cores for Snippy and `bwa`/`samtools` |
| `ART_MODEL` | `HS25` | `art_illumina` sequencing system profile (e.g. `HS25`, `MSv3`) |
| `READ_LEN` | `150` | Simulated paired-end read length |
| `SNP_RATE` | `0.002` | Simulated SNP density (0.2%) |
| `INDEL_RATE` | `0.0002` | Simulated small indel density (0.02%) |
| `LARGE_DELS` | `3` | Number of 2 kb deletions on largest contig (tests low-`mincov` mismapping FPs) |
| `DEPTHS` | `15 30 50 100 200` | Simulated coverage levels |
| `NOISES` | `clean noisy` | `clean` (`-qs 0`) and `noisy` (`-qs -10` quality shift) |
| `MINCOVS` | `4,6,8,10,15,20` | `--mincov` values to sweep |
| `MINFRACS` | `0,0.80,0.85,0.90,0.95` | `--minfrac` values to sweep |

## Output

All results are written to `results/summary.tsv`, including:
- `all_tp`, `all_fp`, `all_fn`, `all_prec`, `all_rec`, `all_f1` (via `rtg vcfeval --squash-ploidy`, or `bcftools isec` if `rtg` is absent)
- Separate `snp_*` and `indel_*` TP/FP/FN/F1 breakdowns
- `med_depth` and `est_err` (chromosomal median depth and consensus-based error rate estimated from `snps.bam`)
- `pct_masked` (% of genome masked as `-`, `N`, or `n` in `snps.aligned.fa`)
- `runtime_s` (wall-clock runtime for Snippy vs. `bwa mem + samtools + bcftools call`)
- Auto-selected threshold rows (`snippy_auto10` and `snippy_auto15`) alongside the full grid
