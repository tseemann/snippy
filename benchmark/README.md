# Snippy v5 Multi-Caller Mini-Genome Benchmark

Reproducible benchmark comparing variant calling accuracy (**TP, FP, FN, Precision, Recall, F1**) and runtime across 6 bacterial variant calling pipelines:

1. **`snippy5`** — Latest Snippy `5.8.1` (`../bin/snippy`, FreeBayes + `delly` large-indel/SV calling)
2. **`snippy4`** — Legacy Snippy `4.6.0` (isolated conda env `snippy4`)
3. **`nasp`** — Northern Arizona SNP Pipeline `1.2.0` (`BWA-mem` + `VarScan` + `nucmer` duplicate masking, isolated conda env `nasp`)
4. **`cfsan`** — CFSAN SNP Pipeline `2.2.1` (`Bowtie2` + `samtools mpileup` + `VarScan mpileup2snp`, isolated conda env `cfsan`)
5. **`snvphyl`** — SNVPhyl (`SMALT` + `FreeBayes` & `bcftools` consensus + `MUMmer` repeat masking, isolated conda env `snvphyl`)
6. **`bcftools`** — Vanilla `bwa mem` + `samtools markdup` + `bcftools mpileup | bcftools call --ploidy 1 -mv` (`QUAL>=30 && FMT/DP>=10`)

## Mini-Genome Suite

`make_minigenomes.py` generates 4 deterministic synthetic microbial mini-genomes from `--seed`:

| Mini-genome | Composition | Size |
|---|---|---|
| `gc35_low` | 35% GC chromosome + 33% GC plasmid | 200 kb + 20 kb |
| `gc50_mid` | 50% GC chromosome + 48% GC plasmid | 200 kb + 20 kb |
| `gc65_high` | 65% GC chromosome + 63% GC plasmid | 200 kb + 20 kb |
| `gc50_repeats` | 50% GC chromosome with 5× 1.2 kb IS-like repeats + homopolymers | 200 kb |

Known variants are injected at a single rate (`--snp-rate 0.002`, `--indel-rate 0.0002`), with indels evenly distributed across 4 size classes (`1–5 bp`, `6–20 bp`, `30–100 bp`, `101–250 bp`, half deletions and half insertions). Reads are simulated with `art_illumina -ss HSXt` (`2×150 bp` PE, `50×` nominal peak coverage, seeded from `--seed`; ART's `NS50` built-in profile caps at 75 bp) followed by deterministic **Nextera XT-style GC-bias read-pair thinning**: each read pair is retained with probability `exp(-0.5 * ((gc - 0.50) / 0.11)^2)` based on pair GC fraction, reducing effective depth to ~20–21× on `gc35_low` and `gc65_high` (with local low-coverage dips) versus ~48× on `gc50_mid` and `gc50_repeats`. Calls are evaluated against ground-truth VCFs using `rtg vcfeval --squash-ploidy`.

## Reproducing with Any Seed

```sh
# 1. Create isolated envs for snippy4, nasp, cfsan, and snvphyl (one-time)
make -C benchmark envs

# 2. Run with default seed (42)
make -C benchmark all SEED=42 CPUS=4

# 3. Reproduce with a different seed
make -C benchmark all SEED=123 CPUS=4
```

Outputs are written to `benchmark/results/benchmark_seed<SEED>.tsv` and `benchmark/results/summary_seed<SEED>.md`.

## Results (`SEED=42`, 50× peak 2×150 bp HSXt, Nextera XT GC bias σ=0.11)

### Aggregate Across All 4 Mini-Genomes (1,892 truth variants: 1,720 SNPs, 86 small indels, 86 large indels)

| Caller | Category | TP | FP | FN | Precision | Recall | F1 | Total Time (s) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `snippy5` | all | 1853 | 0 | 39 | 1.0000 | 0.9794 | **0.9896** | 18.1 |
| `snippy4` | all | 1752 | 0 | 140 | 1.0000 | 0.9260 | **0.9616** | 20.4 |
| `nasp` | all | 1731 | 0 | 161 | 1.0000 | 0.9149 | **0.9556** | 108.9 |
| `cfsan` | all | 1700 | 0 | 192 | 1.0000 | 0.8985 | **0.9465** | 99.1 |
| `snvphyl` | all | 1653 | 2 | 239 | 0.9988 | 0.8737 | **0.9321** | 24.9 |
| `bcftools` | all | 1795 | 0 | 97 | 1.0000 | 0.9487 | **0.9737** | 12.2 |
| `snippy5` | snp | 1711 | 0 | 9 | 1.0000 | 0.9948 | **0.9974** | - |
| `snippy4` | snp | 1678 | 0 | 42 | 1.0000 | 0.9756 | **0.9876** | - |
| `nasp` | snp | 1686 | 0 | 34 | 1.0000 | 0.9802 | **0.9900** | - |
| `cfsan` | snp | 1700 | 0 | 20 | 1.0000 | 0.9884 | **0.9942** | - |
| `snvphyl` | snp | 1653 | 2 | 67 | 0.9988 | 0.9610 | **0.9796** | - |
| `bcftools` | snp | 1691 | 0 | 29 | 1.0000 | 0.9831 | **0.9915** | - |
| `snippy5` | small_indel | 84 | 0 | 2 | 1.0000 | 0.9767 | **0.9882** | - |
| `snippy4` | small_indel | 72 | 0 | 14 | 1.0000 | 0.8372 | **0.9114** | - |
| `nasp` | small_indel | 45 | 0 | 41 | 1.0000 | 0.5233 | **0.6870** | - |
| `cfsan` | small_indel | 0 | 0 | 86 | 1.0000 | 0.0000 | **0.0000** | - |
| `snvphyl` | small_indel | 0 | 0 | 86 | 1.0000 | 0.0000 | **0.0000** | - |
| `bcftools` | small_indel | 85 | 0 | 1 | 1.0000 | 0.9884 | **0.9942** | - |
| `snippy5` | large_indel | 58 | 0 | 28 | 1.0000 | 0.6744 | **0.8056** | - |
| `snippy4` | large_indel | 2 | 0 | 84 | 1.0000 | 0.0233 | **0.0455** | - |
| `nasp` | large_indel | 0 | 0 | 86 | 1.0000 | 0.0000 | **0.0000** | - |
| `cfsan` | large_indel | 0 | 0 | 86 | 1.0000 | 0.0000 | **0.0000** | - |
| `snvphyl` | large_indel | 0 | 0 | 86 | 1.0000 | 0.0000 | **0.0000** | - |
| `bcftools` | large_indel | 19 | 0 | 67 | 1.0000 | 0.2209 | **0.3619** | - |

### Per-Genome All-Variant F1 (showing Nextera XT GC depth drop)

| Genome | Eff. Depth | `snippy5` | `snippy4` | `nasp` | `cfsan` | `snvphyl` | `bcftools` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `gc35_low` | 20.3× | **0.9896** | 0.9478 | 0.9455 | 0.9421 | 0.9150 | 0.9636 |
| `gc50_mid` | 48.3× | **0.9938** | 0.9778 | 0.9647 | 0.9524 | 0.9524 | 0.9821 |
| `gc50_repeats` | 48.3× | **0.9838** | 0.9659 | 0.9623 | 0.9486 | 0.9348 | 0.9815 |
| `gc65_high` | 20.9× | **0.9906** | 0.9546 | 0.9501 | 0.9432 | 0.9256 | 0.9680 |

### Key Findings

- **Overall:** **`snippy5` (`5.8.1`) ranks #1 overall (F1 = 0.9896, 0 FP)** and **#1 on every single mini-genome** (`gc35_low` 0.9896, `gc50_mid` 0.9938, `gc50_repeats` 0.9838, `gc65_high` 0.9906).
- **SNPs (1,720 total):** **`snippy5` ranks #1 of all 6 callers (F1 = 0.9974, 0 FP, 9 FN)** — the only 9 missed SNPs are inside the 5× 1.2 kb duplicated repeats in `gc50_repeats` (MAPQ=0).
- **Small indels (1–20 bp, 86 total):** `bcftools` (`0.9942`) and `snippy5` (`0.9882`, 84/86, 0 FP) lead; `snippy4` gets `0.9114`, `nasp` `0.6870`, and `cfsan` / `snvphyl` are SNP-only (`0.0000`).
- **Large indels (30–250 bp, 86 total):** **`snippy5` (`delly`) achieves 1.0000 precision (0 FP) and F1 = 0.8056** (58/86 recalled) — more than 2.2× `bcftools` (`0.3619`) and 17× `snippy4` (`0.0455`), while `nasp`, `cfsan`, and `snvphyl` detect 0/86.
- **Runtime (4 mini-genomes total):** `bcftools` (12.2 s) < `snippy5` (**18.1 s**, faster than `snippy4`!) < `snippy4` (20.4 s) < `snvphyl` (24.9 s) << `cfsan` (99.1 s) < `nasp` (108.9 s).
