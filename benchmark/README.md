# Snippy v5 Multi-Caller Mini-Genome Benchmark

Reproducible benchmark comparing variant calling accuracy (**TP, FP, FN, Precision, Recall, F1**) across 6 bacterial variant calling pipelines, 6 diverse mini-genomes, and 5 Illumina sequencing platforms:

1. **`snippy5`** — Latest Snippy `5.9.1` (`../bin/snippy`, `fastp` trimming ON by default + FreeBayes + `delly` large-indel/SV calling)
2. **`snippy4`** — Legacy Snippy `4.6.0` (isolated conda env `snippy4`)
3. **`nasp`** — Northern Arizona SNP Pipeline `1.2.0` (`BWA-mem` + `VarScan` + `nucmer` duplicate masking, isolated conda env `nasp`)
4. **`cfsan`** — CFSAN SNP Pipeline `2.2.1` (`Bowtie2` + `samtools mpileup` + `VarScan mpileup2snp`, isolated conda env `cfsan`)
5. **`snvphyl`** — SNVPhyl (`SMALT` + `FreeBayes` & `bcftools` consensus + `MUMmer` repeat masking, isolated conda env `snvphyl`)
6. **`bcftools`** — Vanilla `bwa mem` + `samtools markdup` + `bcftools mpileup | bcftools call --ploidy 1 -mv` (`QUAL>=30 && FMT/DP>=10`)

## Mini-Genome Suite (6 Mini-Genomes, 5,136 Truth Variants)

`make_minigenomes.py` generates 6 deterministic synthetic microbial mini-genomes from `--seed`:

| Mini-genome | Composition | Size |
|---|---|---|
| `gc35_low` | 35% GC chromosome + 33% GC plasmid | 200 kb + 20 kb |
| `gc50_mid` | 50% GC chromosome + 48% GC plasmid | 200 kb + 20 kb |
| `gc65_high` | 65% GC chromosome + 63% GC plasmid | 200 kb + 20 kb |
| `gc50_repeats` | 50% GC chromosome with 5× 1.2 kb IS-like repeats + homopolymers | 200 kb |
| `gc50_complex` | 50% GC chromosome with 20 planted 3–6 bp STR loci (14 expansions, 6 contractions), 10 MNPs, and 10 unequal-length complex delins | 200 kb |
| `gc50_draft` | 7-contig 50% GC draft assembly (`220, 100, 50, 20, 10, 5, 1 kb`) with two 1 kb inter-contig repeat families shared across contigs and 3× variant density across SNPs, multi-size indels, STRs, MNPs, and complex delins | 406 kb (7 contigs) |

Known variants are injected at a single rate (`--snp-rate 0.002`, `--indel-rate 0.0002`), with indels evenly distributed across 4 size classes (`1–5 bp`, `6–20 bp`, `30–100 bp`, `101–250 bp`, half deletions and half insertions).

## Sequencing Datasets (50× Peak + Nextera XT GC Bias σ=0.11)

Reads are simulated with `art_illumina` across 5 Illumina platforms, followed by deterministic **Nextera XT-style GC-bias thinning** (`P(keep) = exp(-0.5 * ((gc - 0.50) / 0.11)^2)`), reducing effective depth to ~20–23× on `gc35_low` and `gc65_high` versus ~42–48× on 50% GC genomes:

1. **`NS50_150PE`** — NextSeq 500 v2 `2×150 bp` PE (`profiles/NS50_150_R1/R2.txt`, 350 bp insert)
2. **`MSv3_250PE`** — MiSeq v3 `2×250 bp` PE overlapping (`-ss MSv3`, 350 bp insert → 150 bp overlap + noisy 3' ends)
3. **`HS20_100PE`** — HiSeq 2000 `2×100 bp` PE (`-ss HS20`, 300 bp insert)
4. **`GA2_75PE`** — GenomeAnalyzer II `2×75 bp` PE (`-ss GA2`, 250 bp insert, noisy legacy Illumina)
5. **`MinS_50SE`** — MiniSeq `1×50 bp` SE (`-ss MinS`, single-end)

Calls are evaluated against ground-truth VCFs using `rtg vcfeval --squash-ploidy`.

## Reproducing with Any Seed

```sh
# 1. Create isolated envs in benchmark/envs/ (one-time; skips any env that already exists)
make -C benchmark envs

# 2. Run all 5 datasets with default seed (42)
make -C benchmark all SEED=42 CPUS=4

# 3. Run in parallel on multi-core servers (total cores ≈ JOBS × CPUS)
#    e.g. on a 128-core server (150 caller jobs run in a flat pool, slowest callers first):
make -C benchmark all SEED=42 JOBS=32 CPUS=4

# 4. Reproduce with a different seed
make -C benchmark all SEED=123 JOBS=8 CPUS=2
```

Use `JOBS` (`--jobs`) to run multiple `(dataset, genome, caller)` jobs concurrently and `CPUS` (`--cpus`) to set threads per caller job (aim for `JOBS × CPUS ≤ available cores`, e.g. `JOBS=32 CPUS=4` or `JOBS=64 CPUS=2` on 128 cores; `make -j` is not needed since `run_benchmark.py` manages the thread pool internally across all 30 read-simulation jobs and 180 caller/evaluation jobs).

Outputs are written to `benchmark/results/benchmark_seed<SEED>.tsv` and `benchmark/results/summary_seed<SEED>.md`. Completed runs are cached per `(dataset, genome, caller)` (pass `--force` to recompute).

---

## Results (`SEED=42`, 6 mini-genomes, 5,136 truth variants)

All tables are sorted by **best performing at top** (highest All F1), with the **best value in each column <u>underlined and bold</u>**.

### Cross-Platform Overview — All-Variant F1 (sorted by Mean F1)

| Caller | Mean F1 | `NS50_150PE` | `MSv3_250PE` | `HS20_100PE` | `GA2_75PE` | `MinS_50SE` | Total FPs |
|---|---:|---:|---:|---:|---:|---:|---:|
| `snippy5` | <u>**0.9698**</u> | <u>**0.9871**</u> | <u>**0.9872**</u> | <u>**0.9786**</u> | 0.9595 | 0.9368 | 2 |
| `bcftools` | 0.9616 | 0.9758 | 0.9632 | 0.9678 | <u>**0.9617**</u> | <u>**0.9396**</u> | 95 |
| `snippy4` | 0.9491 | 0.9705 | 0.9526 | 0.9611 | 0.9381 | 0.9230 | <u>**1**</u> |
| `nasp` | 0.9329 | 0.9488 | 0.9277 | 0.9384 | 0.9266 | 0.9231 | 159 |
| `cfsan` | 0.9288 | 0.9359 | 0.9263 | 0.9338 | 0.9266 | 0.9215 | 97 |
| `snvphyl` | 0.8559 | 0.9240 | 0.9153 | 0.9193 | 0.6109 | 0.9098 | 161 |

---

### 1. `NS50_150PE` — NextSeq 500 2×150 bp PE

| Caller | All F1 | All TP | All FP | All FN | SNP F1 | Small Indel F1 | Large Indel F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `snippy5` | <u>**0.9871**</u> | <u>**5005**</u> | <u>**0**</u> | <u>**131**</u> | <u>**0.9901**</u> | <u>**0.9909**</u> | <u>**0.7979**</u> |
| `bcftools` | 0.9758 | 4898 | 5 | 238 | 0.9780 | 0.9007 | 0.3071 |
| `snippy4` | 0.9705 | 4842 | <u>**0**</u> | 294 | 0.9863 | 0.9817 | 0.2063 |
| `nasp` | 0.9488 | 4661 | 28 | 475 | 0.9743 | 0.5558 | 0.0088 |
| `cfsan` | 0.9359 | 4531 | 16 | 605 | 0.9790 | 0.0000 | 0.0000 |
| `snvphyl` | 0.9240 | 4447 | 43 | 689 | 0.9716 | 0.0000 | 0.0000 |

Per-genome All-Variant F1 (`NS50_150PE`):

| Caller | `gc35_low` (20.2x) | `gc50_complex` (48.3x) | `gc50_draft` (48.3x) | `gc50_mid` (48.3x) | `gc50_repeats` (48.3x) | `gc65_high` (21.1x) |
|---|---:|---:|---:|---:|---:|---:|
| `snippy5` | <u>**0.9927**</u> | <u>**0.9905**</u> | <u>**0.9840**</u> | <u>**0.9938**</u> | <u>**0.9838**</u> | <u>**0.9917**</u> |
| `bcftools` | 0.9569 | 0.9841 | 0.9773 | 0.9832 | 0.9815 | 0.9647 |
| `snippy4` | 0.9512 | 0.9841 | 0.9717 | 0.9800 | 0.9708 | 0.9591 |
| `nasp` | 0.9421 | 0.9370 | 0.9470 | 0.9636 | 0.9635 | 0.9501 |
| `cfsan` | 0.9363 | 0.9165 | 0.9325 | 0.9524 | 0.9486 | 0.9455 |
| `snvphyl` | 0.9052 | 0.9091 | 0.9250 | 0.9524 | 0.9348 | 0.9124 |

---

### 2. `MSv3_250PE` — MiSeq v3 2×250 bp PE (overlapping, noisy 3' ends)

| Caller | All F1 | All TP | All FP | All FN | SNP F1 | Small Indel F1 | Large Indel F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `snippy5` | <u>**0.9872**</u> | <u>**5006**</u> | <u>**0**</u> | <u>**130**</u> | <u>**0.9879**</u> | <u>**0.9665**</u> | <u>**0.8976**</u> |
| `bcftools` | 0.9632 | 4791 | 21 | 345 | 0.9632 | 0.8955 | 0.5419 |
| `snippy4` | 0.9526 | 4671 | <u>**0**</u> | 465 | 0.9720 | 0.9225 | 0.0928 |
| `nasp` | 0.9277 | 4465 | 25 | 671 | 0.9541 | 0.4929 | 0.0088 |
| `cfsan` | 0.9263 | 4448 | 20 | 688 | 0.9692 | 0.0000 | 0.0000 |
| `snvphyl` | 0.9153 | 4365 | 37 | 771 | 0.9629 | 0.0000 | 0.0000 |

Per-genome All-Variant F1 (`MSv3_250PE`):

| Caller | `gc35_low` (20.8x) | `gc50_complex` (48.4x) | `gc50_draft` (48.3x) | `gc50_mid` (48.4x) | `gc50_repeats` (48.5x) | `gc65_high` (21.7x) |
|---|---:|---:|---:|---:|---:|---:|
| `snippy5` | <u>**0.9778**</u> | <u>**0.9969**</u> | <u>**0.9849**</u> | <u>**0.9969**</u> | <u>**0.9931**</u> | <u>**0.9843**</u> |
| `bcftools` | 0.8757 | 0.9763 | 0.9789 | 0.9864 | 0.9873 | 0.8886 |
| `snippy4` | 0.8598 | 0.9798 | 0.9648 | 0.9767 | 0.9696 | 0.8962 |
| `nasp` | 0.8181 | 0.9391 | 0.9470 | 0.9603 | 0.9623 | 0.8295 |
| `cfsan` | 0.8757 | 0.9155 | 0.9332 | 0.9524 | 0.9500 | 0.8962 |
| `snvphyl` | 0.8462 | 0.9091 | 0.9257 | 0.9524 | 0.9348 | 0.8678 |

---

### 3. `HS20_100PE` — HiSeq 2000 2×100 bp PE

| Caller | All F1 | All TP | All FP | All FN | SNP F1 | Small Indel F1 | Large Indel F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `snippy5` | <u>**0.9786**</u> | <u>**4921**</u> | <u>**0**</u> | <u>**215**</u> | <u>**0.9892**</u> | <u>**0.9308**</u> | <u>**0.6344**</u> |
| `bcftools` | 0.9678 | 4837 | 23 | 299 | 0.9777 | 0.8968 | 0.1008 |
| `snippy4` | 0.9611 | 4751 | <u>**0**</u> | 385 | 0.9839 | 0.8924 | 0.0088 |
| `nasp` | 0.9384 | 4578 | 43 | 558 | 0.9718 | 0.3789 | 0.0000 |
| `cfsan` | 0.9338 | 4520 | 25 | 616 | 0.9772 | 0.0000 | 0.0000 |
| `snvphyl` | 0.9193 | 4404 | 41 | 732 | 0.9670 | 0.0000 | 0.0000 |

Per-genome All-Variant F1 (`HS20_100PE`):

| Caller | `gc35_low` (20.8x) | `gc50_complex` (47.6x) | `gc50_draft` (47.5x) | `gc50_mid` (47.6x) | `gc50_repeats` (47.5x) | `gc65_high` (21.5x) |
|---|---:|---:|---:|---:|---:|---:|
| `snippy5` | <u>**0.9853**</u> | <u>**0.9798**</u> | <u>**0.9761**</u> | <u>**0.9874**</u> | 0.9732 | <u>**0.9811**</u> |
| `bcftools` | 0.9535 | 0.9687 | 0.9701 | 0.9767 | <u>**0.9791**</u> | 0.9490 |
| `snippy4` | 0.9386 | 0.9700 | 0.9654 | 0.9746 | 0.9586 | 0.9374 |
| `nasp` | 0.9327 | 0.9247 | 0.9373 | 0.9569 | 0.9536 | 0.9327 |
| `cfsan` | 0.9374 | 0.9165 | 0.9301 | 0.9524 | 0.9448 | 0.9398 |
| `snvphyl` | 0.8874 | 0.9091 | 0.9252 | 0.9524 | 0.9348 | 0.8770 |

---

### 4. `GA2_75PE` — GenomeAnalyzer II 2×75 bp PE (noisy)

| Caller | All F1 | All TP | All FP | All FN | SNP F1 | Small Indel F1 | Large Indel F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `bcftools` | <u>**0.9617**</u> | <u>**4786**</u> | 31 | <u>**350**</u> | 0.9792 | <u>**0.8736**</u> | 0.0000 |
| `snippy5` | 0.9595 | 4737 | <u>**1**</u> | 399 | <u>**0.9872**</u> | 0.6404 | <u>**0.3682**</u> |
| `snippy4` | 0.9381 | 4538 | <u>**1**</u> | 598 | 0.9739 | 0.5383 | 0.0000 |
| `cfsan` | 0.9266 | 4452 | 21 | 684 | 0.9696 | 0.0000 | 0.0000 |
| `nasp` | 0.9266 | 4468 | 40 | 668 | 0.9654 | 0.1945 | 0.0000 |
| `snvphyl` | 0.6109 | 2259 | <u>**1**</u> | 2877 | 0.6629 | 0.0000 | 0.0000 |

Per-genome All-Variant F1 (`GA2_75PE`):

| Caller | `gc35_low` (22.3x) | `gc50_complex` (46.9x) | `gc50_draft` (46.8x) | `gc50_mid` (46.9x) | `gc50_repeats` (46.8x) | `gc65_high` (23.3x) |
|---|---:|---:|---:|---:|---:|---:|
| `bcftools` | 0.9468 | 0.9513 | <u>**0.9620**</u> | <u>**0.9746**</u> | <u>**0.9756**</u> | <u>**0.9603**</u> |
| `snippy5` | <u>**0.9535**</u> | <u>**0.9555**</u> | 0.9599 | 0.9680 | 0.9598 | 0.9580 |
| `snippy4` | 0.8705 | 0.9485 | 0.9499 | 0.9647 | 0.9486 | 0.8835 |
| `cfsan` | 0.8975 | 0.9136 | 0.9307 | 0.9524 | 0.9399 | 0.9062 |
| `nasp` | 0.8874 | 0.9163 | 0.9318 | 0.9546 | 0.9436 | 0.9012 |
| `snvphyl` | 0.1240 | 0.6921 | 0.6908 | 0.6937 | 0.6826 | 0.1131 |

---

### 5. `MinS_50SE` — MiniSeq 1×50 bp SE

| Caller | All F1 | All TP | All FP | All FN | SNP F1 | Small Indel F1 | Large Indel F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `bcftools` | <u>**0.9396**</u> | <u>**4564**</u> | 15 | <u>**572**</u> | 0.9658 | <u>**0.7165**</u> | 0.0000 |
| `snippy5` | 0.9368 | 4526 | 1 | 610 | <u>**0.9869**</u> | 0.3812 | 0.0000 |
| `nasp` | 0.9231 | 4422 | 23 | 714 | 0.9632 | 0.1761 | 0.0000 |
| `snippy4` | 0.9230 | 4402 | <u>**0**</u> | 734 | 0.9732 | 0.3669 | 0.0000 |
| `cfsan` | 0.9215 | 4401 | 15 | 735 | 0.9644 | 0.0000 | 0.0000 |
| `snvphyl` | 0.9098 | 4319 | 39 | 817 | 0.9574 | 0.0000 | 0.0000 |

Per-genome All-Variant F1 (`MinS_50SE`):

| Caller | `gc35_low` (21.4x) | `gc50_complex` (42.0x) | `gc50_draft` (41.9x) | `gc50_mid` (41.9x) | `gc50_repeats` (42.1x) | `gc65_high` (22.0x) |
|---|---:|---:|---:|---:|---:|---:|
| `bcftools` | 0.8835 | <u>**0.9380**</u> | <u>**0.9502**</u> | <u>**0.9680**</u> | <u>**0.9573**</u> | 0.8848 |
| `snippy5` | <u>**0.9304**</u> | 0.9189 | 0.9347 | 0.9591 | 0.9448 | <u>**0.9421**</u> |
| `nasp` | 0.8731 | 0.9162 | 0.9328 | 0.9547 | 0.9398 | 0.8721 |
| `snippy4` | 0.8544 | 0.9189 | 0.9347 | 0.9591 | 0.9436 | 0.8652 |
| `cfsan` | 0.8705 | 0.9165 | 0.9300 | 0.9524 | 0.9372 | 0.8783 |
| `snvphyl` | 0.8238 | 0.9091 | 0.9249 | 0.9514 | 0.9348 | 0.8309 |
