# Snippy v5 Multi-Caller Mini-Genome Benchmark

Reproducible benchmark comparing variant calling accuracy (**TP, FP, FN, Precision, Recall, F1**) across 6 bacterial variant calling pipelines, 5 diverse mini-genomes, and 5 Illumina sequencing platforms:

1. **`snippy5`** — Latest Snippy `5.8.1` (`../bin/snippy`, FreeBayes + `delly` large-indel/SV calling)
2. **`snippy4`** — Legacy Snippy `4.6.0` (isolated conda env `snippy4`)
3. **`nasp`** — Northern Arizona SNP Pipeline `1.2.0` (`BWA-mem` + `VarScan` + `nucmer` duplicate masking, isolated conda env `nasp`)
4. **`cfsan`** — CFSAN SNP Pipeline `2.2.1` (`Bowtie2` + `samtools mpileup` + `VarScan mpileup2snp`, isolated conda env `cfsan`)
5. **`snvphyl`** — SNVPhyl (`SMALT` + `FreeBayes` & `bcftools` consensus + `MUMmer` repeat masking, isolated conda env `snvphyl`)
6. **`bcftools`** — Vanilla `bwa mem` + `samtools markdup` + `bcftools mpileup | bcftools call --ploidy 1 -mv` (`QUAL>=30 && FMT/DP>=10`)

## Mini-Genome Suite (6 Mini-Genomes)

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

Use `JOBS` (`--jobs`) to run multiple `(dataset, genome, caller)` jobs concurrently and `CPUS` (`--cpus`) to set threads per caller job (aim for `JOBS × CPUS ≤ available cores`, e.g. `JOBS=32 CPUS=4` or `JOBS=64 CPUS=2` on 128 cores; `make -j` is not needed since `run_benchmark.py` manages the thread pool internally across all 25 read-simulation jobs and 150 caller/evaluation jobs).

Outputs are written to `benchmark/results/benchmark_seed<SEED>.tsv` and `benchmark/results/summary_seed<SEED>.md`. Completed runs are cached per `(dataset, genome, caller)` (pass `--force` to recompute).

---

## Results (`SEED=42`, 5 mini-genomes, 2,372 truth variants)

All tables are sorted by **best performing at top** (highest All F1), with the **best value in each column <u>underlined and bold</u>**.

### Cross-Platform Overview — All-Variant F1 (sorted by Mean F1)

| Caller | Mean F1 | `NS50_150PE` | `MSv3_250PE` | `HS20_100PE` | `GA2_75PE` | `MinS_50SE` | Total FPs |
|---|---:|---:|---:|---:|---:|---:|---:|
| `snippy5` | <u>**0.9723**</u> | <u>**0.9906**</u> | <u>**0.9898**</u> | <u>**0.9815**</u> | 0.9601 | <u>**0.9397**</u> | 1 |
| `bcftools` | 0.9544 | 0.9740 | 0.9443 | 0.9652 | <u>**0.9614**</u> | 0.9269 | 32 |
| `snippy4` | 0.9393 | 0.9691 | 0.9380 | 0.9560 | 0.9240 | 0.9092 | <u>**0**</u> |
| `cfsan` | 0.9259 | 0.9398 | 0.9181 | 0.9381 | 0.9219 | 0.9114 | 31 |
| `nasp` | 0.9255 | 0.9510 | 0.9044 | 0.9399 | 0.9206 | 0.9116 | 45 |
| `snvphyl` | 0.8269 | 0.9229 | 0.9029 | 0.9125 | 0.5044 | 0.8917 | 6 |

---

### 1. `NS50_150PE` — NextSeq 500 2×150 bp PE

| Caller | All F1 | All TP | All FP | All FN | SNP F1 | Small Indel F1 | Large Indel F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `snippy5` | <u>**0.9906**</u> | <u>**2328**</u> | <u>**0**</u> | <u>**44**</u> | <u>**0.9953**</u> | <u>**0.9960**</u> | <u>**0.8156**</u> |
| `bcftools` | 0.9740 | 2252 | <u>**0**</u> | 120 | 0.9802 | 0.9389 | 0.3817 |
| `snippy4` | 0.9691 | 2230 | <u>**0**</u> | 142 | 0.9872 | 0.9756 | 0.2333 |
| `nasp` | 0.9510 | 2156 | 6 | 216 | 0.9795 | 0.5907 | 0.0187 |
| `cfsan` | 0.9398 | 2107 | 5 | 265 | 0.9859 | 0.0000 | 0.0000 |
| `snvphyl` | 0.9229 | 2034 | 2 | 338 | 0.9788 | 0.0000 | 0.0000 |

Per-genome All-Variant F1 (`NS50_150PE`):

| Caller | `gc35_low` (20.2x) | `gc50_complex` (48.3x) | `gc50_mid` (48.3x) | `gc50_repeats` (48.3x) | `gc65_high` (21.1x) |
|---|---:|---:|---:|---:|---:|
| `snippy5` | <u>**0.9927**</u> | <u>**0.9905**</u> | <u>**0.9938**</u> | <u>**0.9838**</u> | <u>**0.9917**</u> |
| `bcftools` | 0.9569 | 0.9841 | 0.9832 | 0.9815 | 0.9647 |
| `snippy4` | 0.9512 | 0.9841 | 0.9800 | 0.9708 | 0.9591 |
| `nasp` | 0.9421 | 0.9370 | 0.9636 | 0.9635 | 0.9501 |
| `cfsan` | 0.9363 | 0.9165 | 0.9524 | 0.9486 | 0.9455 |
| `snvphyl` | 0.9052 | 0.9091 | 0.9524 | 0.9348 | 0.9124 |

---

### 2. `MSv3_250PE` — MiSeq v3 2×250 bp PE (overlapping, noisy 3' ends)

| Caller | All F1 | All TP | All FP | All FN | SNP F1 | Small Indel F1 | Large Indel F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `snippy5` | <u>**0.9898**</u> | <u>**2324**</u> | <u>**0**</u> | <u>**48**</u> | <u>**0.9920**</u> | <u>**0.9714**</u> | <u>**0.9128**</u> |
| `bcftools` | 0.9443 | 2128 | 7 | 244 | 0.9477 | 0.9308 | 0.5578 |
| `snippy4` | 0.9380 | 2095 | <u>**0**</u> | 277 | 0.9602 | 0.8947 | 0.1071 |
| `cfsan` | 0.9181 | 2019 | 7 | 353 | 0.9640 | 0.0000 | 0.0000 |
| `nasp` | 0.9044 | 1962 | 5 | 410 | 0.9336 | 0.5137 | 0.0000 |
| `snvphyl` | 0.9029 | 1953 | 1 | 419 | 0.9588 | 0.0000 | 0.0000 |

Per-genome All-Variant F1 (`MSv3_250PE`):

| Caller | `gc35_low` (20.8x) | `gc50_complex` (48.4x) | `gc50_mid` (48.4x) | `gc50_repeats` (48.5x) | `gc65_high` (21.7x) |
|---|---:|---:|---:|---:|---:|
| `snippy5` | <u>**0.9778**</u> | <u>**0.9969**</u> | <u>**0.9969**</u> | <u>**0.9931**</u> | <u>**0.9843**</u> |
| `bcftools` | 0.8757 | 0.9763 | 0.9864 | 0.9873 | 0.8886 |
| `snippy4` | 0.8598 | 0.9798 | 0.9767 | 0.9696 | 0.8962 |
| `cfsan` | 0.8757 | 0.9155 | 0.9524 | 0.9500 | 0.8962 |
| `nasp` | 0.8181 | 0.9391 | 0.9603 | 0.9623 | 0.8295 |
| `snvphyl` | 0.8462 | 0.9091 | 0.9524 | 0.9348 | 0.8678 |

---

### 3. `HS20_100PE` — HiSeq 2000 2×100 bp PE

| Caller | All F1 | All TP | All FP | All FN | SNP F1 | Small Indel F1 | Large Indel F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `snippy5` | <u>**0.9815**</u> | <u>**2286**</u> | <u>**0**</u> | <u>**86**</u> | <u>**0.9943**</u> | 0.9277 | <u>**0.6497**</u> |
| `bcftools` | 0.9652 | 2219 | 7 | 153 | 0.9788 | <u>**0.9308**</u> | 0.1071 |
| `snippy4` | 0.9560 | 2172 | <u>**0**</u> | 200 | 0.9828 | 0.8545 | 0.0000 |
| `nasp` | 0.9399 | 2111 | 9 | 261 | 0.9754 | 0.3855 | 0.0000 |
| `cfsan` | 0.9381 | 2100 | 5 | 272 | 0.9842 | 0.0000 | 0.0000 |
| `snvphyl` | 0.9125 | 1991 | 1 | 381 | 0.9684 | 0.0000 | 0.0000 |

Per-genome All-Variant F1 (`HS20_100PE`):

| Caller | `gc35_low` (20.8x) | `gc50_complex` (47.6x) | `gc50_mid` (47.6x) | `gc50_repeats` (47.5x) | `gc65_high` (21.5x) |
|---|---:|---:|---:|---:|---:|
| `snippy5` | <u>**0.9853**</u> | <u>**0.9798**</u> | <u>**0.9874**</u> | 0.9732 | <u>**0.9811**</u> |
| `bcftools` | 0.9535 | 0.9687 | 0.9767 | <u>**0.9791**</u> | 0.9490 |
| `snippy4` | 0.9386 | 0.9700 | 0.9746 | 0.9586 | 0.9374 |
| `nasp` | 0.9327 | 0.9247 | 0.9569 | 0.9536 | 0.9327 |
| `cfsan` | 0.9374 | 0.9165 | 0.9524 | 0.9448 | 0.9398 |
| `snvphyl` | 0.8874 | 0.9091 | 0.9524 | 0.9348 | 0.8770 |

---

### 4. `GA2_75PE` — GenomeAnalyzer II 2×75 bp PE (noisy)

| Caller | All F1 | All TP | All FP | All FN | SNP F1 | Small Indel F1 | Large Indel F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `bcftools` | <u>**0.9614**</u> | <u>**2207**</u> | 12 | <u>**165**</u> | 0.9823 | <u>**0.8871**</u> | 0.0000 |
| `snippy5` | 0.9601 | 2191 | 1 | 181 | <u>**0.9908**</u> | 0.5922 | <u>**0.3939**</u> |
| `snippy4` | 0.9240 | 2037 | <u>**0**</u> | 335 | 0.9617 | 0.5176 | 0.0000 |
| `cfsan` | 0.9219 | 2036 | 9 | 336 | 0.9678 | 0.0000 | 0.0000 |
| `nasp` | 0.9206 | 2035 | 14 | 337 | 0.9604 | 0.2517 | 0.0000 |
| `snvphyl` | 0.5044 | 800 | <u>**0**</u> | 1572 | 0.5479 | 0.0000 | 0.0000 |

Per-genome All-Variant F1 (`GA2_75PE`):

| Caller | `gc35_low` (22.3x) | `gc50_complex` (46.9x) | `gc50_mid` (46.9x) | `gc50_repeats` (46.8x) | `gc65_high` (23.3x) |
|---|---:|---:|---:|---:|---:|
| `bcftools` | 0.9468 | 0.9513 | <u>**0.9746**</u> | <u>**0.9756**</u> | <u>**0.9603**</u> |
| `snippy5` | <u>**0.9546**</u> | <u>**0.9566**</u> | 0.9691 | 0.9623 | 0.9580 |
| `snippy4` | 0.8705 | 0.9485 | 0.9647 | 0.9486 | 0.8835 |
| `cfsan` | 0.8975 | 0.9136 | 0.9524 | 0.9399 | 0.9062 |
| `nasp` | 0.8874 | 0.9163 | 0.9546 | 0.9436 | 0.9012 |
| `snvphyl` | 0.1240 | 0.6921 | 0.6937 | 0.6826 | 0.1131 |

---

### 5. `MinS_50SE` — MiniSeq 1×50 bp SE

| Caller | All F1 | All TP | All FP | All FN | SNP F1 | Small Indel F1 | Large Indel F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `snippy5` | <u>**0.9397**</u> | <u>**2102**</u> | <u>**0**</u> | <u>**270**</u> | <u>**0.9876**</u> | 0.4051 | 0.0000 |
| `bcftools` | 0.9269 | 2054 | 6 | 318 | 0.9559 | <u>**0.7059**</u> | 0.0000 |
| `nasp` | 0.9116 | 1996 | 11 | 376 | 0.9533 | 0.2329 | 0.0000 |
| `cfsan` | 0.9114 | 1990 | 5 | 382 | 0.9572 | 0.0000 | 0.0000 |
| `snippy4` | 0.9092 | 1977 | <u>**0**</u> | 395 | 0.9572 | 0.3742 | 0.0000 |
| `snvphyl` | 0.8917 | 1910 | 2 | 462 | 0.9474 | 0.0000 | 0.0000 |

Per-genome All-Variant F1 (`MinS_50SE`):

| Caller | `gc35_low` (21.4x) | `gc50_complex` (42.0x) | `gc50_mid` (41.9x) | `gc50_repeats` (42.1x) | `gc65_high` (22.0x) |
|---|---:|---:|---:|---:|---:|
| `snippy5` | <u>**0.9316**</u> | 0.9189 | 0.9591 | 0.9448 | <u>**0.9432**</u> |
| `bcftools` | 0.8835 | <u>**0.9380**</u> | <u>**0.9680**</u> | <u>**0.9573**</u> | 0.8848 |
| `nasp` | 0.8731 | 0.9162 | 0.9547 | 0.9398 | 0.8721 |
| `cfsan` | 0.8705 | 0.9165 | 0.9524 | 0.9372 | 0.8783 |
| `snippy4` | 0.8544 | 0.9189 | 0.9591 | 0.9436 | 0.8652 |
| `snvphyl` | 0.8238 | 0.9091 | 0.9514 | 0.9348 | 0.8309 |
