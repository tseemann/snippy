#!/usr/bin/env python3
"""
Benchmark variant calling across 6 pipelines on synthetic microbial mini-genomes:
  1. snippy5   : Latest Snippy (../bin/snippy, FreeBayes + delly)
  2. snippy4   : Legacy Snippy 4.6.0 (isolated conda env)
  3. nasp      : Northern Arizona SNP Pipeline (BWA-mem + VarScan + nucmer dups)
  4. cfsan     : CFSAN SNP Pipeline (Bowtie2 + samtools mpileup + VarScan mpileup2snp)
  5. snvphyl   : SNVPhyl (SMALT + FreeBayes & bcftools consensus + MUMmer repeat mask)
  6. bcftools  : Vanilla bwa mem + samtools markdup + bcftools mpileup/call

Evaluates each caller with `rtg vcfeval --squash-ploidy` against ground-truth VCFs
(overall, SNPs, small indels 1-20 bp, large indels 30-250 bp) and reports
TP, FP, FN, Precision, Recall, F1, and wall-clock runtime.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import random
import re
import shutil
import subprocess
import time
from collections import defaultdict
from pathlib import Path

BENCH_DIR = Path(__file__).resolve().parent
REPO_DIR = BENCH_DIR.parent


def run(cmd: str | list[str], env: dict[str, str] | None = None, cwd: Path | None = None) -> float:
    t0 = time.perf_counter()
    if isinstance(cmd, str):
        subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True, env=env, cwd=cwd)
    else:
        subprocess.run(cmd, check=True, env=env, cwd=cwd)
    return time.perf_counter() - t0


def env_with_prefix(bin_dirs: list[str]) -> dict[str, str]:
    e = os.environ.copy()
    valid = [d for d in bin_dirs if d and Path(d).is_dir()]
    if valid:
        e["PATH"] = ":".join(valid) + ":" + e.get("PATH", "")
    return e


def fasta_total_bp(fa: Path) -> int:
    total = 0
    with fa.open() as fh:
        for line in fh:
            if not line.startswith(">"):
                total += len(line.strip())
    return total


def apply_nextera_gc_bias(
    raw_r1: Path,
    raw_r2: Path,
    out_r1: Path,
    out_r2: Path,
    seed: int,
    gc_opt: float = 0.50,
    gc_sigma: float = 0.11,
) -> tuple[int, int, int]:
    """
    Thin simulated paired-end reads according to a Nextera XT-like Gaussian GC
    coverage curve centered at gc_opt (default 50% GC) with width gc_sigma:
      P(keep) = exp(-0.5 * ((gc - gc_opt) / gc_sigma)^2)
    Returns (kept_pairs, total_pairs, kept_bases).
    """
    rng = random.Random(seed + 10_007)
    inv_2s2 = 0.5 / (gc_sigma * gc_sigma)
    total_pairs = 0
    kept_pairs = 0
    kept_bases = 0

    with raw_r1.open() as f1, raw_r2.open() as f2, out_r1.open("w") as o1, out_r2.open("w") as o2:
        while True:
            h1 = f1.readline()
            if not h1:
                break
            s1 = f1.readline()
            p1 = f1.readline()
            q1 = f1.readline()

            h2 = f2.readline()
            s2 = f2.readline()
            p2 = f2.readline()
            q2 = f2.readline()

            total_pairs += 1
            seq1 = s1.strip().upper()
            seq2 = s2.strip().upper()
            n_bp = len(seq1) + len(seq2)
            if n_bp == 0:
                continue
            gc = (seq1.count("G") + seq1.count("C") + seq2.count("G") + seq2.count("C")) / n_bp
            d = gc - gc_opt
            p_keep = math.exp(-inv_2s2 * d * d)
            if rng.random() < p_keep:
                o1.write(h1)
                o1.write(s1)
                o1.write(p1)
                o1.write(q1)
                o2.write(h2)
                o2.write(s2)
                o2.write(p2)
                o2.write(q2)
                kept_pairs += 1
                kept_bases += n_bp

    return kept_pairs, total_pairs, kept_bases


def simulate_reads(
    mut_fa: Path,
    reads_dir: Path,
    depth: int,
    seed: int,
    seq_sys: str = "NS50",
    read_len: int = 75,
    gc_bias: bool = True,
    gc_sigma: float = 0.11,
) -> tuple[Path, Path, float]:
    tag = f"{seq_sys}_l{read_len}_d{depth}" + (f"_gc{gc_sigma:.2f}" if gc_bias else "_flat")
    out_r1 = reads_dir / f"{tag}_R1.fq"
    out_r2 = reads_dir / f"{tag}_R2.fq"
    genome_bp = fasta_total_bp(mut_fa)

    if out_r1.exists() and out_r2.exists():
        kept_bases = 0
        with out_r1.open() as fh:
            for i, line in enumerate(fh):
                if i % 4 == 1:
                    kept_bases += len(line.strip())
        with out_r2.open() as fh:
            for i, line in enumerate(fh):
                if i % 4 == 1:
                    kept_bases += len(line.strip())
        return out_r1, out_r2, kept_bases / max(1, genome_bp)

    raw_prefix = reads_dir / f"raw_{tag}_R"
    raw_r1 = Path(f"{raw_prefix}1.fq")
    raw_r2 = Path(f"{raw_prefix}2.fq")
    frag_mean = 300 if read_len <= 100 else 350
    run(
        f"art_illumina -ss {seq_sys} -p -na -i '{mut_fa}' -l {read_len} -f {depth} "
        f"-m {frag_mean} -s 50 -rs {seed} -o '{raw_prefix}' >/dev/null 2>&1"
    )

    if gc_bias:
        kept, total, kept_bases = apply_nextera_gc_bias(
            raw_r1, raw_r2, out_r1, out_r2, seed=seed, gc_opt=0.50, gc_sigma=gc_sigma
        )
        raw_r1.unlink(missing_ok=True)
        raw_r2.unlink(missing_ok=True)
        eff_depth = kept_bases / max(1, genome_bp)
        pct = 100.0 * kept / max(1, total)
        print(
            f"  [sim {mut_fa.parent.name}] {seq_sys} 2x{read_len}bp + Nextera GC bias (sigma={gc_sigma}): "
            f"kept {kept}/{total} pairs ({pct:.1f}%), effective depth {eff_depth:.1f}x",
            flush=True,
        )
        return out_r1, out_r2, eff_depth

    raw_r1.rename(out_r1)
    raw_r2.rename(out_r2)
    return out_r1, out_r2, float(depth)


def run_snippy5(ref_fa: Path, r1: Path, r2: Path, outdir: Path, cpus: int, env: dict[str, str]) -> tuple[Path, float]:
    if outdir.exists():
        shutil.rmtree(outdir)
    elapsed = run(
        f"'{REPO_DIR / 'bin' / 'snippy'}' --cpus {cpus} --ram 8 --force --quiet "
        f"--outdir '{outdir}' --ref '{ref_fa}' --R1 '{r1}' --R2 '{r2}'",
        env=env,
    )
    return outdir / "snps.vcf", elapsed


def run_snippy4(ref_fa: Path, r1: Path, r2: Path, outdir: Path, cpus: int, env: dict[str, str]) -> tuple[Path, float]:
    if outdir.exists():
        shutil.rmtree(outdir)
    elapsed = run(
        f"snippy --cpus {cpus} --ram 8 --force --quiet "
        f"--outdir '{outdir}' --ref '{ref_fa}' --R1 '{r1}' --R2 '{r2}'",
        env=env,
    )
    return outdir / "snps.vcf", elapsed


def run_bcftools(ref_fa: Path, r1: Path, r2: Path, outdir: Path, cpus: int, env: dict[str, str]) -> tuple[Path, float]:
    if outdir.exists():
        shutil.rmtree(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    ref_copy = outdir / "ref.fa"
    shutil.copy2(ref_fa, ref_copy)
    bam = outdir / "aln.bam"
    vcf = outdir / "calls.vcf"
    sam_t = max(1, cpus - 1)
    cmd = (
        f"samtools faidx '{ref_copy}' && bwa index '{ref_copy}' 2>/dev/null && "
        f"bwa mem -t {cpus} '{ref_copy}' '{r1}' '{r2}' 2>/dev/null "
        f"| samtools fixmate -m -u - - "
        f"| samtools sort -u --threads {sam_t} - "
        f"| samtools markdup --threads {sam_t} -r --write-index - '{bam}##idx##{bam}.bai' 2>/dev/null && "
        f"bcftools mpileup --threads {sam_t} -Ou -f '{ref_copy}' -a FORMAT/DP,FORMAT/AD '{bam}' 2>/dev/null "
        f"| bcftools call --threads {sam_t} --ploidy 1 -mv -Ou 2>/dev/null "
        f"| bcftools norm -f '{ref_copy}' -Ou 2>/dev/null "
        f"| bcftools filter -i 'QUAL>=30 && FMT/DP>=10' -Ov -o '{vcf}' 2>/dev/null"
    )
    elapsed = run(cmd, env=env)
    return vcf, elapsed


def run_nasp(ref_fa: Path, r1: Path, r2: Path, outdir: Path, cpus: int, nasp_bin: Path, env: dict[str, str]) -> tuple[Path, float]:
    """Run NASP 1.2.0's exact BWA-mem + VarScan + nucmer-duplicates pipeline synchronously."""
    if outdir.exists():
        shutil.rmtree(outdir)
    nasp_out = outdir / "nasp_run"
    ref_dir = nasp_out / "reference"
    bwa_dir = nasp_out / "bwamem"
    vs_dir = nasp_out / "varscan"
    for d in (ref_dir, bwa_dir, vs_dir):
        d.mkdir(parents=True, exist_ok=True)

    ref_nasp = ref_dir / "reference.fasta"
    bam = bwa_dir / "sample-bwamem.bam"
    mpileup = bwa_dir / "sample-bwamem.mpileup"
    sample_txt = vs_dir / "sample-bwamem.txt"
    sample_txt.write_text("sample\n")
    raw_vcf = vs_dir / "sample-bwamem-varscan.vcf"

    # Execute NASP's exact commands synchronously (avoids NASP JobSubmitter=NONE zombie deadlock)
    cmd = (
        f"format_fasta --inputfasta '{ref_fa.resolve()}' --outputfasta '{ref_nasp}' >/dev/null 2>&1 && "
        f"bwa index '{ref_nasp}' >/dev/null 2>&1 && "
        f"samtools faidx '{ref_nasp}' && "
        f"(cd '{ref_dir}' && find_duplicates --nucmerpath '{nasp_bin / 'nucmer'}' --reference '{ref_nasp}' >/dev/null 2>&1) && "
        f"bwa mem -R '@RG\\tID:sample\\tSM:sample' -t {cpus} '{ref_nasp}' '{r1.resolve()}' '{r2.resolve()}' 2>/dev/null "
        f"| samtools view -S -b -h - 2>/dev/null "
        f"| samtools sort -o '{bam}' - 2>/dev/null && "
        f"samtools index '{bam}' && "
        f"samtools mpileup -B -d 10000000 -f '{ref_nasp}' '{bam}' > '{mpileup}' 2>/dev/null && "
        f"varscan mpileup2cns '{mpileup}' --output-vcf 1 "
        f"--vcf-sample-list '{sample_txt}' > '{raw_vcf}' 2>/dev/null"
    )
    elapsed = run(cmd, env=env, cwd=outdir)

    # Load NASP nucmer duplicate positions (if any) so NASP's FindDups=True filter is applied
    dup_sites: set[tuple[str, int]] = set()
    dup_file = ref_dir / "duplicates.txt"
    if dup_file.exists():
        for line in dup_file.read_text().splitlines():
            parts = line.split("::")
            if len(parts) == 2 and parts[1].isdigit():
                dup_sites.add((parts[0], int(parts[1])))

    filt_vcf = outdir / "nasp_calls.vcf"
    # Filter VarScan VCF to variant sites (ALT != '.') meeting NASP's DP>=10, FREQ>=90%, and non-duplicate
    with raw_vcf.open() as fin, filt_vcf.open("w") as fout:
        for line in fin:
            if line.startswith("#"):
                fout.write(line)
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 10:
                continue
            if (cols[0], int(cols[1])) in dup_sites:
                continue
            alt = cols[4]
            if alt == "." or alt == cols[3]:
                continue
            fmt_keys = cols[8].split(":")
            fmt_vals = cols[9].split(":")
            fmap = dict(zip(fmt_keys, fmt_vals))
            gt = fmap.get("GT", "")
            if gt in ("0/0", "./.", "0"):
                continue
            try:
                dp = int(fmap.get("DP", "0"))
            except ValueError:
                dp = 0
            freq_s = fmap.get("FREQ", "0%").rstrip("%")
            try:
                freq = float(freq_s)
            except ValueError:
                freq = 0.0
            if dp >= 10 and freq >= 90.0:
                fout.write(line)
    return filt_vcf, elapsed


def run_cfsan(ref_fa: Path, r1: Path, r2: Path, outdir: Path, cpus: int, env: dict[str, str]) -> tuple[Path, float]:
    """Run CFSAN SNP Pipeline 2.2.1's Bowtie2 + samtools mpileup + VarScan mpileup2snp workflow."""
    if outdir.exists():
        shutil.rmtree(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    ref_copy = outdir / "ref.fa"
    shutil.copy2(ref_fa, ref_copy)
    bam = outdir / "reads.sorted.bam"
    pileup = outdir / "reads.pileup"
    vcf = outdir / "var.flt.vcf"
    cmd = (
        f"samtools faidx '{ref_copy}' && bowtie2-build -q '{ref_copy}' '{ref_copy}' && "
        f"bowtie2 -X 1000 --rg-id sample --rg SM:sample -p {cpus} -x '{ref_copy}' -1 '{r1.resolve()}' -2 '{r2.resolve()}' 2>/dev/null "
        f"| samtools sort -@ {cpus} -o '{bam}' - 2>/dev/null && "
        f"samtools index '{bam}' && "
        f"samtools mpileup -q 0 -Q 13 -A -f '{ref_copy}' '{bam}' > '{pileup}' 2>/dev/null && "
        f"varscan mpileup2snp '{pileup}' --min-avg-qual 15 --min-var-freq 0.90 --min-reads2 5 --output-vcf 1 > '{vcf}' 2>/dev/null"
    )
    elapsed = run(cmd, env=env, cwd=outdir)
    return vcf, elapsed


def run_snvphyl(ref_fa: Path, r1: Path, r2: Path, outdir: Path, cpus: int, env: dict[str, str]) -> tuple[Path, float]:
    """Run SNVPhyl's SMALT + FreeBayes & bcftools consensus + MUMmer repeat-masking workflow."""
    if outdir.exists():
        shutil.rmtree(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    ref_copy = outdir / "ref.fa"
    shutil.copy2(ref_fa, ref_copy)
    repeats_bed = outdir / "repeats.bed"
    bam = outdir / "aln.bam"
    fb_vcf = outdir / "fb.vcf"
    fb_bcf = outdir / "fb.snps.bcf"
    mp_bcf = outdir / "mp.bcf"
    cov_mp_bcf = outdir / "cov_mp.bcf"
    isec_dir = outdir / "isec_dir"
    out_vcf = outdir / "snvphyl.vcf"

    cmd = (
        f"samtools faidx '{ref_copy}' && "
        f"find-repeats.pl '{ref_copy}' -l 150 -p 90 > '{repeats_bed}' 2>/dev/null && "
        f"smalt index -k 13 -s 6 '{outdir / 'ref_idx'}' '{ref_copy}' >/dev/null 2>&1 && "
        f"smalt map -n {cpus} -l pe -i 1000 -j 20 -r 1 -f samsoft -y 0.5 '{outdir / 'ref_idx'}' '{r1.resolve()}' '{r2.resolve()}' 2>/dev/null "
        f"| samtools sort -@ {cpus} -o '{bam}' - 2>/dev/null && "
        f"samtools index '{bam}' && "
        f"freebayes --pvar 0 --ploidy 1 --min-mapping-quality 30 --min-base-quality 30 "
        f"--min-alternate-fraction 0.75 --min-alternate-count 10 -f '{ref_copy}' '{bam}' > '{fb_vcf}' 2>/dev/null && "
        f"vcfallelicprimitives -k '{fb_vcf}' 2>/dev/null | vcfnoindels 2>/dev/null "
        f"| bcftools view -O b -o '{fb_bcf}' 2>/dev/null && bcftools index -f '{fb_bcf}' && "
        f"bcftools mpileup -Ou -f '{ref_copy}' -B -A '{bam}' 2>/dev/null "
        f"| bcftools call --ploidy 1 -c -O b -o '{mp_bcf}' 2>/dev/null && "
        f"bcftools filter -s 'coverage' -i 'DP>=10 || DP4[0]+DP4[1]>=10' -O b -o '{cov_mp_bcf}' '{mp_bcf}' 2>/dev/null && "
        f"bcftools index -f '{cov_mp_bcf}' && "
        f"bcftools isec '{fb_bcf}' '{cov_mp_bcf}' -p '{isec_dir}' -c some -O b 2>/dev/null && "
        f"bcftools filter -m + -e 'INFO/MQM<30 || INFO/AO/INFO/DP<0.75' '{isec_dir / '0002.bcf'}' 2>/dev/null "
        f"| bcftools view -f PASS -v snps -O v -o '{out_vcf}' 2>/dev/null"
    )
    elapsed = run(cmd, env=env, cwd=outdir)

    # Apply SNVPhyl's MUMmer repeat mask (find-repeats.pl) if any repeats were found
    if repeats_bed.exists() and repeats_bed.stat().st_size > 0:
        masked_vcf = outdir / "snvphyl.masked.vcf"
        elapsed += run(
            f"bcftools view -T '^'{repeats_bed} '{out_vcf}' -O v -o '{masked_vcf}' 2>/dev/null",
            env=env,
            cwd=outdir,
        )
        return masked_vcf, elapsed

    return out_vcf, elapsed


def normalize_and_index_vcf(vcf: Path, ref_fa: Path, out_gz: Path) -> Path:
    """Ensure VCF has contig headers, is left-aligned/normalized, bgzipped, and tabix-indexed."""
    cmd = (
        f"bcftools reheader -f '{ref_fa}.fai' '{vcf}' 2>/dev/null "
        f"| bcftools view -v snps,indels,mnps,other -Ou 2>/dev/null "
        f"| bcftools norm -c s -f '{ref_fa}' -Ou 2>/dev/null "
        f"| bcftools sort -Oz -o '{out_gz}' 2>/dev/null "
        f"&& tabix -f -p vcf '{out_gz}'"
    )
    run(cmd)
    return out_gz


def prepare_sdf(ref_fa: Path, sdf_dir: Path) -> Path:
    if not sdf_dir.exists():
        run(f"rtg format -o '{sdf_dir}' '{ref_fa}' >/dev/null 2>&1")
    return sdf_dir


def parse_vcfeval_summary(summary_txt: Path) -> dict[str, float]:
    """Parse rtg vcfeval summary.txt (takes the 'None' / unthresholded row)."""
    lines = [l.strip() for l in summary_txt.read_text().splitlines() if l.strip()]
    # Format: Threshold  True-pos-baseline  True-pos-call  False-pos  False-neg  Precision  Sensitivity  F-measure
    for line in reversed(lines):
        if line.startswith("None"):
            parts = line.split()
            tp = int(parts[1])
            fp = int(parts[3])
            fn = int(parts[4])
            prec = float(parts[5])
            rec = float(parts[6])
            f1 = float(parts[7])
            return {"tp": tp, "fp": fp, "fn": fn, "precision": prec, "recall": rec, "f1": f1}
    raise RuntimeError(f"Could not parse rtg vcfeval summary: {summary_txt}")


def evaluate_vcfeval(
    truth_gz: Path, call_gz: Path, sdf_dir: Path, eval_dir: Path
) -> dict[str, float]:
    if eval_dir.exists():
        shutil.rmtree(eval_dir)
    run(
        f"rtg vcfeval --squash-ploidy --all-records --no-roc "
        f"-b '{truth_gz}' -c '{call_gz}' -t '{sdf_dir}' -o '{eval_dir}' >/dev/null 2>&1"
    )
    return parse_vcfeval_summary(eval_dir / "summary.txt")


def filter_call_vcf_by_category(call_gz: Path, category: str, out_gz: Path) -> Path:
    """Split caller VCF into snp / small_indel (1-20bp) / large_indel (>=21bp) for stratified eval."""
    if category == "all":
        return call_gz
    if category == "snp":
        expr = 'TYPE="snp" || TYPE="mnp"'
    elif category == "small_indel":
        expr = 'TYPE="indel" && abs(ILEN)<=25'
    elif category == "large_indel":
        expr = 'TYPE="indel" && abs(ILEN)>25'
    else:
        raise ValueError(category)
    run(
        f"bcftools view -i '{expr}' '{call_gz}' -Oz -o '{out_gz}' 2>/dev/null "
        f"&& tabix -f -p vcf '{out_gz}'"
    )
    return out_gz


def compute_metrics(tp: int, fp: int, fn: int) -> tuple[float, float, float]:
    prec = tp / (tp + fp) if (tp + fp) > 0 else 1.0
    rec = tp / (tp + fn) if (tp + fn) > 0 else 1.0
    f1 = 2 * prec * rec / (prec + rec) if (prec + rec) > 0 else 0.0
    return prec, rec, f1


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--cpus", type=int, default=4)
    ap.add_argument("--depth", type=int, default=50, help="Nominal peak coverage at 50%% GC")
    ap.add_argument("--seq-sys", type=str, default="HSXt", help="art_illumina sequencing system (default: HSXt; NS50 only supports <=75bp)")
    ap.add_argument("--read-len", type=int, default=150, help="Read length in bp (default: 150)")
    ap.add_argument("--no-gc-bias", action="store_true", help="Disable Nextera XT GC-bias read thinning")
    ap.add_argument("--gc-sigma", type=float, default=0.11, help="Gaussian sigma for Nextera XT GC dropout (default: 0.11)")
    ap.add_argument("--snp-rate", type=float, default=0.002)
    ap.add_argument("--indel-rate", type=float, default=0.0002)
    ap.add_argument("--work", type=Path, default=BENCH_DIR / "work")
    ap.add_argument("--out", type=Path, default=BENCH_DIR / "results")
    ap.add_argument("--snippy5-bin", type=str, default="/home/antigravity/micromamba/envs/snippy-bench/bin:/home/antigravity/micromamba/envs/sv-bench/bin")
    ap.add_argument("--snippy4-bin", type=str, default="/home/antigravity/micromamba/envs/snippy4/bin")
    ap.add_argument("--nasp-bin", type=str, default="/home/antigravity/micromamba/envs/nasp/bin")
    ap.add_argument("--cfsan-bin", type=str, default="/home/antigravity/micromamba/envs/cfsan/bin")
    ap.add_argument("--snvphyl-bin", type=str, default="/home/antigravity/micromamba/envs/snvphyl/bin")
    ap.add_argument("--callers", type=str, default="snippy5,snippy4,nasp,cfsan,snvphyl,bcftools")
    args = ap.parse_args()
    gc_bias = not args.no_gc_bias

    work_dir = args.work / f"seed_{args.seed}"
    work_dir.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)

    env5 = env_with_prefix(args.snippy5_bin.split(":"))
    env4 = env_with_prefix([args.snippy4_bin])
    env_nasp = env_with_prefix([args.nasp_bin])
    env_cfsan = env_with_prefix([args.cfsan_bin])
    env_snvphyl = env_with_prefix([args.snvphyl_bin])
    # Ensure main process PATH has art_illumina, rtg, bcftools, samtools, tabix
    os.environ["PATH"] = env5["PATH"]

    # 1. Generate reproducible mini-genomes
    genomes_dir = work_dir / "genomes"
    run(
        [
            "python3",
            str(BENCH_DIR / "make_minigenomes.py"),
            "--outdir",
            str(genomes_dir),
            "--seed",
            str(args.seed),
            "--snp-rate",
            str(args.snp_rate),
            "--indel-rate",
            str(args.indel_rate),
        ],
        env=env5,
    )

    callers = [c.strip() for c in args.callers.split(",") if c.strip()]
    genomes = sorted(p.name for p in genomes_dir.iterdir() if p.is_dir())
    categories = [
        ("all", "truth.vcf.gz"),
        ("snp", "truth_snp.vcf.gz"),
        ("small_indel", "truth_small_indel.vcf.gz"),
        ("large_indel", "truth_large_indel.vcf.gz"),
    ]

    rows: list[dict[str, object]] = []
    agg: dict[tuple[str, str], dict[str, float]] = defaultdict(lambda: {"tp": 0, "fp": 0, "fn": 0, "time": 0.0})
    eff_depths: dict[str, float] = {}

    for gidx, gname in enumerate(genomes):
        gdir = genomes_dir / gname
        ref_fa = gdir / "ref.fa"
        mut_fa = gdir / "mut.fa"
        sdf_dir = prepare_sdf(ref_fa, gdir / "ref.sdf")

        reads_dir = work_dir / "reads" / gname
        reads_dir.mkdir(parents=True, exist_ok=True)
        r1, r2, eff_depth = simulate_reads(
            mut_fa,
            reads_dir,
            args.depth,
            args.seed * 100 + gidx + 1,
            seq_sys=args.seq_sys,
            read_len=args.read_len,
            gc_bias=gc_bias,
            gc_sigma=args.gc_sigma,
        )
        eff_depths[gname] = eff_depth

        for caller in callers:
            cdir = work_dir / "runs" / gname / caller
            print(f"=== Running {caller} on {gname} (seed={args.seed}, eff_depth={eff_depth:.1f}x) ===", flush=True)
            if caller == "snippy5":
                vcf, secs = run_snippy5(ref_fa, r1, r2, cdir, args.cpus, env5)
            elif caller == "snippy4":
                vcf, secs = run_snippy4(ref_fa, r1, r2, cdir, args.cpus, env4)
            elif caller == "nasp":
                vcf, secs = run_nasp(ref_fa, r1, r2, cdir, args.cpus, Path(args.nasp_bin), env_nasp)
            elif caller == "cfsan":
                vcf, secs = run_cfsan(ref_fa, r1, r2, cdir, args.cpus, env_cfsan)
            elif caller == "snvphyl":
                vcf, secs = run_snvphyl(ref_fa, r1, r2, cdir, args.cpus, env_snvphyl)
            elif caller == "bcftools":
                vcf, secs = run_bcftools(ref_fa, r1, r2, cdir, args.cpus, env5)
            else:
                raise ValueError(f"Unknown caller: {caller}")

            norm_gz = normalize_and_index_vcf(vcf, ref_fa, cdir / "norm.vcf.gz")

            for cat, truth_name in categories:
                truth_gz = gdir / truth_name
                cat_call_gz = filter_call_vcf_by_category(norm_gz, cat, cdir / f"call_{cat}.vcf.gz")
                m = evaluate_vcfeval(truth_gz, cat_call_gz, sdf_dir, cdir / f"vcfeval_{cat}")
                rows.append({
                    "seed": args.seed,
                    "genome": gname,
                    "eff_depth": f"{eff_depth:.1f}",
                    "caller": caller,
                    "category": cat,
                    "tp": m["tp"],
                    "fp": m["fp"],
                    "fn": m["fn"],
                    "precision": f"{m['precision']:.4f}",
                    "recall": f"{m['recall']:.4f}",
                    "f1": f"{m['f1']:.4f}",
                    "time_s": f"{secs:.2f}",
                })
                agg[(caller, cat)]["tp"] += m["tp"]
                agg[(caller, cat)]["fp"] += m["fp"]
                agg[(caller, cat)]["fn"] += m["fn"]
                if cat == "all":
                    agg[(caller, cat)]["time"] += secs

    tsv_path = args.out / f"benchmark_seed{args.seed}.tsv"
    fieldnames = ["seed", "genome", "eff_depth", "caller", "category", "tp", "fp", "fn", "precision", "recall", "f1", "time_s"]
    with tsv_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    bias_desc = f"Nextera XT GC bias (sigma={args.gc_sigma})" if gc_bias else "uniform coverage"
    # Print & save Markdown summary table (aggregated across all 4 mini-genomes)
    md_lines = [
        f"# Snippy Benchmark Summary (seed={args.seed}, {args.depth}x peak 2x{args.read_len}bp {args.seq_sys}, {bias_desc})",
        "",
        "## Aggregate Results Across All 4 Mini-Genomes",
        "",
        "| Caller | Category | TP | FP | FN | Precision | Recall | F1 | Total Time (s) |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for cat, _ in categories:
        for caller in callers:
            d = agg[(caller, cat)]
            prec, rec, f1 = compute_metrics(int(d["tp"]), int(d["fp"]), int(d["fn"]))
            t_str = f"{agg[(caller, 'all')]['time']:.1f}" if cat == "all" else "-"
            md_lines.append(
                f"| `{caller}` | {cat} | {int(d['tp'])} | {int(d['fp'])} | {int(d['fn'])} "
                f"| {prec:.4f} | {rec:.4f} | **{f1:.4f}** | {t_str} |"
            )

    md_lines.extend([
        "",
        "## Per-Genome All-Variant Results",
        "",
        "| Genome | Eff. Depth | Caller | TP | FP | FN | Precision | Recall | F1 | Time (s) |",
        "|---|---:|---|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for r in rows:
        if r["category"] == "all":
            md_lines.append(
                f"| `{r['genome']}` | {r['eff_depth']}x | `{r['caller']}` | {r['tp']} | {r['fp']} | {r['fn']} "
                f"| {r['precision']} | {r['recall']} | **{r['f1']}** | {r['time_s']} |"
            )

    md_text = "\n".join(md_lines) + "\n"
    md_path = args.out / f"summary_seed{args.seed}.md"
    md_path.write_text(md_text)
    print("\n" + md_text)
    print(f"Wrote {tsv_path} and {md_path}")


if __name__ == "__main__":
    main()
