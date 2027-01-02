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
import threading
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

BENCH_DIR = Path(__file__).resolve().parent
REPO_DIR = BENCH_DIR.parent
_LOG_LOCK = threading.Lock()


def log(msg: str) -> None:
    with _LOG_LOCK:
        print(msg, flush=True)


def run(
    cmd: str | list[str],
    env: dict[str, str] | None = None,
    cwd: Path | None = None,
    log_file: Path | None = None,
) -> float:
    t0 = time.perf_counter()
    shell_cmd = ["bash", "-o", "pipefail", "-c", cmd] if isinstance(cmd, str) else cmd
    if log_file is not None:
        with log_file.open("a") as lfh:
            res = subprocess.run(shell_cmd, env=env, cwd=cwd, stderr=lfh)
        if res.returncode != 0:
            tail = "\n".join(log_file.read_text(errors="replace").splitlines()[-30:])
            raise RuntimeError(
                f"Command failed (exit {res.returncode}); see {log_file}\n"
                f"--- stderr tail ---\n{tail}"
            )
    else:
        subprocess.run(shell_cmd, check=True, env=env, cwd=cwd)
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


DATASETS: dict[str, dict[str, object]] = {
    "NS50_150PE": {
        "seq_sys": "NS50",
        "qprof1": BENCH_DIR / "profiles" / "NS50_150_R1.txt",
        "qprof2": BENCH_DIR / "profiles" / "NS50_150_R2.txt",
        "read_len": 150,
        "frag_mean": 350,
        "frag_sd": 50,
        "paired": True,
        "label": "NextSeq 500 2x150bp PE (NS50)",
    },
    "MSv3_250PE": {
        "seq_sys": "MSv3",
        "read_len": 250,
        "frag_mean": 350,
        "frag_sd": 40,
        "paired": True,
        "label": "MiSeq v3 2x250bp PE overlapping (MSv3, noisy 3' ends)",
    },
    "HS20_100PE": {
        "seq_sys": "HS20",
        "read_len": 100,
        "frag_mean": 300,
        "frag_sd": 50,
        "paired": True,
        "label": "HiSeq 2000 2x100bp PE (HS20)",
    },
    "GA2_75PE": {
        "seq_sys": "GA2",
        "read_len": 75,
        "frag_mean": 250,
        "frag_sd": 40,
        "paired": True,
        "label": "GenomeAnalyzer II 2x75bp PE (GA2, noisy)",
    },
    "MinS_50SE": {
        "seq_sys": "MinS",
        "read_len": 50,
        "paired": False,
        "label": "MiniSeq 1x50bp SE (MinS)",
    },
    "HSXt_150PE": {
        "seq_sys": "HSXt",
        "read_len": 150,
        "frag_mean": 350,
        "frag_sd": 50,
        "paired": True,
        "label": "HiSeqX 2x150bp PE (HSXt)",
    },
}


def apply_nextera_gc_bias(
    raw_r1: Path,
    raw_r2: Path | None,
    out_r1: Path,
    out_r2: Path | None,
    seed: int,
    gc_opt: float = 0.50,
    gc_sigma: float = 0.11,
) -> tuple[int, int, int]:
    """
    Thin simulated reads (PE pairs or SE reads) according to a Nextera XT-like
    Gaussian GC coverage curve centered at gc_opt (default 50% GC) with width gc_sigma:
      P(keep) = exp(-0.5 * ((gc - gc_opt) / gc_sigma)^2)
    Returns (kept_units, total_units, kept_bases).
    """
    rng = random.Random(seed + 10_007)
    inv_2s2 = 0.5 / (gc_sigma * gc_sigma)
    total_units = 0
    kept_units = 0
    kept_bases = 0

    if raw_r2 is not None and out_r2 is not None:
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

                total_units += 1
                seq1 = s1.strip().upper()
                seq2 = s2.strip().upper()
                n_bp = len(seq1) + len(seq2)
                if n_bp == 0:
                    continue
                gc = (seq1.count("G") + seq1.count("C") + seq2.count("G") + seq2.count("C")) / n_bp
                d = gc - gc_opt
                if rng.random() < math.exp(-inv_2s2 * d * d):
                    o1.write(h1 + s1 + p1 + q1)
                    o2.write(h2 + s2 + p2 + q2)
                    kept_units += 1
                    kept_bases += n_bp
    else:
        with raw_r1.open() as f1, out_r1.open("w") as o1:
            while True:
                h1 = f1.readline()
                if not h1:
                    break
                s1 = f1.readline()
                p1 = f1.readline()
                q1 = f1.readline()

                total_units += 1
                seq1 = s1.strip().upper()
                n_bp = len(seq1)
                if n_bp == 0:
                    continue
                gc = (seq1.count("G") + seq1.count("C")) / n_bp
                d = gc - gc_opt
                if rng.random() < math.exp(-inv_2s2 * d * d):
                    o1.write(h1 + s1 + p1 + q1)
                    kept_units += 1
                    kept_bases += n_bp

    return kept_units, total_units, kept_bases


def simulate_reads(
    mut_fa: Path,
    reads_dir: Path,
    depth: int,
    seed: int,
    seq_sys: str = "NS50",
    read_len: int = 150,
    paired: bool = True,
    frag_mean: int = 350,
    frag_sd: int = 50,
    qprof1: Path | None = None,
    qprof2: Path | None = None,
    gc_bias: bool = True,
    gc_sigma: float = 0.11,
) -> tuple[Path, Path | None, float]:
    mode = "PE" if paired else "SE"
    tag = f"{seq_sys}_l{read_len}_{mode}_d{depth}" + (f"_gc{gc_sigma:.2f}" if gc_bias else "_flat")
    out_r1 = reads_dir / f"{tag}_R1.fq"
    out_r2 = (reads_dir / f"{tag}_R2.fq") if paired else None
    genome_bp = fasta_total_bp(mut_fa)

    if out_r1.exists() and (out_r2 is None or out_r2.exists()):
        kept_bases = 0
        for p in ([out_r1, out_r2] if out_r2 is not None else [out_r1]):
            with p.open() as fh:
                for i, line in enumerate(fh):
                    if i % 4 == 1:
                        kept_bases += len(line.strip())
        return out_r1, out_r2, kept_bases / max(1, genome_bp)

    prof_args = (
        f"-1 '{qprof1}' -2 '{qprof2}'"
        if (qprof1 is not None and qprof2 is not None)
        else f"-ss {seq_sys}"
    )
    if paired:
        raw_prefix = reads_dir / f"raw_{tag}_R"
        raw_r1 = Path(f"{raw_prefix}1.fq")
        raw_r2: Path | None = Path(f"{raw_prefix}2.fq")
        run(
            f"art_illumina {prof_args} -p -na -i '{mut_fa}' -l {read_len} -f {depth} "
            f"-m {frag_mean} -s {frag_sd} -rs {seed} -o '{raw_prefix}' >/dev/null 2>&1"
        )
    else:
        raw_prefix = reads_dir / f"raw_{tag}_SE"
        raw_r1 = Path(f"{raw_prefix}.fq")
        raw_r2 = None
        run(
            f"art_illumina {prof_args} -na -i '{mut_fa}' -l {read_len} -f {depth} "
            f"-rs {seed} -o '{raw_prefix}' >/dev/null 2>&1"
        )

    if gc_bias:
        kept, total, kept_bases = apply_nextera_gc_bias(
            raw_r1, raw_r2, out_r1, out_r2, seed=seed, gc_opt=0.50, gc_sigma=gc_sigma
        )
        raw_r1.unlink(missing_ok=True)
        if raw_r2 is not None:
            raw_r2.unlink(missing_ok=True)
        eff_depth = kept_bases / max(1, genome_bp)
        pct = 100.0 * kept / max(1, total)
        unit = "pairs" if paired else "reads"
        log(
            f"  [sim {mut_fa.parent.name}] {seq_sys} {'2x' if paired else '1x'}{read_len}bp {mode} "
            f"+ Nextera GC bias (sigma={gc_sigma}): kept {kept}/{total} {unit} ({pct:.1f}%), eff_depth {eff_depth:.1f}x"
        )
        return out_r1, out_r2, eff_depth

    raw_r1.rename(out_r1)
    if raw_r2 is not None and out_r2 is not None:
        raw_r2.rename(out_r2)
    return out_r1, out_r2, float(depth)


def run_snippy5(ref_fa: Path, r1: Path, r2: Path | None, outdir: Path, cpus: int, env: dict[str, str]) -> tuple[Path, float]:
    if outdir.exists():
        shutil.rmtree(outdir)
    read_args = f"--R1 '{r1}' --R2 '{r2}'" if r2 is not None else f"--se '{r1}'"
    elapsed = run(
        f"'{REPO_DIR / 'bin' / 'snippy'}' --cpus {cpus} --ram 8 --force --quiet "
        f"--outdir '{outdir}' --ref '{ref_fa}' {read_args}",
        env=env,
    )
    return outdir / "snps.vcf", elapsed


def run_snippy4(ref_fa: Path, r1: Path, r2: Path | None, outdir: Path, cpus: int, env: dict[str, str]) -> tuple[Path, float]:
    if outdir.exists():
        shutil.rmtree(outdir)
    read_args = f"--R1 '{r1}' --R2 '{r2}'" if r2 is not None else f"--se '{r1}'"
    elapsed = run(
        f"snippy --cpus {cpus} --ram 8 --force --quiet "
        f"--outdir '{outdir}' --ref '{ref_fa}' {read_args}",
        env=env,
    )
    return outdir / "snps.vcf", elapsed


def run_bcftools(ref_fa: Path, r1: Path, r2: Path | None, outdir: Path, cpus: int, env: dict[str, str]) -> tuple[Path, float]:
    if outdir.exists():
        shutil.rmtree(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    ref_copy = outdir / "ref.fa"
    shutil.copy2(ref_fa, ref_copy)
    bam = outdir / "aln.bam"
    vcf = outdir / "calls.vcf"
    sam_t = max(1, cpus - 1)
    if r2 is not None:
        align_pipe = (
            f"bwa mem -t {cpus} '{ref_copy}' '{r1}' '{r2}' 2>/dev/null "
            f"| samtools fixmate -m -u - - "
            f"| samtools sort -u --threads {sam_t} - "
            f"| samtools markdup --threads {sam_t} -r --write-index - '{bam}##idx##{bam}.bai' 2>/dev/null"
        )
    else:
        align_pipe = (
            f"bwa mem -t {cpus} '{ref_copy}' '{r1}' 2>/dev/null "
            f"| samtools sort --threads {sam_t} --write-index -o '{bam}##idx##{bam}.bai' - 2>/dev/null"
        )
    cmd = (
        f"samtools faidx '{ref_copy}' && bwa index '{ref_copy}' 2>/dev/null && "
        f"{align_pipe} && "
        f"bcftools mpileup --threads {sam_t} -Ou -f '{ref_copy}' -a FORMAT/DP,FORMAT/AD '{bam}' 2>/dev/null "
        f"| bcftools call --threads {sam_t} --ploidy 1 -mv -Ou 2>/dev/null "
        f"| bcftools norm -f '{ref_copy}' -Ou 2>/dev/null "
        f"| bcftools filter -i 'QUAL>=30 && FMT/DP>=10' -Ov -o '{vcf}' 2>/dev/null"
    )
    elapsed = run(cmd, env=env)
    return vcf, elapsed


def run_nasp(ref_fa: Path, r1: Path, r2: Path | None, outdir: Path, cpus: int, nasp_bin: Path, env: dict[str, str]) -> tuple[Path, float]:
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
    bwa_reads = f"'{r1.resolve()}' '{r2.resolve()}'" if r2 is not None else f"'{r1.resolve()}'"

    # Execute NASP's exact commands synchronously (avoids NASP JobSubmitter=NONE zombie deadlock)
    cmd = (
        f"format_fasta --inputfasta '{ref_fa.resolve()}' --outputfasta '{ref_nasp}' >/dev/null 2>&1 && "
        f"bwa index '{ref_nasp}' >/dev/null 2>&1 && "
        f"samtools faidx '{ref_nasp}' && "
        f"(cd '{ref_dir}' && find_duplicates --nucmerpath '{nasp_bin / 'nucmer'}' --reference '{ref_nasp}' >/dev/null 2>&1) && "
        f"bwa mem -R '@RG\\tID:sample\\tSM:sample' -t {cpus} '{ref_nasp}' {bwa_reads} 2>/dev/null "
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


def run_cfsan(ref_fa: Path, r1: Path, r2: Path | None, outdir: Path, cpus: int, env: dict[str, str]) -> tuple[Path, float]:
    """Run CFSAN SNP Pipeline 2.2.1's Bowtie2 + samtools mpileup + VarScan mpileup2snp workflow."""
    if outdir.exists():
        shutil.rmtree(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    ref_copy = outdir / "ref.fa"
    shutil.copy2(ref_fa, ref_copy)
    bam = outdir / "reads.sorted.bam"
    pileup = outdir / "reads.pileup"
    vcf = outdir / "var.flt.vcf"
    bt2_reads = f"-X 1000 -1 '{r1.resolve()}' -2 '{r2.resolve()}'" if r2 is not None else f"-U '{r1.resolve()}'"
    cmd = (
        f"samtools faidx '{ref_copy}' && bowtie2-build -q '{ref_copy}' '{ref_copy}' && "
        f"bowtie2 --rg-id sample --rg SM:sample -p {cpus} -x '{ref_copy}' {bt2_reads} 2>/dev/null "
        f"| samtools sort -@ {cpus} -o '{bam}' - 2>/dev/null && "
        f"samtools index '{bam}' && "
        f"samtools mpileup -q 0 -Q 13 -A -f '{ref_copy}' '{bam}' > '{pileup}' 2>/dev/null && "
        f"varscan mpileup2snp '{pileup}' --min-avg-qual 15 --min-var-freq 0.90 --min-reads2 5 --output-vcf 1 > '{vcf}' 2>/dev/null"
    )
    elapsed = run(cmd, env=env, cwd=outdir)
    return vcf, elapsed


def run_snvphyl(ref_fa: Path, r1: Path, r2: Path | None, outdir: Path, cpus: int, env: dict[str, str]) -> tuple[Path, float]:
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
    smalt_args = (
        f"-l pe -i 1000 -j 20 -r 1 -f samsoft -y 0.5 '{outdir / 'ref_idx'}' '{r1.resolve()}' '{r2.resolve()}'"
        if r2 is not None
        else f"-r 1 -f samsoft -y 0.5 '{outdir / 'ref_idx'}' '{r1.resolve()}'"
    )

    log_file = outdir / "run.log"
    cmd = (
        f"samtools faidx '{ref_copy}' && "
        f"find-repeats.pl '{ref_copy}' -l 150 -p 90 > '{repeats_bed}' && "
        f"smalt index -k 13 -s 6 '{outdir / 'ref_idx'}' '{ref_copy}' >/dev/null && "
        f"smalt map -n {cpus} {smalt_args} "
        f"| samtools sort -@ {cpus} -o '{bam}' - && "
        f"samtools index '{bam}' && "
        f"freebayes --pvar 0 --ploidy 1 --min-mapping-quality 30 --min-base-quality 30 "
        f"--min-alternate-fraction 0.75 --min-alternate-count 10 -f '{ref_copy}' '{bam}' > '{fb_vcf}' && "
        f"bcftools norm -a -f '{ref_copy}' '{fb_vcf}' "
        f"| bcftools view -v snps -O b -o '{fb_bcf}' && bcftools index -f '{fb_bcf}' && "
        f"bcftools mpileup -Ou -f '{ref_copy}' -B -A '{bam}' "
        f"| bcftools call --ploidy 1 -c -O b -o '{mp_bcf}' && "
        f"bcftools filter -s 'coverage' -i 'DP>=10 || DP4[0]+DP4[1]>=10' -O b -o '{cov_mp_bcf}' '{mp_bcf}' && "
        f"bcftools index -f '{cov_mp_bcf}' && "
        f"bcftools isec '{fb_bcf}' '{cov_mp_bcf}' -p '{isec_dir}' -c some -O b && "
        f"bcftools filter -m + -e 'INFO/MQM<30 || INFO/AO/INFO/DP<0.75' '{isec_dir / '0002.bcf'}' "
        f"| bcftools view -f PASS -v snps -O v -o '{out_vcf}'"
    )
    elapsed = run(cmd, env=env, cwd=outdir, log_file=log_file)

    # Apply SNVPhyl's MUMmer repeat mask (find-repeats.pl) if any repeats were found
    if repeats_bed.exists() and repeats_bed.stat().st_size > 0:
        masked_vcf = outdir / "snvphyl.masked.vcf"
        elapsed += run(
            f"bcftools view -T '^'{repeats_bed} '{out_vcf}' -O v -o '{masked_vcf}'",
            env=env,
            cwd=outdir,
            log_file=log_file,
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


def default_env_bin(name: str) -> str:
    """Resolve bin dir for env <name>: prefer benchmark/envs/<name>/bin, then global conda/mamba roots."""
    local = BENCH_DIR / "envs" / name / "bin"
    candidates = [local]
    mamba_root = os.environ.get("MAMBA_ROOT_PREFIX")
    if mamba_root:
        candidates.append(Path(mamba_root) / "envs" / name / "bin")
    home = Path.home()
    for root in ("micromamba", "miniforge3", "mambaforge", "miniconda3", "anaconda3"):
        candidates.append(home / root / "envs" / name / "bin")
    for p in candidates:
        if p.is_dir():
            return str(p)
    return str(local)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--cpus", type=int, default=4, help="Threads per caller job")
    ap.add_argument("--jobs", type=int, default=1, help="Number of benchmark jobs to run in parallel (total cores ~ jobs * cpus)")
    ap.add_argument("--depth", type=int, default=50, help="Nominal peak coverage at 50%% GC")
    ap.add_argument(
        "--datasets",
        type=str,
        default="NS50_150PE,MSv3_250PE,HS20_100PE,GA2_75PE,MinS_50SE",
        help=f"Comma-separated datasets from: {','.join(DATASETS.keys())}",
    )
    ap.add_argument("--no-gc-bias", action="store_true", help="Disable Nextera XT GC-bias read thinning")
    ap.add_argument("--gc-sigma", type=float, default=0.11, help="Gaussian sigma for Nextera XT GC dropout (default: 0.11)")
    ap.add_argument("--snp-rate", type=float, default=0.002)
    ap.add_argument("--indel-rate", type=float, default=0.0002)
    ap.add_argument("--work", type=Path, default=BENCH_DIR / "work")
    ap.add_argument("--out", type=Path, default=BENCH_DIR / "results")
    ap.add_argument("--snippy5-bin", type=str, default=default_env_bin("snippy-bench"))
    ap.add_argument("--snippy4-bin", type=str, default=default_env_bin("snippy4"))
    ap.add_argument("--nasp-bin", type=str, default=default_env_bin("nasp"))
    ap.add_argument("--cfsan-bin", type=str, default=default_env_bin("cfsan"))
    ap.add_argument("--snvphyl-bin", type=str, default=default_env_bin("snvphyl"))
    ap.add_argument("--callers", type=str, default="snippy5,snippy4,nasp,cfsan,snvphyl,bcftools")
    ap.add_argument("--force", action="store_true", help="Re-run callers even if cached outputs exist")
    args = ap.parse_args()
    if args.jobs < 1:
        raise ValueError("--jobs must be >= 1")
    gc_bias = not args.no_gc_bias

    work_dir = args.work / f"seed_{args.seed}"
    work_dir.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)

    env5 = env_with_prefix(args.snippy5_bin.split(":"))
    env4 = env_with_prefix([args.snippy4_bin])
    env_nasp = env_with_prefix([args.nasp_bin])
    env_cfsan = env_with_prefix([args.cfsan_bin])
    env_snvphyl = env_with_prefix([args.snvphyl_bin])
    os.environ["PATH"] = env5["PATH"]

    # 1. Generate reproducible mini-genomes
    genomes_dir = work_dir / "genomes"
    if args.force or not (genomes_dir / "gc50_draft" / "truth.vcf.gz").exists():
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

    datasets = [d.strip() for d in args.datasets.split(",") if d.strip()]
    for ds in datasets:
        if ds not in DATASETS:
            raise ValueError(f"Unknown dataset '{ds}'. Choose from: {', '.join(DATASETS)}")
    callers = [c.strip() for c in args.callers.split(",") if c.strip()]
    genomes = sorted(p.name for p in genomes_dir.iterdir() if p.is_dir())
    categories = [
        ("all", "truth.vcf.gz"),
        ("snp", "truth_snp.vcf.gz"),
        ("small_indel", "truth_small_indel.vcf.gz"),
        ("large_indel", "truth_large_indel.vcf.gz"),
    ]

    t_bench0 = time.perf_counter()
    log(
        f"Benchmark: {len(datasets)} datasets x {len(genomes)} genomes x {len(callers)} callers "
        f"= {len(datasets) * len(genomes) * len(callers)} jobs (jobs={args.jobs}, cpus/job={args.cpus})"
    )

    # Phase 1a: Prepare RTG SDFs and .fai indices once per genome (in parallel)
    sdf_by_genome: dict[str, Path] = {}

    def _prep_genome(gname: str) -> tuple[str, Path]:
        gdir = genomes_dir / gname
        ref_fa = gdir / "ref.fa"
        if not (gdir / "ref.fa.fai").exists():
            run(f"samtools faidx '{ref_fa}'")
        return gname, prepare_sdf(ref_fa, gdir / "ref.sdf")

    with ThreadPoolExecutor(max_workers=min(args.jobs, max(1, len(genomes)))) as ex:
        for gname, sdf_dir in ex.map(_prep_genome, genomes):
            sdf_by_genome[gname] = sdf_dir

    # Phase 1b: Simulate reads for all (dataset, genome) pairs (in parallel)
    sim_tasks: list[tuple[int, str, int, str]] = [
        (didx, ds, gidx, gname)
        for didx, ds in enumerate(datasets)
        for gidx, gname in enumerate(genomes)
    ]
    reads_by_pair: dict[tuple[str, str], tuple[Path, Path | None, float]] = {}

    def _sim_one(task: tuple[int, str, int, str]) -> tuple[str, str, Path, Path | None, float]:
        didx, ds, gidx, gname = task
        dcfg = DATASETS[ds]
        mut_fa = genomes_dir / gname / "mut.fa"
        reads_dir = work_dir / "reads" / gname
        reads_dir.mkdir(parents=True, exist_ok=True)
        qprof1 = dcfg.get("qprof1")
        qprof2 = dcfg.get("qprof2")
        r1, r2, eff_depth = simulate_reads(
            mut_fa,
            reads_dir,
            args.depth,
            args.seed * 1000 + didx * 100 + gidx + 1,
            seq_sys=str(dcfg["seq_sys"]),
            read_len=int(dcfg["read_len"]),
            paired=bool(dcfg["paired"]),
            frag_mean=int(dcfg.get("frag_mean", 350)),
            frag_sd=int(dcfg.get("frag_sd", 50)),
            qprof1=qprof1 if isinstance(qprof1, Path) else None,
            qprof2=qprof2 if isinstance(qprof2, Path) else None,
            gc_bias=gc_bias,
            gc_sigma=args.gc_sigma,
        )
        return ds, gname, r1, r2, eff_depth

    with ThreadPoolExecutor(max_workers=min(args.jobs, max(1, len(sim_tasks)))) as ex:
        for ds, gname, r1, r2, eff_depth in ex.map(_sim_one, sim_tasks):
            reads_by_pair[(ds, gname)] = (r1, r2, eff_depth)

    # Phase 2: Run all (dataset, genome, caller) jobs in a flat pool (slowest callers first)
    slow_priority = {"cfsan": 0, "snvphyl": 1, "nasp": 2, "snippy4": 3, "snippy5": 4, "bcftools": 5}
    call_jobs: list[tuple[str, str, str]] = [
        (ds, gname, caller)
        for ds in datasets
        for gname in genomes
        for caller in callers
    ]
    if args.jobs > 1:
        call_jobs.sort(key=lambda t: (slow_priority.get(t[2], 99), t[0], t[1]))

    def _run_one(job: tuple[str, str, str]) -> tuple[str, str, str, list[dict[str, object]], float]:
        ds, gname, caller = job
        gdir = genomes_dir / gname
        ref_fa = gdir / "ref.fa"
        sdf_dir = sdf_by_genome[gname]
        r1, r2, eff_depth = reads_by_pair[(ds, gname)]
        cdir = work_dir / "runs" / ds / gname / caller
        time_file = cdir / "elapsed_s.txt"
        all_eval_done = (
            not args.force
            and (cdir / "norm.vcf.gz").exists()
            and all((cdir / f"vcfeval_{cat}" / "summary.txt").exists() for cat, _ in categories)
        )
        job_rows: list[dict[str, object]] = []
        if all_eval_done:
            secs = float(time_file.read_text().strip()) if time_file.exists() else 0.0
            log(f"=== Reusing cached {caller} on {ds}/{gname} ===")
            for cat, _ in categories:
                m = parse_vcfeval_summary(cdir / f"vcfeval_{cat}" / "summary.txt")
                job_rows.append({
                    "seed": args.seed,
                    "dataset": ds,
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
            return ds, gname, caller, job_rows, secs

        log(f"=== Running {caller} on {ds}/{gname} (seed={args.seed}, eff_depth={eff_depth:.1f}x) ===")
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

        time_file.write_text(f"{secs:.4f}\n")
        norm_gz = normalize_and_index_vcf(vcf, ref_fa, cdir / "norm.vcf.gz")

        for cat, truth_name in categories:
            truth_gz = gdir / truth_name
            cat_call_gz = filter_call_vcf_by_category(norm_gz, cat, cdir / f"call_{cat}.vcf.gz")
            m = evaluate_vcfeval(truth_gz, cat_call_gz, sdf_dir, cdir / f"vcfeval_{cat}")
            job_rows.append({
                "seed": args.seed,
                "dataset": ds,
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
        return ds, gname, caller, job_rows, secs

    results_by_key: dict[tuple[str, str, str], tuple[list[dict[str, object]], float]] = {}
    if args.jobs == 1:
        for job in call_jobs:
            ds, gname, caller, job_rows, secs = _run_one(job)
            results_by_key[(ds, gname, caller)] = (job_rows, secs)
    else:
        with ThreadPoolExecutor(max_workers=args.jobs) as ex:
            futures = [ex.submit(_run_one, job) for job in call_jobs]
            for fut in as_completed(futures):
                ds, gname, caller, job_rows, secs = fut.result()
                results_by_key[(ds, gname, caller)] = (job_rows, secs)

    # Assemble rows and aggregates in deterministic (datasets, genomes, callers, categories) order
    rows: list[dict[str, object]] = []
    agg: dict[tuple[str, str, str], dict[str, float]] = defaultdict(
        lambda: {"tp": 0, "fp": 0, "fn": 0, "time": 0.0}
    )
    for ds in datasets:
        for gname in genomes:
            for caller in callers:
                job_rows, secs = results_by_key[(ds, gname, caller)]
                for r in job_rows:
                    rows.append(r)
                    cat = str(r["category"])
                    agg[(ds, caller, cat)]["tp"] += int(r["tp"])
                    agg[(ds, caller, cat)]["fp"] += int(r["fp"])
                    agg[(ds, caller, cat)]["fn"] += int(r["fn"])
                    if cat == "all":
                        agg[(ds, caller, cat)]["time"] += secs

    log(f"All {len(call_jobs)} benchmark jobs finished in {time.perf_counter() - t_bench0:.1f}s wall-clock.")

    tsv_path = args.out / f"benchmark_seed{args.seed}.tsv"
    fieldnames = [
        "seed", "dataset", "genome", "eff_depth", "caller", "category",
        "tp", "fp", "fn", "precision", "recall", "f1", "time_s",
    ]
    with tsv_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    def fmt_best(val_str: str, is_best: bool) -> str:
        return f"<u>**{val_str}**</u>" if is_best else val_str

    bias_desc = f"Nextera XT GC bias (sigma={args.gc_sigma})" if gc_bias else "uniform coverage"
    md_lines = [
        f"# Snippy Benchmark Summary (seed={args.seed}, {args.depth}x peak, {len(genomes)} mini-genomes, {bias_desc})",
        "",
    ]
    for ds in datasets:
        dcfg = DATASETS[ds]
        # Compute per-caller metrics for this dataset and sort by All F1 desc, FP asc
        ds_stats: dict[str, dict[str, float]] = {}
        for caller in callers:
            s: dict[str, float] = {}
            for cat, _ in categories:
                d = agg[(ds, caller, cat)]
                p, r, f1 = compute_metrics(int(d["tp"]), int(d["fp"]), int(d["fn"]))
                s[f"{cat}_tp"] = d["tp"]
                s[f"{cat}_fp"] = d["fp"]
                s[f"{cat}_fn"] = d["fn"]
                s[f"{cat}_f1"] = f1
            ds_stats[caller] = s

        ranked = sorted(callers, key=lambda c: (-ds_stats[c]["all_f1"], ds_stats[c]["all_fp"], c))
        best_all_f1 = max(ds_stats[c]["all_f1"] for c in ranked)
        best_all_fp = min(ds_stats[c]["all_fp"] for c in ranked)
        best_snp_f1 = max(ds_stats[c]["snp_f1"] for c in ranked)
        best_si_f1 = max(ds_stats[c]["small_indel_f1"] for c in ranked)
        best_li_f1 = max(ds_stats[c]["large_indel_f1"] for c in ranked)

        md_lines.extend([
            f"## Dataset: `{ds}` — {dcfg['label']}",
            "",
            f"### Aggregate Across All {len(genomes)} Mini-Genomes (sorted by All F1)",
            "",
            "| Caller | All F1 | All TP | All FP | All FN | SNP F1 | Small Indel F1 | Large Indel F1 |",
            "|---|---:|---:|---:|---:|---:|---:|---:|",
        ])
        for c in ranked:
            s = ds_stats[c]
            all_f1_s = fmt_best(f"{s['all_f1']:.4f}", abs(s["all_f1"] - best_all_f1) < 1e-9)
            all_fp_s = fmt_best(str(int(s["all_fp"])), s["all_fp"] == best_all_fp)
            snp_f1_s = fmt_best(f"{s['snp_f1']:.4f}", abs(s["snp_f1"] - best_snp_f1) < 1e-9)
            si_f1_s = fmt_best(f"{s['small_indel_f1']:.4f}", abs(s["small_indel_f1"] - best_si_f1) < 1e-9)
            li_f1_s = fmt_best(
                f"{s['large_indel_f1']:.4f}",
                abs(s["large_indel_f1"] - best_li_f1) < 1e-9 and best_li_f1 > 0,
            )
            md_lines.append(
                f"| `{c}` | {all_f1_s} | {int(s['all_tp'])} | {all_fp_s} | {int(s['all_fn'])} "
                f"| {snp_f1_s} | {si_f1_s} | {li_f1_s} |"
            )

        # Per-genome table: callers as rows (sorted by All F1 top-to-bottom), genomes as columns (best in each column underlined+bold)
        g_f1: dict[tuple[str, str], float] = {}
        g_depth: dict[str, str] = {}
        for gname in genomes:
            for r in rows:
                if r["dataset"] == ds and r["genome"] == gname and r["category"] == "all":
                    g_f1[(str(r["caller"]), gname)] = float(r["f1"])
                    g_depth[gname] = str(r["eff_depth"])
        best_per_g = {g: max(g_f1.get((c, g), 0.0) for c in ranked) for g in genomes}

        md_lines.extend([
            "",
            "### Per-Genome All-Variant F1 (sorted by All F1)",
            "",
            "| Caller | " + " | ".join(f"`{g}` ({g_depth.get(g, '?')}x)" for g in genomes) + " |",
            "|---|" + "|".join("---:" for _ in genomes) + "|",
        ])
        for c in ranked:
            cells = [
                fmt_best(f"{g_f1.get((c, g), 0.0):.4f}", abs(g_f1.get((c, g), 0.0) - best_per_g[g]) < 1e-9)
                for g in genomes
            ]
            md_lines.append(f"| `{c}` | " + " | ".join(cells) + " |")
        md_lines.append("")

    md_text = "\n".join(md_lines) + "\n"
    md_path = args.out / f"summary_seed{args.seed}.md"
    md_path.write_text(md_text)
    print("\n" + md_text)
    print(f"Wrote {tsv_path} and {md_path}")


if __name__ == "__main__":
    main()
