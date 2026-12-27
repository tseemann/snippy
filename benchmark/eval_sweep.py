#!/usr/bin/env python3
"""
Sweep (mincov, minfrac) thresholds on a Snippy output directory (snps.bam + snps.raw.vcf),
evaluate candidate auto-(mincov, minfrac) formulas, and optionally compare against a
baseline bcftools call VCF using rtg vcfeval (with bcftools isec fallback).
"""

import argparse
import concurrent.futures
import gzip
import math
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path

BASE_RE = re.compile(r"\^.|[$]|[\+\-]([0-9]+)")


def run(cmd: list[str], capture: bool = False) -> str:
    res = subprocess.run(
        cmd,
        check=True,
        text=True,
        stdout=subprocess.PIPE if capture else subprocess.DEVNULL,
        stderr=subprocess.PIPE,
    )
    return res.stdout if capture else ""


def parse_pileup_bases(bases: str, ref_base: str) -> list[str]:
    """Parse samtools mpileup base string into uppercase A/C/G/T calls."""
    out: list[str] = []
    i = 0
    n = len(bases)
    ref_u = ref_base.upper()
    while i < n:
        c = bases[i]
        if c == "^":
            i += 2  # skip '^' and mapping quality char
            continue
        if c == "$":
            i += 1
            continue
        if c in "+-":
            i += 1
            num = []
            while i < n and bases[i].isdigit():
                num.append(bases[i])
                i += 1
            i += int("".join(num)) if num else 0
            continue
        if c in ".,":
            if ref_u in "ACGT":
                out.append(ref_u)
        elif c.upper() in "ACGT":
            out.append(c.upper())
        i += 1
    return out


def estimate_bam_stats(
    bam: Path, ref: Path, mapqual: int, basequal: int, sample_bp: int = 100_000
) -> tuple[float, float]:
    """
    Estimate chromosomal median depth and consensus-based sequencing error rate
    from a fast mpileup subsample on the largest contig.
    """
    fai = Path(f"{ref}.fai")
    if not fai.exists():
        run(["samtools", "faidx", str(ref)])
    largest_chrom = ""
    largest_len = 0
    with fai.open() as fh:
        for line in fh:
            cols = line.strip().split("\t")
            clen = int(cols[1])
            if clen > largest_len:
                largest_len = clen
                largest_chrom = cols[0]

    region = f"{largest_chrom}:1-{min(sample_bp, largest_len)}"
    proc = subprocess.Popen(
        [
            "samtools",
            "mpileup",
            "-r",
            region,
            "-f",
            str(ref),
            "-q",
            str(mapqual),
            "-Q",
            str(basequal),
            "-d",
            "0",
            str(bam),
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
    )
    depths: list[int] = []
    err_bases = 0
    tot_bases = 0
    assert proc.stdout is not None
    for line in proc.stdout:
        cols = line.rstrip("\n").split("\t")
        if len(cols) < 5:
            continue
        ref_b = cols[2]
        dp = int(cols[3])
        depths.append(dp)
        if dp >= 20:
            calls = parse_pileup_bases(cols[4], ref_b)
            if len(calls) >= 20:
                counts = {b: calls.count(b) for b in "ACGT"}
                maj = max(counts.values())
                if maj / len(calls) >= 0.85:  # exclude obvious het/CNV sites
                    err_bases += len(calls) - maj
                    tot_bases += len(calls)
    proc.wait()

    med_depth = float(statistics.median(depths)) if depths else 0.0
    err_rate = (err_bases / tot_bases) if tot_bases > 0 else 0.005
    return med_depth, err_rate


def auto_thresholds(med_depth: float, err_rate: float, depth_frac: float = 0.15) -> tuple[int, float]:
    """Compute candidate auto (mincov, minfrac) from median depth and empirical error rate."""
    mincov = max(4, min(20, int(round(depth_frac * med_depth))))
    eff_err = max(err_rate, 0.005)
    d_eff = max(med_depth, 1.0)
    raw_frac = 1.0 - (eff_err + 4.0 * math.sqrt(eff_err * (1.0 - eff_err) / d_eff))
    minfrac = round(max(0.75, min(0.95, raw_frac)), 3)
    return mincov, minfrac


def bgzip_and_index(vcf_in: Path, vcf_gz: Path) -> None:
    run(["bcftools", "view", "-Oz", "-o", str(vcf_gz), str(vcf_in)])
    run(["bcftools", "index", "-f", "-t", str(vcf_gz)])


def count_vcf_types(path: Path) -> tuple[int, int, int]:
    """Return (all, snp, indel) record counts from a .vcf or .vcf.gz file."""
    n_all = n_snp = n_indel = 0
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.split("\t", 5)
            ref, alt = cols[3], cols[4].split(",")[0]
            n_all += 1
            if len(ref) == len(alt):
                n_snp += 1
            else:
                n_indel += 1
    return n_all, n_snp, n_indel


def metrics_from_counts(tp: int, fp: int, fn: int) -> tuple[int, int, int, float, float, float]:
    prec = tp / (tp + fp) if (tp + fp) else 0.0
    rec = tp / (tp + fn) if (tp + fn) else 0.0
    f1 = (2 * prec * rec / (prec + rec)) if (prec + rec) else 0.0
    return (tp, fp, fn, prec, rec, f1)


def eval_vcfeval(
    truth_gz: Path, call_gz: Path, sdf_dir: Path, work_dir: Path
) -> dict[str, tuple[int, int, int, float, float, float]]:
    """Evaluate ALL, SNP, and INDEL metrics using a single rtg vcfeval invocation."""
    out_dir = work_dir / "vcfeval"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    run(
        [
            "rtg",
            "vcfeval",
            "-b",
            str(truth_gz),
            "-c",
            str(call_gz),
            "-t",
            str(sdf_dir),
            "-o",
            str(out_dir),
            "--squash-ploidy",
            "-T",
            "1",
        ]
    )
    tp_all, tp_snp, tp_indel = count_vcf_types(out_dir / "tp-baseline.vcf.gz")
    fp_all, fp_snp, fp_indel = count_vcf_types(out_dir / "fp.vcf.gz")
    fn_all, fn_snp, fn_indel = count_vcf_types(out_dir / "fn.vcf.gz")
    return {
        "all": metrics_from_counts(tp_all, fp_all, fn_all),
        "snp": metrics_from_counts(tp_snp, fp_snp, fn_snp),
        "indel": metrics_from_counts(tp_indel, fp_indel, fn_indel),
    }


def eval_isec(
    truth_gz: Path, call_gz: Path, work_dir: Path
) -> dict[str, tuple[int, int, int, float, float, float]]:
    """Fallback evaluator using a single bcftools isec invocation."""
    isec_dir = work_dir / "isec"
    if isec_dir.exists():
        shutil.rmtree(isec_dir)
    run(["bcftools", "isec", "-p", str(isec_dir), str(truth_gz), str(call_gz)])
    fn_all, fn_snp, fn_indel = count_vcf_types(isec_dir / "0000.vcf")
    fp_all, fp_snp, fp_indel = count_vcf_types(isec_dir / "0001.vcf")
    tp_all, tp_snp, tp_indel = count_vcf_types(isec_dir / "0002.vcf")
    return {
        "all": metrics_from_counts(tp_all, fp_all, fn_all),
        "snp": metrics_from_counts(tp_snp, fp_snp, fn_snp),
        "indel": metrics_from_counts(tp_indel, fp_indel, fn_indel),
    }


def compute_depth_histogram(bam: Path, mapqual: int, basequal: int) -> tuple[int, dict[int, int]]:
    """Run samtools depth -aa once and return (total_bp, depth -> site_count histogram)."""
    proc = subprocess.Popen(
        ["samtools", "depth", "-aa", "-q", str(basequal), "-Q", str(mapqual), "-d", "0", str(bam)],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
    )
    hist: dict[int, int] = {}
    total_bp = 0
    assert proc.stdout is not None
    for line in proc.stdout:
        dp = int(line.rsplit("\t", 1)[1])
        hist[dp] = hist.get(dp, 0) + 1
        total_bp += 1
    proc.wait()
    return total_bp, hist


def pct_masked(
    total_bp: int,
    depth_hist: dict[int, int],
    raw_vcf: Path,
    mincov: int,
    minfrac: float,
    minqual: float,
) -> float:
    """Estimate % of genome masked as '-' (0 cov), 'N' (< mincov), or 'n' (het/low-qual/low-minfrac)."""
    if total_bp == 0:
        return 0.0
    low_or_zero = sum(cnt for dp, cnt in depth_hist.items() if dp < mincov)
    het_filter = f'GT="het" || QUAL<{minqual}'
    if minfrac > 0:
        het_filter += f" || (FMT/AO)/(FMT/DP)<{minfrac}"
    out = run(
        ["bcftools", "query", "-i", het_filter, "-f", "%REF\n", str(raw_vcf)],
        capture=True,
    )
    het_bp = sum(len(ln.strip()) for ln in out.splitlines() if ln.strip())
    return min(100.0, 100.0 * (low_or_zero + het_bp) / total_bp)


def main() -> None:
    ap = argparse.ArgumentParser(description="Benchmark Snippy (mincov, minfrac) sweep vs bcftools.")
    ap.add_argument("--ref", required=True, type=Path)
    ap.add_argument("--truth-vcf", required=True, type=Path)
    ap.add_argument("--snippy-dir", required=True, type=Path)
    ap.add_argument("--bcftools-vcf", type=Path, help="Optional baseline bcftools VCF")
    ap.add_argument("--mincovs", default="4,6,8,10,15,20")
    ap.add_argument("--minfracs", default="0,0.80,0.85,0.90,0.95")
    ap.add_argument("--minqual", type=float, default=100.0)
    ap.add_argument("--mapqual", type=int, default=60)
    ap.add_argument("--basequal", type=int, default=13)
    ap.add_argument("--label", default="sample")
    ap.add_argument("--snippy-time", type=float, default=0.0)
    ap.add_argument("--bcftools-time", type=float, default=0.0)
    ap.add_argument("--cpus", type=int, default=4)
    ap.add_argument("--out-tsv", required=True, type=Path)
    args = ap.parse_args()

    bam = args.snippy_dir / "snps.bam"
    raw_vcf = args.snippy_dir / "snps.raw.vcf"
    for p in (args.ref, args.truth_vcf, bam, raw_vcf):
        if not p.exists():
            sys.exit(f"ERROR: Missing required input: {p}")

    has_rtg = shutil.which("rtg") is not None
    med_depth, err_rate = estimate_bam_stats(bam, args.ref, args.mapqual, args.basequal)
    auto10_cov, auto10_frac = auto_thresholds(med_depth, err_rate, depth_frac=0.10)
    auto15_cov, auto15_frac = auto_thresholds(med_depth, err_rate, depth_frac=0.15)
    print(
        f"[{args.label}] BAM stats: median_depth={med_depth:.1f}x, est_err={err_rate*100:.3f}%, "
        f"auto10=({auto10_cov},{auto10_frac}), auto15=({auto15_cov},{auto15_frac}), "
        f"evaluator={'rtg vcfeval' if has_rtg else 'bcftools isec'}",
        file=sys.stderr,
    )

    total_bp, depth_hist = compute_depth_histogram(bam, args.mapqual, args.basequal)

    mincovs = [int(x) for x in args.mincovs.split(",") if x.strip()]
    minfracs = [float(x) for x in args.minfracs.split(",") if x.strip()]

    configs: list[tuple[str, int, float]] = []
    for mc in mincovs:
        for mf in minfracs:
            configs.append(("snippy_grid", mc, mf))
    configs.append(("snippy_auto10", auto10_cov, auto10_frac))
    configs.append(("snippy_auto15", auto15_cov, auto15_frac))

    header = [
        "label", "method", "mincov", "minfrac", "med_depth", "est_err", "pct_masked", "runtime_s",
        "all_tp", "all_fp", "all_fn", "all_prec", "all_rec", "all_f1",
        "snp_tp", "snp_fp", "snp_fn", "snp_f1",
        "indel_tp", "indel_fp", "indel_fn", "indel_f1",
    ]
    rows_out: list[list[str]] = []

    with tempfile.TemporaryDirectory(prefix="snippy_bench_") as tmp:
        tdir = Path(tmp)
        truth_gz = tdir / "truth.vcf.gz"
        bgzip_and_index(args.truth_vcf, truth_gz)

        sdf_dir = tdir / "ref.sdf"
        if has_rtg:
            run(["rtg", "format", "-o", str(sdf_dir), str(args.ref)])

        def evaluate(call_gz: Path, work: Path):
            return eval_vcfeval(truth_gz, call_gz, sdf_dir, work) if has_rtg else eval_isec(truth_gz, call_gz, work)

        def eval_one(item: tuple[int, str, int, float]) -> list[str]:
            idx, method, mc, mf = item
            work = tdir / f"cfg_{idx}"
            work.mkdir()
            filt_expr = f'FMT/GT="1/1" && QUAL>={args.minqual} && FMT/DP>={mc} && (FMT/AO)/(FMT/DP)>={mf}'
            call_gz = work / "call.vcf.gz"
            p1 = subprocess.Popen(
                ["bcftools", "view", "--include", filt_expr, "-Ou", str(raw_vcf)],
                stdout=subprocess.PIPE,
                stderr=subprocess.DEVNULL,
            )
            p2 = subprocess.Popen(
                ["bcftools", "norm", "-f", str(args.ref), "-Oz", "-o", str(call_gz), "-"],
                stdin=p1.stdout,
                stderr=subprocess.DEVNULL,
            )
            assert p1.stdout is not None
            p1.stdout.close()
            p2.wait()
            p1.wait()
            if p2.returncode != 0:
                raise RuntimeError(f"bcftools norm failed for {method} ({mc}, {mf})")
            run(["bcftools", "index", "-f", "-t", str(call_gz)])

            metrics = evaluate(call_gz, work)
            masked = pct_masked(total_bp, depth_hist, raw_vcf, mc, mf, args.minqual)
            a_tp, a_fp, a_fn, a_p, a_r, a_f1 = metrics["all"]
            s_tp, s_fp, s_fn, _, _, s_f1 = metrics["snp"]
            i_tp, i_fp, i_fn, _, _, i_f1 = metrics["indel"]
            return [
                args.label, method, str(mc), f"{mf:.3f}", f"{med_depth:.1f}", f"{err_rate:.5f}",
                f"{masked:.3f}", f"{args.snippy_time:.2f}",
                str(a_tp), str(a_fp), str(a_fn), f"{a_p:.4f}", f"{a_r:.4f}", f"{a_f1:.4f}",
                str(s_tp), str(s_fp), str(s_fn), f"{s_f1:.4f}",
                str(i_tp), str(i_fp), str(i_fn), f"{i_f1:.4f}",
            ]

        work_items = [(i, m, mc, mf) for i, (m, mc, mf) in enumerate(configs)]
        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.cpus)) as ex:
            rows_out.extend(ex.map(eval_one, work_items))

        if args.bcftools_vcf and args.bcftools_vcf.exists():
            work = tdir / "cfg_bcftools"
            work.mkdir()
            call_gz = work / "bcftools.vcf.gz"
            bgzip_and_index(args.bcftools_vcf, call_gz)
            metrics = evaluate(call_gz, work)
            a_tp, a_fp, a_fn, a_p, a_r, a_f1 = metrics["all"]
            s_tp, s_fp, s_fn, _, _, s_f1 = metrics["snp"]
            i_tp, i_fp, i_fn, _, _, i_f1 = metrics["indel"]
            rows_out.append([
                args.label, "bcftools_call", "-", "-", f"{med_depth:.1f}", f"{err_rate:.5f}",
                "-", f"{args.bcftools_time:.2f}",
                str(a_tp), str(a_fp), str(a_fn), f"{a_p:.4f}", f"{a_r:.4f}", f"{a_f1:.4f}",
                str(s_tp), str(s_fp), str(s_fn), f"{s_f1:.4f}",
                str(i_tp), str(i_fp), str(i_fn), f"{i_f1:.4f}",
            ])

    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with args.out_tsv.open("w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows_out:
            fh.write("\t".join(r) + "\n")


if __name__ == "__main__":
    main()
