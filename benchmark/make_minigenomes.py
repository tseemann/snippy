#!/usr/bin/env python3
"""
Generate a reproducible series of synthetic microbial mini-genomes with known
SNPs and multi-size INDELs (1-5 bp, 6-20 bp, 30-100 bp, 101-250 bp).

For each mini-genome, writes:
  - ref.fa
  - mut.fa
  - truth.vcf.gz (+ .tbi)              : all truth variants
  - truth_snp.vcf.gz (+ .tbi)          : SNPs only
  - truth_small_indel.vcf.gz (+ .tbi)  : indels 1-20 bp
  - truth_large_indel.vcf.gz (+ .tbi)  : indels 30-250 bp
"""

from __future__ import annotations

import argparse
import random
import subprocess
from pathlib import Path

BASES = ("A", "C", "G", "T")
ALT_BASES = {b: tuple(x for x in BASES if x != b) for b in BASES}

# Indel size buckets (equal probability across buckets):
#   small: 1-5 bp, 6-20 bp
#   large: 30-100 bp, 101-250 bp
INDEL_BUCKETS = [
    ("small_indel", 1, 5),
    ("small_indel", 6, 20),
    ("large_indel", 30, 100),
    ("large_indel", 101, 250),
]


def rand_dna(length: int, gc: float, rng: random.Random) -> str:
    at_p = (1.0 - gc) / 2.0
    gc_p = gc / 2.0
    weights = [at_p, gc_p, gc_p, at_p]  # A, C, G, T
    return "".join(rng.choices(BASES, weights=weights, k=length))


def build_minigenome_specs(seed: int) -> tuple[list[tuple[str, list[tuple[str, str]]]], list[tuple[int, str, int]]]:
    """Build 5 diverse mini-genomes deterministically from seed."""
    rng = random.Random(seed)
    specs: list[tuple[str, list[tuple[str, str]]]] = []

    # 1. Low GC (35% GC, e.g. S. aureus / E. faecium-like) + plasmid
    specs.append((
        "gc35_low",
        [
            ("chr1", rand_dna(200_000, 0.35, rng)),
            ("plasmid1", rand_dna(20_000, 0.33, rng)),
        ],
    ))

    # 2. Mid GC (50% GC, e.g. E. coli / Salmonella-like) + plasmid
    specs.append((
        "gc50_mid",
        [
            ("chr1", rand_dna(200_000, 0.50, rng)),
            ("plasmid1", rand_dna(20_000, 0.48, rng)),
        ],
    ))

    # 3. High GC (65% GC, e.g. M. tuberculosis / B. pseudomallei-like) + plasmid
    specs.append((
        "gc65_high",
        [
            ("chr1", rand_dna(200_000, 0.65, rng)),
            ("plasmid1", rand_dna(20_000, 0.63, rng)),
        ],
    ))

    # 4. Repeat-rich 50% GC genome (5 copies of a 1.2 kb IS-like repeat + homopolymers)
    chr_rep = list(rand_dna(200_000, 0.50, rng))
    repeat_unit = rand_dna(1_200, 0.50, rng)
    for offset in (25_000, 65_000, 105_000, 145_000, 175_000):
        # Introduce ~0.5% divergence in copies 2..5 to mimic real IS elements
        unit = list(repeat_unit)
        if offset > 25_000:
            for _ in range(6):
                idx = rng.randrange(len(unit))
                unit[idx] = rng.choice(ALT_BASES[unit[idx]])
        chr_rep[offset : offset + len(unit)] = unit
    # Sprinkle 10-12 bp homopolymer tracts
    for pos in range(10_000, 195_000, 15_000):
        base = rng.choice(BASES)
        chr_rep[pos : pos + 10] = [base] * 10
    specs.append(("gc50_repeats", [("chr1", "".join(chr_rep))]))

    # 5. Complex-variant & STR-rich 50% GC genome (20 planted 3-6 bp tandem repeat loci)
    chr_cpx = list(rand_dna(200_000, 0.50, rng))
    str_loci: list[tuple[int, str, int]] = []
    for i in range(20):
        pos = 6_000 + i * 9_200
        motif_len = rng.choice((3, 4, 5, 6))
        # Build non-homopolymer repeat motif
        while True:
            motif = rand_dna(motif_len, 0.50, rng)
            if len(set(motif)) >= 2:
                break
        copies = rng.randint(4, 6)
        tract = list(motif * copies)
        chr_cpx[pos : pos + len(tract)] = tract
        str_loci.append((pos, motif, copies))
    specs.append(("gc50_complex", [("chr1", "".join(chr_cpx))]))

    return specs, str_loci


def mutate_contig(
    chrom: str,
    seq: str,
    snp_rate: float,
    indel_rate: float,
    min_spacing: int,
    rng: random.Random,
    str_loci: list[tuple[int, str, int]] | None = None,
    add_complex: bool = False,
) -> tuple[str, list[tuple[str, int, str, str, str]]]:
    """Introduce non-overlapping SNPs, multi-size indels, and optional STRs/complex variants on one contig."""
    n = len(seq)
    occupied = bytearray(n)
    events: list[tuple[int, int, str, str]] = []  # (0-based pos, ref_len, alt, category)

    # 0. Planted STR expansions/contractions + MNPs + complex delins (gc50_complex)
    if str_loci:
        for i, (spos, motif, copies) in enumerate(str_loci):
            tract_len = len(motif) * copies
            pad_s = max(0, spos - min_spacing)
            pad_e = min(n, spos + tract_len + min_spacing)
            if any(occupied[pad_s:pad_e]):
                continue
            for p in range(pad_s, pad_e):
                occupied[p] = 1
            if i < 14:
                # Expansion: +1 to +3 repeat units (anchor at spos-1)
                delta = rng.randint(1, 3)
                ins_seq = motif * delta
                anc = seq[spos - 1]
                events.append((spos - 1, 1, anc + ins_seq, "small_indel"))
            else:
                # Contraction: -1 to -2 repeat units (anchor at spos-1)
                delta = rng.randint(1, 2)
                del_len = len(motif) * delta
                anc = seq[spos - 1]
                events.append((spos - 1, 1 + del_len, anc, "small_indel"))

    if add_complex:
        # 10 MNPs (2-4 bp) + 10 unequal-length complex substitutions (delins)
        for kind in ("mnp", "delins"):
            placed = 0
            attempts = 0
            while placed < 10 and attempts < 500:
                attempts += 1
                ref_len = rng.randint(2, 4) if kind == "mnp" else rng.randint(3, 6)
                pos = rng.randint(500, n - 500 - ref_len)
                pad_s = max(0, pos - min_spacing)
                pad_e = min(n, pos + ref_len + min_spacing)
                if any(occupied[pad_s:pad_e]):
                    continue
                ref_slice = seq[pos : pos + ref_len]
                if any(b not in BASES for b in ref_slice):
                    continue
                for p in range(pad_s, pad_e):
                    occupied[p] = 1
                if kind == "mnp":
                    alt = "".join(rng.choice(ALT_BASES[b]) for b in ref_slice)
                else:
                    alt_len = rng.choice([l for l in range(2, 8) if l != ref_len])
                    # Ensure first and last bases differ from ref so bcftools norm keeps it complex
                    first_b = rng.choice(ALT_BASES[ref_slice[0]])
                    last_b = rng.choice(ALT_BASES[ref_slice[-1]])
                    mid = "".join(rng.choice(BASES) for _ in range(max(0, alt_len - 2)))
                    alt = first_b + mid + last_b
                events.append((pos, ref_len, alt, "complex"))
                placed += 1

    # 1. Multi-size indels (half DEL, half INS across the 4 size buckets)
    n_indels = max(4, int(round(n * indel_rate)))
    placed = 0
    attempts = 0
    while placed < n_indels and attempts < n_indels * 50:
        attempts += 1
        cat, lo, hi = INDEL_BUCKETS[placed % len(INDEL_BUCKETS)]
        length = rng.randint(lo, hi)
        is_ins = (placed // len(INDEL_BUCKETS)) % 2 == 0
        ref_len = 1 if is_ins else length + 1
        margin = max(600, hi + 100)
        if n <= 2 * margin + ref_len:
            break
        pos = rng.randint(margin, n - margin - ref_len)
        pad_s = max(0, pos - min_spacing)
        pad_e = min(n, pos + ref_len + min_spacing)
        if any(occupied[pad_s:pad_e]):
            continue
        ref_slice = seq[pos : pos + ref_len]
        if any(b not in BASES for b in ref_slice):
            continue
        for p in range(pad_s, pad_e):
            occupied[p] = 1
        if is_ins:
            ins_seq = "".join(rng.choice(BASES) for _ in range(length))
            events.append((pos, 1, ref_slice + ins_seq, cat))
        else:
            events.append((pos, ref_len, ref_slice[0], cat))
        placed += 1

    # 2. SNPs
    n_snps = int(round(n * snp_rate))
    placed = 0
    attempts = 0
    while placed < n_snps and attempts < max(200, n_snps * 25):
        attempts += 1
        pos = rng.randint(500, n - 500)
        pad_s = max(0, pos - min_spacing)
        pad_e = min(n, pos + 1 + min_spacing)
        if any(occupied[pad_s:pad_e]):
            continue
        ref_b = seq[pos]
        if ref_b not in BASES:
            continue
        for p in range(pad_s, pad_e):
            occupied[p] = 1
        alt_b = rng.choice(ALT_BASES[ref_b])
        events.append((pos, 1, alt_b, "snp"))
        placed += 1

    # Apply edits from right to left to build mutated sequence
    events.sort(key=lambda x: x[0])
    mut_parts: list[str] = []
    cursor = 0
    records: list[tuple[str, int, str, str, str]] = []
    for pos, ref_len, alt, cat in events:
        mut_parts.append(seq[cursor:pos])
        mut_parts.append(alt)
        cursor = pos + ref_len
        ref_allele = seq[pos : pos + ref_len]
        records.append((chrom, pos + 1, ref_allele, alt, cat))
    mut_parts.append(seq[cursor:])
    return "".join(mut_parts), records


def write_fasta(path: Path, contigs: list[tuple[str, str]], width: int = 80) -> None:
    with path.open("w") as fh:
        for name, seq in contigs:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i : i + width] + "\n")


def write_and_index_vcf(
    vcf_gz: Path,
    ref_fa: Path,
    contigs: list[tuple[str, str]],
    records: list[tuple[str, int, str, str, str]],
) -> None:
    raw_vcf = vcf_gz.with_suffix("")  # .vcf
    with raw_vcf.open("w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        for name, seq in contigs:
            fh.write(f"##contig=<ID={name},length={len(seq)}>\n")
        fh.write('##INFO=<ID=CAT,Number=1,Type=String,Description="Truth category">\n')
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\n")
        for chrom, pos, ref, alt, cat in records:
            fh.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t100\tPASS\tCAT={cat}\tGT\t1/1\n")

    # Left-align & normalize with bcftools, bgzip, and tabix-index
    cmd = f"bcftools norm -f '{ref_fa}' '{raw_vcf}' -Oz -o '{vcf_gz}' && tabix -f -p vcf '{vcf_gz}'"
    subprocess.run(["bash", "-o", "pipefail", "-c", cmd], check=True)
    raw_vcf.unlink()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--snp-rate", type=float, default=0.002)
    ap.add_argument("--indel-rate", type=float, default=0.0002)
    ap.add_argument("--min-spacing", type=int, default=50)
    args = ap.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    specs, str_loci = build_minigenome_specs(args.seed)

    for idx, (gname, contigs) in enumerate(specs):
        gdir = args.outdir / gname
        gdir.mkdir(parents=True, exist_ok=True)
        rng = random.Random(args.seed * 1000 + idx + 1)

        ref_fa = gdir / "ref.fa"
        mut_fa = gdir / "mut.fa"
        write_fasta(ref_fa, contigs)
        subprocess.run(["samtools", "faidx", str(ref_fa)], check=True)

        mut_contigs: list[tuple[str, str]] = []
        all_recs: list[tuple[str, int, str, str, str]] = []
        for chrom, seq in contigs:
            is_cpx = (gname == "gc50_complex" and chrom == "chr1")
            mseq, recs = mutate_contig(
                chrom,
                seq,
                args.snp_rate,
                args.indel_rate,
                args.min_spacing,
                rng,
                str_loci=str_loci if is_cpx else None,
                add_complex=is_cpx,
            )
            mut_contigs.append((chrom, mseq))
            all_recs.extend(recs)
        write_fasta(mut_fa, mut_contigs)

        write_and_index_vcf(gdir / "truth.vcf.gz", ref_fa, contigs, all_recs)
        write_and_index_vcf(
            gdir / "truth_snp.vcf.gz",
            ref_fa,
            contigs,
            [r for r in all_recs if r[4] == "snp"],
        )
        write_and_index_vcf(
            gdir / "truth_small_indel.vcf.gz",
            ref_fa,
            contigs,
            [r for r in all_recs if r[4] == "small_indel"],
        )
        write_and_index_vcf(
            gdir / "truth_large_indel.vcf.gz",
            ref_fa,
            contigs,
            [r for r in all_recs if r[4] == "large_indel"],
        )

        counts = {c: sum(1 for r in all_recs if r[4] == c) for c in ("snp", "small_indel", "large_indel", "complex")}
        print(
            f"[{gname}] total={len(all_recs)} snp={counts['snp']} small_indel={counts['small_indel']} "
            f"large_indel={counts['large_indel']} complex={counts['complex']}"
        )


if __name__ == "__main__":
    main()
