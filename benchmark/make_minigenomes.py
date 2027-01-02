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


def build_minigenome_specs(
    seed: int,
) -> tuple[list[tuple[str, list[tuple[str, str]]]], dict[tuple[str, str], list[tuple[int, str, int]]]]:
    """Build 6 diverse mini-genomes deterministically from seed."""
    rng = random.Random(seed)
    specs: list[tuple[str, list[tuple[str, str]]]] = []
    str_loci_map: dict[tuple[str, str], list[tuple[int, str, int]]] = {}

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
    str_loci_map[("gc50_complex", "chr1")] = str_loci

    # 6. Multi-contig draft-like 50% GC genome (220, 100, 50, 20, 10, 5, 1 kb = 406 kb)
    #    with 1,000 bp inter-contig repeats and higher density of all variant types
    draft_sizes = [220_000, 100_000, 50_000, 20_000, 10_000, 5_000, 1_000]
    draft_seqs = [list(rand_dna(sz, 0.50, rng)) for sz in draft_sizes]

    # Two 1,000 bp inter-contig repeat families shared across contigs (some exact, some ~0.3% diverged)
    rep_a = rand_dna(1_000, 0.50, rng)
    rep_b = rand_dna(1_000, 0.50, rng)
    # rep_a across ctg1 (220k), ctg2 (100k), ctg3 (50k), ctg4 (20k)
    for cidx, offset, diverge in ((0, 40_000, 0), (1, 30_000, 0), (2, 18_000, 3), (3, 7_000, 3)):
        unit = list(rep_a)
        for _ in range(diverge):
            idx = rng.randrange(len(unit))
            unit[idx] = rng.choice(ALT_BASES[unit[idx]])
        draft_seqs[cidx][offset : offset + len(unit)] = unit
    # rep_b across ctg1 (220k), ctg2 (100k), ctg5 (10k), ctg6 (5k)
    for cidx, offset, diverge in ((0, 150_000, 0), (1, 70_000, 3), (4, 4_000, 0), (5, 2_000, 3)):
        unit = list(rep_b)
        for _ in range(diverge):
            idx = rng.randrange(len(unit))
            unit[idx] = rng.choice(ALT_BASES[unit[idx]])
        draft_seqs[cidx][offset : offset + len(unit)] = unit

    # Plant STR loci on ctg1 (15 loci) and ctg2 (10 loci)
    for cidx, count, step in ((0, 15, 13_000), (1, 10, 8_500)):
        c_loci: list[tuple[int, str, int]] = []
        for i in range(count):
            pos = 5_000 + i * step
            # Avoid overlapping the 1 kb repeats
            if cidx == 0 and (39_500 <= pos <= 41_500 or 149_500 <= pos <= 151_500):
                pos += 3_000
            if cidx == 1 and (29_500 <= pos <= 31_500 or 69_500 <= pos <= 71_500):
                pos += 3_000
            motif_len = rng.choice((3, 4, 5, 6))
            while True:
                motif = rand_dna(motif_len, 0.50, rng)
                if len(set(motif)) >= 2:
                    break
            copies = rng.randint(4, 6)
            tract = list(motif * copies)
            draft_seqs[cidx][pos : pos + len(tract)] = tract
            c_loci.append((pos, motif, copies))
        str_loci_map[("gc50_draft", f"ctg{cidx + 1}")] = c_loci

    specs.append((
        "gc50_draft",
        [(f"ctg{i + 1}", "".join(s)) for i, s in enumerate(draft_seqs)],
    ))

    return specs, str_loci_map


def mutate_contig(
    chrom: str,
    seq: str,
    snp_rate: float,
    indel_rate: float,
    min_spacing: int,
    rng: random.Random,
    str_loci: list[tuple[int, str, int]] | None = None,
    complex_count: int = 0,
) -> tuple[str, list[tuple[str, int, str, str, str]]]:
    """Introduce non-overlapping SNPs, multi-size indels, and optional STRs/complex variants on one contig."""
    n = len(seq)
    occupied = bytearray(n)
    events: list[tuple[int, int, str, str]] = []  # (0-based pos, ref_len, alt, category)
    snp_margin = min(500, max(100, n // 10))

    # 0. Planted STR expansions/contractions + MNPs + complex delins
    if str_loci:
        n_exp = int(round(len(str_loci) * 0.7))
        for i, (spos, motif, copies) in enumerate(str_loci):
            tract_len = len(motif) * copies
            pad_s = max(0, spos - min_spacing)
            pad_e = min(n, spos + tract_len + min_spacing)
            if any(occupied[pad_s:pad_e]):
                continue
            for p in range(pad_s, pad_e):
                occupied[p] = 1
            if i < n_exp:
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

    if complex_count > 0 and n > 2 * snp_margin + 20:
        # complex_count MNPs (2-4 bp) + complex_count unequal-length complex substitutions (delins)
        for kind in ("mnp", "delins"):
            placed = 0
            attempts = 0
            while placed < complex_count and attempts < max(500, complex_count * 50):
                attempts += 1
                ref_len = rng.randint(2, 4) if kind == "mnp" else rng.randint(3, 6)
                pos = rng.randint(snp_margin, n - snp_margin - ref_len)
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
    n_indels = max(1 if n < 5_000 else 4, int(round(n * indel_rate)))
    buckets = INDEL_BUCKETS if n >= 5_000 else [b for b in INDEL_BUCKETS if b[0] == "small_indel"]
    placed = 0
    attempts = 0
    while placed < n_indels and attempts < n_indels * 50:
        attempts += 1
        cat, lo, hi = buckets[placed % len(buckets)]
        length = rng.randint(lo, hi)
        is_ins = (placed // len(buckets)) % 2 == 0
        ref_len = 1 if is_ins else length + 1
        margin = min(600, max(100, hi + 100)) if n < 5_000 else max(600, hi + 100)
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
        if n <= 2 * snp_margin + 1:
            break
        pos = rng.randint(snp_margin, n - snp_margin)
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
    specs, str_loci_map = build_minigenome_specs(args.seed)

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
            is_draft = (gname == "gc50_draft")
            snp_r = args.snp_rate * 3.0 if is_draft else args.snp_rate
            indel_r = args.indel_rate * 3.0 if is_draft else args.indel_rate
            spacing = min(args.min_spacing, 25) if is_draft else args.min_spacing
            cpx_n = 0
            if gname == "gc50_complex" and chrom == "chr1":
                cpx_n = 10
            elif is_draft and len(seq) >= 10_000:
                cpx_n = max(2, int(round(len(seq) / 15_000)))
            mseq, recs = mutate_contig(
                chrom,
                seq,
                snp_r,
                indel_r,
                spacing,
                rng,
                str_loci=str_loci_map.get((gname, chrom)),
                complex_count=cpx_n,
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
