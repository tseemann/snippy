#!/usr/bin/env python3
"""
Simulate known SNPs, small indels, and optional large deletions on a FASTA reference.

Outputs:
  - Mutated genome FASTA (--out-fasta)
  - Ground-truth VCFv4.2 (--out-vcf) for SNPs and small indels
  - Optional BED of large deleted regions (--out-del-bed)
"""

import argparse
import random
import sys
from pathlib import Path

BASES = ("A", "C", "G", "T")
ALT_BASES = {b: tuple(x for x in BASES if x != b) for b in BASES}


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = None
    chunks: list[str] = []
    with path.open() as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks).upper()))
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks).upper()))
    return records


def write_fasta(path: Path, records: list[tuple[str, str]], width: int = 80) -> None:
    with path.open("w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i : i + width] + "\n")


def mutate_contig(
    chrom: str,
    seq: str,
    snp_rate: float,
    indel_rate: float,
    max_indel_len: int,
    large_dels: int,
    large_del_len: int,
    min_spacing: int,
    rng: random.Random,
) -> tuple[str, list[tuple[str, int, str, str, str]], list[tuple[str, int, int]]]:
    """Apply non-overlapping SNPs, small indels, and optional large deletions."""
    n = len(seq)
    occupied = bytearray(n)
    events: list[tuple[int, int, str, str]] = []  # (0-based start, ref_len, alt_seq, vtype)
    del_regions: list[tuple[str, int, int]] = []

    # 1. Optional large deletions (useful for exposing mismapping FPs at low mincov)
    if large_dels > 0 and n > large_del_len * (large_dels + 2):
        margin = max(1000, large_del_len)
        attempts = 0
        placed = 0
        while placed < large_dels and attempts < large_dels * 50:
            attempts += 1
            start = rng.randint(margin, n - margin - large_del_len)
            end = start + large_del_len
            pad_s = max(0, start - min_spacing)
            pad_e = min(n, end + min_spacing)
            if any(occupied[pad_s:pad_e]):
                continue
            for p in range(pad_s, pad_e):
                occupied[p] = 1
            # Keep anchor base at start - 1
            anchor = seq[start - 1]
            if anchor not in BASES:
                continue
            events.append((start - 1, large_del_len + 1, anchor, "large_del"))
            del_regions.append((chrom, start, end))
            placed += 1

    # 2. Small indels (half insertions, half deletions, 1..max_indel_len bp)
    n_indels = int(round(n * indel_rate))
    attempts = 0
    placed = 0
    while placed < n_indels and attempts < max(100, n_indels * 20):
        attempts += 1
        pos = rng.randint(1, n - max_indel_len - 2)
        if seq[pos] not in BASES:
            continue
        length = rng.randint(1, max_indel_len)
        is_ins = rng.random() < 0.5
        ref_len = 1 if is_ins else length + 1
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
            events.append((pos, 1, ref_slice + ins_seq, "ins"))
        else:
            events.append((pos, ref_len, ref_slice[0], "del"))
        placed += 1

    # 3. SNPs
    n_snps = int(round(n * snp_rate))
    attempts = 0
    placed = 0
    while placed < n_snps and attempts < max(100, n_snps * 20):
        attempts += 1
        pos = rng.randint(1, n - 2)
        b = seq[pos]
        if b not in BASES:
            continue
        pad_s = max(0, pos - min_spacing)
        pad_e = min(n, pos + 1 + min_spacing)
        if any(occupied[pad_s:pad_e]):
            continue
        for p in range(pad_s, pad_e):
            occupied[p] = 1
        alt = rng.choice(ALT_BASES[b])
        events.append((pos, 1, alt, "snp"))
        placed += 1

    events.sort(key=lambda e: e[0])

    # Build mutated sequence and VCF records (1-based coordinates)
    out_chunks: list[str] = []
    vcf_rows: list[tuple[str, int, str, str, str]] = []
    cursor = 0
    for start, ref_len, alt_seq, vtype in events:
        out_chunks.append(seq[cursor:start])
        out_chunks.append(alt_seq)
        ref_seq = seq[start : start + ref_len]
        if vtype != "large_del":
            vcf_rows.append((chrom, start + 1, ref_seq, alt_seq, vtype))
        cursor = start + ref_len
    out_chunks.append(seq[cursor:])

    return "".join(out_chunks), vcf_rows, del_regions


def write_vcf(
    path: Path,
    contigs: list[tuple[str, int]],
    rows: list[tuple[str, int, str, str, str]],
    sample: str = "SIM",
) -> None:
    with path.open("w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        for chrom, length in contigs:
            fh.write(f"##contig=<ID={chrom},length={length}>\n")
        fh.write('##INFO=<ID=TYPE,Number=A,Type=String,Description="Variant type">\n')
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n")
        for chrom, pos, ref, alt, vtype in rows:
            fh.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t1000\tPASS\tTYPE={vtype}\tGT\t1/1\n")


def main() -> None:
    ap = argparse.ArgumentParser(description="Inject known SNPs/indels into a reference FASTA.")
    ap.add_argument("--ref", required=True, type=Path, help="Input reference FASTA")
    ap.add_argument("--out-fasta", required=True, type=Path, help="Output mutated FASTA")
    ap.add_argument("--out-vcf", required=True, type=Path, help="Output truth VCF")
    ap.add_argument("--out-del-bed", type=Path, help="Optional BED of large deletions")
    ap.add_argument("--snp-rate", type=float, default=0.002, help="SNP density (default: 0.002)")
    ap.add_argument("--indel-rate", type=float, default=0.0002, help="Indel density (default: 0.0002)")
    ap.add_argument("--max-indel-len", type=int, default=10, help="Max small indel length (default: 10)")
    ap.add_argument("--large-dels", type=int, default=0, help="Number of large deletions on largest contig")
    ap.add_argument("--large-del-len", type=int, default=2000, help="Length of each large deletion (default: 2000)")
    ap.add_argument("--min-spacing", type=int, default=15, help="Minimum bp between mutations (default: 15)")
    ap.add_argument("--seed", type=int, default=42, help="Random seed (default: 42)")
    args = ap.parse_args()

    rng = random.Random(args.seed)
    records = read_fasta(args.ref)
    if not records:
        sys.exit(f"ERROR: No sequences found in {args.ref}")

    largest_idx = max(range(len(records)), key=lambda i: len(records[i][1]))
    mutated_records: list[tuple[str, str]] = []
    all_vcf: list[tuple[str, int, str, str, str]] = []
    all_dels: list[tuple[str, int, int]] = []

    for idx, (chrom, seq) in enumerate(records):
        ld = args.large_dels if idx == largest_idx else 0
        mut_seq, vcf_rows, del_regs = mutate_contig(
            chrom=chrom,
            seq=seq,
            snp_rate=args.snp_rate,
            indel_rate=args.indel_rate,
            max_indel_len=args.max_indel_len,
            large_dels=ld,
            large_del_len=args.large_del_len,
            min_spacing=args.min_spacing,
            rng=rng,
        )
        mutated_records.append((chrom, mut_seq))
        all_vcf.extend(vcf_rows)
        all_dels.extend(del_regs)

    args.out_fasta.parent.mkdir(parents=True, exist_ok=True)
    args.out_vcf.parent.mkdir(parents=True, exist_ok=True)
    write_fasta(args.out_fasta, mutated_records)
    write_vcf(args.out_vcf, [(c, len(s)) for c, s in records], all_vcf)

    if args.out_del_bed:
        args.out_del_bed.parent.mkdir(parents=True, exist_ok=True)
        with args.out_del_bed.open("w") as fh:
            for chrom, start, end in all_dels:
                fh.write(f"{chrom}\t{start}\t{end}\n")

    n_snp = sum(1 for r in all_vcf if r[4] == "snp")
    n_ins = sum(1 for r in all_vcf if r[4] == "ins")
    n_del = sum(1 for r in all_vcf if r[4] == "del")
    print(
        f"Mutated {args.ref.name}: {n_snp} SNPs, {n_ins} INS, {n_del} DEL, {len(all_dels)} large dels",
        file=sys.stderr,
    )


if __name__ == "__main__":
    main()
