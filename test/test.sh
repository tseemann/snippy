#!/usr/bin/env bats

# Extensive BATS test suite for Snippy v5+
# Run with: bats test/test.sh

setup_file() {
  export REPO_DIR="$(cd "$BATS_TEST_DIRNAME/.." && pwd)"
  export PATH="$REPO_DIR/bin:$PATH"
  export REF_FA="$REPO_DIR/test/example.fna"
  export REF_GBK="$REPO_DIR/test/example.gbk"
  export REF_BED="$REPO_DIR/test/example.bed"
  export CPUS="${SNIPPY_TEST_CPUS:-2}"
  export TEST_TMP="$(mktemp -d "${TMPDIR:-/tmp}/snippy_bats.XXXXXX")"

  # Build mutated genome from example.fna with known SNPs, small indels,
  # a 150 bp deletion, a 90 bp insertion, and an N-run (for --asm N-filtering).
  perl -e '
    use strict; use warnings;
    open my $fh, "<", $ARGV[0] or die $!;
    my (%seq, @ord, $cur);
    while (<$fh>) {
      chomp;
      if (/^>(\S+)/) { $cur = $1; push @ord, $cur; $seq{$cur} = ""; }
      else { $seq{$cur} .= uc($_); }
    }
    close $fh;

    my %flip = (A=>"T", T=>"A", C=>"G", G=>"C");
    my $s1 = $seq{$ord[0]};
    # 10 well-spaced SNPs on contig 1
    for my $p (5000, 10000, 15000, 20000, 25000, 30000, 35000, 40000, 45000, 50000) {
      my $b = substr($s1, $p, 1);
      substr($s1, $p, 1, $flip{$b} // "A");
    }
    # Apply indels from right to left so coordinates do not shift earlier edits:
    # 90 bp insertion at 90000
    my $ins90 = "ACGTACGTAG" x 9;
    substr($s1, 90000, 0, $ins90);
    # 150 bp deletion at 75000
    substr($s1, 75000, 150, "");
    # 5 bp insertion at 65000
    substr($s1, 65000, 0, "GCTAG");
    # 5 bp deletion at 60000
    substr($s1, 60000, 5, "");
    $seq{$ord[0]} = $s1;

    # Also build a variant with 20 Ns on contig 3 for --asm N-filtering test
    my $s3 = $seq{$ord[2]};
    substr($s3, 5000, 20, "N" x 20);
    $seq{$ord[2]} = $s3;

    open my $out, ">", $ARGV[1] or die $!;
    for my $id (@ord) {
      print $out ">$id\n";
      for (my $i = 0; $i < length($seq{$id}); $i += 80) {
        print $out substr($seq{$id}, $i, 80), "\n";
      }
    }
    close $out;
  ' "$REF_FA" "$TEST_TMP/mut.fa"

  # Mutated genome without Ns (for clean read simulation)
  perl -pe 's/N/A/g unless /^>/' "$TEST_TMP/mut.fa" > "$TEST_TMP/mut_clean.fa"

  # Simulate ~35x paired-end 150 bp reads from mut_clean.fa (zero extra mutations)
  wgsim -S 42 -e 0.002 -r 0 -R 0 -X 0 -N 40000 -1 150 -2 150 -d 350 -s 30 \
    "$TEST_TMP/mut_clean.fa" "$TEST_TMP/R1.fq" "$TEST_TMP/R2.fq" >/dev/null

  # Simulate ~35x PE reads with SNPs/tiny indels only (no SVs) for 0-SV delly regression test
  wgsim -S 99 -e 0.002 -r 0.005 -N 35000 -1 150 -2 150 -d 350 -s 30 \
    "$REF_FA" "$TEST_TMP/ref_R1.fq" "$TEST_TMP/ref_R2.fq" >/dev/null

  # Interleaved PE reads
  seqtk mergepe "$TEST_TMP/R1.fq" "$TEST_TMP/R2.fq" > "$TEST_TMP/peil.fq"

  # Simulate ~30x high-accuracy ONT-like long reads (4 kb, ~0.3% error rate)
  perl -e '
    use strict; use warnings;
    srand(123);
    open my $fh, "<", $ARGV[0] or die $!;
    my (%seq, @ord, $cur);
    while (<$fh>) {
      chomp;
      if (/^>(\S+)/) { $cur = $1; push @ord, $cur; $seq{$cur} = ""; }
      else { $seq{$cur} .= uc($_); }
    }
    close $fh;
    my @bases = qw(A C G T);
    open my $out, ">", $ARGV[1] or die $!;
    my $n = 0;
    for my $id (@ord) {
      my $s = $seq{$id};
      my $L = length($s);
      my $rlen = $L < 4000 ? $L : 4000;
      my $nreads = int(30 * $L / $rlen) + 1;
      for (1 .. $nreads) {
        my $pos = $L > $rlen ? int(rand($L - $rlen)) : 0;
        my $rd = substr($s, $pos, $rlen);
        if (rand() < 0.5) {
          $rd = reverse($rd);
          $rd =~ tr/ACGT/TGCA/;
        }
        # ~0.3% random substitutions
        my $errs = int(0.003 * $rlen);
        for (1 .. $errs) {
          substr($rd, int(rand($rlen)), 1, $bases[int(rand(4))]);
        }
        my $q = "9" x $rlen; # Q24
        print $out "\@ont_", ++$n, "\n$rd\n+\n$q\n";
      }
    }
    close $out;
  ' "$TEST_TMP/mut_clean.fa" "$TEST_TMP/ont.fq"
}

teardown_file() {
  rm -rf "$TEST_TMP"
}

# =====================================================================
# 1. CLI: --version, --help, --check across all scripts
# =====================================================================

@test "snippy --version and --check" {
  run snippy --version
  [ "$status" -eq 0 ]
  [[ "$output" =~ ^snippy\ [0-9]+\.[0-9]+\.[0-9]+$ ]]

  run snippy --check
  [ "$status" -eq 0 ]
  [[ "$output" == *"Found minimap2"* ]]
  [[ "$output" == *"Found paftools.js"* ]]
  [[ "$output" == *"Found delly"* ]]
  [[ "$output" == *"Dependencies look good!"* ]]
}

@test "snippy-core --version and --check" {
  run snippy-core --version
  [ "$status" -eq 0 ]
  [[ "$output" =~ ^snippy-core\ [0-9]+\.[0-9]+\.[0-9]+$ ]]

  run snippy-core --check
  [ "$status" -eq 0 ]
  [[ "$output" == *"Dependencies look good!"* ]]
}

@test "all scripts --help exit 0 and follow consistent style" {
  for s in snippy snippy-core snippy-clean_full_aln snippy-fasta_to_bed \
           snippy-multi snippy-vcf_extract_subs snippy-vcf_report snippy-vcf_to_tab; do
    run "$s" --help
    [ "$status" -eq 0 ]
    [[ "$output" == *"SYNOPSIS"* ]]
    [[ "$output" == *"USAGE"* ]]
    [[ "$output" == *"HOMEPAGE"* ]]
    # Should not leak raw Getopt sigils
    [[ "$output" != *"=s "* ]]
    [[ "$output" != *"=i "* ]]
    [[ "$output" != *"=f "* ]]
  done
}

# =====================================================================
# 2. Parameter validation & error paths
# =====================================================================

@test "snippy rejects removed --targets with helpful bcftools message" {
  run snippy --outdir "$TEST_TMP/err_tgt" --ref "$REF_FA" --asm "$TEST_TMP/mut.fa" --targets "$REF_BED"
  [ "$status" -ne 0 ]
  [[ "$output" == *"--targets has been removed"* ]]
  [[ "$output" == *"bcftools"* ]]
}

@test "snippy rejects invalid --cpus, --ram, --minfrac, and mixed inputs" {
  run snippy --cpus 0 --outdir "$TEST_TMP/e1" --ref "$REF_FA" --asm "$TEST_TMP/mut.fa"
  [ "$status" -ne 0 ]

  run snippy --ram 0 --outdir "$TEST_TMP/e2" --ref "$REF_FA" --asm "$TEST_TMP/mut.fa"
  [ "$status" -ne 0 ]

  run snippy --minfrac 1.5 --outdir "$TEST_TMP/e3" --ref "$REF_FA" --asm "$TEST_TMP/mut.fa"
  [ "$status" -ne 0 ]

  run snippy --outdir "$TEST_TMP/e4" --ref "$REF_FA" --R1 "$TEST_TMP/R1.fq"
  [ "$status" -ne 0 ]
  [[ "$output" == *"Both --R1 and --R2"* ]]

  run snippy --outdir "$TEST_TMP/e5" --ref "$REF_FA" --asm "$TEST_TMP/mut.fa" --long "$TEST_TMP/ont.fq"
  [ "$status" -ne 0 ]
  [[ "$output" == *"Can not mix"* ]]

  run snippy --outdir "$TEST_TMP/e6" --ref "$REF_FA" --asm "$TEST_TMP/mut.fa" --report
  [ "$status" -ne 0 ]

  run snippy --outdir "$TEST_TMP/e7" --ref "$REF_FA" --asm "$TEST_TMP/mut.fa" --unmapped
  [ "$status" -ne 0 ]

  run snippy --outdir "$TEST_TMP/e8" --ref "$REF_FA" --asm "$TEST_TMP/mut.fa" --subsample 0.5
  [ "$status" -ne 0 ]

  run snippy --prefix "" --outdir "$TEST_TMP/e9" --ref "$REF_FA" --asm "$TEST_TMP/mut.fa"
  [ "$status" -ne 0 ]

  run snippy --basequal -1 --outdir "$TEST_TMP/e10" --ref "$REF_FA" --asm "$TEST_TMP/mut.fa"
  [ "$status" -ne 0 ]

  run snippy --mapqual -1 --outdir "$TEST_TMP/e11" --ref "$REF_FA" --asm "$TEST_TMP/mut.fa"
  [ "$status" -ne 0 ]

  run snippy --minqual -1 --outdir "$TEST_TMP/e12" --ref "$REF_FA" --asm "$TEST_TMP/mut.fa"
  [ "$status" -ne 0 ]

  run snippy --mapqual 256 --outdir "$TEST_TMP/e13" --ref "$REF_FA" --asm "$TEST_TMP/mut.fa"
  [ "$status" -ne 0 ]

  run snippy --prefix "bad name" --outdir "$TEST_TMP/e14" --ref "$REF_FA" --asm "$TEST_TMP/mut.fa"
  [ "$status" -ne 0 ]

  run snippy --outdir "$TEST_TMP/e15" --ref "$REF_FA" --asm "$TEST_TMP/R1.fq"
  [ "$status" -ne 0 ]
  [[ "$output" == *"expected FASTA"* ]]

  run snippy --outdir "$TEST_TMP/e16" --ref "$REF_FA" --bam "$TEST_TMP/R1.fq"
  [ "$status" -ne 0 ]
  [[ "$output" == *"expected BAM"* ]]

  gzip -c "$REF_FA" > "$TEST_TMP/ref.fa.gz"
  run snippy --outdir "$TEST_TMP/e17" --ref "$TEST_TMP/ref.fa.gz" --asm "$TEST_TMP/mut.fa"
  [ "$status" -ne 0 ]
  [[ "$output" == *"uncompressed"* ]]

  run snippy-core --maxhap 0 --ref "$REF_FA" "$TEST_TMP/asm"
  [ "$status" -ne 0 ]

  run snippy-core --inprefix "a/b" --ref "$REF_FA" "$TEST_TMP/asm"
  [ "$status" -ne 0 ]

  run snippy-vcf_report --cpus 0 --vcf "$TEST_TMP/asm/snps.vcf" --ref "$REF_FA" --bam "$TEST_TMP/pe/snps.bam"
  [ "$status" -ne 0 ]
}

@test "Snippy::Validate check_int rejects non-integers and out-of-range values" {
  local I="-I$REPO_DIR/perl5"
  for expr in \
    'check_int("--x", undef, 0)' \
    'check_int("--x", "", 0)' \
    'check_int("--x", "abc", 0)' \
    'check_int("--x", "1.5", 0)' \
    'check_int("--x", -1, 0)' \
    'check_int("--x", 0, 1)' \
    'check_int("--x", 256, 0, 255)'
  do
    run perl "$I" -MSnippy::Validate=check_int -e "$expr"
    [ "$status" -ne 0 ]
  done

  # Boundary values pass
  run perl "$I" -MSnippy::Validate=check_int -e 'check_int("--x", 0, 0, 255); check_int("--x", 255, 0, 255); check_int("--x", -5)'
  [ "$status" -eq 0 ]
}

@test "Snippy::Validate check_num rejects NaN, inf, strings, and out-of-range values" {
  local I="-I$REPO_DIR/perl5"
  for expr in \
    'check_num("--x", undef, 0, 1)' \
    'check_num("--x", "abc", 0, 1)' \
    'check_num("--x", "NaN", 0, 1)' \
    'check_num("--x", "inf", 0)' \
    'check_num("--x", "-inf", 0)' \
    'check_num("--x", -0.1, 0, 1)' \
    'check_num("--x", 0, 0, 1, 1)' \
    'check_num("--x", 1.01, 0, 1)'
  do
    run perl "$I" -MSnippy::Validate=check_num -e "$expr"
    [ "$status" -ne 0 ]
  done

  # Boundary values pass
  run perl "$I" -MSnippy::Validate=check_num -e 'check_num("--x", 0, 0, 1); check_num("--x", 1, 0, 1, 1); check_num("--x", 0.5, 0, 1, 1)'
  [ "$status" -eq 0 ]
}

@test "Snippy::Validate check_prefix rejects empty, dots, slashes, spaces, and shell chars" {
  local I="-I$REPO_DIR/perl5"
  for expr in \
    'check_prefix("--p", "", 1)' \
    'check_prefix("--p", undef, 1)' \
    'check_prefix("--p", ".", 1)' \
    'check_prefix("--p", "..", 1)' \
    'check_prefix("--p", "a/b", 1)' \
    'check_prefix("--p", "bad name", 0)' \
    'check_prefix("--p", "a;rm", 0)' \
    'check_prefix("--p", "a\$b", 0)' \
    'check_prefix("--p", "a*b", 0)' \
    'check_prefix("--p", "a'\''b", 0)'
  do
    run perl "$I" -MSnippy::Validate=check_prefix -e "$expr"
    [ "$status" -ne 0 ]
  done

  # Valid prefixes pass (including slash when no_slash=0)
  run perl "$I" -MSnippy::Validate=check_prefix -e 'check_prefix("--p", "snps_1.2-a", 1); check_prefix("--p", "/tmp/core", 0)'
  [ "$status" -eq 0 ]
}

@test "Snippy::Validate check_char rejects empty, undef, and multi-character strings" {
  local I="-I$REPO_DIR/perl5"
  for expr in \
    'check_char("--c", undef)' \
    'check_char("--c", "")' \
    'check_char("--c", "NN")'
  do
    run perl "$I" -MSnippy::Validate=check_char -e "$expr"
    [ "$status" -ne 0 ]
  done

  run perl "$I" -MSnippy::Validate=check_char -e 'check_char("--c", "N"); check_char("--c", "-")'
  [ "$status" -eq 0 ]
}

@test "Snippy::Validate check_dir rejects missing, non-dir, and read-only directories" {
  local I="-I$REPO_DIR/perl5"
  run perl "$I" -MSnippy::Validate=check_dir -e 'check_dir("--d", "", 0)'
  [ "$status" -ne 0 ]

  run perl "$I" -MSnippy::Validate=check_dir -e 'check_dir("--d", $ARGV[0], 0)' "$TEST_TMP/no_such_dir"
  [ "$status" -ne 0 ]

  run perl "$I" -MSnippy::Validate=check_dir -e 'check_dir("--d", $ARGV[0], 0)' "$REF_FA"
  [ "$status" -ne 0 ]

  mkdir -p "$TEST_TMP/ro_dir"
  chmod 0555 "$TEST_TMP/ro_dir"
  run perl "$I" -MSnippy::Validate=check_dir -e 'check_dir("--d", $ARGV[0], 1)' "$TEST_TMP/ro_dir"
  chmod 0755 "$TEST_TMP/ro_dir"
  # Skip assertion only if running as root where -w is still true
  if [ "$(id -u)" -ne 0 ]; then
    [ "$status" -ne 0 ]
    [[ "$output" == *"not writable"* ]]
  fi
}

@test "Snippy::Validate check_file and detect_format reject bad paths and mismatched formats" {
  local I="-I$REPO_DIR/perl5"
  run perl "$I" -MSnippy::Validate=check_file -e 'check_file("--f", "")'
  [ "$status" -ne 0 ]

  run perl "$I" -MSnippy::Validate=check_file -e 'check_file("--f", $ARGV[0])' "$TEST_TMP/missing.fq"
  [ "$status" -ne 0 ]

  run perl "$I" -MSnippy::Validate=check_file -e 'check_file("--f", $ARGV[0])' "$TEST_TMP"
  [ "$status" -ne 0 ]

  printf "not a genomics file\n" > "$TEST_TMP/junk.txt"
  run perl "$I" -MSnippy::Validate=check_file -e 'check_file("--f", $ARGV[0], "fasta", "fastq")' "$TEST_TMP/junk.txt"
  [ "$status" -ne 0 ]
  [[ "$output" == *"unknown"* ]]

  # Mismatched valid formats
  run perl "$I" -MSnippy::Validate=check_file -e 'check_file("--f", $ARGV[0], "fastq")' "$REF_FA"
  [ "$status" -ne 0 ]
  [[ "$output" == *"expected FASTQ"* ]]

  run perl "$I" -MSnippy::Validate=check_file -e 'check_file("--f", $ARGV[0], "vcf")' "$TEST_TMP/R1.fq"
  [ "$status" -ne 0 ]
  [[ "$output" == *"expected VCF"* ]]

  # Valid format detection including gzipped files and GenBank
  gzip -c "$TEST_TMP/R1.fq" > "$TEST_TMP/R1_v.fq.gz"
  run perl "$I" -MSnippy::Validate=check_file -e '
    my($f1, $z1) = check_file("--a", $ARGV[0], "fasta");   die "fa"  unless $f1 eq "fasta"   && !$z1;
    my($f2, $z2) = check_file("--b", $ARGV[1], "genbank"); die "gbk" unless $f2 eq "genbank" && !$z2;
    my($f3, $z3) = check_file("--c", $ARGV[2], "fastq");   die "fqz" unless $f3 eq "fastq"   && $z3;
  ' "$REF_FA" "$REF_GBK" "$TEST_TMP/R1_v.fq.gz"
  [ "$status" -eq 0 ]
}

@test "helper scripts reject bad inputs via Snippy::Validate" {
  # snippy-core
  run snippy-core --fuzzy 0 --ref "$REF_FA" "$TEST_TMP/missing_dir"
  [ "$status" -ne 0 ]
  run snippy-core --fuzzy 1.1 --ref "$REF_FA" "$TEST_TMP/missing_dir"
  [ "$status" -ne 0 ]
  run snippy-core --gap-char ab --ref "$REF_FA" "$TEST_TMP/missing_dir"
  [ "$status" -ne 0 ]
  run snippy-core --mask-char "" --ref "$REF_FA" "$TEST_TMP/missing_dir"
  [ "$status" -ne 0 ]
  run snippy-core --mask "$TEST_TMP/no_such.bed" --ref "$REF_FA" "$TEST_TMP/missing_dir"
  [ "$status" -ne 0 ]

  # snippy-vcf_to_tab
  run snippy-vcf_to_tab --ref "$REF_FA" --vcf "$TEST_TMP/R1.fq"
  [ "$status" -ne 0 ]
  run snippy-vcf_to_tab --ref "$TEST_TMP/R1.fq" --vcf "$TEST_TMP/no_such.vcf"
  [ "$status" -ne 0 ]
  run snippy-vcf_to_tab --ref "$REF_FA" --vcf "$TEST_TMP/no_such.vcf" --gff "$TEST_TMP/no_such.gff"
  [ "$status" -ne 0 ]

  # snippy-vcf_report
  run snippy-vcf_report --cpus 1 --vcf "$TEST_TMP/R1.fq" --ref "$REF_FA" --bam "$REF_FA"
  [ "$status" -ne 0 ]
  run snippy-vcf_report --cpus 1 --vcf "$TEST_TMP/no_such.vcf" --ref "$REF_FA" --bam "$REF_FA"
  [ "$status" -ne 0 ]

  # snippy-clean_full_aln
  run snippy-clean_full_aln --to NN "$REF_FA"
  [ "$status" -ne 0 ]
  run snippy-clean_full_aln --to "" "$REF_FA"
  [ "$status" -ne 0 ]
}

# =====================================================================
# 3. Core input modes: PE, --nosv, 0-SV, --se, --peil, --long, --asm, --ctgs, --bam (BAM+CRAM)
# =====================================================================

@test "snippy PE Illumina with GenBank ref + delly large DEL/INS + snpEff annotation" {
  run snippy --cpus "$CPUS" --ram 2 --force --rgid MY_PE \
    --outdir "$TEST_TMP/pe" --ref "$REF_GBK" \
    --R1 "$TEST_TMP/R1.fq" --R2 "$TEST_TMP/R2.fq"
  [ "$status" -eq 0 ]
  [ -s "$TEST_TMP/pe/snps.vcf" ]
  [ -s "$TEST_TMP/pe/snps.sv.vcf" ]
  [ -s "$TEST_TMP/pe/snps.tab" ]
  [ -s "$TEST_TMP/pe/snps.aligned.fa" ]
  [ -s "$TEST_TMP/pe/snps.bam" ]
  [ -s "$TEST_TMP/pe/snps.bam.bai" ]

  # Verify --rgid propagated to VCF sample name
  run bcftools query -l "$TEST_TMP/pe/snps.vcf"
  [ "$status" -eq 0 ]
  [ "$output" = "MY_PE" ]

  # Verify snps.tab header has EFFECT before LOCUS_TAG
  hdr="$(head -n 1 "$TEST_TMP/pe/snps.tab")"
  [[ "$hdr" == *"AA_POS"$'\t'"EFFECT"$'\t'"LOCUS_TAG"* ]]

  # Verify all 10 SNPs + small indels + large 150 bp DEL called in snps.vcf
  run awk 'NR>1 && $3=="snp"' "$TEST_TMP/pe/snps.tab"
  [ "$status" -eq 0 ]
  [ "$(echo "$output" | wc -l)" -ge 10 ]

  # Large 150 bp deletion merged from delly into snps.tab
  run awk 'NR>1 && $3=="del" && length($4) >= 140' "$TEST_TMP/pe/snps.tab"
  [ "$status" -eq 0 ]
  [ -n "$output" ]

  # Valid SV VCF readable by bcftools
  run bcftools view -H "$TEST_TMP/pe/snps.sv.vcf"
  [ "$status" -eq 0 ]
  [ -n "$output" ]
}

@test "snippy PE 0-SV regression (delly empty-VCF header)" {
  run snippy --cpus "$CPUS" --ram 2 --force \
    --outdir "$TEST_TMP/pe_0sv" --ref "$REF_GBK" \
    --R1 "$TEST_TMP/ref_R1.fq" --R2 "$TEST_TMP/ref_R2.fq"
  [ "$status" -eq 0 ]
  [ -f "$TEST_TMP/pe_0sv/snps.sv.vcf" ]
  # Must be a valid VCF header parseable by bcftools
  run bcftools view -h "$TEST_TMP/pe_0sv/snps.sv.vcf"
  [ "$status" -eq 0 ]
  [[ "$output" == *$'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO'* ]]
}

@test "snippy --nosv skips delly and does not create snps.sv.vcf" {
  run snippy --cpus "$CPUS" --ram 2 --force --nosv \
    --outdir "$TEST_TMP/pe_nosv" --ref "$REF_FA" \
    --R1 "$TEST_TMP/R1.fq" --R2 "$TEST_TMP/R2.fq"
  [ "$status" -eq 0 ]
  [ ! -e "$TEST_TMP/pe_nosv/snps.sv.vcf" ]
  [ -s "$TEST_TMP/pe_nosv/snps.vcf" ]
}

@test "snippy --se cleanly skips delly without crashing" {
  run snippy --cpus "$CPUS" --ram 2 --force \
    --outdir "$TEST_TMP/se" --ref "$REF_FA" \
    --se "$TEST_TMP/R1.fq"
  [ "$status" -eq 0 ]
  [ -s "$TEST_TMP/se/snps.vcf" ]
  [ ! -e "$TEST_TMP/se/snps.sv.vcf" ]
}

@test "snippy --peil interleaved paired-end reads" {
  run snippy --cpus "$CPUS" --ram 2 --force --nosv \
    --outdir "$TEST_TMP/peil" --ref "$REF_FA" \
    --peil "$TEST_TMP/peil.fq"
  [ "$status" -eq 0 ]
  [ -s "$TEST_TMP/peil/snps.vcf" ]
  [ "$(awk 'NR>1 && $3=="snp"' "$TEST_TMP/peil/snps.tab" | wc -l)" -ge 10 ]
}

@test "snippy --long ONT high-accuracy reads + delly lr" {
  run snippy --cpus "$CPUS" --ram 2 --force --rgid MY_ONT \
    --outdir "$TEST_TMP/long" --ref "$REF_FA" \
    --long "$TEST_TMP/ont.fq"
  [ "$status" -eq 0 ]
  [ -s "$TEST_TMP/long/snps.vcf" ]
  [ -s "$TEST_TMP/long/snps.sv.vcf" ]
  [ -s "$TEST_TMP/long/snps.aligned.fa" ]

  run bcftools query -l "$TEST_TMP/long/snps.vcf"
  [ "$output" = "MY_ONT" ]

  # Verify SNPs + large 150 bp DEL + large 90 bp INS all called
  [ "$(awk 'NR>1 && $3=="snp"' "$TEST_TMP/long/snps.tab" | wc -l)" -ge 10 ]
  [ "$(awk 'NR>1 && $3=="del" && length($4) >= 140' "$TEST_TMP/long/snps.tab" | wc -l)" -ge 1 ]
  [ "$(awk 'NR>1 && $3=="ins" && length($5) >= 85' "$TEST_TMP/long/snps.tab" | wc -l)" -ge 1 ]
}

@test "snippy --asm direct assembly alignment + deletion masking + N filtering" {
  run snippy --cpus "$CPUS" --ram 2 --force --rgid MY_ASM \
    --outdir "$TEST_TMP/asm" --ref "$REF_GBK" \
    --asm "$TEST_TMP/mut.fa"
  [ "$status" -eq 0 ]
  [ -s "$TEST_TMP/asm/snps.vcf" ]
  [ -s "$TEST_TMP/asm/snps.tab" ]
  [ -s "$TEST_TMP/asm/snps.aligned.fa" ]
  [ ! -e "$TEST_TMP/asm/snps.bam" ]
  [ ! -e "$TEST_TMP/asm/snps.sv.vcf" ]

  # Sample name from --rgid
  run bcftools query -l "$TEST_TMP/asm/snps.vcf"
  [ "$output" = "MY_ASM" ]

  # Verify SNPs, 150 bp DEL, 90 bp INS called
  [ "$(awk 'NR>1 && $3=="snp"' "$TEST_TMP/asm/snps.tab" | wc -l)" -eq 10 ]
  [ "$(awk 'NR>1 && $3=="del" && length($4) == 151' "$TEST_TMP/asm/snps.tab" | wc -l)" -eq 1 ]
  [ "$(awk 'NR>1 && $3=="ins" && length($5) == 91' "$TEST_TMP/asm/snps.tab" | wc -l)" -eq 1 ]

  # No N alleles leaked into snps.vcf from the 20-N gap on contig 3
  run awk 'NR>1 && ($4 ~ /N/ || $5 ~ /N/)' "$TEST_TMP/asm/snps.tab"
  [ -z "$output" ]

  # Deleted bases marked as '-' in snps.aligned.fa (at least 150 + 5 = 155 dashes)
  dashes="$(grep -v '^>' "$TEST_TMP/asm/snps.aligned.fa" | tr -cd '-' | wc -c)"
  [ "$dashes" -ge 155 ]
}

@test "snippy --ctgs legacy shredded contigs mode" {
  run snippy --cpus "$CPUS" --ram 2 --force \
    --outdir "$TEST_TMP/ctgs" --ref "$REF_FA" \
    --ctgs "$TEST_TMP/mut_clean.fa"
  [ "$status" -eq 0 ]
  [ -s "$TEST_TMP/ctgs/snps.vcf" ]
  [ ! -e "$TEST_TMP/ctgs/snps.sv.vcf" ]
  [ "$(awk 'NR>1 && $3=="snp"' "$TEST_TMP/ctgs/snps.tab" | wc -l)" -ge 10 ]
}

@test "snippy --bam supports both BAM and CRAM (with deleted original ref)" {
  # BAM input
  run snippy --cpus "$CPUS" --ram 2 --force --nosv \
    --outdir "$TEST_TMP/from_bam" --ref "$REF_FA" \
    --bam "$TEST_TMP/pe/snps.bam"
  [ "$status" -eq 0 ]
  [ -s "$TEST_TMP/from_bam/snps.vcf" ]

  # CRAM input encoded against a temporary ref that is then deleted
  cp "$REF_FA" "$TEST_TMP/cram_tmp_ref.fa"
  samtools view -C -T "$TEST_TMP/cram_tmp_ref.fa" -o "$TEST_TMP/test.cram" "$TEST_TMP/pe/snps.bam"
  rm -f "$TEST_TMP/cram_tmp_ref.fa" "$TEST_TMP/cram_tmp_ref.fa.fai"

  run snippy --cpus "$CPUS" --ram 2 --force --nosv \
    --outdir "$TEST_TMP/from_cram" --ref "$REF_FA" \
    --bam "$TEST_TMP/test.cram"
  [ "$status" -eq 0 ]
  [ -s "$TEST_TMP/from_cram/snps.vcf" ]
  [ "$(awk 'NR>1 && $3=="snp"' "$TEST_TMP/from_cram/snps.tab" | wc -l)" -ge 10 ]
}

# =====================================================================
# 4. Output & workflow flags: --all-files, --cleanup, --unmapped, --subsample, --report
# =====================================================================

@test "snippy --all-files produces consensus, BED, GFF, CSV, HTML, TXT, vcf.gz" {
  run snippy --cpus "$CPUS" --ram 2 --force --all-files \
    --outdir "$TEST_TMP/asm_all" --ref "$REF_FA" \
    --asm "$TEST_TMP/mut.fa"
  [ "$status" -eq 0 ]
  for ext in txt csv html bed gff filt.vcf subs.vcf consensus.fa consensus.subs.fa aligned.fa.bed vcf.gz vcf.gz.csi; do
    [ -s "$TEST_TMP/asm_all/snps.$ext" ]
  done
}

@test "snippy --cleanup removes BAM and raw VCF but keeps core files" {
  run snippy --cpus "$CPUS" --ram 2 --force --nosv --cleanup \
    --outdir "$TEST_TMP/pe_clean" --ref "$REF_FA" \
    --R1 "$TEST_TMP/R1.fq" --R2 "$TEST_TMP/R2.fq"
  [ "$status" -eq 0 ]
  [ ! -e "$TEST_TMP/pe_clean/snps.bam" ]
  [ ! -e "$TEST_TMP/pe_clean/snps.bam.bai" ]
  [ ! -e "$TEST_TMP/pe_clean/snps.raw.vcf" ]
  [ -s "$TEST_TMP/pe_clean/snps.aligned.fa" ]
  [ -s "$TEST_TMP/pe_clean/snps.vcf" ]
  [ -s "$TEST_TMP/pe_clean/snps.tab" ]
}

@test "snippy --unmapped --subsample --report on PE reads" {
  run snippy --cpus "$CPUS" --ram 2 --force --nosv --unmapped --subsample 0.5 --report \
    --outdir "$TEST_TMP/pe_opts" --ref "$REF_FA" \
    --R1 "$TEST_TMP/R1.fq" --R2 "$TEST_TMP/R2.fq"
  [ "$status" -eq 0 ]
  [ -f "$TEST_TMP/pe_opts/snps.unmapped_R1.fq.gz" ]
  [ -f "$TEST_TMP/pe_opts/snps.unmapped_R2.fq.gz" ]
  [ -s "$TEST_TMP/pe_opts/snps.report.txt" ]
  grep -q "^# snippy-vcf_report " "$TEST_TMP/pe_opts/snps.report.txt"
  grep -q "RO=" "$TEST_TMP/pe_opts/snps.report.txt"
  grep -q "AF=" "$TEST_TMP/pe_opts/snps.report.txt"
  grep -q "STRAND=" "$TEST_TMP/pe_opts/snps.report.txt"
  grep -qE "^ +v+" "$TEST_TMP/pe_opts/snps.report.txt"
}

@test "snippy-vcf_report supports --html, --width, .vcf.gz, and empty VCF" {
  local vcf="$TEST_TMP/pe_opts/snps.vcf"
  local bam="$TEST_TMP/pe_opts/snps.bam"
  local ref="$TEST_TMP/pe_opts/reference/ref.fa"
  bcftools view -O z -o "$TEST_TMP/pe_opts.vcf.gz" "$vcf"
  grep '^#' "$vcf" > "$TEST_TMP/empty.vcf"

  run bash -c "snippy-vcf_report --cpus $CPUS --width 100 --vcf '$TEST_TMP/pe_opts.vcf.gz' --bam '$bam' --ref '$ref'"
  [ "$status" -eq 0 ]
  [[ "$output" == *"# WIDTH: 100"* ]]
  [[ "$output" == *"RO="* ]]

  run bash -c "snippy-vcf_report --html --cpus $CPUS --width 100 --vcf '$vcf' --bam '$bam' --ref '$ref'"
  [ "$status" -eq 0 ]
  [ "$(echo "$output" | grep -c '<!DOCTYPE html>')" -eq 1 ]
  [[ "$output" == *'<table id="summary">'* ]]
  [[ "$output" == *'<section class="variant" id="v1">'* ]]
  [[ "$output" == *'title="QA/(QA+QR)"'* ]]
  [[ "$output" == *'&#x25bc;'* ]]

  run snippy-vcf_report --vcf "$TEST_TMP/empty.vcf" --bam "$bam" --ref "$ref"
  [ "$status" -eq 0 ]
  [[ "$output" == *"No variants found"* ]]
}

@test "snippy trims Illumina reads with fastp by default, supports --notrim, --fastpopt, --all-files" {
  # PE default (trimming ON): fastp runs and snps.fastp.json is cleaned up without --all-files
  run snippy --cpus "$CPUS" --ram 2 --force --nosv \
    --outdir "$TEST_TMP/pe_trim" --ref "$REF_FA" \
    --R1 "$TEST_TMP/R1.fq" --R2 "$TEST_TMP/R2.fq"
  [ "$status" -eq 0 ]
  [ -s "$TEST_TMP/pe_trim/snps.vcf" ]
  [ ! -e "$TEST_TMP/pe_trim/snps.fastp.json" ]
  grep -q "fastp " "$TEST_TMP/pe_trim/snps.log"
  [ "$(awk 'NR>1 && $3=="snp"' "$TEST_TMP/pe_trim/snps.tab" | wc -l)" -ge 10 ]

  # SE default (trimming ON) + --all-files + --fastpopt (keeps snps.fastp.json)
  run snippy --cpus "$CPUS" --ram 2 --force --all-files --fastpopt "--length_required 40" \
    --outdir "$TEST_TMP/se_trim" --ref "$REF_FA" \
    --se "$TEST_TMP/R1.fq"
  [ "$status" -eq 0 ]
  [ -s "$TEST_TMP/se_trim/snps.vcf" ]
  [ -s "$TEST_TMP/se_trim/snps.fastp.json" ]

  # --notrim disables fastp completely (no snps.fastp.json even with --all-files)
  run snippy --cpus "$CPUS" --ram 2 --force --nosv --notrim --all-files \
    --outdir "$TEST_TMP/se_notrim" --ref "$REF_FA" \
    --se "$TEST_TMP/R1.fq"
  [ "$status" -eq 0 ]
  [ -s "$TEST_TMP/se_notrim/snps.vcf" ]
  [ ! -e "$TEST_TMP/se_notrim/snps.fastp.json" ]
  ! grep -q "fastp " "$TEST_TMP/se_notrim/snps.log"

  # Non-Illumina (--asm) skips fastp cleanly and old --trim flag is rejected
  run snippy --cpus "$CPUS" --ram 2 --force \
    --outdir "$TEST_TMP/asm_notrim" --ref "$REF_FA" \
    --asm "$TEST_TMP/mut.fa"
  [ "$status" -eq 0 ]
  [ ! -e "$TEST_TMP/asm_notrim/snps.fastp.json" ]

  run snippy --trim --outdir "$TEST_TMP/old_trim" --ref "$REF_FA" --asm "$TEST_TMP/mut.fa"
  [ "$status" -ne 0 ]

  # FASTA reads for --se must fail loudly (no base qualities for FreeBayes / fastp)
  awk 'NR%4==1{sub(/^@/,">"); print; next} NR%4==2{print}' "$TEST_TMP/R1.fq" > "$TEST_TMP/R1.fa"
  run snippy --cpus "$CPUS" --ram 2 --force --nosv \
    --outdir "$TEST_TMP/se_fasta" --ref "$REF_FA" \
    --se "$TEST_TMP/R1.fa"
  [ "$status" -ne 0 ]
  [[ "$output" == *"FASTA"* && "$output" == *"FASTQ"* ]]

  # --basequal 0 and --basequal 35 must not crash fastp (--cut_mean_quality accepts 1..30)
  run snippy --cpus "$CPUS" --ram 2 --force --nosv --basequal 0 \
    --outdir "$TEST_TMP/se_bq0" --ref "$REF_FA" \
    --se "$TEST_TMP/R1.fq"
  [ "$status" -eq 0 ]
  run snippy --cpus "$CPUS" --ram 2 --force --nosv --basequal 35 \
    --outdir "$TEST_TMP/se_bq35" --ref "$REF_FA" \
    --se "$TEST_TMP/R1.fq"
  [ "$status" -eq 0 ]
  [[ "$output" == *"Clamping fastp --cut_mean_quality"* ]]

  # Re-running --force --notrim --all-files removes stale snps.fastp.json
  run snippy --cpus "$CPUS" --ram 2 --force --nosv --notrim --all-files \
    --outdir "$TEST_TMP/se_trim" --ref "$REF_FA" \
    --se "$TEST_TMP/R1.fq"
  [ "$status" -eq 0 ]
  [ ! -e "$TEST_TMP/se_trim/snps.fastp.json" ]
}

# =====================================================================
# 5. snippy-core: mixed modes, --fuzzy, --mask, --mask auto, --complex
# =====================================================================

@test "snippy-core combines PE, --long, and --asm folders with --fuzzy and --mask" {
  run snippy-core --prefix "$TEST_TMP/core" --ref "$REF_FA" --fuzzy 0.95 \
    "$TEST_TMP/pe" "$TEST_TMP/long" "$TEST_TMP/asm"
  [ "$status" -eq 0 ]
  for ext in aln full.aln tab vcf txt ref.fa; do
    [ -s "$TEST_TMP/core.$ext" ]
  done
  # Reference + 3 samples = 4 sequences in core.aln
  [ "$(grep -c '^>' "$TEST_TMP/core.aln")" -eq 4 ]

  # Strict 100% core + BED mask
  run snippy-core --prefix "$TEST_TMP/core_mask" --ref "$REF_FA" --fuzzy 1 --mask "$REF_BED" \
    "$TEST_TMP/pe" "$TEST_TMP/asm"
  [ "$status" -eq 0 ]
  [ -s "$TEST_TMP/core_mask.aln" ]

  # --mask auto
  run snippy-core --prefix "$TEST_TMP/core_auto" --ref "$REF_FA" --mask auto \
    "$TEST_TMP/pe" "$TEST_TMP/asm"
  [ "$status" -eq 0 ]
  [ -f "$TEST_TMP/core_auto.self_mask.bed" ]
}

@test "snippy-core --complex masks unequal-length complex by default and aligns with --complex" {
  mkdir -p "$TEST_TMP/cpx_iso"
  cp "$TEST_TMP/asm/snps.aligned.fa" "$TEST_TMP/cpx_iso/snps.aligned.fa"
  # Extract 6 bp from contig 1 (pos 2000..2005), flip pos 0 & 5, drop pos 3 -> unequal-length complex
  ref6="$(awk '/^>/{if(n++)exit; next} {printf "%s",$0}' "$REF_FA" | cut -c2000-2005 | tr 'acgt' 'ACGT')"
  b0="$(echo "${ref6:0:1}" | tr 'ACGT' 'TGCA')"
  b5="$(echo "${ref6:5:1}" | tr 'ACGT' 'TGCA')"
  alt5="${b0}${ref6:1:2}${ref6:4:1}${b5}"
  cat > "$TEST_TMP/cpx_iso/snps.vcf" <<EOF
##fileformat=VCFv4.2
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	cpx_iso
LBB_contig000001	2000	.	$ref6	$alt5	100	.	TYPE=complex	GT	1/1
EOF

  run snippy-core --prefix "$TEST_TMP/cpx_def" --ref "$REF_FA" "$TEST_TMP/cpx_iso"
  [ "$status" -eq 0 ]
  # Default masks all 6 bases as '-' (0 SNPs)
  [ "$(grep -c -v '^CHR' "$TEST_TMP/cpx_def.tab")" -eq 0 ]

  run snippy-core --prefix "$TEST_TMP/cpx_nw" --ref "$REF_FA" --complex "$TEST_TMP/cpx_iso"
  [ "$status" -eq 0 ]
  # --complex recovers the embedded SNPs
  [ "$(grep -c -v '^CHR' "$TEST_TMP/cpx_nw.tab")" -ge 1 ]
}

# =====================================================================
# 6. Helper scripts: snippy-multi, snippy-clean_full_aln, snippy-fasta_to_bed,
#                    snippy-vcf_extract_subs, snippy-vcf_to_tab
# =====================================================================

@test "snippy-multi generates --R1/--R2, --se, and --asm commands" {
  printf "isoPE\t%s\t%s\nisoSE\t%s\nisoASM\t%s\n" \
    "$TEST_TMP/R1.fq" "$TEST_TMP/R2.fq" "$TEST_TMP/R1.fq" "$TEST_TMP/mut.fa" \
    > "$TEST_TMP/input.tab"
  run snippy-multi "$TEST_TMP/input.tab" --ref "$REF_GBK" --cpus 4
  [ "$status" -eq 0 ]
  [[ "$output" == *"--outdir 'isoPE' --R1 "* ]]
  [[ "$output" == *"--outdir 'isoSE' --se "* ]]
  [[ "$output" == *"--outdir 'isoASM' --asm "* ]]
  [[ "$output" == *"snippy-core --ref"* ]]
}

@test "snippy-clean_full_aln and snippy-fasta_to_bed" {
  run snippy-clean_full_aln "$TEST_TMP/core.full.aln"
  [ "$status" -eq 0 ]
  # No lowercase or 'X' characters remain in sequence lines
  bad="$(echo "$output" | grep -v '^>' | tr -d -- 'ACGTN\n-')"
  [ -z "$bad" ]

  run snippy-fasta_to_bed --mask '-' "$TEST_TMP/asm/snps.aligned.fa"
  [ "$status" -eq 0 ]
  [ -n "$output" ]
}

@test "snippy-vcf_extract_subs and snippy-vcf_to_tab" {
  run snippy-vcf_extract_subs "$TEST_TMP/asm/snps.vcf"
  [ "$status" -eq 0 ]
  # Only SNPs remain, no ins/del
  [[ "$output" != *"TYPE=del"* ]]
  [[ "$output" != *"TYPE=ins"* ]]
  [[ "$output" == *"TYPE=snp"* ]]

  run snippy-vcf_to_tab --ref "$REF_FA" --vcf "$TEST_TMP/asm/snps.vcf"
  [ "$status" -eq 0 ]
  [[ "$output" == *"CHROM"*"EFFECT"*"LOCUS_TAG"* ]]
}
