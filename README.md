[![CI](https://github.com/tseemann/snippy/actions/workflows/CI.yml/badge.svg)](https://github.com/tseemann/snippy/actions/workflows/CI.yml)
[![License: GPL v2](https://img.shields.io/badge/License-GPL%20v2-blue.svg)](https://www.gnu.org/licenses/old-licenses/gpl-2.0.en.html)
![Don't judge me](https://img.shields.io/badge/Language-Perl_5-steelblue.svg)
[![Version](https://img.shields.io/github/v/release/tseemann/snippy)](https://github.com/tseemann/snippy/releases)
[![Conda Downloads](https://img.shields.io/conda/dn/bioconda/snippy)](https://anaconda.org/bioconda/snippy)

# Snippy
Rapid microbial reference-based haploid variant calling and core genome alignment from short reads, long reads, and genome assemblies

## Synopsis

<img src="snippy-logo.png" alt="Snippy logo" width="160" align="right" />

Snippy finds variants (SNPs, INDELs, SVs) between a haploid reference genome and your high-throughput sequence
reads.  It will find both substitutions (snps) and insertions/deletions
(indels).  It will use as many CPUs as you can give it on a single computer
(tested to 64 cores).  It is designed with speed in mind, and produces a
consistent set of output files in a single folder.  It can then take a set
of Snippy results using the same reference and generate a core SNP alignment
(and ultimately a phylogenomic tree).

## Quick Start
```
% snippy --cpus 16 --outdir FDA --ref Listeria.gbk --R1 FDA_R1.fastq.gz --R2 FDA_R2.fastq.gz

% head -n 7 FDA/snps.tab
CHROM  POS     TYPE    REF   ALT    EVIDENCE        FTYPE STRAND NT_POS AA_POS EFFECT                                       LOCUS_TAG GENE PRODUCT
chr      5958  snp     A     G      G:44 A:0        CDS   +      41/600 13/200 missense_variant c.548A>C p.Lys183Thr        ECO_0001  dnaA replication protein DnaA
chr     35524  snp     G     T      T:73 G:1 C:1    tRNA  -
chr     45722  ins     ATT   ATTT   ATTT:43 ATT:1   CDS   -                    frameshift_variant                           ECO_0045  gyrA DNA gyrase
chr    100541  del     CAAA  CAA    CAA:38 CAAA:1   CDS   +                    frameshift_variant                           ECO_0179       hypothetical protein
plas      619  complex GATC  AATA   AATA:28 GATC:0
plas     3221  mnp     GA    CT     CT:39 GA:0      CDS   +                    missense_variant                             ECO_p012  rep  hypothetical protein

% snippy --cpus 16 --outdir CDC --ref Listeria.gbk --long ONT.fq.gz

% snippy --outdir NSA --ref Listeria.gbk --asm spades.fasta

% snippy-core --ref Listeria.gbk --fuzzy 0.95 FDA/ CDC/ NSA/
Loaded 3 SNP tables.
Found 2814 core SNPs from 96615 SNPs.

% ls core.*
core.aln core.full.aln core.tab core.txt core.vcf

% iqtree --pathogen -s core.full.aln --prefix core -T AUTO

# open Newick file "core.treefile" in your treeviewer
```

# Installation

Install [Bioconda](https://bioconda.github.io/user/install.html) then:
```sh
conda install -c conda-forge -c bioconda snippy
snippy --version
snippy --check
```

# Running Snippy

## Input files

### Reference

Supply a haploid reference genome with `--ref` (or `--reference`). It may
contain multiple contigs/replicons (e.g. chromosome + plasmids) and must be
uncompressed:

Format | Extensions | Consequences | Notes
-------|------------|--------------|------
FASTA | `.fa`, `.fna`, `.fasta` | No | Calls variants only (no gene/functional annotation)
GenBank | `.gbk`, `.gbff` | Yes (`snpEff`) | Extracts annotations; populates `ANN` in `.vcf`/`.sv.vcf` and feature columns in `.tab`
GFF3 | `.gff`, `.gff3` | — | Currently unsupported

### Reads

Choose **one** input mode (cannot be mixed in a single run):

Option | Data type | File format
-------|-----------|------------
`--R1` & `--R2` | Paired-end short reads (e.g. Illumina) | FASTQ (`.gz` supported)
`--peil` | Interleaved paired-end short reads | FASTQ (`.gz` supported)
`--se` | Single-end short reads (e.g. Illumina SE, IonTorrent) | FASTQ (`.gz` supported)
`--long` | High-accuracy long reads (ONT R10.4+ SUP, PacBio HiFi) | FASTQ (`.gz` supported)
`--asm` | Assembled genome / contigs (fast `minimap2` + `paftools.js` alignment) | FASTA (`.gz` supported)
`--ctgs` | Assembled genome / contigs (shredded into 250 bp synthetic reads) | FASTA (`.gz` supported)
`--bam` | Pre-aligned reads mapped to the same `--ref` (skips alignment) | BAM, CRAM, or SAM

## Output Files

### All versions

Extension | Description
----------|--------------
`.tab` | A simple [tab-separated](http://en.wikipedia.org/wiki/Tab-separated_values) summary of all the variants
`.vcf` | The final annotated variants in [VCF](http://en.wikipedia.org/wiki/Variant_Call_Format) format
`.bam` | The alignments in [BAM](http://en.wikipedia.org/wiki/SAMtools) format. Includes unmapped, multimapping reads. Excludes duplicates.
`.bam.bai` | Index for the .bam file
`.log` | A log file with the commands run and their outputs
`.aligned.fa` | A version of the reference with substitution variants applied, `-` at positions with `depth=0`, `N` for `0 < depth < --mincov`, and `n` for heterozygous/low-qual sites (no indels)
`.raw.vcf` | The unfiltered variant calls from Freebayes

### v5.x only

Extension | Description
----------|--------------
`.sv.vcf` | Large indels and structural variants called by `delly` (disable with `--nosv`)

### Up to v4 + v5 with `--all-files`

Extension | Description
----------|--------------
`.txt` | Summary statistics of the Snippy run and variant counts
`.csv` | A [comma-separated](http://en.wikipedia.org/wiki/Comma-separated_values) version of the .tab file
`.html` | An [HTML](http://en.wikipedia.org/wiki/HTML) version of the .tab file
`.bed` | The variants in [BED](http://genome.ucsc.edu/FAQ/FAQformat.html#format1) format
`.gff` | The variants in [GFF3](http://www.sequenceontology.org/gff3.shtml) format
`.filt.vcf` | The filtered variant calls (Freebayes + merged `delly` large indels, or `paftools.js` for `--asm`)
`.subs.vcf` | Substitution-only variants extracted from `.filt.vcf`
`.consensus.fa` | A version of the reference genome with *all* variants instantiated
`.consensus.subs.fa` | A version of the reference genome with *only substitution* variants instantiated
`.aligned.fa.bed` | BED mask of low/zero coverage and heterozygous sites used for consensus
`.vcf.gz` | Compressed .vcf file via [BGZIP](http://blastedbio.blogspot.com.au/2011/11/bgzf-blocked-bigger-better-gzip.html)
`.vcf.gz.csi` | Index for the .vcf.gz via `bcftools index`
`.fastp.json` | JSON trimming report from `fastp` (Illumina reads; disable with `--notrim`)

### Up to v3.x only

Extension | Description
----------|--------------
`.vcf.gz.tbi` | Index for the .vcf.gz via [TABIX](http://bioinformatics.oxfordjournals.org/content/27/5/718.full)
`.depth.gz` | Output of `samtools depth -aa` for the `.bam` file
`.depth.gz.tbi` | Index for the `.depth.gz` file

## Columns in the TAB/CSV/HTML formats

Name | Description
-----|------------
CHROM | The sequence the variant was found in eg. the name after the ```>``` in the FASTA reference
POS | Position in the sequence, counting from 1
TYPE | The variant type: snp mnp ins del complex
REF | The nucleotide(s) in the reference
ALT | The alternate nucleotide(s) supported by the reads
EVIDENCE | Frequency counts for REF and ALT

If you supply a GenBank file as the `--reference` rather than a FASTA
file, Snippy will fill in these extra columns by using the genome annotation
to tell you which feature was affected by the variant:

Name | Description
-----|------------
FTYPE | Class of feature affected: CDS tRNA rRNA ...
STRAND | Strand the feature was on: + - .
NT_POS | Nucleotide position of the variant within the feature / Length in nt
AA_POS | Residue position / Length in aa (only if FTYPE is CDS)
EFFECT | The `snpEff` annotated consequence of this variant (ANN tag in .vcf)
LOCUS_TAG | The `/locus_tag` of the feature (if it existed)
GENE | The `/gene` tag of the feature (if it existed)
PRODUCT | The `/product` tag of the feature (if it existed)

## Variant Types

### Short variants and resolved indels (`snps.vcf` / `snps.tab`)

Type | Name | Example
-----|------|-------------
`snp` | Single Nucleotide Polymorphism | A => T
`mnp` | Multiple Nucleotide Polymorphism | GC => AT
`ins` | Insertion | ATT => AGTT
`del` | Deletion | ACGG => ACG
`complex` | Combination of snp/mnp | ATTC => GTTA

### Structural variants (`snps.sv.vcf`)

Unless `--nosv` (or `--asm`) is set, Snippy also runs `delly` to detect large
indels (≥30 bp) and structural variants, writing all `PASS` calls (annotated
with `snpEff` if the reference has features) to `snps.sv.vcf`. Non-overlapping
sequence-resolved `DEL` and `INS` calls are automatically merged into
`snps.vcf` and `snps.tab` as `del` and `ins`, while symbolic SVs remain in
`snps.sv.vcf`:

`SVTYPE` | Name | Notes
---------|------|------
`DEL` | Large deletion (≥30 bp) | Sequence-resolved; also merged into `snps.vcf` / `snps.tab` as `del`
`INS` | Large insertion (≥30 bp) | Sequence-resolved calls are also merged as `ins`; unresolved large insertions stay in `snps.sv.vcf` as symbolic `<INS>`
`DUP` | Tandem duplication | Symbolic `<DUP>`, `snps.sv.vcf` only
`INV` | Inversion | Symbolic `<INV>`, `snps.sv.vcf` only
`BND` / `TRA` | Breakend / translocation | Inter-contig rearrangements (e.g. plasmid–chromosome), `snps.sv.vcf` only

## The variant caller

Short variant calling is performed by
[Freebayes](https://github.com/ekg/freebayes), and large indels / structural
variants are called by [Delly](https://github.com/dellytools/delly) (disable with
`--nosv`). When using `--asm`, variants are called directly via whole-genome
alignment with `minimap2 -cx asm5` and `paftools.js`.
The key parameters under user control are:

* `--mincov` - the minimum number of reads covering a site to be considered (default=0, AUTO: 20% of chromosomal median depth, clamped to 5–25; 10 for `--ctgs`)
* `--minfrac` - the minimum quality-weighted proportion `QA/(QA+QR)` of reads supporting the variant (default=0.9, 0=OFF)
* `--minqual` - the minimum VCF variant call "quality" (default=30)

In v5, `--minfrac` uses the base-quality-weighted allele fraction `QA/(QA+QR)`
(where `QA` and `QR` are Freebayes's sums of base qualities supporting the
alternate and reference alleles, respectively) rather than raw read counts
(`AO/DP`). Weighting by base quality downweights low-quality sequencing errors
and behaves consistently across both SNPs and indels. Because Freebayes is run
diploid (`-p 2`) to detect mixtures, any `0/1` site that passes
`QA/(QA+QR) >= --minfrac` and `QUAL >= --minqual` is rescued as a haploid
(`1/1`) variant call, while sites below `--minfrac` or `--minqual` are masked
as `n` in `snps.aligned.fa`.

## Looking at variants in detail with `snippy-vcf_report`

If you run Snippy with the `--report` option it will automatically run
`snippy-vcf_report` on a MAPQ-filtered copy of `snps.bam` (`-q --mapqual`)
and generate a `snps.report.txt` containing a summary header, enriched
per-variant metadata (`RO`, `AO`, `AF`, strand counts, `FILTER`, and
`snpEff` annotation when present), a column pointer (`v`) marking the
variant site, and a `samtools tview` alignment for each variant in `snps.vcf`:
```
# snippy-vcf_report 5.9.10
# VCF: snps.vcf (12 variants)
# BAM: /tmp/snippy.12345.Q60.bam
# REF: reference/ref.fa
# WIDTH: 80

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
>LBB_contig000001:10332 snp A=>T DP=7 RO=0 AO=7 AF=1.00 STRAND=R:0/0,A:3/4 Q=66.3 dnaA missense_variant c.103A>T p.Ile35Phe [7]

         10301     10311     10321     10331     10341     10351     10361
                                        v
tcttctccgagaagggaatataatttaaaaaaattcttaaataattcccttccctcccgttataaaaattcttcgcttat
........................................T.......................................
,,,,,,  ,,,,,,,,,,,,,,,,,,,,,t,,,,,,,,,,t,,t,,,,,,,,,,,,,,,,g,,,,,,,g,,,,,,,,,t,
,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,, .......T..................A............A.......
.........................A........A.....T...........    .........C..............
.....A.....................C..C........CT.................TA.............
,a,,,,,a,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,t,t,,,g,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,
,,,,,ga,,,,,,,c,,,,,,,t,,,,,,,,,,g,,,,,,t,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,,
                            ............T.C..............G...............G......
                                                    ,,,,,,,g,,,,,,,,g,,,,,,,,,,,
                                                           g,,,,,,,,,,,,,,,,,,,,
```

If you wish to generate this report *after* you have run Snippy, you can
run it directly (it accepts plain `.vcf`, bgzipped `.vcf.gz`, and `.bcf`
files, and note that `--auto` reads the unfiltered `snps.bam`):
```
cd snippydir
snippy-vcf_report --cpus 8 --width 120 --auto > snps.report.txt
```
If you want a self-contained HTML report (with a searchable summary table,
colour-coded bases, highlighted variant columns, and anchor links) for
viewing in a web browser, use the `--html` option:
```
cd snippydir
snippy-vcf_report --html --cpus 16 --width 120 --auto > snps.report.html
```
It works by running `samtools tview` for each variant, which can be slow
if you have 1000s of variants. Using `--cpus` as high as possible is recommended.

## Options

Option | Default | Description
-------|---------|------------
`--rgid` | `--outdir` name | Sets the Read Group (`RG`) `ID` and Sample (`SM`) in the BAM and VCF files.
`--mapqual` | `60` | Minimum mapping quality to accept in variant calling (`60` is BWA MEM's value for a uniquely mapped read).
`--basequal` | `13` | Minimum base quality to use in variant calling (`13` ≈ 5% error probability, a traditional SAMtools default).
`--maxsoft` | `10` | Maximum soft-clipped bases allowed before discarding an alignment (`samclip`), encouraging global over local alignment.
`--mincov` | `0` (`AUTO`) | Minimum site depth for calling variants (`0` = AUTO: 20% of chromosomal median depth, clamped to 5–25; 10 for `--ctgs`).
`--minfrac` | `0.9` | Minimum base-quality-weighted allele fraction `QA/(QA+QR)` for both SNPs and indels (`0` = OFF).
`--minqual` | `30` | Minimum VCF variant call quality (`QUAL` column).
`--nosv` | OFF | Disables large-indel and structural variant calling with `delly` (skips `snps.sv.vcf` and large-indel merging).
`--notrim` | OFF | Disables Illumina read adapter and low-quality tail trimming with `fastp` (trimming is ON by default using `--basequal`, streamed directly into `bwa mem`).
`--fastpopt` | `''` | Extra options to pass to `fastp` during read trimming.


# Core SNP phylogeny

If you call SNPs for multiple isolates from the same reference, you can
produce an alignment of "core SNPs" which can be used to build a
high-resolution phylogeny (ignoring possible recombination).  A "core site"
is a genomic position that is present in _all_ the samples.  A core site can
have the same nucleotide in every sample ("monomorphic") or some samples can
be different ("polymorphic" or "variant").  If we ignore the complications
of "ins", "del" variant types, and just use variant sites, these are the "core SNP genome".

## Input files
* a set of Snippy folders which used the same `--ref` sequence.

### Using `snippy-multi`

To simplify running a set of isolate sequences (reads or contigs)
against the same reference, you can use the `snippy-multi` script.
This script requires a *tab separated* input file as follows, and
can handle paired-end reads, single-end reads, and assembled contigs.
```
# input.tab = ID R1 [R2]
Isolate1	/path/to/R1.fq.gz	/path/to/R2.fq.gz
Isolate1b	/path/to/R1.fastq.gz	/path/to/R2.fastq.gz
# single end reads supported too
Isolate2	/path/to/SE.fq.gz
Isolate2b	/path/to/iontorrent.fastq
# or already assembled contigs if you don't have reads
Isolate3	/path/to/contigs.fa
Isolate3b	/path/to/reference.fna.gz
```
Then one would run this to generate the output script.
The first parameter should be the `input.tab` file.
The remaining parameters should be any remaining
shared `snippy` parameters. The `ID` will be used for
each isolate's `--outdir`.
```
% snippy-multi input.tab --ref Reference.gbk --cpus 16 > runme.sh

% less runme.sh   # check the script makes sense

% sh ./runme.sh   # leave it running over lunch
```
It will also run `snippy-core` at the end to generate the
core genome SNP alignment files `core.*`.

## Running `snippy-core`

`snippy-core` combines a set of Snippy output folders generated against the same
reference genome into a whole-genome alignment (`core.full.aln`), a core SNP
alignment (`core.aln`), and a multi-sample VCF (`core.vcf`):

Option | Default | Description
-------|---------|------------
`--prefix` | `core` | Output filename prefix for all generated alignment and summary files.
`--fuzzy` | `0.95` | Soft-core fraction (`> 0` and `<= 1`) passed to `coresnpfilter -c` when generating `core.aln` (`1` = strict 100% core).
`--complex` | OFF | Align unequal-length `complex` variants via Needleman-Wunsch to recover embedded SNPs instead of masking those sites as `-`.
`--maxhap` | `100` | Maximum haplotype/variant length (bp) to decompose into individual SNPs.

## Output Files

Extension | Description
----------|--------------
`.aln` | A core SNP alignment in FASTA format (filtered with `coresnpfilter`)
`.full.aln` | A whole genome SNP alignment (includes invariant sites)
`.tab` | Tab-separated columnar list of **core** SNP sites with alleles but NO annotations
`.vcf` | Multi-sample VCF file with genotype `GT` tags for all discovered alleles
`.txt` | Tab-separated columnar list of alignment/core-size statistics
`.ref.fa` | FASTA version/copy of the `--ref`
`.self_mask.bed` | BED file generated if `--mask auto` is used.

## Columns in `core.txt`

Name | Description
-----|------------
ID | Reference + Sample
LENGTH | Length of the reference
ALIGNED | Number of sites aligned to
UNALIGNED | Number of sites unaligned
VARIANT | Number of sites different from the reference
HET | Number of sites heterozygous or poor quality genotype represented with an n (`--minqual`)
MASKED | Number of sites masked in reference represented with an X (`--mask`)
LOWCOV | Number of sites low coverage in this sample represented with an N (`--mincov`)

## Why is `core.full.aln` an alphabet soup?

The `core.full.aln` file is a FASTA formatted multiple sequence alignment file.
It has one sequence for the reference, and one for each sample participating in
the core genome calculation.  Each sequence has the same length as the reference
sequence.

Character | Meaning
----------|-----------
`ATGC`    | Same as the reference
`atgc`    | Different from the reference
`-`       | Zero coverage in this sample **or** a deletion relative to the reference
`N`       | Low coverage in this sample (based on `--mincov`)
`X`       | Masked region of reference (from `--mask`)
`n`       | Heterozygous or poor quality genotype (alt fraction `< --minfrac` or `QUAL < --minqual` in `snps.raw.vcf`)

You can remove all the "weird" characters and replace them with `N` using the included
`snippy-clean_full_aln`.  This is useful when you need to pass it to a tree-building
or recombination-removal tool:

```
% snippy-clean_full_aln core.full.aln > clean.full.aln
% run_gubbins.py -p gubbins clean.full.aln
% coresnpfilter -e -c 0.95 gubbins.filtered_polymorphic_sites.fasta > clean.core.aln
% iqtree --pathogen -s clean.core.aln --prefix clean.core
```

## Options

* If you want to mask certain regions of the genome, you can provide a BED file
  with the `--mask` parameter. Any SNPs in those regions will be excluded. This
  is common for genomes like *M. tuberculosis* where pesky repetitive PE/PPE/PGRS
  genes cause false positives, or masking phage regions. A `--mask` BED file
  for *M.tb* is provided with Snippy at `etc/Mtb_NC_000962.3_mask.bed`.
  It is derived from the XLSX file from https://gph.niid.go.jp/tgs-tb/

# Advanced usage

## Increasing speed when too many reads

Sometimes you will have far more sequencing depth than you need to call SNPs.
A common problem is a whole MiSeq flowcell for a single bacterial isolate,
where 25 million reads results in genome depth as high as 2000x. This makes
Snippy far slower than it needs to be, as most SNPs will be recovered with
50-100x depth. If you know you have 10 times as much data as you need,
Snippy can randomly sub-sample your FASTQ data:
```
# have 1000x depth, only need 100x so sample at 10%
snippy --subsample 0.1  ...
<snip>
Sub-sampling reads at rate 0.1
<snip>
```

## Finding SNPs between contigs

Sometimes one of your samples is only available as contigs or a draft assembly,
without corresponding FASTQ reads. You can still use these assemblies with
Snippy to find variants against a reference using the `--asm` (alias
`--assembly`) option, which aligns the assembly directly with `minimap2 -cx asm5`
and calls variants (including large indels) with `paftools.js`:

```
% ls
ref.gbk mut1.fasta mut2.fasta

% snippy --outdir mut1 --ref ref.gbk --asm mut1.fasta
Identified 257 variants.

% snippy --outdir mut2 --ref ref.gbk --asm mut2.fasta
Identified 413 variants.

% snippy-core --ref ref.gbk mut1 mut2
Found 129 core SNPs from 541 variant sites.

% ls
core.aln core.full.aln ...
```

This output folder is completely compatible with `snippy-core` so you can
mix FASTQ and assembly based `snippy` output folders to produce alignments.

*(The legacy `--ctgs` option is also still supported and shreds contigs into
250 bp synthetic reads at `2 × --mincov` uniform coverage.)*

## Unmapped Reads

Sometimes you are interested in the reads which did *not* align to the reference genome.
These reads represent DNA that was novel to *your* sample which is potentially interesting.
A standard strategy is to *de novo* assemble the unmapped reads to discover these novel
DNA elements, which often comprise mobile genetic elements such as plasmids.

By default, Snippy does **not** write unmapped reads to separate FASTQ files
(though they are kept in `snps.bam`). If you want them extracted, use the
`--unmapped` option and the unaligned reads will be saved to compressed FASTQ files:

```
% snippy --outdir out --unmapped ....

% ls out/
snps.unmapped_R0.fq.gz snps.unmapped_R1.fq.gz snps.unmapped_R2.fq.gz snps.unmapped_SE.fq.gz ....
```

# Information

## Etymology

The name Snippy is a combination of
[SNP](http://en.wikipedia.org/wiki/Single-nucleotide_polymorphism)
(pronounced "snip"), [snappy](http://www.thefreedictionary.com/snappy)
(meaning "quick") and [Skippy the Bush
Kangaroo](http://en.wikipedia.org/wiki/Skippy_the_Bush_Kangaroo) (to
represent its Australian origin)

## License

Snippy is free software, released under the 
[GPL (version 2)](https://raw.githubusercontent.com/tseemann/snippy/master/LICENSE).

## Issues

Please submit suggestions and bug reports to the 
[Issue Tracker](https://github.com/tseemann/snippy/issues)

## Author
[Torsten Seemann](https://twitter.com/torstenseemann)

