[![CI](https://github.com/tseemann/snippy/actions/workflows/CI.yml/badge.svg)](https://github.com/tseemann/snippy/actions/workflows/CI.yml)
[![License: GPL v2](https://img.shields.io/badge/License-GPL%20v2-blue.svg)](https://www.gnu.org/licenses/old-licenses/gpl-2.0.en.html)
![Don't judge me](https://img.shields.io/badge/Language-Perl_5-steelblue.svg)
[![Version](https://img.shields.io/github/v/release/tseemann/snippy)](https://github.com/tseemann/snippy/releases)
[![Conda Downloads](https://img.shields.io/conda/dn/bioconda/snippy)](https://anaconda.org/bioconda/snippy)

# Snippy
Rapid haploid variant calling and core genome alignment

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
% snippy --cpus 16 --outdir mysnps --ref Listeria.gbk --R1 FDA_R1.fastq.gz --R2 FDA_R2.fastq.gz
<cut>
Walltime used: 3 min, 42 sec
Results folder: mysnps
Done.

% ls mysnps
snps.aligned.fa snps.bam snps.bam.bai snps.log snps.raw.vcf snps.sv.vcf snps.tab snps.vcf reference/
```

```
% head -5 mysnps/snps.tab
CHROM  POS     TYPE    REF   ALT    EVIDENCE        FTYPE STRAND NT_POS AA_POS LOCUS_TAG GENE PRODUCT EFFECT
chr      5958  snp     A     G      G:44 A:0        CDS   +      41/600 13/200 ECO_0001  dnaA replication protein DnaA missense_variant c.548A>C p.Lys183Thr
chr     35524  snp     G     T      T:73 G:1 C:1    tRNA  -   
chr     45722  ins     ATT   ATTT   ATTT:43 ATT:1   CDS   -                    ECO_0045  gyrA DNA gyrase
chr    100541  del     CAAA  CAA    CAA:38 CAAA:1   CDS   +                    ECO_0179      hypothetical protein
plas      619  complex GATC  AATA   GATC:28 AATA:0  
plas     3221  mnp     GA    CT     CT:39 CT:0      CDS   +                    ECO_p012  rep  hypothetical protein

% snippy-core --prefix core mysnps1 mysnps2 mysnps3 mysnps4 
Loaded 4 SNP tables.
Found 2814 core SNPs from 96615 SNPs.

% ls core.*
core.aln core.full.aln core.tab core.txt core.vcf
```

# Installation

## Conda
Install [Bioconda](https://bioconda.github.io/user/install.html) then:
```
conda install -c conda-forge -c bioconda snippy
```

# Check installation
Ensure you have the desired version:
```
snippy --version
```
Check that all dependencies are installed and working:
```
snippy --check
```

# Calling variants

## Input Requirements

You must provide a reference genome (`--ref`), an output directory (`--outdir`),
and **one** of the read/assembly input types below.

### Reference

Supply a haploid reference genome with `--ref` (or `--reference`). It may
contain multiple contigs/replicons (e.g. chromosome + plasmids) and must be an
uncompressed file in one of the following formats:

* **FASTA** (`.fa`, `.fna`, `.fasta`) — calls variants only (no gene/functional consequences).
* **GenBank** (`.gbk`, `.gbff`) or **EMBL** (`.embl`) — in addition to calling
  variants, Snippy automatically extracts the genome annotations and runs
  `snpEff` to predict variant consequences (`missense_variant`, `stop_gained`,
  `frameshift_variant`, etc.), populating the `ANN` tag in `snps.vcf` /
  `snps.sv.vcf` and the feature columns (`FTYPE`, `STRAND`, `NT_POS`, `AA_POS`,
  `LOCUS_TAG`, `GENE`, `PRODUCT`, `EFFECT`) in `snps.tab`.

*(Standalone GFF3 files are not supported as `--ref`.)*

### Reads

Choose **one** input mode (cannot be mixed in a single run):

Option | Aliases | Data type | File format
-------|---------|-----------|------------
`--R1` & `--R2` | `--pe1`/`--left`, `--pe2`/`--right` | Paired-end short reads (e.g. Illumina) | FASTQ or FASTA (`.gz` supported)
`--peil` | — | Interleaved paired-end short reads | FASTQ or FASTA (`.gz` supported)
`--se` | `--single` | Single-end short reads (e.g. Illumina SE, IonTorrent) | FASTQ or FASTA (`.gz` supported)
`--long` | `--ont` | High-accuracy long reads (ONT R10.4+ SUP, PacBio HiFi) | FASTQ or FASTA (`.gz` supported)
`--asm` | `--assembly` | Assembled genome / contigs (fast `minimap2` + `paftools.js` alignment) | FASTA (`.gz` supported)
`--ctgs` | `--contigs` | Assembled genome / contigs (shredded into 250 bp synthetic reads) | FASTA (`.gz` supported)
`--bam` | — | Pre-aligned reads mapped to the same `--ref` (skips alignment) | BAM

## Output Files

### All versions

Extension | Description
----------|--------------
.tab | A simple [tab-separated](http://en.wikipedia.org/wiki/Tab-separated_values) summary of all the variants
.vcf | The final annotated variants in [VCF](http://en.wikipedia.org/wiki/Variant_Call_Format) format
.sv.vcf | Large indels and structural variants called by `dysgu` (disable with `--nosv`)
.bam | The alignments in [BAM](http://en.wikipedia.org/wiki/SAMtools) format. Includes unmapped, multimapping reads. Excludes duplicates.
.bam.bai | Index for the .bam file
.log | A log file with the commands run and their outputs
.aligned.fa | A version of the reference but with `-` at position with `depth=0` and `N` for `0 < depth < --mincov` (**does not have variants**)
.raw.vcf | The unfiltered variant calls from Freebayes

### Up to v4 + v5 with `--all-files`

Extension | Description
----------|--------------
.txt | Summary statistics of the Snippy run and variant counts
.csv | A [comma-separated](http://en.wikipedia.org/wiki/Comma-separated_values) version of the .tab file
.html | A [HTML](http://en.wikipedia.org/wiki/HTML) version of the .tab file
.bed | The variants in [BED](http://genome.ucsc.edu/FAQ/FAQformat.html#format1) format
.gff | The variants in [GFF3](http://www.sequenceontology.org/gff3.shtml) format
.filt.vcf | The filtered variant calls from Freebayes
.subs.vcf | Substitution-only variants extracted from `.filt.vcf`
.consensus.fa | A version of the reference genome with *all* variants instantiated
.consensus.subs.fa | A version of the reference genome with *only substitution* variants instantiated
.aligned.fa.bed | BED mask of low/zero coverage and heterozygous sites used for consensus
.vcf.gz | Compressed .vcf file via [BGZIP](http://blastedbio.blogspot.com.au/2011/11/bgzf-blocked-bigger-better-gzip.html)
.vcf.gz.csi | Index for the .vcf.gz via `bcftools index`

### Up to v3.x only

Extension | Description
----------|--------------
.vcf.gz.tbi | Index for the .vcf.gz via [TABIX](http://bioinformatics.oxfordjournals.org/content/27/5/718.full)
.depth.gz | Output of `samtools depth -aa` for the `.bam` file
.depth.gz.tbi | Index for the `.depth.gz` file

## Columns in the TAB/CSV/HTML formats

Name | Description
-----|------------
CHROM | The sequence the variant was found in eg. the name after the ```>``` in the FASTA reference
POS | Position in the sequence, counting from 1
TYPE | The variant type: snp mnp ins del complex
REF | The nucleotide(s) in the reference
ALT | The alternate nucleotide(s) supported by the reads
EVIDENCE | Frequency counts for REF and ALT

If you supply a Genbank file as the `--reference` rather than a FASTA
file, Snippy will fill in these extra columns by using the genome annotation
to tell you which feature was affected by the variant:

Name | Description
-----|------------
FTYPE | Class of feature affected: CDS tRNA rRNA ...
STRAND | Strand the feature was on: + - .
NT_POS | Nucleotide position of the variant within the feature / Length in nt
AA_POS | Residue position / Length in aa (only if FTYPE is CDS)
LOCUS_TAG | The `/locus_tag` of the feature (if it existed)
GENE | The `/gene` tag of the feature (if it existed)
PRODUCT | The `/product` tag of the feature (if it existed)
EFFECT | The `snpEff` annotated consequence of this variant (ANN tag in .vcf)

## Variant Types

### Short variants and resolved indels (`snps.vcf` / `snps.tab`)

Type | Name | Example
-----|------|-------------
snp  | Single Nucleotide Polymorphism |  A => T
mnp  | Multiple Nucleotide Polymorphism | GC => AT
ins  | Insertion | ATT => AGTT
del  | Deletion | ACGG => ACG
complex | Combination of snp/mnp | ATTC => GTTA

### Structural variants (`snps.sv.vcf`)

Unless `--nosv` (or `--asm`) is set, Snippy also runs `dysgu` to detect large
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
variants are called by [dysgu](https://github.com/kcleal/dysgu) (disable with
`--nosv`). When using `--asm`, variants are called directly via whole-genome
alignment with `minimap2 -cx asm5` and `paftools.js`.
The key parameters under user control are:

* `--mincov` - the minimum number of reads covering a site to be considered (default=0, AUTO: 20% of chromosomal median depth, clamped to 5–25; 10 for `--ctgs`)
* `--minfrac` - the minimum quality-weighted proportion `QA/(QA+QR)` of reads supporting the variant (default=0.9, 0=OFF)
* `--minqual` - the minimum VCF variant call "quality" (default=30)

## Looking at variants in detail with `snippy-vcf_report`

If you run Snippy with the `--report` option it will automatically run
`snippy-vcf_report` and generate a `snps.report.txt` which has a section
like this for each SNP in `snps.vcf`:
```
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
>LBB_contig000001:10332 snp A=>T DP=7 Q=66.3052 [7]

         10301     10311     10321     10331     10341     10351     10361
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
run it directly:
```
cd snippydir
snippy-vcf_report --cpus 8 --auto > snps.report.txt
```
If you want a HTML version for viewing in a web browser, use the `--html` option:
```
cd snippydir
snippy-vcf_report --html --cpus 16 --auto > snps.report.html
```
It works by running `samtools tview` for each variant, which can be very slow
if you have 1000s of variants. Using `--cpus` as high as possible is recommended.

## Options

* `--rgid` will set the Read Group (`RG`) ID (`ID`) and Sample (`SM`) in the BAM and VCF file.
If not supplied, it will use the `--outdir` folder name for both `ID` and `SM`.

* `--mapqual` is the minimum mapping quality to accept in variant calling. BWA MEM uses `60`
to mean a read is "uniquely mapped". 

* `--basequal` is minimum quality a nucleotide needs to be used in variant calling. We use
`13` which corresponds to error probability of ~5%. It is a traditional SAMtools value.

* `--maxsoft` is how many bases of an alignment to allow to be soft-clipped before discarding
the alignment. This is to encourage global over local alignment, and is passed to the
`samclip` tool.

* `--mincov` and `--minfrac` apply hard thresholds to variant calling beyond
the statistical model. `--mincov` defaults to `0` (`AUTO`: 20% of the
chromosomal median depth, clamped between 5 and 25, or 10 for `--ctgs`).
`--minfrac` defaults to `0.9` (`0` = OFF) and requires a base-quality-weighted
allele fraction `QA/(QA+QR)` of at least `--minfrac` for both SNPs and indels.
You can set explicit values (e.g. `--mincov 10 --minfrac 0.9`) to override.

* `--nosv` disables large-indel and structural variant calling with `dysgu`
(skips `snps.sv.vcf` and large-indel merging).

* `--long` (alias `--ont`) enables long-read mode for high-accuracy ONT R10.4+
SUP or PacBio HiFi reads (`minimap2 -ax lr:hq` + Freebayes + `dysgu --mode nanopore-r10`).

* `--targets` takes a BED file and only calls variants in those regions. Not normally needed
unless you are only interested in variants in specific loci (eg. AMR genes) but are still
performing WGS rather than amplicon sequencing.

* `--contigs` (`--ctgs`) allows you to call SNPs from contigs rather than reads. It shreds the contigs
into synthetic reads, to put the calls on even footing with other read samples in a
multi-sample analysis.

* `--asm` (alias `--assembly`) calls variants directly from an assembly/contigs FASTA using
whole-genome alignment (`minimap2 -cx asm5` + `paftools.js`), which is much faster than
`--ctgs` and handles large indels natively while producing the same `snippy-core`-compatible
output files.


# Core SNP phylogeny

If you call SNPs for multiple isolates from the same reference, you can
produce an alignment of "core SNPs" which can be used to build a
high-resolution phylogeny (ignoring possible recombination).  A "core site"
is a genomic position that is present in _all_ the samples.  A core site can
have the same nucleotide in every sample ("monomorphic") or some samples can
be different ("polymorphic" or "variant").  If we ignore the complications
of "ins", "del" variant types, and just use variant sites, these are the "core SNP genome".

## Input Requirements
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
Isolate1c	/path/to/R1.fa		/path/to/R2.fa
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

## Output Files

Extension | Description
----------|--------------
.aln | A core SNP alignment in FASTA format (filtered with `coresnpfilter`)
.full.aln | A whole genome SNP alignment (includes invariant sites)
.tab | Tab-separated columnar list of **core** SNP sites with alleles but NO annotations
.vcf | Multi-sample VCF file with genotype `GT` tags for all discovered alleles
.txt | Tab-separated columnar list of alignment/core-size statistics
.ref.fa | FASTA version/copy of the `--ref`
.self_mask.bed | BED file generated if `--mask auto` is used.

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
`n`       | Heterozygous or poor quality genotype  (has `GT=0/1` or `QUAL < --minqual` in `snps.raw.vcf`)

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

* Use `--fuzzy` (a number `> 0` and `<= 1`, default `0.95`) to set the soft-core
  threshold passed to `coresnpfilter -c` when generating `core.aln`. Use
  `--fuzzy 1` for a strict 100% core SNP alignment.
* Use `--complex` to align unequal-length `complex` variants (via Needleman-Wunsch)
  and recover embedded SNPs instead of masking those positions as `-` (default).
* If you want to mask certain regions of the genome, you can provide a BED file
  with the `--mask` parameter. Any SNPs in those regions will be excluded. This
  is common for genomes like *M.tuberculosis* where pesky repetitive PE/PPE/PGRS
  genes cause false positives, or masking phage regions. A `--mask` bed file
  for *M.tb* is provided with Snippy in the `etc/Mtb_NC_000962.3_mask.bed`
  folder. It is derived from the XLSX file from https://gph.niid.go.jp/tgs-tb/
* If you use the `snippy --cleanup` option the reference files will be deleted.
  This means `snippy-core` can not "auto-find" the reference. In this case you
  simply use `snippy-core --ref REF` to provide the reference in FASTA format.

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

## Only calling SNPs in particular regions

If you are looking for specific SNPs, say AMR related ones in particular genes
in your reference genome, you can save much time by only calling variants there.
Just put the regions of interest into a BED file:
```
snippy --targets sites.bed ...
```

## Finding SNPs between contigs

Sometimes one of your samples is only available as contigs, without
corresponding FASTQ reads. You can still use these contigs with Snippy
to find variants against a reference. It does this by shredding the contigs
into 250 bp single-end reads at `2 × --mincov` uniform coverage.

To use this feature, instead of providing `--R1` and `--R2` you use the
`--ctgs` option with the contigs file:

```
% ls
ref.gbk mutant.fasta

% snippy --outdir mut1 --ref ref.gbk --ctgs mut1.fasta
Shredding mut1.fasta into pseudo-reads.
Identified 257 variants.

% snippy --outdir mut2 --ref ref.gbk --ctgs mut2.fasta
Shredding mut2.fasta into pseudo-reads.
Identified 413 variants.

% snippy-core mut1 mut2 
Found 129 core SNPs from 541 variant sites.

% ls
core.aln core.full.aln ...
```

This output folder is completely compatible with `snippy-core` so you can
mix FASTQ and contig based `snippy` output folders to produce alignments.

Alternatively, you can use `--asm` (alias `--assembly`) to align an assembly
directly with `minimap2 -cx asm5` and call variants with `paftools.js`:

```
% snippy --outdir mut1 --ref ref.gbk --asm mut1.fasta
```

`--asm` is much faster than `--ctgs`, natively calls large indels without
shredding, and produces the same `snippy-core`-compatible output files.

## Correcting assembly errors

The _de novo_ assembly process attempts to reconstruct the reads into the original 
DNA sequences they were derived from. These reconstructed sequences are called 
_contigs_ or _scaffolds_. For various reasons, small errors can be introduced into
the assembled contigs which are not supported by the original reads used in the 
assembly process.

A common strategy is to align the reads back to the contigs to check for discrepancies.
These errors appear as variants (SNPs and indels). If we can _reverse_ these variants
then we can "correct" the contigs to match the evidence provided by the original reads.
Obviously this strategy can go wrong if one is not careful about _how_ the read alignment
is performed and which variants are accepted.

Snippy is able to help with this contig correction process. With `--all-files`, it
produces a `snps.consensus.fa` FASTA file which is the `ref.fa` input file provided
but with the discovered variants in `snps.vcf` applied!

However, Snippy is not perfect and sometimes finds questionable variants. Typically
you would make a copy of `snps.vcf` (let's call it `corrections.vcf`) and remove those
lines corresponding to variants we don't trust. For example, when correcting Roche 454
and PacBio SMRT contigs, we primarily expect to find homopolymer errors and hence
expect to see `ins` more than `snp` type variants. 

In this case you need to run the correcting process manually using these steps:

```
% cd snippy-outdir
% cp snps.vcf corrections.vcf
% $EDITOR corrections.vcf
% bcftools view -Oz -o corrections.vcf.gz corrections.vcf
% bcftools index corrections.vcf.gz
% bcftools consensus -f ref.fa corrections.vcf.gz > corrected.fa
```

You may wish to _iterate_ this process by using `corrected.fa` as a new `--ref` for
a repeated run of Snippy. Sometimes correcting one error allows BWA to align things
it couldn't before, and new errors are uncovered.

Snippy may not be the best way to correct assemblies - you should consider
dedicated tools such as [PILON](http://www.broadinstitute.org/software/pilon/) 
or [iCorn2](http://icorn.sourceforge.net/), or adjust the 
Quiver parameters (for Pacbio data).

## Unmapped Reads

Sometimes you are interested in the reads which did *not* align to the reference genome.
These reads represent DNA that was novel to *your* sample which is potentially interesting.
A standard strategy is to *de novo* assemble the unmapped reads to discover these novel
DNA elements, which often comprise mobile genetic elements such as plasmids.

By default, Snippy does **not** keep the unmapped reads, not even in the BAM file.
If you wish to keep them, use the `--unmapped` option and the unaligned reads will
be saved to compressed FASTQ files:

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

