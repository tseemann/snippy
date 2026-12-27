SHELL := /bin/bash
.ONESHELL:
.DELETE_ON_ERROR:

# Configurable parameters
CPUS       ?= 4
RAM        ?= 8
SNIPPY     ?= ../bin/snippy
ART_MODEL  ?= HS25
READ_LEN   ?= 150
FRAG_MEAN  ?= 350
FRAG_SD    ?= 50
SNP_RATE   ?= 0.002
INDEL_RATE ?= 0.0002
LARGE_DELS ?= 3

# Sweep grids
DEPTHS     ?= 15 30 50 100 200
NOISES     ?= clean noisy
MINCOVS    ?= 4,6,8,10,15,20
MINFRACS   ?= 0,0.80,0.85,0.90,0.95

# Discover reference FASTAs in refs/*.fa (or run `make smoke` using ../test/example.fna)
REFS       := $(wildcard refs/*.fa)
GENOMES    := $(basename $(notdir $(REFS)))

RESULTS    := $(foreach g,$(GENOMES),$(foreach d,$(DEPTHS),$(foreach n,$(NOISES),results/$(g)_$(d)x_$(n).tsv)))

.PHONY: all smoke summary clean help

help:
	@echo "Snippy (mincov, minfrac) benchmark harness"
	@echo "Usage:"
	@echo "  1. Place one or more complete reference FASTAs in benchmark/refs/*.fa"
	@echo "  2. Run: make all CPUS=8"
	@echo "  Or run a quick smoke test on ../test/example.fna:"
	@echo "     make smoke"

all: results/summary.tsv

smoke:
	mkdir -p refs
	cp -f ../test/example.fna refs/example.fa
	$(MAKE) all DEPTHS="15 50 100" NOISES="clean noisy" LARGE_DELS=0

# 1. Mutate reference genome -> mutated FASTA + truth VCF
work/%/truth.vcf work/%/mutated.fa: refs/%.fa mutate_genome.py
	mkdir -p work/$*
	python3 mutate_genome.py \
		--ref $< \
		--out-fasta work/$*/mutated.fa \
		--out-vcf work/$*/truth.vcf \
		--out-del-bed work/$*/large_dels.bed \
		--snp-rate $(SNP_RATE) \
		--indel-rate $(INDEL_RATE) \
		--large-dels $(LARGE_DELS) \
		--seed 42

# 2. Simulate 2x150 PE Illumina reads with art_illumina
#    clean: -qs 0, noisy: -qs -10, contam: 85% target + 15% diverged strain
work/%/R1.fq work/%/R2.fq:
	@set -euo pipefail
	STEM="$*"
	GENOME="$${STEM%_*x_*}"
	REST="$${STEM#$${GENOME}_}"
	DEPTH="$${REST%x_*}"
	NOISE="$${REST#*_}"
	$(MAKE) work/$$GENOME/mutated.fa
	mkdir -p work/$*
	if [ "$$NOISE" = "contam" ]; then
		python3 mutate_genome.py --ref refs/$$GENOME.fa \
			--out-fasta work/$$GENOME/contam.fa \
			--out-vcf work/$$GENOME/contam.vcf \
			--snp-rate 0.01 --indel-rate 0.0005 --large-dels 0 --seed 99
		D_MAIN=$$(python3 -c "print(max(1, round($$DEPTH * 0.85, 1)))")
		D_CONT=$$(python3 -c "print(max(1, round($$DEPTH * 0.15, 1)))")
		art_illumina -ss $(ART_MODEL) -sam -i work/$$GENOME/mutated.fa \
			-p -l $(READ_LEN) -f $$D_MAIN -m $(FRAG_MEAN) -s $(FRAG_SD) \
			-rs 42 -o work/$*/main_R
		art_illumina -ss $(ART_MODEL) -sam -i work/$$GENOME/contam.fa \
			-p -l $(READ_LEN) -f $$D_CONT -m $(FRAG_MEAN) -s $(FRAG_SD) \
			-rs 99 -o work/$*/cont_R
		cat work/$*/main_R1.fq work/$*/cont_R1.fq > work/$*/R1.fq
		cat work/$*/main_R2.fq work/$*/cont_R2.fq > work/$*/R2.fq
		rm -f work/$*/main_R* work/$*/cont_R*
	else
		QS=0
		if [ "$$NOISE" = "noisy" ]; then QS=-10; fi
		art_illumina -ss $(ART_MODEL) -sam -i work/$$GENOME/mutated.fa \
			-p -l $(READ_LEN) -f $$DEPTH -m $(FRAG_MEAN) -s $(FRAG_SD) \
			-qs $$QS -qs2 $$QS -rs 42 -o work/$*/sim_R
		mv work/$*/sim_R1.fq work/$*/R1.fq
		mv work/$*/sim_R2.fq work/$*/R2.fq
		rm -f work/$*/sim_R.sam work/$*/sim_R1.aln work/$*/sim_R2.aln
	fi

# 3. Run Snippy once per dataset (with --mincov 1 --minfrac 0 so raw.vcf captures all candidate sites)
work/%/snippy/snps.raw.vcf: work/%/R1.fq work/%/R2.fq
	@set -euo pipefail
	STEM="$*"
	GENOME="$${STEM%_*x_*}"
	T0=$$(date +%s.%N)
	$(SNIPPY) --force --cpus $(CPUS) --ram $(RAM) \
		--ref refs/$$GENOME.fa \
		--R1 work/$*/R1.fq --R2 work/$*/R2.fq \
		--mincov 1 --minfrac 0 \
		--outdir work/$*/snippy
	T1=$$(date +%s.%N)
	python3 -c "print(f'{$$T1 - $$T0:.2f}')" > work/$*/snippy.time

# 4. Run baseline bwa mem + samtools sort/markdup + bcftools call pipeline
work/%/bcftools.vcf: work/%/R1.fq work/%/R2.fq
	@set -euo pipefail
	STEM="$*"
	GENOME="$${STEM%_*x_*}"
	REF="refs/$$GENOME.fa"
	[ -f "$$REF.bwt" ] || bwa index "$$REF"
	[ -f "$$REF.fai" ] || samtools faidx "$$REF"
	T0=$$(date +%s.%N)
	bwa mem -t $(CPUS) "$$REF" work/$*/R1.fq work/$*/R2.fq \
		| samtools sort -n -@ $(CPUS) - \
		| samtools fixmate -m -@ $(CPUS) - - \
		| samtools sort -@ $(CPUS) - \
		| samtools markdup -r -@ $(CPUS) - work/$*/bcftools.bam
	samtools index work/$*/bcftools.bam
	bcftools mpileup -Ou -f "$$REF" -q 60 -Q 13 -a FORMAT/AD,FORMAT/DP work/$*/bcftools.bam \
		| bcftools call --ploidy 1 -mv -Ou \
		| bcftools norm -f "$$REF" -Ov -o work/$*/bcftools.vcf
	T1=$$(date +%s.%N)
	python3 -c "print(f'{$$T1 - $$T0:.2f}')" > work/$*/bcftools.time

# 5. Sweep (mincov, minfrac) + auto formulas + bcftools baseline
results/%.tsv: work/%/snippy/snps.raw.vcf work/%/bcftools.vcf eval_sweep.py
	@set -euo pipefail
	STEM="$*"
	GENOME="$${STEM%_*x_*}"
	ST=$$(cat work/$*/snippy.time)
	BT=$$(cat work/$*/bcftools.time)
	python3 eval_sweep.py \
		--ref refs/$$GENOME.fa \
		--truth-vcf work/$$GENOME/truth.vcf \
		--snippy-dir work/$*/snippy \
		--bcftools-vcf work/$*/bcftools.vcf \
		--mincovs $(MINCOVS) \
		--minfracs $(MINFRACS) \
		--cpus $(CPUS) \
		--label "$*" \
		--snippy-time "$$ST" \
		--bcftools-time "$$BT" \
		--out-tsv $@

# 6. Combine all per-dataset TSVs into results/summary.tsv and print top summary
results/summary.tsv: $(RESULTS)
	@set -euo pipefail
	if [ -z "$(RESULTS)" ]; then
		echo "ERROR: No reference FASTAs found in benchmark/refs/*.fa (or run 'make smoke')" >&2
		exit 1
	fi
	mkdir -p results
	head -n 1 $(word 1,$(RESULTS)) > $@
	for f in $(RESULTS); do tail -n +2 "$$f" >> $@; done
	@echo "=== Summary written to results/summary.tsv ==="
	@python3 -c 'import csv; r=list(csv.DictReader(open("results/summary.tsv"), delimiter="\t")); cols=["label","method","mincov","minfrac","med_depth","est_err","pct_masked","all_fp","all_fn","all_f1","snp_f1","indel_f1","runtime_s"]; print("\t".join(cols)); [print("\t".join(x[c] for c in cols)) for x in r if x["method"]!="snippy_grid" or (x["mincov"]=="10" and x["minfrac"] in ("0.000","0.900"))]'

clean:
	rm -rf work results
