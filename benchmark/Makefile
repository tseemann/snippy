SHELL := /bin/bash

SEED       ?= 42
CPUS       ?= 4
DEPTH      ?= 50
SEQ_SYS    ?= HSXt
READ_LEN   ?= 150
GC_SIGMA   ?= 0.11
SNP_RATE   ?= 0.002
INDEL_RATE ?= 0.0002
CALLERS    ?= snippy5,snippy4,nasp,cfsan,snvphyl,bcftools

.PHONY: all envs clean help

help:
	@echo "Snippy v5 multi-caller mini-genome benchmark"
	@echo "Usage:"
	@echo "  make all SEED=42 CPUS=4 DEPTH=50"
	@echo "  make all SEED=123                # reproduce with a different seed"
	@echo "  make envs                        # create isolated conda envs"
	@echo "  make clean                       # remove work/ and results/"

all:
	python3 run_benchmark.py \
		--seed $(SEED) \
		--cpus $(CPUS) \
		--depth $(DEPTH) \
		--seq-sys $(SEQ_SYS) \
		--read-len $(READ_LEN) \
		--gc-sigma $(GC_SIGMA) \
		--snp-rate $(SNP_RATE) \
		--indel-rate $(INDEL_RATE) \
		--callers $(CALLERS)

envs:
	micromamba create -y -n snippy4 -c conda-forge -c bioconda snippy=4.6.0
	micromamba create -y -n nasp -c conda-forge -c bioconda nasp
	micromamba create -y -n cfsan -c conda-forge -c bioconda snp-pipeline 'setuptools<81' bowtie2 samtools bcftools varscan picard
	micromamba create -y -n snvphyl -c conda-forge -c bioconda snvphyl-tools smalt freebayes bcftools samtools mummer vcflib

clean:
	rm -rf work results __pycache__
