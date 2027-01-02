SHELL := /bin/bash

SEED       ?= 42
CPUS       ?= 4
JOBS       ?= 1
DEPTH      ?= 50
DATASETS   ?= NS50_150PE,MSv3_250PE,HS20_100PE,GA2_75PE,MinS_50SE
GC_SIGMA   ?= 0.11
SNP_RATE   ?= 0.002
INDEL_RATE ?= 0.0002
CALLERS    ?= snippy5,snippy4,nasp,cfsan,snvphyl,bcftools

MAMBA      ?= $(shell command -v micromamba || command -v mamba || command -v conda)
ENVS_DIR   ?= envs

.PHONY: all envs clean clean-envs help

help:
	@echo "Snippy v5 multi-caller mini-genome benchmark"
	@echo ""
	@echo "Targets:"
	@echo "  make envs                        # create isolated envs in $(ENVS_DIR)/ (skips existing)"
	@echo "  make all SEED=42 CPUS=4 JOBS=1   # sequential jobs, 4 threads each"
	@echo "  make all JOBS=32 CPUS=4          # parallel jobs on a 128-core server"
	@echo "  make all SEED=123                # reproduce with a different seed"
	@echo "  make clean                       # remove work/ and results/"
	@echo "  make clean-envs                  # remove $(ENVS_DIR)/"
	@echo ""
	@echo "Variables (defaults):"
	@echo "  SEED=$(SEED)             Random seed for genomes & read simulation"
	@echo "  JOBS=$(JOBS)              Parallel benchmark jobs (total cores ~ JOBS x CPUS)"
	@echo "  CPUS=$(CPUS)              Threads per caller job"
	@echo "  DEPTH=$(DEPTH)            Peak read depth at 50% GC"
	@echo "  GC_SIGMA=$(GC_SIGMA)       Nextera XT GC-bias sigma"
	@echo "  SNP_RATE=$(SNP_RATE)      Planted SNP rate per bp"
	@echo "  INDEL_RATE=$(INDEL_RATE)  Planted indel rate per bp"
	@echo "  DATASETS=$(DATASETS)"
	@echo "  CALLERS=$(CALLERS)"
	@echo "  ENVS_DIR=$(ENVS_DIR)       Directory for isolated conda/mamba envs"
	@echo "  MAMBA=$(MAMBA)"

all:
	python3 run_benchmark.py \
		--seed $(SEED) \
		--cpus $(CPUS) \
		--jobs $(JOBS) \
		--depth $(DEPTH) \
		--datasets $(DATASETS) \
		--gc-sigma $(GC_SIGMA) \
		--snp-rate $(SNP_RATE) \
		--indel-rate $(INDEL_RATE) \
		--callers $(CALLERS)

envs:
	@test -n "$(MAMBA)" || { echo "ERROR: micromamba, mamba, or conda not found in PATH" >&2; exit 1; }
	@mkdir -p "$(ENVS_DIR)"
	@if [ -d "$(ENVS_DIR)/snippy-bench" ]; then echo "=== Env $(ENVS_DIR)/snippy-bench already exists, skipping ==="; else $(MAMBA) env create -y -p "$(ENVS_DIR)/snippy-bench" -f environment.yml; fi
	@if [ -d "$(ENVS_DIR)/snippy4" ]; then echo "=== Env $(ENVS_DIR)/snippy4 already exists, skipping ==="; else $(MAMBA) create -y -p "$(ENVS_DIR)/snippy4" -c conda-forge -c bioconda snippy=4.6.0; fi
	@if [ -d "$(ENVS_DIR)/nasp" ]; then echo "=== Env $(ENVS_DIR)/nasp already exists, skipping ==="; else $(MAMBA) create -y -p "$(ENVS_DIR)/nasp" -c conda-forge -c bioconda nasp; fi
	@if [ -d "$(ENVS_DIR)/cfsan" ]; then echo "=== Env $(ENVS_DIR)/cfsan already exists, skipping ==="; else $(MAMBA) create -y -p "$(ENVS_DIR)/cfsan" -c conda-forge -c bioconda snp-pipeline 'setuptools<81' bowtie2 samtools bcftools varscan picard; fi
	@if [ -d "$(ENVS_DIR)/snvphyl" ]; then echo "=== Env $(ENVS_DIR)/snvphyl already exists, skipping ==="; else $(MAMBA) create -y -p "$(ENVS_DIR)/snvphyl" -c conda-forge -c bioconda snvphyl-tools smalt freebayes 'bcftools>=1.16' samtools mummer; fi

clean:
	rm -rf work results __pycache__

clean-envs:
	rm -rf "$(ENVS_DIR)"
