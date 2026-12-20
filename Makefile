# ============================
# AIVC Makefile
# ============================

.DEFAULT_GOAL := push

.PHONY: push status log check-branch \
        data-push-Xenium data-push out-pull data-push-dry out-pull-dry \
        enrich-push enrich-push-dry \
        ncd-push ncd-push-dry ncd-pull ncd-pull-dry \
        ncd-raw-push ncd-raw-push-dry ncd-raw-pull ncd-raw-pull-dry \
        ncd-module-push ncd-module-push-dry ncd-module-pull ncd-module-pull-dry \
        ncd-diagnostic-pull ncd-diagnostic-pull-dry \
        env-check env-create env-update env-recreate

# ----------------------------
# Git automation
# ----------------------------
BRANCH := main
REMOTE := origin
TIMESTAMP := $(shell date "+%Y-%m-%d %H:%M:%S")

check-branch:
	@CURRENT=$$(git branch --show-current); \
	if [ "$$CURRENT" != "$(BRANCH)" ]; then \
	  echo "❌ On branch $$CURRENT (expected $(BRANCH))"; exit 1; \
	fi

push: check-branch
	@echo "🔍 Checking git status..."
	@git rev-parse --is-inside-work-tree >/dev/null 2>&1 || \
	  (echo "❌ Not a git repository" && exit 1)
	@echo "📌 Staging changes..."
	@git add -A
	@echo "📝 Committing changes..."
	@git diff --cached --quiet || \
	  git commit -m "Auto-commit: $(TIMESTAMP)"
	@echo "🚀 Pushing to $(REMOTE)/$(BRANCH)..."
	@git push $(REMOTE) $(BRANCH)
	@echo "✅ Done."

status:
	@git status

log:
	@git --no-pager log --oneline -5

# ============================
# Data/output sync (rsync)
# ============================

HGCC_USER := cyuan36
HGCC_HOST := hgcc.emory.edu

HGCC_BASE := ~/hulab/projects/AIVC
LOCAL_BASE := $(HOME)/Dropbox/AIVC

LOCAL_DATA := $(LOCAL_BASE)/data
LOCAL_OUT  := $(LOCAL_BASE)/output

REMOTE_DATA := $(HGCC_BASE)/data
REMOTE_OUT  := $(HGCC_BASE)/output

RSYNC_COMMON := -avh --progress
RSYNC_FAST := $(RSYNC_COMMON) --partial --inplace
# Pulls of output/ never replace a local file that is newer than the HGCC copy: the pooled notebooks of
# code/1_exploration rewrite their embedded .h5ad in place with the subtype labels, and a plain pull restored the
# HGCC original over such a file (2026-11-03). A re-run on HGCC (newer there) still replaces the local copy.
RSYNC_PULL := $(RSYNC_FAST) --update

# Push only Xenium* subfolders from local data -> HGCC
data-push-Xenium:
	@ssh $(HGCC_USER)@$(HGCC_HOST) "mkdir -p '$(REMOTE_DATA)'"
	@set -e; \
	if ls "$(LOCAL_DATA)"/Xenium* >/dev/null 2>&1; then \
	  rsync $(RSYNC_FAST) "$(LOCAL_DATA)"/Xenium* \
	    $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_DATA)"/ ; \
	else \
	  echo "⚠️  No Xenium* folders found under $(LOCAL_DATA). Nothing to sync."; \
	fi

# Push ALL local data -> HGCC (use with care)
data-push:
	@ssh $(HGCC_USER)@$(HGCC_HOST) "mkdir -p '$(REMOTE_DATA)'"
	rsync $(RSYNC_FAST) \
	  "$(LOCAL_DATA)"/ \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_DATA)"/

# Pull HGCC output -> local output (local files newer than the HGCC copy are kept, see RSYNC_PULL)
out-pull:
	@mkdir -p "$(LOCAL_OUT)"
	rsync $(RSYNC_PULL) \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)"/ \
	  "$(LOCAL_OUT)"/

# Push the cytoplasm-enriched gene sets (output/1_exploration/enrichment, from 1_enrichment.ipynb) -> HGCC
ENRICH_SUBDIR := 1_exploration/enrichment
enrich-push:
	@ssh $(HGCC_USER)@$(HGCC_HOST) "mkdir -p '$(REMOTE_OUT)/$(ENRICH_SUBDIR)'"
	rsync $(RSYNC_FAST) \
	  "$(LOCAL_OUT)/$(ENRICH_SUBDIR)"/ \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)/$(ENRICH_SUBDIR)"/

enrich-push-dry:
	rsync $(RSYNC_FAST) --dry-run \
	  "$(LOCAL_OUT)/$(ENRICH_SUBDIR)"/ \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)/$(ENRICH_SUBDIR)"/

# NCD analysis with the pseudo-count ratio, step 4 (code/1_exploration/2_ncd/pseudo_ratio/4_embedding.sh).
# ncd-push: the gene lists the HGCC job needs (shared/1_filter/ and pseudo_ratio/3_audit/) -> HGCC.
# ncd-pull: the results of the job, output/1_exploration/ncd/pseudo_ratio/4_embedding/ -> local (local files that are
#           newer than the HGCC copy are kept).
NCD_SUBDIR := 1_exploration/ncd
NCD_SCORE := pseudo_ratio
NCD_PUSH_FILTER := --include='/shared/' --include='/shared/1_filter/' --include='/shared/1_filter/filtered_genes.npy' \
                   --include='/$(NCD_SCORE)/' --include='/$(NCD_SCORE)/3_audit/' \
                   --include='/$(NCD_SCORE)/3_audit/target_genes.npy' \
                   --include='/$(NCD_SCORE)/3_audit/target_genes_union.npy' --exclude='*'
ncd-push:
	@ssh $(HGCC_USER)@$(HGCC_HOST) "mkdir -p '$(REMOTE_OUT)/$(NCD_SUBDIR)'"
	rsync $(RSYNC_FAST) $(NCD_PUSH_FILTER) \
	  "$(LOCAL_OUT)/$(NCD_SUBDIR)"/ \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)/$(NCD_SUBDIR)"/

ncd-push-dry:
	rsync $(RSYNC_FAST) --dry-run $(NCD_PUSH_FILTER) \
	  "$(LOCAL_OUT)/$(NCD_SUBDIR)"/ \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)/$(NCD_SUBDIR)"/

ncd-pull:
	@mkdir -p "$(LOCAL_OUT)/$(NCD_SUBDIR)/$(NCD_SCORE)/4_embedding"
	rsync $(RSYNC_PULL) \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)/$(NCD_SUBDIR)/$(NCD_SCORE)/4_embedding"/ \
	  "$(LOCAL_OUT)/$(NCD_SUBDIR)/$(NCD_SCORE)/4_embedding"/

ncd-pull-dry:
	@mkdir -p "$(LOCAL_OUT)/$(NCD_SUBDIR)/$(NCD_SCORE)/4_embedding"
	rsync $(RSYNC_PULL) --dry-run \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)/$(NCD_SUBDIR)/$(NCD_SCORE)/4_embedding"/ \
	  "$(LOCAL_OUT)/$(NCD_SUBDIR)/$(NCD_SCORE)/4_embedding"/

# NCD analysis with the raw ratio, step 4R (code/1_exploration/2_ncd/raw_ratio/4_embedding.sh).
# ncd-raw-push: the gene lists the HGCC job needs (shared/1_filter/ and raw_ratio/3_audit/) -> HGCC.
# ncd-raw-pull: the results of the job, output/1_exploration/ncd/raw_ratio/4_embedding/ -> local (local files that
#               are newer than the HGCC copy are kept).
NCD_RAW := raw_ratio
NCD_RAW_PUSH_FILTER := --include='/shared/' --include='/shared/1_filter/' --include='/shared/1_filter/filtered_genes.npy' \
                       --include='/$(NCD_RAW)/' --include='/$(NCD_RAW)/3_audit/' \
                       --include='/$(NCD_RAW)/3_audit/target_genes.npy' --exclude='*'
ncd-raw-push:
	@ssh $(HGCC_USER)@$(HGCC_HOST) "mkdir -p '$(REMOTE_OUT)/$(NCD_SUBDIR)'"
	rsync $(RSYNC_FAST) $(NCD_RAW_PUSH_FILTER) \
	  "$(LOCAL_OUT)/$(NCD_SUBDIR)"/ \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)/$(NCD_SUBDIR)"/

ncd-raw-push-dry:
	rsync $(RSYNC_FAST) --dry-run $(NCD_RAW_PUSH_FILTER) \
	  "$(LOCAL_OUT)/$(NCD_SUBDIR)"/ \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)/$(NCD_SUBDIR)"/

ncd-raw-pull:
	@mkdir -p "$(LOCAL_OUT)/$(NCD_SUBDIR)/$(NCD_RAW)/4_embedding"
	rsync $(RSYNC_PULL) \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)/$(NCD_SUBDIR)/$(NCD_RAW)/4_embedding"/ \
	  "$(LOCAL_OUT)/$(NCD_SUBDIR)/$(NCD_RAW)/4_embedding"/

ncd-raw-pull-dry:
	rsync $(RSYNC_PULL) --dry-run \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)/$(NCD_SUBDIR)/$(NCD_RAW)/4_embedding"/ \
	  "$(LOCAL_OUT)/$(NCD_SUBDIR)/$(NCD_RAW)/4_embedding"/

# Residual-based NCD analysis (code/1_exploration/2_ncd/module/), steps computed on HGCC.
# ncd-module-push: the program list the jobs read, output/1_exploration/ncd/pathway/0_programs/programs.gmt -> HGCC.
# ncd-module-pull: the parts written by the jobs of the two tasks,
#                  output/1_exploration/ncd/module/{gene_baseline,cell_baseline}/**/parts/ -> local (local files that
#                  are newer than the HGCC copy are kept). Nothing else is transferred; the folders of the first
#                  version on HGCC (archived locally in old/) are not touched.
NCD_MODULE := module
NCD_MODULE_TASKS := gene_baseline cell_baseline
# The pattern '**/parts/**' is the form the rsync of macOS (openrsync) accepts; 'parts/**' transfers nothing there.
NCD_MODULE_FILTER := --include='*/' --include='**/parts/**' --exclude='*' --prune-empty-dirs
NCD_MODULE_PUSH_FILTER := --include='/pathway/' --include='/pathway/0_programs/' \
                          --include='/pathway/0_programs/programs.gmt' --exclude='*'
ncd-module-push:
	@ssh $(HGCC_USER)@$(HGCC_HOST) "mkdir -p '$(REMOTE_OUT)/$(NCD_SUBDIR)'"
	rsync $(RSYNC_FAST) $(NCD_MODULE_PUSH_FILTER) \
	  "$(LOCAL_OUT)/$(NCD_SUBDIR)"/ \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)/$(NCD_SUBDIR)"/

ncd-module-push-dry:
	rsync $(RSYNC_FAST) --dry-run $(NCD_MODULE_PUSH_FILTER) \
	  "$(LOCAL_OUT)/$(NCD_SUBDIR)"/ \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)/$(NCD_SUBDIR)"/

ncd-module-pull:
	@for t in $(NCD_MODULE_TASKS); do \
	  mkdir -p "$(LOCAL_OUT)/$(NCD_SUBDIR)/$(NCD_MODULE)/$$t"; \
	  rsync $(RSYNC_PULL) $(NCD_MODULE_FILTER) \
	    $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)/$(NCD_SUBDIR)/$(NCD_MODULE)/$$t"/ \
	    "$(LOCAL_OUT)/$(NCD_SUBDIR)/$(NCD_MODULE)/$$t"/ || true; \
	done

ncd-module-pull-dry:
	@for t in $(NCD_MODULE_TASKS); do \
	  rsync $(RSYNC_PULL) --dry-run $(NCD_MODULE_FILTER) \
	    $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)/$(NCD_SUBDIR)/$(NCD_MODULE)/$$t"/ \
	    "$(LOCAL_OUT)/$(NCD_SUBDIR)/$(NCD_MODULE)/$$t"/ || true; \
	done

# NCD diagnostic check, last step (code/1_exploration/2_ncd/diagnostic/3_embedding.sh): embedding on the raw ratio
# of gene programs. The job reads the program list sent by ncd-module-push.
# ncd-diagnostic-pull: the results of the job, output/1_exploration/ncd/diagnostic/3_embedding/ -> local (local
#                      files that are newer than the HGCC copy are kept).
NCD_DIAG_EMB := diagnostic/3_embedding
ncd-diagnostic-pull:
	@mkdir -p "$(LOCAL_OUT)/$(NCD_SUBDIR)/$(NCD_DIAG_EMB)"
	rsync $(RSYNC_PULL) \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)/$(NCD_SUBDIR)/$(NCD_DIAG_EMB)"/ \
	  "$(LOCAL_OUT)/$(NCD_SUBDIR)/$(NCD_DIAG_EMB)"/

ncd-diagnostic-pull-dry:
	rsync $(RSYNC_PULL) --dry-run \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)/$(NCD_SUBDIR)/$(NCD_DIAG_EMB)"/ \
	  "$(LOCAL_OUT)/$(NCD_SUBDIR)/$(NCD_DIAG_EMB)"/

# Pull granule_adata.h5ad from HGCC -> local data
pull_granule_data:
	@mkdir -p "$(LOCAL_DATA)"
	rsync $(RSYNC_FAST) \
	  --include='*/' \
	  --include='processed_data/' \
	  --include='processed_data/granule_adata.h5ad' \
	  --exclude='*' \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_DATA)"/ \
	  "$(LOCAL_DATA)"/

# Optional: preview what would transfer (no changes)
data-push-Xenium-dry:
	@ssh $(HGCC_USER)@$(HGCC_HOST) "mkdir -p '$(REMOTE_DATA)'"
	@set -e; \
	if ls "$(LOCAL_DATA)"/Xenium* >/dev/null 2>&1; then \
	  rsync $(RSYNC_FAST) --dry-run "$(LOCAL_DATA)"/Xenium* \
	    $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_DATA)"/ ; \
	else \
	  echo "⚠️  No Xenium* folders found under $(LOCAL_DATA). Nothing to sync."; \
	fi

data-push-dry:
	@ssh $(HGCC_USER)@$(HGCC_HOST) "mkdir -p '$(REMOTE_DATA)'"
	rsync $(RSYNC_FAST) --dry-run \
	  "$(LOCAL_DATA)"/ \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_DATA)"/

out-pull-dry:
	@mkdir -p "$(LOCAL_OUT)"
	rsync $(RSYNC_PULL) --dry-run \
	  $(HGCC_USER)@$(HGCC_HOST):"$(REMOTE_OUT)"/ \
	  "$(LOCAL_OUT)"/

# ============================
# Conda environment helpers
# ============================

ENV_YAML := code/utils/env.yaml
ENV_NAME := AIVC-env

env-check:
	@conda env list | grep -q "^$(ENV_NAME)\b" && \
	  echo "✅ Found $(ENV_NAME)" || \
	  echo "❌ Conda env $(ENV_NAME) not found"

# Create env only if it does not exist
env-create:
	@conda env list | grep -q "^$(ENV_NAME)\b" && \
	  echo "ℹ️  $(ENV_NAME) already exists; skipping create." || \
	  conda env create -f $(ENV_YAML)

# Update env if it exists, otherwise create it
env-update:
	@conda env list | grep -q "^$(ENV_NAME)\b" && \
	  conda env update -f $(ENV_YAML) --prune || \
	  conda env create -f $(ENV_YAML)

# Explicitly destroy and rebuild (dangerous, but sometimes necessary)
env-recreate:
	@echo "⚠️  Recreating $(ENV_NAME) from scratch..."
	conda remove -n $(ENV_NAME) --all -y
	conda env create -f $(ENV_YAML)