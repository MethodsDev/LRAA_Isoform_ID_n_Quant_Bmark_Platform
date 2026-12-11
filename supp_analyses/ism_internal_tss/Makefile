# ISM S/L pairs and internal TSSs, PBMC, ALS, bulk PacBio. Reads existing GTFs and BAMs only; no LRAA run.
# LRAA version: env LRAA_VER, else the file LRAA_VERSION (bin/common.py derives the code dir and the bulk GTF label from it).
# out/LRAA_VERSION.txt records the version the tables were built from; the report and Supp Table 2 read it.
# Whole pipeline: about 1 h. Heavy steps run in a memory-capped scope.
SHELL := /bin/bash
RUN := systemd-run --user --scope -q -p MemoryMax=20G -p MemorySwapMax=0
DS := PBMC ALS BT474 K562 HG002 UHRR
.PHONY: all tables report tools version paper
all: tables report
version:
	cd bin && python3 version_stamp.py > ../out/LRAA_VERSION.txt.new
tables: version
	cd bin && $(RUN) python3 gencode_cache.py ../out/gencode47.pkl
	cd bin && for d in $(DS); do $(RUN) python3 enumerate_pairs.py $$d ../out/pairs/$$d.pairs.tsv.gz || exit 1; done
	cd bin && for d in $(DS); do $(RUN) python3 scan_reads.py $$d 6 || exit 1; done
	cd bin && for d in $(DS); do $(RUN) python3 score_sites.py $$d ../out/scored/$$d.sites.tsv.gz && $(RUN) python3 protein.py $$d ../out/scored/$$d.pairs.tsv.gz || exit 1; done
	cd bin && $(RUN) python3 assemble.py ../out/stage1.tsv $(DS) && $(RUN) python3 run_orfs.py ../out/stage1.tsv
	cd bin && for d in $(DS); do $(RUN) python3 protein.py $$d ../out/scored/$$d.pairs.tsv.gz ../out/orf/orfs.tsv || exit 1; done
	cd bin && $(RUN) python3 assemble.py ../out/candidates.full.tsv $(DS) && gzip -f ../out/candidates.full.tsv
	cd bin && $(RUN) python3 summarize.py ../out/candidates.full.tsv.gz && python3 cap_class_counts.py ../candidates.tsv > ../out/strict_ISM_cap_class.tsv && $(RUN) python3 select_ftd_example.py ../out/candidates.full.tsv.gz && $(RUN) python3 make_examples.py ../out/candidates.full.tsv.gz && python3 uniprot_features.py
	rm -f out/stage1.tsv
	mv out/LRAA_VERSION.txt.new out/LRAA_VERSION.txt
report:
	rm -rf ISM_internal_TSS_files
	$(RUN) Rscript -e 'rmarkdown::render("ISM_internal_TSS.Rmd")' > logs/knit.log 2>&1
# tool comparison (bulk, tool-neutral pools; tool_own_ism.py = Supp Fig panel c): about 2 h
tools:
	cd bin && ./run_pool.sh && $(RUN) python3 tool_recall.py && $(RUN) python3 tool_own_ism.py
# paper consumers of these tables: Supp Fig (PDF copied to the manuscript) and Supp Table 2
paper:
	cd ../../__PaperFigs/supp_figs && Rscript SuppFig_ISM_internal_TSS.R
	cd ../../__PaperFigs/supp_tables && python3 make_ISM_supp_table.py
	cp ../../__PaperFigs/supp_figs/SuppFig_ISM_internal_TSS.pdf ../../LRAA-paper-LaTeX/figures/supp/
