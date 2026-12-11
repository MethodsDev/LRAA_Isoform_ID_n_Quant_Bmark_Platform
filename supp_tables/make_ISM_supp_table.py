#!/usr/bin/env python3
"""
Supplementary Table 2: internal TSSs of strict ISM isoforms that imply an N-terminally truncated protein.

Reads __Benchmark_extras/ISM_internal_TSS/out/candidates.full.tsv.gz (LRAA version from out/LRAA_VERSION.txt), keeps the qualifying rows
(pile-up + cap + CAGE or refTSS, not a canonical TSS, >= 5 reads over the L intron S drops, annotated start lost), one
row per dataset x site with its primary L. Isoforms are named by splice hash, never by LRAA model ID.

Writes SuppTable2_ISM_internal_TSS.xlsx and .tsv. Run from this directory:  python3 make_ISM_supp_table.py
"""
import pandas as pd
VER = dict(l.rstrip("\n").split("\t") for l in open("../supp_analyses/ism_internal_tss/out/LRAA_VERSION.txt"))["LRAA_VER"]
d = pd.read_csv("../supp_analyses/ism_internal_tss/out/candidates.full.tsv.gz", sep="\t", low_memory=False)
q = d[d.core & d.protein_qualifying & ~d.s_at_canonical_tss & (d.l_up_junc_reads >= 5) & (d["class"] == "strict_ISM")]
q = q.sort_values(["primary_L", "n_site"], ascending=False).drop_duplicates(["dataset", "chrom", "strand", "peak"])
q = q.assign(library=q.dataset.replace({"ALS": "FTD"}), cap_pct=(100 * q.cap_frac).round(1), annotated_start=q.ev_annot_tx.astype(bool))
cols = {"gene": "gene", "library": "library", "regime": "regime", "chrom": "chrom", "strand": "strand", "peak": "site", "n_site": "reads_at_site", "cap_pct": "capped_pct",
        "cage_dist": "CAGE_dist_nt", "reftss_dist": "refTSS_dist_nt", "annotated_start": "GENCODE_start_shares_first_intron", "protein_class": "protein_class", "aa_total": "L_aa",
        "aa_remaining": "S_aa", "kozak": "kozak", "cds_route": "L_CDS_source", "L_gencode_tx": "L_GENCODE_transcript", "s_hash": "S_splice_hash", "l_hash": "L_splice_hash",
        "l_up_junc_reads": "reads_over_dropped_L_intron", "core_datasets": "libraries_with_core_site", "du_HC_events": "high_confidence_DEXSeq_events"}
t = q[list(cols)].rename(columns=cols).sort_values(["gene", "library"])
t["libraries_with_core_site"] = t.libraries_with_core_site.str.replace("ALS", "FTD")
t.to_csv("SuppTable2_ISM_internal_TSS.tsv", sep="\t", index=False)
README = [
    ("Supplementary Table 2", "Internal TSSs of strict ISM isoforms that imply an N-terminally truncated protein (LRAA " + VER + "; Methods)"),
    ("Rows", "one per library and site; a site is kept when it has a capped read pile-up at a CAGE or refTSS peak, is not "
             "the gene's canonical TSS, has >= 5 reads over the L intron that S lacks, and loses L's annotated start"),
    ("gene", "gene symbol"),
    ("library", "PBMC, FTD, or a bulk cell line library (BT474, K562, HG002, UHRR; E0)"),
    ("regime", "LRAA run the site was found in: denovo or refGuided"),
    ("chrom, strand, site", "genomic position of the internal TSS (the read pile-up peak, 1-based)"),
    ("reads_at_site", "reads starting within 5 nt of the site"),
    ("capped_pct", "share of those reads carrying the 5' cap signature (%)"),
    ("CAGE_dist_nt, refTSS_dist_nt", "distance to the nearest same-strand FANTOM5 CAGE / refTSS v4.1 peak (nt)"),
    ("GENCODE_start_shares_first_intron", "a GENCODE v47 transcript starts within 50 nt of the site and shares S's first intron"),
    ("protein_class", "N_truncated: S's first ATG is in L's frame; N_truncated_after_uORF: the first in-frame ATG after a uORF of < 30 codons"),
    ("L_aa, S_aa", "protein lengths of the longer (L) and shorter (S) isoform (amino acids)"),
    ("kozak", "Kozak context of S's start codon (strong, adequate, weak)"),
    ("L_CDS_source", "GENCODE: L's coding region from the GENCODE v47 transcript with L's intron chain; pyTD: ORF predicted on L"),
    ("L_GENCODE_transcript", "that GENCODE v47 transcript, when L_CDS_source is GENCODE"),
    ("S_splice_hash, L_splice_hash", "the isoforms' splice hashes (stable across LRAA versions)"),
    ("reads_over_dropped_L_intron", "reads carrying the L intron that S lacks"),
    ("libraries_with_core_site", "libraries in which the site passes the read, cap and atlas filters"),
    ("high_confidence_DEXSeq_events", "high-confidence DEXSeq TSS site-switch events at this site between cell clusters (single-cell libraries; Supplementary Table 1)"),
]
with pd.ExcelWriter("SuppTable2_ISM_internal_TSS.xlsx", engine="xlsxwriter") as xw:
    pd.DataFrame(README, columns=["item", "description"]).to_excel(xw, sheet_name="README", index=False)
    xw.sheets["README"].set_column(0, 0, 36); xw.sheets["README"].set_column(1, 1, 120)
    t.to_excel(xw, sheet_name="internal_TSS", index=False)
print(len(t), t.drop_duplicates(["chrom", "strand", "site"]).shape[0], t.gene.nunique())
