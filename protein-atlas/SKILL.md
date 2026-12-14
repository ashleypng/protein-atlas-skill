---
name: protein-atlas
description: Query the Human Protein Atlas (proteinatlas.org, HPA) from a local DuckDB snapshot, including the Mann lab's MS data in it (Weiss et al. cell type-resolved DVP proteome of 27 cell types, and the 20-tissue bulk MS proteome). Use for any question about where a protein or gene is expressed (tissue, cell type, subcellular, blood concentration), tissue- or cell-type-enriched proteins, antibody (IHC) evidence and its reliability, and comparisons of MS protein levels with RNA or antibody data. Auto-invokes for Protein Atlas, HPA, proteinatlas.org, Uhlén, Lundberg, Lindskog, Weiss et al., Deep Visual Proteomics atlas, cell type proteome, tissue specificity, nTPM, protein versus RNA correlation.
---

# Protein Atlas (local snapshot, with the Weiss et al. MS proteomes)

Built on public data (Human Protein Atlas, CC BY 4.0). The snapshot is downloaded by the user; this repository holds no data. The MS proteomes (DVP cell types, bulk tissues) were made by the Mann lab (Weiss et al.); the user of this skill is not their author, so never call them "our data".

## Quick start
The snapshot lives in `~/LocalData/protein_atlas/v<version>/hpa.duckdb` (set `HPA_ROOT` to put it elsewhere) (`CURRENT` names the active version; `hpa_snapshot.py` uses `HPA_ROOT` too). Scripts are self-contained; run them with uv from `scripts/`:

```bash
uv run hpa.py info                       # tables, row counts, atlas version, download date
uv run hpa.py gene ZP3                   # all evidence for one gene (symbol, synonym or ENSG)
uv run hpa.py profile GFAP --data dvp    # dvp | ms_tissue | rna_tissue | rna_cell | ihc
uv run hpa.py enriched oocytes --data dvp --fold 5 --top 30
uv run hpa.py compare cell               # DVP MS (24 groups) vs matched single-cell RNA
uv run hpa.py compare tissue             # bulk MS vs RNA tissue consensus
uv run hpa.py compare ihc                # antibody staining vs bulk MS (18 IHC -> 19 MS tissues)
uv run hpa.py compare ihc --per-ihc-tissue   # same, Small intestine counted once, not twice
uv run hpa.py sql "select ..."           # anything else; table list in references/tables.md
uv run hpa_snapshot.py                   # rebuild for a new atlas release (about 1 min; 0.8 GB with raw files, database 0.16 GB)
```

If the snapshot is missing, run `hpa_snapshot.py` first. For one gene's full current entry or image links, fetch `https://www.proteinatlas.org/<ENSG>.json` (136 summary fields; the MS values themselves are only in the tables).

Skill version 1.0.3 (14-Dec-2026, fork of MannLabs 1.0.1). 1.0.3: `compare` leaves out genes whose rho is undefined (constant protein or RNA). 1.0.2: neutral voice; HPA_ROOT in the snapshot script; partial snapshots not made current; shared-peptide families labelled; average-rank Spearman; Small intestine double count reported (`--per-ihc-tissue`).

## The Weiss et al. MS data in the atlas
Entered in HPA 25.1 (25-May-2026). Source: Weiss C et al., "A cell type-resolved proteomic atlas of the human body" (bioRxiv, May 2026). One healthy female donor.

**Atlas version.** Weiss et al. analyzed HPA 25.1; the snapshot is the version `hpa.py info` reports (26.0 when this was written). Trends hold, but exact numbers can differ from the paper. Never compare a snapshot number one to one with a number in the paper; when you put them side by side, name both versions.

| Atlas section | Tables | Content |
|---|---|---|
| Single Cell → DVP | `dvp_cell_type`, `dvp_cell_type_group_data`, `dvp_sample_data`, `dvp_cell_types` | 27 cell types (24 groups) from 14 tissues; 13,496 genes detected; group table has `Matched nCPM` from single-cell RNA. Blood and immune: neutrophils (bone marrow); B cells, CD4 and CD8 T cells, macrophages (lymph node) |
| Tissue → MS | `ms_tissue`, `ms_tissue_sample_data`, `ms_tissue_tissues` | 20 bulk tissues (including bone marrow, spleen, lymph node); 12,708 genes detected |

Method as stated by the atlas: Deep Visual Proteomics, DIA on Orbitrap Astral Zoom with Evosep One, DIA-NN library-free, directLFQ normalization. A tissue value is missing if more than half of the technical replicates lack it.

Not from Weiss et al.: Tiannan Guo's ProteinTalks-DB (43 normal tissues, 25 cancers; added in 26.0, shown on the website, no download table found on 11-Nov-2026), CPTAC (`cancer_cptac`), blood MS concentrations.

## Rules for answers
1. **Name the evidence type with every statement:** MS (Weiss et al.), RNA (bulk nTPM or single-cell nCPM), antibody (IHC or subcellular, with its reliability: Enhanced > Supported > Approved > Uncertain).
2. **Missing is not absent.** MS has a detection limit; say "not detected by MS (Weiss et al.)", and give how many cell types or tissues did detect it.
3. **Check readthrough genes before saying "not detected".** Insulin has no value under INS; its signal is under INS-IGF2. `hpa.py gene` lists such related genes. The same can happen in other shared-peptide families.
   **Abundant families are missing by design.** Protein groups that map to more than one gene (195 groups) were excluded, so actins (ACTB, ACTG1, ACTA2, ACTC1), 57 histone genes, ubiquitin (UBB, UBC, UBA52, RPS27A), calmodulin (CALM1–3), some tubulins and the metallothioneins have no MS value and show "Not detected". Never report these as absent; say "excluded as not gene-resolved". `hpa.py gene` and `profile` print a note for these families.
   **Blood content differs between cell types.** Plasma proteins are 5.9× and erythrocyte proteins 19× the median in alveolar cells; glomeruli 3.9× and 7.1×; neurons and keratinocytes 0.14×. A secreted or erythrocyte protein "enriched" in alveolar cells or glomeruli is blood until shown otherwise. `scripts/careful.py` computes the index and a blood-corrected enrichment.
4. **One donor.** The Weiss et al. data have no biological replicates across people; replicates in `*_sample_data` are technical.
5. **Intensities are linear and comparable within one data set only.** Compare a protein across cell types, or rank proteins within a cell type; never compare DVP intensities with bulk-tissue intensities or with Guo's data directly.
6. **Two name levels for DVP.** `dvp_cell_type` (used by `profile` and `enriched`) has 27 cell types; `dvp_cell_type_group_data` (used by `compare cell` and `careful.py`) has 24 groups, e.g. "alveolar cells type 1" and "type 2" are the group "alveolar cell types"; CD4 and CD8 T cells are "t-cells".
7. **Units:** nTPM (bulk RNA), nCPM (single-cell RNA), pg/L (blood). Tissue names are lower case in MS and RNA tables and capitalized in the IHC table; join on `lower()`.
   **Antibody against bulk MS:** join through the view `ihc_ms_tissue(ihc_tissue, ms_tissue)`, which `hpa.py` creates on every connection. It maps the IHC tissue "Small intestine" to both ileum and jejunum, as Weiss et al. do, so 18 IHC tissues cover 19 MS tissues; blood vessel has no IHC counterpart. A plain name join finds only 17. Pairs through the view count each Small intestine staining call twice (ileum and jejunum): on HPA 26.0, 13,115 calls give 26,230 of the 248,999 pairs; `compare ihc --per-ihc-tissue` counts each once (235,884 pairs; shares move by at most 0.6 points).
8. **State the atlas version** (`hpa.py info`) and cite the atlas plus Weiss et al. for the MS data. When comparing with the paper, say that it used HPA 25.1.
9. Start a new analysis on ten known proteins (ALB, GFAP, ZP3, GCG, PADI6, …) before any genome-wide query.

## Reference results (HPA 26.0, 11-Nov-2026; reproduce with `compare`)
Protein versus RNA, Spearman with average ranks for ties (since 1.0.2; 1.0.1 used minimum ranks, which differ by at most 0.004 here), pairs where the protein was detected:
- Cell types, across genes: 0.08 (glomeruli; 0.07 in 1.0.1) to 0.34 (hepatocytes).
- Cell types, across cell types within a gene: median 0.25 (7,830 genes with a defined rho; 1.0.1 and 1.0.2 printed 7,850); 44% of genes below 0.2.
- Bulk tissues, across genes: 0.28 (colon) to 0.42 (liver); within a gene: median 0.30 (6,357 genes; 6,361 before 1.0.3).
- Bulk ileum and jejunum have no RNA counterpart in the consensus table (it has small intestine and duodenum).

Antibody against bulk MS (`compare ihc`; 18 IHC tissues, 19 MS tissues, 248,999 gene and tissue pairs; HPA 26.0, 28-Nov-2026), share of pairs detected at High / Medium / Low / no staining: Enhanced 78 / 69 / 57 / 28%; Supported 68 / 64 / 62 / 30%; Approved 49 / 47 / 42 / 29%; Uncertain 33 / 31 / 29 / 27%.

RNA and protein peak in the same cell type group for 23% of genes (the group with the highest MS intensity vs the highest matched nCPM, each over all 24 groups; 13,416 genes with protein detected and any RNA; 24% if RNA must reach 20 nCPM; HPA 26.0). Secreted proteins that accumulate away from their RNA after blood correction: small filtered proteins in proximal tubules (CFD, RNASE2, LYZ, RNASE6), adiponectin in cardiomyocytes, liver-made proteins in vascular smooth muscle (LECT2, APCS, ANG, AMBP).

## Open points
- A download or API for the Westlake data and for AtlasAI (launched in 26.0).
- Images (tissue, subcellular) are not in the snapshot.

More: `references/tables.md` (tables, columns, example queries).
