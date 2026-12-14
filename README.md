# Protein Atlas skill

Fork of [MannLabs/protein-atlas-skill](https://github.com/MannLabs/protein-atlas-skill) 1.0.1 with fixes (1.0.2, below). Cite the original.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24583185.svg)](https://doi.org/10.5281/zenodo.24583185)

Ask the Human Protein Atlas questions in plain language, from your own laptop, through an AI coding agent.

The skill has five parts:

| Part | File | What it does |
|---|---|---|
| Download | `protein-atlas/scripts/hpa_snapshot.py` | Fetches 18 tables of the [Human Protein Atlas](https://www.proteinatlas.org) into one local DuckDB file (about a minute; 0.16 GB database plus 0.67 GB of raw tables, as of HPA 26.0) and records the atlas version and date |
| Store | `hpa.duckdb` (made by you, not in this repository) | 12.4 M rows: MS proteomics, RNA, antibody staining, subcellular location, blood concentrations |
| Query | `protein-atlas/scripts/hpa.py` | `gene`, `profile`, `enriched`, `compare` and free `sql`; most questions answer in milliseconds |
| Rules | `protein-atlas/SKILL.md` | What an expert knows before reading the data: name the evidence type, missing is not absent, correct for blood, one donor |
| Screen | `protein-atlas/scripts/careful.py` | Blood content index per cell type group and a blood-corrected RNA/protein mismatch screen |

It includes the cell type-resolved proteome of 27 human cell types (Deep Visual Proteomics) and the 20-tissue bulk MS proteome that entered the atlas in version 25.1.

## Install

You need [uv](https://docs.astral.sh/uv/) (Python 3.11 or newer is fetched automatically).

```bash
git clone https://github.com/ashleypng/protein-atlas-skill
cd protein-atlas-skill/protein-atlas/scripts
uv run hpa_snapshot.py          # download the atlas tables once
uv run hpa.py info              # check: tables, row counts, atlas version
uv run hpa.py enriched oocytes --data dvp --fold 5 --top 20
```

To use it with an agent, put the `protein-atlas` folder where your agent looks for skills (for Claude Code: `~/.claude/skills/`), or point the agent to `SKILL.md`. The scripts also work on their own from the command line.

Set `HPA_ROOT` to keep the snapshot somewhere other than `~/LocalData/protein_atlas`; both scripts read it (`--root` overrides it for the download).

## Test

```bash
uv run --python 3.12 --with duckdb --with pytest pytest protein-atlas/tests -q
```

## Changes

- **1.0.3** (14-Dec-2026, this fork). `compare` no longer counts genes whose within-gene rho is undefined (constant protein or RNA ranks): on HPA 26.0 the gene counts are 7,830 and 6,357, not 7,850 and 6,361; medians unchanged at two decimals. `SKILL.md` states the gene filter behind the 23% RNA-protein peak figure. Test added.
- **1.0.2** (14-Dec-2026, this fork). `hpa_snapshot.py` reads `HPA_ROOT` like `hpa.py`; if any table fails it leaves `CURRENT` unchanged and exits with status 1. `hpa.py gene` and `profile` label shared-peptide families (actins, histones, ubiquitin, calmodulin, metallothioneins, some tubulins) as excluded, not absent. `compare` uses average ranks for ties, as scipy does (per-group values move by at most 0.004 on HPA 26.0; glomeruli now shows 0.08, oocytes 0.27). `compare ihc` reports the Small intestine double count and has `--per-ihc-tissue`. `enriched` explains cell type groups versus cell types. The skill text attributes the MS data to Weiss et al. instead of "our data". Tests for each change.
- **1.0.1** (28-Nov-2026). `hpa.py info` notes that Weiss et al. analyzed HPA 25.1, so numbers from a newer snapshot can differ from the paper. The antibody (IHC) tissue "Small intestine" now maps to both ileum and jejunum of the bulk MS proteome, as in the paper: 18 IHC tissues cover 19 MS tissues (view `ihc_ms_tissue`, new command `hpa.py compare ihc`, test in `protein-atlas/tests`).
- **1.0.0** (26-Nov-2026). First public version.

## Cite

- This software: Mann M. protein-atlas-skill: the Human Protein Atlas as a local database for AI coding agents. Zenodo, 2026. https://doi.org/10.5281/zenodo.24583185 (all versions; v1.0.1 is 10.5281/zenodo.24635175, v1.0.0 is 10.5281/zenodo.24583186).
- Human Protein Atlas, proteinatlas.org (data under CC BY 4.0; state the atlas version you used).
- Weiss C, …, Mann M. A cell type-resolved proteomic atlas of the human body. bioRxiv, 2026.

Code under the Apache License 2.0. This repository contains no data.
