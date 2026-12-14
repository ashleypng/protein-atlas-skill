# /// script
# requires-python = ">=3.11"
# dependencies = ["duckdb>=1.0"]
# ///
"""Query the local Human Protein Atlas snapshot (built by hpa_snapshot.py).

  uv run hpa.py info
  uv run hpa.py gene ALB                      # summary across all evidence types
  uv run hpa.py profile ZP3 --data dvp        # dvp | ms_tissue | rna_tissue | rna_cell | ihc
  uv run hpa.py enriched oocytes --data dvp   # proteins highest in one cell type / tissue
  uv run hpa.py compare cell                  # Weiss et al. DVP MS vs matched single-cell RNA
  uv run hpa.py compare tissue                # Weiss et al. bulk MS vs RNA tissue consensus
  uv run hpa.py compare ihc                   # antibody staining vs bulk MS (18 IHC -> 19 MS tissues)
  uv run hpa.py compare ihc --per-ihc-tissue  # same, each gene and IHC tissue counted once
  uv run hpa.py sql "select ... from dvp_cell_type ..."

Genes are given as symbol or ENSG id. Intensities are MS intensities as the atlas
publishes them (linear scale); missing means not detected, not absent. The MS data
(DVP cell types, bulk tissues) are from Weiss et al. (Mann lab), in the atlas since 25.1.
"""
from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path

import duckdb

ROOT = Path(os.environ.get("HPA_ROOT", "~/LocalData/protein_atlas")).expanduser()

# data set -> (table, column that holds the tissue / cell type, value column, unit)
SETS = {
    "dvp": ("dvp_cell_type", "Cell type", "Intensity", "MS intensity"),
    "ms_tissue": ("ms_tissue", "Tissue", "Intensity", "MS intensity"),
    "rna_tissue": ("rna_tissue_consensus", "Tissue", "nTPM", "nTPM"),
    "rna_cell": ("rna_single_cell_type", "Cell type", "nCPM", "nCPM"),
}

# Antibody (IHC) tissue -> bulk MS tissue(s), where the names differ. The atlas annotates
# staining for "Small intestine"; the bulk MS proteome has ileum and jejunum. Weiss et al.
# map it to both. All other tissues match by lower-case name. Result for HPA 25.1 and 26.0:
# 18 IHC tissues cover 19 MS tissues; only "blood vessel" has no IHC counterpart.
IHC_TO_MS = {"small intestine": ("ileum", "jejunum")}

# Version of the atlas that Weiss et al. analyzed; the snapshot is usually newer.
PAPER_HPA_VERSION = "25.1"

# Protein groups that map to more than one gene were left out of the MS tables (Weiss et al.),
# so these families show no MS value although the proteins are abundant. Checked on HPA 26.0:
# 4 actins, 57 histones, UBB/UBC/UBA52, CALM1-3, 10 metallothioneins, TUBA3C/TUBA3D.
SHARED_PEPTIDE_FAMILIES = {
    "actin": r"ACT(B|G1|G2|A1|A2|C1)",
    "histone": r"H1-[0-9A-Z]+|H2A[A-Z0-9-]*|H2B[A-Z0-9-]*|H3[A-Z0-9-]*|H4[A-Z0-9-]*|MACROH2A[0-9]",
    "ubiquitin": r"UBB|UBC|UBA52|RPS27A",
    "calmodulin": r"CALM[1-3]",
    "metallothionein": r"MT1[A-Z]*|MT2A|MT3|MT4",
    "tubulin": r"TUB[AB][0-9A-Z]*",
}


def shared_peptide_family(symbol: str) -> str | None:
    """Name of the shared-peptide family a gene symbol belongs to, or None."""
    for fam, pat in SHARED_PEPTIDE_FAMILIES.items():
        if re.fullmatch(pat, symbol.upper()):
            return fam
    return None


def exclusion_note(db, g: str, symbol: str) -> str | None:
    """Warning text if a gene of a shared-peptide family has no MS value in any MS table."""
    fam = shared_peptide_family(symbol)
    if fam is None:
        return None
    n = db.execute('select (select count(Intensity) from dvp_cell_type where Gene = ?) + '
                   '(select count(Intensity) from ms_tissue where Gene = ?)', [g, g]).fetchone()[0]
    if n:
        return None
    return (f"Note: {symbol} ({fam} family) has no MS value because protein groups shared by several "
            "genes were excluded. Report it as 'excluded as not gene-resolved', not as absent.")


def add_ihc_ms_view(db: duckdb.DuckDBPyConnection) -> None:
    """Temporary view ihc_ms_tissue(ihc_tissue, ms_tissue): use it to join normal_ihc_data with ms_tissue."""
    pairs = ", ".join(f"('{i}', '{m}')" for i, ms in IHC_TO_MS.items() for m in ms)
    db.execute(f"""create or replace temp view ihc_ms_tissue as
        select distinct lower(i.Tissue) as ihc_tissue, m.Tissue as ms_tissue
        from (select distinct Tissue from normal_ihc_data) i
        join ms_tissue_tissues m on lower(m.Tissue) = lower(i.Tissue)
        union
        select v.ihc_tissue, m.Tissue
        from (values {pairs}) v(ihc_tissue, ms_tissue)
        join ms_tissue_tissues m on lower(m.Tissue) = v.ms_tissue
        where v.ihc_tissue in (select lower(Tissue) from normal_ihc_data)""")


def connect() -> duckdb.DuckDBPyConnection:
    if not (ROOT / "CURRENT").exists():
        sys.exit(f"No snapshot under {ROOT}. Run hpa_snapshot.py first (it uses $HPA_ROOT too).")
    cur = (ROOT / "CURRENT").read_text().strip()
    db = duckdb.connect(str(ROOT / cur / "hpa.duckdb"), read_only=True)
    add_ihc_ms_view(db)
    return db


def show(db, sql: str, params=None, title: str | None = None) -> None:
    rel = db.execute(sql, params or [])
    cols = [d[0] for d in rel.description]
    rows = rel.fetchall()
    if title:
        print(f"\n## {title}")
    if not rows:
        print("(no rows)")
        return
    def fmt(v):
        if v is None:
            return "—"
        if isinstance(v, float):
            return f"{v:.3g}" if (abs(v) >= 1e5 or 0 < abs(v) < 1e-2) else f"{v:,.2f}".rstrip("0").rstrip(".")
        return str(v)
    cells = [[fmt(v) for v in r] for r in rows]
    w = [min(60, max(len(c), *(len(r[i]) for r in cells))) for i, c in enumerate(cols)]
    print("  ".join(c.ljust(w[i]) for i, c in enumerate(cols)))
    for r in cells:
        print("  ".join(v[: w[i]].ljust(w[i]) for i, v in enumerate(r)))


def ensg(db, gene: str) -> tuple[str, str]:
    """Resolve a symbol, synonym or ENSG id to (ENSG, symbol)."""
    r = db.execute('select Ensembl, Gene from proteinatlas where Ensembl = ? or upper(Gene) = upper(?)',
                   [gene, gene]).fetchall()
    if not r:  # fall back to synonyms
        r = db.execute("""select Ensembl, Gene from proteinatlas
                          where list_contains(string_split(upper("Gene synonym"), ', '), upper(?))""", [gene]).fetchall()
    if not r:
        sys.exit(f"Gene not found: {gene}")
    if len(r) > 1:
        print(f"Note: {gene} matches {len(r)} genes: {', '.join(x[1] for x in r)}; using {r[0][1]}")
    return r[0]


def cmd_info(db, a) -> None:
    show(db, "select tbl, n_rows, n_cols, hpa_version, strftime(downloaded, '%d-%b-%Y') as downloaded from _meta")
    v = db.execute("select any_value(hpa_version) from _meta").fetchone()[0]
    if v != PAPER_HPA_VERSION:
        print(f"\nNote: this snapshot is HPA {v}; Weiss et al. analyzed HPA {PAPER_HPA_VERSION}. Trends hold, "
              "but exact numbers can differ from the paper. Say so when comparing with it.")


def cmd_gene(db, a) -> None:
    g, name = ensg(db, a.gene)
    show(db, """select Gene, Ensembl, Uniprot, "Gene description", Evidence, "Protein class",
                "Subcellular location", "Secretome location",
                "RNA tissue specificity", "RNA tissue specific nTPM",
                "Protein tissue specificity", "Protein tissue distribution",
                "Protein cell type specificity", "Protein cell type distribution",
                "Blood concentration - Conc. blood IM [pg/L]" as blood_immunoassay_pg_L,
                "Blood concentration - Conc. blood MS [pg/L]" as blood_ms_pg_L
                from proteinatlas where Ensembl = ?""", [g], f"{name} ({g}) — atlas summary")
    note = exclusion_note(db, g, name)
    if note:
        print("\n" + note)
    for key, top in (("dvp", 8), ("ms_tissue", 8), ("rna_tissue", 5), ("rna_cell", 5)):
        t, col, val, unit = SETS[key]
        n, k = db.execute(f'select count(*), count("{val}") from "{t}" where Gene = ?', [g]).fetchone()
        src = " (Weiss et al., Mann lab)" if key in ("dvp", "ms_tissue") else ""
        show(db, f'select "{col}", "{val}" as "{unit}" from "{t}" where Gene = ? and "{val}" is not null '
                 f'order by "{val}" desc limit {top}', [g], f"{key}{src}: detected in {k} of {n}; top {top}")
    # Readthrough and fusion genes can carry the protein's MS signal (insulin sits under INS-IGF2).
    show(db, """select "Gene name" as related_gene, count(Intensity) as dvp_cell_types_detected,
                max(Intensity) as max_intensity from dvp_cell_type
                where "Gene name" like ? or "Gene name" like ? group by 1 having count(Intensity) > 0""",
         [f"{name}-%", f"%-{name}"], "Related readthrough genes with MS signal (check before saying 'not detected')")
    show(db, """select Reliability, Level, count(*) as n_cell_types,
                string_agg(distinct lower(Tissue), ', ' order by lower(Tissue)) as tissues
                from normal_ihc_data where Gene = ? group by Reliability, Level order by
                case Level when 'High' then 0 when 'Medium' then 1 when 'Low' then 2 else 3 end""",
         [g], "Antibody (IHC) by staining level")
    show(db, 'select Reliability, "Main location", "Additional location", "Extracellular location" '
             'from subcellular_location where Gene = ?', [g], "Subcellular location (antibody)")


def cmd_profile(db, a) -> None:
    g, name = ensg(db, a.gene)
    if a.data == "ihc":
        show(db, 'select Tissue, "Cell type", Level, Reliability from normal_ihc_data where Gene = ? '
                 "order by case Level when 'High' then 0 when 'Medium' then 1 when 'Low' then 2 else 3 end, Tissue",
             [g], f"{name}: antibody staining")
        return
    t, col, val, unit = SETS[a.data]
    # rank within the gene and share of the gene's summed signal: both are scale-free
    show(db, f"""select "{col}", "{val}" as "{unit}",
                 round(100 * "{val}" / sum("{val}") over (), 1) as pct_of_total
                 from "{t}" where Gene = ? order by "{val}" desc nulls last""", [g], f"{name}: {a.data}")
    if a.data in ("dvp", "ms_tissue"):
        note = exclusion_note(db, g, name)
        if note:
            print("\n" + note)


def cmd_enriched(db, a) -> None:
    t, col, val, unit = SETS[a.data]
    hit = db.execute(f'select distinct "{col}" from "{t}" where lower("{col}") = lower(?)', [a.where]).fetchall()
    if not hit and a.data == "dvp":
        # compare cell and careful.py work on the 24 cell type groups; this table has the 27 cell types.
        members = [r[0] for r in db.execute('select "Cell type name" from dvp_cell_types '
                                            'where lower("Cell type group") = lower(?) order by 1', [a.where]).fetchall()]
        if members:
            sys.exit(f"'{a.where}' is a cell type group (the level used by 'compare cell' and careful.py). "
                     f"enriched --data dvp works on cell types; use one of: {', '.join(members)}")
    if not hit:
        opts = ", ".join(r[0] for r in db.execute(f'select distinct "{col}" from "{t}" order by 1').fetchall())
        sys.exit(f"'{a.where}' not in {a.data}. Options: {opts}")
    # fold = value here / highest value anywhere else (0 elsewhere -> treated as detection-limit floor)
    show(db, f"""
        with x as (select Gene, "Gene name", "{col}" as w, coalesce("{val}", 0) as v from "{t}"),
        s as (select Gene, any_value("Gene name") as symbol,
                     max(v) filter (where lower(w) = lower(?)) as here,
                     max(v) filter (where lower(w) <> lower(?)) as best_elsewhere,
                     count(*) filter (where v > 0) as n_detected
              from x group by Gene)
        select symbol, here as "{unit}", best_elsewhere, n_detected,
               round(here / nullif(best_elsewhere, 0), 1) as fold
        from s where here > 0 and here >= ? * best_elsewhere
        order by (best_elsewhere = 0) desc, here / nullif(best_elsewhere, 0) desc, here desc limit ?""",
         [a.where, a.where, a.fold, a.top],
         f"{a.data}: highest in {hit[0][0]} (at least {a.fold}x the next; rows with best_elsewhere 0 are exclusive)")


def _avg_rank(by: str, v: str) -> str:
    """Average rank of v within each group (ties share the mean of their ranks, as in scipy)."""
    return (f"(rank() over (partition by {by} order by {v}) + count(*) over (partition by {by}) + 1 "
            f"- rank() over (partition by {by} order by {v} desc)) / 2.0")


def _spearman(db, src: str, by: str, x: str, y: str, min_n: int) -> str:
    """Spearman = Pearson correlation of average ranks, computed per group in SQL.

    Groups where rho is undefined (all x or all y tied, so corr() returns NaN) are left out:
    DuckDB counts NaN as not null and sorts it above every number, so keeping them would
    inflate the gene counts and nudge medians and quantiles."""
    return f"""
        with r as (select {by} as k,
                          {_avg_rank(by, x)} as rx,
                          {_avg_rank(by, y)} as ry
                   from ({src})),
             c as (select k, count(*) as n, corr(rx, ry) as rho from r group by k having count(*) >= {min_n})
        select * from c where rho is not null and not isnan(rho)"""


def cmd_compare_ihc(db, per_ihc_tissue: bool = False) -> None:
    """Antibody staining against bulk MS detection, per reliability and staining level.

    By default each gene is paired with every MS tissue its IHC tissue maps to, as Weiss et al.
    do, so "Small intestine" pairs count twice (ileum and jejunum). With per_ihc_tissue, each
    gene and IHC tissue counts once, as detected if bulk MS detects it in any mapped MS tissue.
    """
    show(db, """select m.Tissue as ms_tissue, coalesce(string_agg(v.ihc_tissue, ', '), '(no IHC tissue)') as ihc_tissue
                from ms_tissue_tissues m left join ihc_ms_tissue v on v.ms_tissue = m.Tissue
                group by 1 order by (count(v.ihc_tissue) = 0) desc, 1""", title="Tissue matching (ihc_ms_tissue)")
    n_ihc, n_ms = db.execute("select count(distinct ihc_tissue), count(distinct ms_tissue) from ihc_ms_tissue").fetchone()
    print(f"\n{n_ihc} IHC tissues matched to {n_ms} MS tissues.")
    ihc = """with ihc as (select Gene, lower(Tissue) as t, any_value(Reliability) as rel,
                        max(case Level when 'High' then 3 when 'Medium' then 2 when 'Low' then 1 else 0 end) as lvl
                        from normal_ihc_data group by 1, 2),
             pairs as (select i.Gene, i.t, i.rel, i.lvl, m.Tissue as ms_t, m.Intensity from ihc i
                       join ihc_ms_tissue v on v.ihc_tissue = i.t
                       join ms_tissue m on m.Gene = i.Gene and m.Tissue = v.ms_tissue)"""
    n_all, n_once = db.execute(ihc + " select count(*), count(distinct (Gene, t)) from pairs").fetchone()
    if per_ihc_tissue:
        print(f"Counting each gene and IHC tissue once: {n_once:,} pairs "
              f"({n_all - n_once:,} fewer than the default, which pairs Small intestine with ileum and jejunum).")
        j = """, j as (select any_value(rel) as rel, any_value(lvl) as lvl,
                          max(Intensity) as Intensity from pairs group by Gene, t)"""
    else:
        print(f"{n_all:,} gene and MS tissue pairs; {n_all - n_once:,} of them repeat a Small intestine "
              "staining call (once for ileum, once for jejunum). --per-ihc-tissue counts each once.")
        j = ", j as (select rel, lvl, Intensity from pairs)"
    # Staining level per gene and IHC tissue = strongest call in any cell type of that tissue.
    show(db, ihc + j + """
                select rel as reliability,
                       case lvl when 3 then 'High' when 2 then 'Medium' when 1 then 'Low' else 'Not detected' end as ihc_level,
                       count(*) as pairs, round(100.0 * count(Intensity) / count(*), 1) as pct_ms_detected
                from j group by rel, lvl
                order by case rel when 'Enhanced' then 1 when 'Supported' then 2 when 'Approved' then 3 else 4 end, lvl desc""",
         title="Gene and tissue pairs: share detected by bulk MS, by antibody reliability and staining level")


def cmd_compare(db, a) -> None:
    if a.level == "ihc":
        cmd_compare_ihc(db, a.per_ihc_tissue)
        return
    if a.level == "cell":
        src = ('select Gene, "Cell type name" as w, Intensity as p, "Matched nCPM" as r '
               'from dvp_cell_type_group_data where Intensity is not null and "Matched nCPM" is not null')
        label = "DVP cell type groups (MS intensity; 24 groups, not the 27 cell types) vs matched single-cell RNA (nCPM)"
    else:
        src = ('select m.Gene, m.Tissue as w, m.Intensity as p, r.nTPM as r from ms_tissue m '
               'join rna_tissue_consensus r on r.Gene = m.Gene and lower(r.Tissue) = lower(m.Tissue) '
               'where m.Intensity is not null')
        label = "bulk tissue MS intensity vs RNA tissue consensus (nTPM)"
        show(db, """select m.Tissue, (r.Tissue is not null) as has_rna_match from ms_tissue_tissues m
                    left join (select distinct Tissue from rna_tissue_consensus) r
                    on lower(r.Tissue) = lower(m.Tissue) order by 2, 1""", title="Tissue name matching")
    print(f"\n# {label}\nPairs where the protein was detected and RNA was measured. Spearman rank correlation.")
    show(db, f"select k as tissue_or_cell_type, n as n_genes, round(rho, 3) as spearman from ({_spearman(db, src, 'w', 'p', 'r', 100)}) "
             "order by rho desc", title="Across genes, within each tissue / cell type")
    per_gene = _spearman(db, src, "Gene", "p", "r", a.min_n)
    show(db, f"""select count(*) as n_genes, round(median(rho), 3) as median_spearman,
                 round(quantile_cont(rho, 0.25), 3) as q25, round(quantile_cont(rho, 0.75), 3) as q75,
                 round(100.0 * count(*) filter (where rho < 0.2) / count(*), 1) as pct_below_0_2
                 from ({per_gene}) where rho is not null""",
         title=f"Across tissues / cell types, within each gene (genes detected in at least {a.min_n})")


def cmd_sql(db, a) -> None:
    show(db, a.query)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("info")
    p = sub.add_parser("gene"); p.add_argument("gene")
    p = sub.add_parser("profile"); p.add_argument("gene"); p.add_argument("--data", default="dvp", choices=[*SETS, "ihc"])
    p = sub.add_parser("enriched"); p.add_argument("where"); p.add_argument("--data", default="dvp", choices=list(SETS))
    p.add_argument("--fold", type=float, default=5.0); p.add_argument("--top", type=int, default=30)
    p = sub.add_parser("compare"); p.add_argument("level", choices=["cell", "tissue", "ihc"]); p.add_argument("--min-n", type=int, default=8)
    p.add_argument("--per-ihc-tissue", action="store_true", help="compare ihc: count each gene and IHC tissue once")
    p = sub.add_parser("sql"); p.add_argument("query")
    a = ap.parse_args()
    db = connect()
    {"info": cmd_info, "gene": cmd_gene, "profile": cmd_profile, "enriched": cmd_enriched,
     "compare": cmd_compare, "sql": cmd_sql}[a.cmd](db, a)


if __name__ == "__main__":
    main()
