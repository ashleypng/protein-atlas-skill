# /// script
# requires-python = ">=3.11"
# dependencies = ["duckdb>=1.0"]
# ///
"""Download Human Protein Atlas tables into one local DuckDB file.

Usage:  uv run hpa_snapshot.py [--version 26.0] [--root ~/LocalData/protein_atlas]

The default root is $HPA_ROOT if set (the same variable hpa.py reads), else
~/LocalData/protein_atlas.

Each table is stored under the name of its download file. A `_meta` table
records the atlas version, the download time, and the row count per table.
Re-running skips files that are already downloaded (use --refresh to force).
If any table fails, the snapshot is not made current (CURRENT is left as it was)
and the script exits with status 1; run it again to fetch only what is missing.
"""
from __future__ import annotations

import argparse
import datetime as dt
import io
import os
import re
import urllib.request
import zipfile
from pathlib import Path

import duckdb

BASE = "https://www.proteinatlas.org/download"
UA = {"User-Agent": "Mozilla/5.0 (protein-atlas-skill)"}

# name -> path below BASE.  Weiss et al. MS data first (Mann lab, in the atlas since 25.1).
TABLES = {
    # Mann lab, cell type-resolved (DVP)
    "dvp_cell_type": "tsv/dvp_cell_type.tsv.zip",
    "dvp_cell_types": "tsv/dvp_cell_types.tsv.zip",
    "dvp_cell_type_group_data": "tsv/dvp_cell_type_group_data.tsv.zip",
    "dvp_cell_type_group_cell_type_groups": "tsv/dvp_cell_type_group_cell_type_groups.tsv.zip",
    "dvp_sample_data": "tsv/dvp_sample_data.tsv.zip",
    # Mann lab, 20 bulk tissues
    "ms_tissue": "tsv/ms_tissue.tsv.zip",
    "ms_tissue_tissues": "tsv/ms_tissue_tissues.tsv.zip",
    "ms_tissue_sample_data": "tsv/ms_tissue_sample_data.tsv.zip",
    # RNA
    "rna_tissue_consensus": "tsv/rna_tissue_consensus.tsv.zip",
    "rna_tissue_hpa": "tsv/rna_tissue_hpa.tsv.zip",
    "rna_single_cell_type": "tsv/rna_single_cell_type.tsv.zip",
    "rna_single_cell_type_group": "tsv/rna_single_cell_type_group.tsv.zip",
    # Antibody-based
    "normal_ihc_data": "tsv/normal_ihc_data.tsv.zip",
    "subcellular_location": "tsv/subcellular_location.tsv.zip",
    # Blood
    "blood_ms_concentration": "tsv/blood_ms_concentration.tsv.zip",
    "blood_immunoassay_concentration": "tsv/blood_immunoassay_concentration.tsv.zip",
    # Cancer proteomics (CPTAC)
    "cancer_cptac": "tsv/cancer_cptac.tsv.zip",
    # One row per gene, about 130 summary columns
    "proteinatlas": "proteinatlas.tsv.zip",
}


def default_root() -> str:
    """Snapshot root: $HPA_ROOT if set, as in hpa.py, else ~/LocalData/protein_atlas."""
    return os.environ.get("HPA_ROOT") or "~/LocalData/protein_atlas"


def live_version() -> str:
    req = urllib.request.Request("https://www.proteinatlas.org/about/releases", headers=UA)
    html = urllib.request.urlopen(req, timeout=60).read(400_000).decode("utf8", "ignore")
    m = re.search(r"Protein Atlas version\s+([0-9.]+)", html)
    return m.group(1) if m else "unknown"


def fetch(name: str, rel: str, raw: Path, refresh: bool) -> Path:
    """Download one zip and extract its single TSV; return the TSV path."""
    tsv = raw / f"{name}.tsv"
    if tsv.exists() and not refresh:
        return tsv
    req = urllib.request.Request(f"{BASE}/{rel}", headers=UA)
    blob = urllib.request.urlopen(req, timeout=600).read()
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        members = [m for m in z.namelist() if not m.endswith("/")]
        if len(members) != 1:
            raise RuntimeError(f"{name}: expected one file in zip, found {members}")
        tsv.write_bytes(z.read(members[0]))
    return tsv


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", default=None, help="atlas version label; default: read from the website")
    ap.add_argument("--root", default=default_root(), help="default: $HPA_ROOT, else ~/LocalData/protein_atlas")
    ap.add_argument("--refresh", action="store_true")
    a = ap.parse_args()

    version = a.version or live_version()
    out = Path(a.root).expanduser() / f"v{version}"
    raw = out / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    db = duckdb.connect(str(out / "hpa.duckdb"))
    db.execute("create or replace table _meta(tbl varchar, n_rows bigint, n_cols int, "
               "source varchar, hpa_version varchar, downloaded timestamp)")
    now = dt.datetime.now()
    failed: list[str] = []
    for name, rel in TABLES.items():
        try:
            tsv = fetch(name, rel, raw, a.refresh)
        except Exception as e:  # keep going; report at the end
            print(f"FAILED  {name}: {e}")
            failed.append(name)
            continue
        # DuckDB types the numeric columns; empty cells become NULL.
        # Only the per-gene table quotes its fields; elsewhere a stray quote must stay literal.
        q = '"' if name == "proteinatlas" else ""
        db.execute(f"create or replace table \"{name}\" as "
                   f"select * from read_csv('{tsv}', delim='\t', header=true, sample_size=-1, quote='{q}')")
        n = db.execute(f'select count(*) from "{name}"').fetchone()[0]
        n_lines = sum(1 for _ in open(tsv, "rb")) - 1
        ncol = len(db.execute(f'describe "{name}"').fetchall())
        flag = "" if n == n_lines else f"  !! file has {n_lines} data lines"
        db.execute("insert into _meta values (?,?,?,?,?,?)", [name, n, ncol, f"{BASE}/{rel}", version, now])
        print(f"{name:42s} {n:>10,d} rows {ncol:>4d} cols{flag}")
    db.close()
    if failed:
        # A partial snapshot must not become the one hpa.py reads.
        raise SystemExit(f"\n{len(failed)} of {len(TABLES)} tables failed: {', '.join(failed)}.\n"
                         f"CURRENT was not changed. Run the command again; downloaded tables are kept.")
    (Path(a.root).expanduser() / "CURRENT").write_text(f"v{version}\n")
    print(f"\nSnapshot: {out / 'hpa.duckdb'}  (HPA {version})")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:  # DuckDB raises a fatal error when it may not delete its own .wal file
        if "Operation not permitted" in str(e) or "checkpoint" in str(e):
            raise SystemExit(
                "\nThe database could not finish writing (a file in the snapshot folder could not be removed).\n"
                "This happens when the script runs inside a sandbox that restricts that folder.\n"
                "Run the command again; the downloaded tables are kept, so it finishes in seconds.\n"
                "If it fails again, run it in a normal terminal or allow writing to the snapshot folder.\n"
                f"Original error: {e}")
        raise
