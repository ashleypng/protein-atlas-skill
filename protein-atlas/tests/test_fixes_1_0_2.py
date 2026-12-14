"""Tests for the 1.0.2 fixes. All use toy tables and need no download.

Run from the repository root:
    uv run --python 3.12 --with duckdb --with pytest pytest protein-atlas/tests -q
"""
from __future__ import annotations

import sys
from pathlib import Path
from types import SimpleNamespace

import duckdb
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import hpa  # noqa: E402
import hpa_snapshot  # noqa: E402


# ---------- hpa_snapshot.py ----------

def test_snapshot_root_follows_hpa_root(monkeypatch, tmp_path):
    monkeypatch.setenv("HPA_ROOT", str(tmp_path))
    assert hpa_snapshot.default_root() == str(tmp_path)
    monkeypatch.delenv("HPA_ROOT")
    assert hpa_snapshot.default_root() == "~/LocalData/protein_atlas"


def test_failed_table_leaves_current_unchanged(monkeypatch, tmp_path):
    (tmp_path / "CURRENT").write_text("v1.0\n")

    def boom(name, rel, raw, refresh):
        raise OSError("network down")

    monkeypatch.setattr(hpa_snapshot, "fetch", boom)
    monkeypatch.setattr(sys, "argv", ["hpa_snapshot.py", "--version", "9.9", "--root", str(tmp_path)])
    with pytest.raises(SystemExit) as e:
        hpa_snapshot.main()
    assert "CURRENT was not changed" in str(e.value.code)
    assert (tmp_path / "CURRENT").read_text() == "v1.0\n"


# ---------- toy atlas for hpa.py ----------

@pytest.fixture
def db():
    d = duckdb.connect()
    d.execute('create table proteinatlas (Ensembl varchar, Gene varchar, "Gene synonym" varchar)')
    d.execute("insert into proteinatlas values ('E1','ACTB',''), ('E2','ALB',''), ('E3','H2BC12',''), ('E4','TUBB','')")
    d.execute('create table dvp_cell_type (Gene varchar, "Gene name" varchar, "Cell type" varchar, Intensity double)')
    d.execute("""insert into dvp_cell_type values
        ('E1','ACTB','hepatocytes',null), ('E1','ACTB','b-cells',null),
        ('E2','ALB','hepatocytes',100), ('E2','ALB','b-cells',null),
        ('E3','H2BC12','hepatocytes',null), ('E3','H2BC12','b-cells',null),
        ('E4','TUBB','hepatocytes',5), ('E4','TUBB','b-cells',4)""")
    d.execute('create table ms_tissue (Gene varchar, "Gene name" varchar, Tissue varchar, Intensity double)')
    d.execute("""insert into ms_tissue values ('E1','ACTB','liver',null), ('E2','ALB','liver',50),
                 ('E3','H2BC12','liver',null), ('E4','TUBB','liver',3),
                 ('E2','ALB','ileum',1), ('E2','ALB','jejunum',null)""")
    d.execute('create table dvp_cell_types ("Cell type name" varchar, "Cell type group" varchar, '
              '"Cell type class" varchar, "Tissue name" varchar)')
    d.execute("""insert into dvp_cell_types values ('cd4 t-cells','t-cells','x','lymph node'),
                 ('cd8 t-cells','t-cells','x','lymph node'), ('hepatocytes','hepatocytes','x','liver'),
                 ('b-cells','b-cells','x','lymph node')""")
    d.execute('create table normal_ihc_data (Gene varchar, "Gene name" varchar, Tissue varchar, '
              '"IHC tissue name" varchar, "Cell type" varchar, Level varchar, Reliability varchar)')
    d.execute("""insert into normal_ihc_data values
        ('E2','ALB','Liver','','hepatocytes','High','Enhanced'),
        ('E2','ALB','Small intestine','','glandular cells','High','Enhanced')""")
    d.execute('create table ms_tissue_tissues (Tissue varchar, Organ varchar)')
    d.execute("insert into ms_tissue_tissues values ('liver','x'), ('ileum','x'), ('jejunum','x')")
    hpa.add_ihc_ms_view(d)
    return d


def test_shared_peptide_family_matches_only_known_families():
    assert hpa.shared_peptide_family("ACTB") == "actin"
    assert hpa.shared_peptide_family("H2BC12") == "histone"
    assert hpa.shared_peptide_family("calm2") == "calmodulin"
    assert hpa.shared_peptide_family("MT2A") == "metallothionein"
    assert hpa.shared_peptide_family("ALB") is None
    assert hpa.shared_peptide_family("ACTN4") is None


def test_exclusion_note_only_when_family_and_no_ms_value(db):
    assert "excluded as not gene-resolved" in hpa.exclusion_note(db, "E1", "ACTB")
    assert hpa.exclusion_note(db, "E3", "H2BC12") is not None
    assert hpa.exclusion_note(db, "E4", "TUBB") is None   # family, but detected
    assert hpa.exclusion_note(db, "E2", "ALB") is None    # not a family


def test_profile_prints_exclusion_note(db, capsys):
    hpa.cmd_profile(db, SimpleNamespace(gene="ACTB", data="dvp"))
    assert "excluded as not gene-resolved" in capsys.readouterr().out
    hpa.cmd_profile(db, SimpleNamespace(gene="ALB", data="dvp"))
    assert "excluded" not in capsys.readouterr().out


def test_enriched_explains_cell_type_group(db):
    with pytest.raises(SystemExit) as e:
        hpa.cmd_enriched(db, SimpleNamespace(where="t-cells", data="dvp", fold=5, top=10))
    msg = str(e.value.code)
    assert "cell type group" in msg and "cd4 t-cells" in msg and "cd8 t-cells" in msg


def test_compare_ihc_reports_and_removes_double_count(db, capsys):
    hpa.cmd_compare_ihc(db)
    out = capsys.readouterr().out
    assert "3 gene and MS tissue pairs; 1 of them repeat" in out
    hpa.cmd_compare_ihc(db, per_ihc_tissue=True)
    out = capsys.readouterr().out
    assert "each gene and IHC tissue once: 2 pairs" in out
    # ALB small intestine: detected in ileum, not jejunum -> counted once as detected
    assert "Enhanced     High       2      100" in out


def _avg_ranks(v):
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return r


def _pearson(a, b):
    n = len(a); ma = sum(a) / n; mb = sum(b) / n
    cov = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    return cov / (sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b)) ** 0.5


def test_spearman_uses_average_ranks_for_ties():
    p = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
    r = [0.0, 0.0, 0.0, 1.0, 1.0, 5.0, 2.0, 9.0]   # heavy ties, as in nCPM
    d = duckdb.connect()
    d.execute("create table t (g varchar, p double, r double)")
    d.executemany("insert into t values ('a', ?, ?)", list(zip(p, r)))
    rho = d.execute(f"select rho from ({hpa._spearman(d, 'select * from t', 'g', 'p', 'r', 1)})").fetchone()[0]
    assert rho == pytest.approx(_pearson(_avg_ranks(p), _avg_ranks(r)), abs=1e-12)


def test_spearman_leaves_out_undefined_rho():
    """A gene whose RNA is constant has no defined rho; it must not be counted (1.0.3)."""
    d = duckdb.connect()
    d.execute("create table t (g varchar, p double, r double)")
    d.executemany("insert into t values (?, ?, ?)",
                  [("ok", 1, 1), ("ok", 2, 3), ("ok", 3, 2), ("flat", 1, 5), ("flat", 2, 5), ("flat", 3, 5)])
    rows = d.execute(hpa._spearman(d, "select * from t", "g", "p", "r", 3)).fetchall()
    assert [r[0] for r in rows] == ["ok"]
