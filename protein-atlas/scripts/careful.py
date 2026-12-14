# /// script
# requires-python = ">=3.11"
# dependencies = ["duckdb>=1.0"]
# ///
"""Careful RNA/protein mismatch analysis and gene-mapping screen on the HPA snapshot (Weiss et al. DVP data).

Works on the 24 cell type groups of dvp_cell_type_group_data, not the 27 cell types."""
import duckdb, os, time
ROOT = os.path.expanduser(os.environ.get('HPA_ROOT', '~/LocalData/protein_atlas'))
db = duckdb.connect(os.path.join(ROOT, open(os.path.join(ROOT, 'CURRENT')).read().strip(), 'hpa.duckdb'), read_only=True)
T0 = time.perf_counter()
def show(title, sql, n=60, w=600):
    r = db.execute(sql); cols = [d[0] for d in r.description]; rows = r.fetchall()
    print(f"\n## {title}  [{len(rows)} rows]\n" + " | ".join(cols))
    for x in rows[:n]: print((" | ".join("—" if v is None else (f"{v:.3g}" if isinstance(v, float) else str(v)) for v in x))[:w])
PLASMA = "('ALB','APOA1','APOA2','A2M','HPX','SERPINA1','FGB','FGG','HP')"      # abundant, liver-made, not known for uptake
RBC = "('HBB','HBA1','SLC4A1','SPTA1','SPTB','ANK1','CA1')"
# --- blood content of each cell type group: geometric mean of reference proteins
db.execute(f"""create temp table blood as
  select "Cell type name" ct,
         exp(avg(ln(Intensity)) filter (where "Gene name" in {PLASMA})) plasma, count(Intensity) filter (where "Gene name" in {PLASMA}) n_pl,
         exp(avg(ln(Intensity)) filter (where "Gene name" in {RBC})) rbc, count(Intensity) filter (where "Gene name" in {RBC}) n_rbc
  from dvp_cell_type_group_data group by 1""")
show("Blood content index per cell type (relative to the median cell type)",
     "select ct, round(plasma/(select median(plasma) from blood),2) plasma_x, n_pl, round(rbc/(select median(rbc) from blood),2) rbc_x, n_rbc from blood order by 2 desc", 30)
# --- replicate support per gene and cell type group
db.execute("""create temp table rep as
  select s.Gene, t."Cell type group" ct, count(*) n, count(s.Intensity) k from dvp_sample_data s
  join dvp_cell_types t on t."Cell type name" = s."Cell type" group by 1,2""")
# --- working table
db.execute("""create temp table g as
  select d.Gene, d."Gene name" sym, d."Cell type name" ct, d.Intensity p, d."Matched nCPM" r,
         max(d.Intensity) over w pmax, median(d.Intensity) over w pmed, count(d.Intensity) over w pn,
         max(d."Matched nCPM") over w rmax, arg_max(d."Cell type name", d."Matched nCPM") over w rtop,
         d.Intensity / b.plasma pp, median(d.Intensity / b.plasma) over w pp_med,
         d.Intensity / b.rbc pr, median(d.Intensity / b.rbc) over w pr_med,
         s."Secretome location" sec, l."Main location" loc, rep.k, rep.n
  from dvp_cell_type_group_data d join blood b on b.ct = d."Cell type name"
  left join proteinatlas s on s.Ensembl = d.Gene left join subcellular_location l on l.Gene = d.Gene
  left join rep on rep.Gene = d.Gene and rep.ct = d."Cell type name"
  window w as (partition by d.Gene)""")
# ===== A: protein peaks where RNA is absent, after blood correction and replicate requirement
db.execute("""create temp table a0 as select * from g where p = pmax and pn >= 3 and p >= 10*pmed and r < 1 and rmax >= 20""")
db.execute("""create temp table a as select *, pp/pp_med e_plasma, pr/pr_med e_rbc from a0
              where k = n and pp >= 5*pp_med and pr >= 5*pr_med""")
show("A. funnel", """select (select count(*) from a0) first_pass, (select count(*) from a0 where k = n) all_replicates,
                     (select count(*) from a0 where k = n and pp >= 5*pp_med) plasma_corrected, (select count(*) from a) also_rbc_corrected""")
show("A. removed by the blood correction (examples)", "select ct, string_agg(sym, ', ' order by p desc) genes from a0 where k = n and not (pp >= 5*pp_med and pr >= 5*pr_med) group by 1 order by count(*) desc", 12)
db.execute("""create temp table ihc as select Gene, lower(Tissue) tissue, max(case Level when 'High' then 3 when 'Medium' then 2 when 'Low' then 1 else 0 end) lvl, any_value(Reliability) rel from normal_ihc_data group by 1,2""")
db.execute("""create temp table tis as select distinct "Cell type group" ct, "Tissue name" tissue from dvp_cell_types""")
show("A. careful candidates", """select a.sym, a.rtop made_in, round(a.rmax) rna_there, a.ct found_in, round(a.p/a.pmed) x_own_median, round(a.e_plasma) x_over_plasma,
        a.k||'/'||a.n reps, coalesce(a.sec,'—') secretome, coalesce(a.loc,'—') subcellular,
        coalesce(case i.lvl when 3 then 'High' when 2 then 'Medium' when 1 then 'Low' when 0 then 'none' end || ' (' || i.rel || ')', 'no antibody data') ihc_in_that_tissue
      from a left join tis on tis.ct = a.ct left join ihc i on i.Gene = a.Gene and i.tissue = tis.tissue order by a.ct, a.e_plasma desc""", 120, 400)
show("A. by cell type", "select ct, count(*) n, count(*) filter (where sec like 'Secreted%') secreted from a group by 1 order by 2 desc", 30)
# ===== Map: where do blood-secreted proteins accumulate beyond blood content?
show("Secreted-to-blood proteins: cell type with the highest level relative to plasma content (>= 10x the protein's own median ratio, all replicates, RNA < 1 there)",
     """with x as (select *, pp/pp_med e from g where sec = 'Secreted to blood' and p is not null and k = n and r < 1),
        y as (select *, row_number() over (partition by Gene order by e desc) rk from x)
        select ct, count(*) n, string_agg(sym || ' (' || round(e)::int || 'x)', ', ' order by e desc) proteins from y where rk = 1 and e >= 10 group by 1 order by 2 desc""", 30, 700)
# ===== B: RNA peaks here, protein absent here; restricted to where absence is informative
db.execute("""create temp table depth as select "Cell type name" ct, count(Intensity) n_det, quantile_cont(Intensity, 0.25) q25 from dvp_cell_type_group_data group by 1""")
show("Depth per cell type group", "select ct, n_det, q25 from depth order by n_det", 30)
SN = "('neurons','astrocytes and neuropil','microglia and neuropil','glomeruli','proximal tubules','distal tubules','collecting ducts','skeletal myofibers','cardiomyocytes')"
db.execute(f"""create temp table b as select g.*, d.n_det from g join depth d using (ct)
               where r = rmax and r >= 50 and p is null and pn >= 8 and pmed >= 3*d.q25 and d.n_det >= 6000 and ct not in {SN}""")
show("B. funnel", f"""select (select count(*) from g where r = rmax and r >= 50 and p is null and pn >= 3) first_pass,
        (select count(*) from g where r = rmax and r >= 50 and p is null and pn >= 8) seen_in_8_plus,
        (select count(*) from g join depth d using (ct) where r = rmax and r >= 50 and p is null and pn >= 8 and pmed >= 3*d.q25) abundant_enough,
        (select count(*) from b) deep_scRNA_cell_types_only""")
show("B. careful candidates by cell type", """select ct, count(*) n, count(*) filter (where sec like 'Secreted%') secreted,
        string_agg(sym || ' (' || round(r)::int || ')', ', ' order by r desc) genes_with_nCPM from b group by 1 order by 2 desc""", 30, 900)
# ===== Mapping screen
show("Readthrough genes with MS signal, and their parent genes",
     """with rt as (select Gene, any_value("Gene name") g, count(Intensity) n_rt, max(Intensity) mx from dvp_cell_type where "Gene name" like '%-%' group by 1 having count(Intensity) > 0),
        parts as (select rt.*, unnest(string_split(g, '-')) part from rt),
        par as (select "Gene name" s, count(Intensity) n_par from dvp_cell_type group by 1),
        rna as (select "Gene name" s, max(nCPM) rmax from rna_single_cell_type group by 1)
        select parts.g readthrough, n_rt, parts.part parent, par.n_par parent_detected_in, round(rna.rmax) parent_rna_max,
               case when par.n_par = 0 and rna.rmax >= 20 then 'CHECK: parent has RNA but no protein' when par.n_par = 0 then 'parent silent' else 'parent also detected' end verdict
        from parts join par on par.s = parts.part left join rna on rna.s = parts.part order by (par.n_par = 0) desc, rna.rmax desc""", 60)
show("Genes in the MS tables that are not protein-coding genes in the atlas summary", "select count(distinct d.Gene) from dvp_cell_type d left join proteinatlas p on p.Ensembl = d.Gene where p.Ensembl is null")
show("Very high RNA in a matched cell type, never detected by MS anywhere (DVP or bulk): top 60",
     """with nd as (select Gene from dvp_cell_type group by 1 having count(Intensity) = 0),
        nb as (select Gene from ms_tissue group by 1 having count(Intensity) = 0)
        select g.sym, g.ct, round(g.r) nCPM, coalesce(g.sec,'—') secretome, p."Protein class" cls
        from g join nd using (Gene) left join nb on nb.Gene = g.Gene join proteinatlas p on p.Ensembl = g.Gene
        where g.r = g.rmax and g.r >= 500 and (nb.Gene is not null or g.Gene not in (select Gene from ms_tissue)) order by g.r desc""", 60, 230)
print(f"\nTotal {time.perf_counter()-T0:.2f} s")
