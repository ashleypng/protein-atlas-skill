# Tables in the snapshot (HPA 26.0)

Each table has the name of its download file (`https://www.proteinatlas.org/download/tsv/<name>.tsv.zip`; `proteinatlas` is `/download/proteinatlas.tsv.zip`). `Gene` is the Ensembl id (ENSG), `Gene name` the symbol. Column names contain spaces, so quote them in SQL.

| Table | Rows | Columns |
|---|---|---|
| `dvp_cell_type` | 521,019 | Gene, Gene name, Cell type, Intensity |
| `dvp_cell_types` | 27 | Cell type name, Cell type group, Cell type class, Tissue name |
| `dvp_cell_type_group_data` | 463,128 | Gene, Gene name, Cell type name, Intensity, Matched nCPM |
| `dvp_cell_type_group_cell_type_groups` | 24 | Cell type group, Cell type class |
| `dvp_sample_data` | 2,470,016 | Gene, Gene name, Sample name, Cell type, Replicate, Intensity |
| `ms_tissue` | 385,940 | Gene, Gene name, Tissue, Intensity |
| `ms_tissue_tissues` | 20 | Tissue, Organ |
| `ms_tissue_sample_data` | 1,157,820 | Gene, Gene name, sample_name, Tissue, replicate_nr, Intensity |
| `rna_tissue_consensus` | 1,026,292 | Gene, Gene name, Tissue, nTPM (51 tissues, HPA + GTEx) |
| `rna_tissue_hpa` | 806,480 | HPA's own bulk RNA, with TPM, pTPM, nTPM |
| `rna_single_cell_type` | 3,107,242 | Gene, Gene name, Cell type, nCPM |
| `rna_single_cell_type_group` | 1,087,242 | Gene, Gene name, Cell type group, nCPM |
| `normal_ihc_data` | 1,179,586 | Gene, Gene name, Tissue, IHC tissue name, Cell type, Level, Reliability |
| `subcellular_location` | 13,658 | Gene, Gene name, Reliability, Main location, Additional location, Extracellular location, … |
| `blood_ms_concentration` | 4,285 | Gene (symbol), ENSG ID, Conc [pg/L] |
| `blood_immunoassay_concentration` | 1,187 | gene, ENSG ID, conc [pg/L], sample type, number_of_samples, pubmed id |
| `cancer_cptac` | 109,388 | Cancer, Gene, Gene name, pval_adj, logFC |
| `proteinatlas` | 20,162 | one row per gene, 136 summary columns (Gene = symbol, Ensembl = ENSG, Uniprot, specificity calls, blood concentrations, …) |
| `_meta` | 18 | table, rows, source URL, atlas version, download time |

Note the two naming traps: in `proteinatlas` the symbol column is `Gene` and the id is `Ensembl`; in the blood tables `Gene` is also the symbol.

## Example queries

Secreted to blood and highest in hepatocytes in the Weiss et al. DVP data:
```sql
select d."Gene name", d.Intensity, p."Blood concentration - Conc. blood MS [pg/L]" as blood_pg_L
from dvp_cell_type d join proteinatlas p on p.Ensembl = d.Gene
where d."Cell type" = 'hepatocytes' and p."Secretome location" = 'Secreted to blood'
order by d.Intensity desc limit 30;
```

Antibody says High, bulk MS says not detected, in the same tissue (candidates for antibody problems or MS blind spots). Join through `ihc_ms_tissue` (a view `hpa.py` creates; IHC "Small intestine" maps to ileum and jejunum, 18 IHC tissues to 19 MS tissues):
```sql
select i."Gene name", i.Tissue, v.ms_tissue, i."Cell type", i.Reliability
from normal_ihc_data i
join ihc_ms_tissue v on v.ihc_tissue = lower(i.Tissue)
join ms_tissue m on m.Gene = i.Gene and m.Tissue = v.ms_tissue
where i.Level = 'High' and m.Intensity is null order by i.Reliability, i."Gene name";
```

Technical spread of one protein in one cell type:
```sql
select "Sample name", Intensity from dvp_sample_data
where "Gene name" = 'ZP3' and "Cell type" = 'oocytes';
```
