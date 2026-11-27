# Siletti single-nucleus table (assets/siletti_hipamy.bin.gz)

Built from the Human Brain Cell Atlas v1.0 (Siletti et al. 2023, Science 382:eadd7046, CC BY 4.0)
in CELLxGENE Census release 2025-01-30, read directly from its public S3 bucket.

1. List the "Dissection: ..." datasets of the hippocampus, parahippocampal/entorhinal cortex and
   amygdala (21 datasets, ~694,000 nuclei) into `hipamy_datasets.csv`, and map every nucleus to its
   supercluster (the "Supercluster: ..." datasets, matched by `observation_joinid`) into `sc_map.parquet`.
2. `agg.py`: per dissection and supercluster, the mean of log1p(counts / total counts * 1e4) and the
   fraction of nuclei with any count, for every gene, from the raw counts.
3. `packsc.py`: keeps groups with at least 30 nuclei and genes expressed in at least 0.5% of some
   group, and writes the binary table the page reads (format described in index.html).

Requires `pip install cellxgene-census`; `cxopen.py` opens Census by its S3 path.

## Cluster table (assets/siletti_clusters.bin.gz), the "Detailed" view

4. `clmap.py`: reads `cluster_id` for every nucleus from the obs of the 31 supercluster .h5ad
   files (Census `h5ads/` folder on S3; only the obs columns are read) into `cl_map.parquet`.
5. `agg2.py`: per Siletti cluster, pooled over the 21 dissections: mean log1p(counts per 10k) and
   fraction expressing for every gene, plus the number of nuclei per dissection.
6. `packcl.py`: keeps clusters with at least 30 nuclei here, adds Siletti's names and annotations
   from `tables/cluster_annotation.xlsx` (github.com/linnarsson-lab/adult-human-brain), and picks
   four protein-coding markers per cluster (largest fraction expressing over its sibling clusters
   in the same supercluster; ribosomal and mitochondrial genes excluded). Needs HGNC's
   `gene_with_protein_product.txt` as `pc.txt`.

7. `agg5.py`: the linear means, mean(counts / total counts * 1e4) with no log, per dissection and
   supercluster and per cluster, from the same raw counts, nuclei and cell totals (about 15 minutes).
   Run it before the packers: both append these as a third block (gene-major, one byte per group or
   cluster, scaled to the gene's maximum `lmax` in the header) after the log means and fractions.
   The page uses the linear means for both the colours and co-expression.

`scdefs.py` holds the dissection order and labels and the supercluster order used by both packers.

## Protein Atlas clusters (`siletti_hpa.bin.gz`)

8. `hpa_ref.py`: from the Human Protein Atlas downloads `rna_single_cell_cluster.tsv` and
   `rna_single_cell_clusters.tsv` (tissues "brain neurons" and "brain non-neurons", put under `hpa/`
   as `brain_cl.tsv` / `brain_clusters.tsv`), the clusters included in the Protein Atlas aggregation
   and, per cluster, its 50 most specific genes (log ratio to the other clusters, nCPM >= 50): about
   1,400 marker genes, as log1p(nCPM / 100).
9. `agg6.py`: every nucleus of the 21 dissections goes to the cluster whose marker profile it
   correlates with best (Pearson r over the markers, log1p counts per 10k); then log means, linear
   means and fractions per cluster and dissection (about 20 minutes). Median r 0.86; for about a
   third of nuclei the second-best cluster is within 0.02 (mostly sibling clusters of one type).
10. `packhpa.py`: clusters with at least 30 nuclei, in the clusters-file format, with the Protein
   Atlas names (`mtg` holds the detailed name, `sc` its cell type).

## Reclustering the hippocampal principal neurons by human markers

11. `rc1.py`: raw counts of ~3,000 informative genes (plus the subfield markers) for every nucleus of
   Siletti's CA1-3, CA4 and dentate gyrus superclusters in the 11 hippocampal dissections
   (150,623 nuclei).
12. `rc2.py [resolution]`: counts per 10k (by each nucleus's total), log1p, scaled; PCA (50), kNN
   (15), Leiden; each new cluster labelled DG (PROX1+, no CA1 marker), CA1 (FIBCD1+ or FNDC1+),
   CA2 (RGS14+), subiculum (PCP4+ or FN1+, PROX1-), CA3 (HS3ST4+), in that order, a cluster
   counting as positive when at least half its nuclei have any count.

## Brief custom (reclustered hippocampal neurons)

The "Brief custom" toggle in the cells window replaces the Brief "subfield by markers" rows with our own reclustering:

1. `rc1.py` fetches raw counts for all hippocampal nuclei (11 dissections, 150,623 nuclei) from CELLxGENE Census.
2. `rc2.py` normalises them (counts per 10k, log1p, scaling), runs PCA (50 components), builds a kNN graph (k = 15) and runs Leiden at resolution 1.0, which gives 42 clusters. Each cluster is labelled by the share of its nuclei that express each marker (positive when at least 50% do), checked in order:
   - CA1: FIBCD1 or FNDC1
   - CA2: RGS14
   - SUB: PCP4 or FN1, and not PROX1
   - CA3: HS3ST4
   - DG: PROX1
   - Unlabelled: the nuclei that match none of these markers. They are kept as their own row.
3. `agg7.py` sums the whole genome per (dissection × label): log1p cp10k means, linear cp10k means and detection fractions.
4. `packcu.py` writes `assets/siletti_custom.bin.gz` in the SILETTI1 format. Its groups are [dissection, label, n], with n ≥ 30.

Each label's Allen column pools the matching Allen subfields: CA1→CA1, CA2→CA2, CA3→CA3+CA4, SUB→S, DG→DG. The Unlabelled row has no Allen column. Allen data were not used to choose the markers.

### Revised labels (rc3.py)

The labels were revised after checking candidate markers (NPNT, HACD2, COL21A1) in the Leiden clusters:

- NPNT is specific to CA3. About 87% of nuclei in the main CA3 cluster express it, against 2% or less in CA1 and DG. HS3ST4 is also high in the CA2 and subiculum clusters.
- COL21A1 is high in CA2, subiculum and DG, and low in CA1 and CA3.
- HACD2 is broad and was not used.

`rc3.py` relabels the same 42 Leiden clusters. The rules are checked in this order:

1. CA1: FIBCD1 or FNDC1
2. CA3: HS3ST4 and NPNT (NPNT at a 30% threshold)
3. CA2: RGS14 and COL21A1
4. SUB: PCP4 or FN1, and not PROX1
5. DG: PROX1
6. Unlabelled: none of these

Two clusters change label: c22 goes from CA2 to CA3 (60% of its nuclei express NPNT), and c10 goes from CA3 to Unlabelled. Run it as follows:

    LABELS=rc_labels_v2.parquet OUT=agg8 python agg7.py; AGG=agg8 python packcu.py

The file stores each cluster's marker percentages (`rcClusters`) and the rules (`rules`), and the row tooltips show them.

## Count histograms (hist.py)

In the cells window, the green "expressing" part of each count bar is split by how many counts each expressing nucleus has. From left to right the colours are red (8 or more counts), orange (4–7), yellow (2–3) and green (1 count). The bar keeps its length, which is the share of expressing nuclei; only its colouring changes.

`hist.py` stores, for every gene and row unit, the share of the unit's nuclei with 2 or more, 4 or more and 8 or more raw counts. It writes them as `<file>_hist.bin.gz` (uint8, layout [bin][gene][unit]). There are two outputs:

- `MODE=region` covers the dissection × supercluster groups of `siletti_hipamy`.
- `MODE=custom` covers the reclustered labels of `siletti_custom`.

Siletti and Protein Atlas cluster rows have no histogram file, so their bars stay plain green.

## Raw differential (rawmean.py)

`rawmean.py` stores the mean raw count per nucleus for every gene and row unit, without dividing by each nucleus's total counts. It writes `<file>_raw.bin.gz`: float32 per-gene maxima, then uint8 [gene][unit]. It has the same two modes as `hist.py`, `MODE=region` and `MODE=custom`.

The "Diff. raw" button in the cells window uses these means. It ranks genes on per-cell amounts, which is closer to what a flow cytometer measures than counts per 10k. Large cells, such as CA1 and CA2 pyramidal neurons, score higher for most genes. "Diff. raw" works on Brief rows only.

## Brain and Neocortex views (wb.py, wbcx.py)

The Brain and Neocortex views each have their own data pass and packing script:

- **Brain.** `wb.py` covers all 105 Siletti dissections, with 3.37M nuclei pooled into 12 brain regions × 31 superclusters. `packwb.py` writes `siletti_brain*`.
- **Neocortex.** `wbcx.py` takes the 25 neocortical dissections, pooled per area and supercluster. `packcx.py` writes `siletti_ncx*`. Entorhinal, perirhinal, parahippocampal (TH-TL), retrosplenial and prostriata are left out because they are not isocortex.

Each script writes the same three outputs as the Brief rows: the brief-file format, a count-histogram file and a raw-mean file.

The passes read Census in small batches through `open_c_small` in `cxopen.py`, which keeps memory to about 5 GB.

## Neocortex clusters (wbcl.py)

`wbcl.py` pools the 25 neocortical dissections per Siletti cluster. `packcl3.py` writes `siletti_ncxcl*`, keeping the 174 clusters that have 30 or more nuclei. 158 of them take their names, neurotransmitter and markers from the cluster table; the rest are named c<id>. Each cluster's supercluster is the one most of its nuclei belong to.

The "Ncx clusters" view shows a section per supercluster and a row per cluster.

## Brain norm (brainref.py)

`brainref.py` stores, per gene, the whole-brain mean counts per 10k (CP10k) over all 3.37M nuclei: the 235 units of `siletti_brain` (12 regions × superclusters) weighted by their nuclei, donors pooled. It writes `siletti_brainref.json.gz`. (Regions therefore count by how many nuclei were sequenced in them: cerebral cortex 37%, spinal cord 0.7%.)

In "Brain norm" mode the cells window shows each row's z-score against that reference, (row mean − brain mean) / brain SD. The squares use the Allen colour scale at a fixed size. This is the single-nucleus counterpart of the Allen z, which is standardised across a donor's whole-brain samples.

Raw (mean raw counts per nucleus) and Cell norm (counts per 10k) are the other two modes. Brain norm CP10k shows the row's mean CP10k divided by the gene's whole-brain mean CP10k (all nuclei, donors pooled), as log2 in Allen colours.

## Per-donor tables (four Siletti donors: H19.30.002, H19.30.001, H18.30.002, H18.30.001)

- `bnorm.py` → `assets/<file>_bnorm.bin.gz`: per unit, donor and gene, the fold of CP10k over that donor's own
  whole-brain mean CP10k (log2-coded uint8), with nuclei per unit and donor. The page averages the donors itself,
  weighted by nuclei (Brain & Cell norm. (CP10k) squares). `python bnorm.py --write` rewrites from the saved sums.
- `donors.py A` (hipamy, custom, clusters, hpa) and `donors.py B` (brain, ncx, ncxcl) → `<file>_donor.bin.gz`:
  per unit, donor and gene: nuclei, share expressing, mean raw count, mean CP10k, shares with >= 2..128 counts.
  `donsplit.py` splits each into `assets/<file>_donor0..3.bin.gz` (one per donor, under GitHub's 100 MB limit);
  the page loads them on the first click on a count bar (the by-donor bar plots).

## Finer linear means (`linfine.py`)

The linear means (counts per 10k) were stored as a byte of each gene's maximum (256 even steps), so small means
were rounded to 0 or to a few steps. `linfine.py` recomputes them exactly from the Census and stores them with a
logarithmic byte code (header `"linCode": "log4096"`: value = lmax × ((1 + 4096)^(code/255) − 1) / 4096, steps of
about 3% from 1/4096 of the maximum up). It rebuilds Siletti's supercluster and cluster labels per nucleus
(`maps`), runs one pass over the 105 dissections (`pass`, resumable), and rewrites a table only if every unit's
nuclei count matches its header (`write`). Covered: `siletti_hipamy`, `siletti_brain`, `siletti_ncx`,
`siletti_clusters`, `siletti_ncxcl`. `siletti_custom` (re-clustered marker units) and `siletti_hpa` (Protein Atlas
assignment) need their per-nucleus labels from `rc2.py` and `agg6.py`, which are not kept, so they keep the even
code. The page decodes both codes (`linT` in `loadSingleCell`).

## Other tables

- `donorn.py` → `siletti_donorn.json.gz`: each unit's nuclei per donor (from the `_bnorm` files), for the donor
  make-up in row tooltips and Diff.'s warning when the two sides come from different donors.
- `probemeta.py` → `probe_meta.tsv.gz` (Allen probes): detection in the six donors (PACall), differential
  stability between donors, and the probe re-annotation of Arnatkeviciute et al. (2019).
- `corrmni.py` adds the corrected (nonlinear) MNI coordinates of alleninf to `SampleAnnot_all.csv`.
- `genetables.py` rebuilds `hgnc_aliases.tsv.gz` and `gene_lengths.tsv.gz` from the HGNC complete set and UCSC's
  hg38 ncbiRefSeq (without `--write` it compares with the current tables: newer releases change a few hundred
  alias rows and lengths by a few kb).
