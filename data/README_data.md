# BOLD–INSDC record-level overlap by taxonomic class

Derived tables from a census of the **BOLD Public Data Package, 30 June 2026**
([10.5883/DP-BOLD_Public.30-Jun-2026](https://doi.org/10.5883/DP-BOLD_Public.30-Jun-2026)),
23,954,047 sequence records.

Every record is partitioned into three provenance states — **imported** from
INSDC, **deposited** (native to BOLD, with a copy lodged in INSDC), or
**exclusive** to BOLD — and counts are aggregated at phylum, class and order.

Generated with **BOLDprovenance** (see Related identifiers). The source package
is not redistributed here: it has its own persistent identifier and should be
cited directly.

---

## Headline figures

Across the 95 taxonomic classes with at least 1,000 records:

| | |
| --- | ---: |
| Median share of BOLD records also held by INSDC | **79%** |
| Classes above 50% | **90 of 95** |
| Median exclusive fraction (what a BOLD query adds) | **21%** |
| Range across classes | 17% (Insecta) – 92% (Mammalia) |

---

## Provenance criterion — read before recomputing

A record counts as **imported** when its `inst` field declares INSDC origin
("Mined from GenBank, NCBI"). It counts as **deposited** when it is not imported
and carries an `insdc_acs`. Everything else is **exclusive**.

**The GB processid prefix is deliberately not used**, although BOLD mints it for
ingested records. Auditing the full snapshot showed that category to be
heterogeneous: of 374,100 such records, some are genuine imports the institution
field fails to declare — carrying NCBI GI-number sampleids and populated
accessions — while others are project codes that merely begin with those two
letters (`GB028-08`, sampleid `Google028`, held by the Centre for Biodiversity
Genomics). Including the prefix yields 3,155,717 imported records, **more** than
the 2,931,157 the package summary itself attributes to the declared runsite;
excluding it yields 2,781,652, slightly fewer.

The conservative criterion was adopted. **The shared fractions in these tables
are therefore lower bounds, not point estimates.** `audit_mined.json` contains
the full cross-tabulation with worked examples of each category.

---

## Files

| File | Content |
| --- | --- |
| `bidirectional.csv` | Three-state partition per taxon, all markers |
| `bidirectional_coi.csv` | The same, restricted to COI markers |
| `bcdm_census.csv` | Per-taxon census with COI-restricted counts and import dates |
| `audit_mined.json` | Provenance-criterion audit, with examples of each category |

### Columns in `bidirectional.csv` and `bidirectional_coi.csv`

| Column | Meaning |
| --- | --- |
| `rank`, `taxon` | Taxonomic rank (phylum, class, order) and name |
| `total_records` | Records in this taxon |
| `imported`, `imported_pct` | Ingested from INSDC |
| `deposited`, `deposited_pct` | Native to BOLD, carrying an INSDC accession |
| `exclusive_to_bold`, `exclusive_pct` | Native, no accession — what a BOLD query adds |
| `shared_with_insdc_pct` | imported + deposited: exposure to double counting |
| `top_native_institution` | Largest non-imported contributor |
| `top_native_share_of_total` | Its share of all records in the taxon |

`bidirectional_coi.csv` restricts the count to COI markers, for comparability
with published COI-based figures. Classes barcoded with other loci — plants
(rbcL, matK), fungi (ITS) — are not meaningfully represented in it.

### Additional columns in `bcdm_census.csv`

| Column | Meaning |
| --- | --- |
| `coi_records`, `coi_mined_records`, `coi_mined_pct` | Exact COI-restricted counts |
| `coi_pct_of_records` | Share of the taxon's records that are COI |
| `mined_by_gb_prefix_only` | Records attributable to the rejected prefix criterion |
| `first_import`, `last_import` | Earliest and latest minting dates among imported records |

---

## Two cautions

**Do not use the database-wide totals.** Across the whole of BOLD, 74% of
records appear exclusive to it. Insecta alone contributes 19.3 of 24 million
records and is exceptionally self-contained (17% shared), so any aggregate
statistic about BOLD is in practice a statistic about arthropod barcoding
campaigns. Use the per-class values.

**No causal explanation is supported by these tables.** An apparent predictor of
the imported fraction — the share held by the largest native contributor —
yielded ρ = −0.653 (R² = 0.42, n = 95) and was rejected on testing. Both
quantities divide by the same total, and ratios sharing a denominator correlate
even when their numerators do not. A null simulation redrawing each class's
composition at random yields a mean ρ of −0.483; re-expressing both without the
shared denominator removes the association entirely (ρ = −0.070, p = 0.50); and
alternative formulations reverse its sign. The association is not a finding, and
should not be recovered from these tables and reported as one. `null_test.py` in
the accompanying software reproduces all three tests.

---

## Citation

> Patti, F. P. (2026). BOLD–INSDC record-level overlap by taxonomic class
> (BOLD Public Data Package 30-Jun-2026) [Data set]. Zenodo.
> https://doi.org/10.5281/zenodo.22181406
>
> **Software:** Patti, F. P. (2026). BOLDprovenance (v1.0.1). Zenodo.
> https://doi.org/10.5281/zenodo.22178810
>
> **Source data:** Barcode of Life Data System. BOLD Public Data Package
> 30-Jun-2026. https://doi.org/10.5883/DP-BOLD_Public.30-Jun-2026

Cite this dataset when using the tables as published. Cite the software as well
if you recompute the figures, and the source data package in either case: it is
where every count originates.

## License

CC BY 4.0

---

## Verification outputs (v2.0.0)

Produced by the `verification/` module, which queries INSDC directly rather
than inferring overlap from BOLD's metadata.

### `frame_counts.json`

Stratum sizes in the full data package, keyed `"class|state|accession_category"`.
These are the weights: the sample deliberately over-represents the small
strata, so every published estimate is reweighted by this file. Regenerate it
with one pass over the data package if the snapshot changes.

### `lca_by_class.csv`

What a pooled BOLD + INSDC reference library returns per taxonomic class, under
the lowest common ancestor rule.

| Column | Meaning |
| --- | --- |
| `n_eligible` | Specimens whose two sequences match and which BOLD identifies to species |
| `n_degraded`, `pct_degraded` | Those returning below species level from the pooled library |
| `to_genus`, `to_family`, `to_order`, `to_class` | The rank each degradation falls to |

Classes with fewer than 100 eligible records are omitted. The percentages here
are **unweighted sample proportions within each class**, which is what a
per-class figure needs; the database-wide estimates are in `lca_summary.json`
and are weighted.

### `lca_summary.json`

The design-based estimates, with standard errors and the raw counts behind
each. `figure_lca.py` draws from this file rather than recomputing, so the
figure cannot disagree with the analysis that produced it.

## Record-level files behind the verification

These are the inputs the estimates are computed from, deposited so that every
figure in the analysis can be recomputed without re-querying NCBI.

| File | Content |
| --- | --- |
| `sample.csv` | The stratified sample drawn from the data package: one row per sampled record, with its stratum, provenance state and accession category |
| `verified.jsonl` | One JSON object per sampled accession: what NCBI returned (organism, taxid, accession version, creation and update dates, status) and the outcome of the sequence comparison |
| `lineage.csv` | BOLD's own lineage for each sampled accession, used to place the INSDC label |
| `ncbi_lineage.csv` | NCBI's taxonomic lineage for every taxid returned by the verification: the other half of the lowest common ancestor |
| `lca_by_class.csv` | Per class: eligible records, degradations, the raw proportion and the design-weighted estimate with its 95% interval |
| `lca_summary.json` | The design-based estimates, standard errors and raw counts behind the headline figures |
| `frame_counts.json` | Stratum sizes in the full data package: the weights |

`verified.jsonl` is the file named `verified2.jsonl` in the working tree, the
run after the orientation fix; it is the one every published figure uses.

## Caution

The unit of analysis is the record, not the specimen. The 26,542 eligible
records belong to 26,338 distinct BOLD process identifiers, because one
specimen can be sequenced at more than one marker.

Small strata are over-sampled by design. A raw percentage over the pooled
sample is an artefact of that design, not a population estimate: the raw
sequence-disagreement rate is 10.6% and the weighted estimate 2.79%. Quote the
weighted figures.
