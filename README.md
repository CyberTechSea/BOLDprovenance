# BOLDprovenance

**How much of BOLD is also in INSDC?** A record-level census of overlap between
the two principal DNA barcode repositories, computed from a citable snapshot.

For the median taxonomic class, **79% of the records BOLD holds are also held by
INSDC**. Ninety of the 95 classes with at least 1,000 records exceed 50%. The
median gain from querying BOLD in addition to INSDC — the exclusive fraction —
is **21%**.

---

## Why this exists

Reference libraries of DNA barcodes are assembled by querying BOLD, then
querying GenBank, and pooling the results, on the assumption that the two
archives return partly different things. Content moves between them in both
directions, and for most taxa the assumption does not hold. These tools measure
by how much, for any taxon, from a snapshot anyone can download.

The overlap itself is not a new observation — see Pentinsaari et al. (2020) and
Nakazato & Jinbo (2022) in the references below. What was missing is the figure a
compiler needs: not how much of an archive came from elsewhere, but how much of
what you are about to download you already have.

---

## Quick start

```bash
pip install pyarrow pandas scipy matplotlib

# 1. download a BOLD data package (Parquet distribution) from
#    https://boldsystems.org/data/data-packages  — use a HISTORICAL package,
#    which carries a stable DOI; the weekly ones are not archived.

# 2. census: provenance per taxon, three ranks
python bcdm_census.py --package BOLD_Public.30-Jun-2026.parquet \
    --out bcdm_census.csv

# 3. three-state partition: imported / deposited / exclusive
python bidirectional.py --package BOLD_Public.30-Jun-2026.parquet \
    --out bidirectional.csv
python bidirectional.py --package BOLD_Public.30-Jun-2026.parquet \
    --out bidirectional_coi.csv --coi-only

# 4. audit the provenance criterion (see "How provenance is determined")
python audit_mined.py --package BOLD_Public.30-Jun-2026.parquet

# 5. figure
python figure1.py
```

The package is read columnar: only the eight columns needed are touched, and the
sequence column — which holds nearly all the bytes — is never read. A 2.4 GB
package processes in minutes on a laptop.

---

## What each script does

| Script | Purpose |
| --- | --- |
| `bcdm_census.py` | Per-taxon counts at phylum, class and order: total records, imported, COI-restricted equivalents, native-contribution concentration, first and last import dates |
| `bidirectional.py` | Partitions every record into imported / deposited / exclusive, and reports the shared fraction. `--coi-only` restricts to COI for comparability with published figures |
| `audit_mined.py` | Cross-tabulates the two candidate provenance criteria and reports, for each cell, how many records carry an INSDC accession. This is the evidence for the criterion adopted |
| `null_test.py` | Tests an apparent statistical association against the shared-denominator artefact, by null simulation, permutation, and denominator-free reformulation |
| `figure1.py` | Renders the overlap figure |

`docs/workflow_en.pdf` explains the pipeline for a non-specialist reader: the
three provenance states, the five stages, what the operator supplies and what
the analysis deliberately does not do. `docs/make_workflow_en.py` regenerates it.

---

## The verification module

The census above infers overlap from BOLD's own metadata, which measures what
one archive says about the relationship rather than the relationship. The
scripts in `verification/` go and check, against INSDC itself, and then measure
what the overlap costs a pipeline that queries a pooled library.

| Script | Purpose |
| --- | --- |
| `sample_accessions.py` | Draws a stratified sample of records carrying an INSDC accession, in one streaming pass, with a fixed seed. Also classifies what the `insdc_acs` field actually contains |
| `verify_insdc.py` | Resolves each accession at INSDC through E-utilities and compares organism, accession version, dates and sequence. Resumable; `--selftest` exercises every parser without a network |
| `recheck_sequences.py` | Re-evaluates only the records a previous run called different, without re-querying the rest |
| `report_insdc.py` | Describes the **sample**. Not population estimates — see the caution below |
| `estimate_weighted.py` | Design-based estimates for the whole frame, with standard errors |
| `build_lineage.py` | Reads BOLD's whole taxonomic ladder for the sampled records out of the data package: phylum to subspecies, plus `identification_rank` and `taxid` |
| `ncbi_lineage.py` | Fetches NCBI's lineage for every taxid the verification returned, resolving merged identifiers so that each record joins. Resumable; `--selftest` exercises the parser without a network |
| `lca_assignment.py` | What a pooled library returns under the lowest common ancestor rule (Huson et al. 2007), computed from the two lineages, per class and overall |
| `figure_lca.py` | Draws the figure from `lca_assignment.py`'s outputs, so the figure cannot disagree with the numbers |

### Running it

```bash
cd verification

# 0. check the parsers (1 second, no network)
python3 verify_insdc.py --selftest
python3 ncbi_lineage.py x --selftest
python3 lca_assignment.py --selftest

# 1. draw the sample (~1 minute over the data package)
python3 sample_accessions.py ../BOLD_Public.30-Jun-2026.parquet \
    --uniform 5000 --per-cell 150 --out sample.csv

# 2. query INSDC. Smoke-test first: it confirms the API key and the network
#    path before committing to the full run, which takes about half an hour
python3 verify_insdc.py sample.csv --limit 200 --out smoke.jsonl
python3 verify_insdc.py sample.csv --out verified.jsonl

# 3. repair the sequence comparison of an older run, if needed
python3 recheck_sequences.py verified.jsonl sample.csv --out verified2.jsonl

# 4. both taxonomic lineages. BOLD's comes out of the data package; NCBI's
#    is one request per 200 taxids, a couple of minutes
python3 build_lineage.py sample.csv ../BOLD_Public.30-Jun-2026.parquet \
    -o lineage.csv
python3 ncbi_lineage.py verified2.jsonl -o ncbi_lineage.csv

# 5. estimates and the lowest-common-ancestor result
python3 estimate_weighted.py verified2.jsonl ../data/frame_counts.json
python3 lca_assignment.py verified2.jsonl lineage.csv \
    ../data/frame_counts.json --ncbi ncbi_lineage.csv \
    --out-class ../data/lca_by_class.csv --out-summary ../data/lca_summary.json
python3 figure_lca.py ../data/lca_summary.json ../data/lca_by_class.csv \
    --out ../docs/fig_lca.png

# Steps 1 to 4 need the data package and a network. From the deposited data
# alone, step 5 reproduces every number in the paper on its own.
```

An NCBI API key in `api_NCBI_Key.txt` raises the rate limit from 3 to 10
requests a second; without one the scripts throttle themselves accordingly. The
key is never written to the output.

### A caution about which numbers to quote

The small strata are **over-sampled on purpose**, so that each can be estimated
in its own right. An unweighted percentage over the pooled sample is therefore
an artefact of the design, not a population estimate. `report_insdc.py`
describes the sample and is for inspection; `estimate_weighted.py` and
`lca_assignment.py` reweight each stratum by its known size in the data package
and are what any published figure should come from. The difference is not
small: the raw sequence-disagreement rate on this data is 10.6% and the
weighted estimate 2.79%.

### What it found

| | Estimate |
| --- | ---: |
| Accessions that resolve at INSDC | 99.95% (± 0.03) |
| Identical species name, where both archives have one | 77.90% (± 1.00) |
| INSDC record revised past version .1 | 0.25% (± 0.08) |
| Sequences genuinely differing | 2.79% (± 0.27) |
| **Records returning below species level from a pooled library** | **18.37% (± 0.94)** |
| the same, excluding every record BOLD flags as withdrawn | 12.81% (± 0.97) |
| the same, restricted to identical sequences | 14.73% (± 0.98) |

The last row is the strict form of the claim. Pipelines that rank by bit score
fall back to a lowest common ancestor only on ties, and two copies carrying the
same sequence tie exactly: same bit score, same percent identity, same alignment
length. Where BOLD's barcode merely sits inside a longer INSDC record the
alignment length differs and the tie is not exact, so that subset is estimated
apart. It makes almost no difference, which is the useful part.

`CHANGELOG.md` records two bugs found after the first full run, both of which
changed results silently rather than failing, and both of which now have
regression tests.

---

## How provenance is determined

A record counts as **imported** when its `inst` field declares INSDC origin
("Mined from GenBank, NCBI"). A record counts as **deposited** when it is not
imported and carries an `insdc_acs`. Everything else is **exclusive**.

**The GB processid prefix is deliberately not used**, although BOLD mints it for
ingested records. Auditing the full snapshot showed that cell to be
heterogeneous: 374,100 records, of which some are genuine imports the institution
field fails to declare — carrying NCBI GI-number sampleids and populated
accessions — while others are project codes that merely begin with those two
letters (`GB028-08`, sampleid `Google028`, held by the Centre for Biodiversity
Genomics). Including the prefix yields 3,155,717 imported records, more than the
2,931,157 the package summary itself attributes to the declared runsite;
excluding it yields 2,781,652, slightly fewer. The conservative criterion was
adopted, and the shared fractions reported are therefore **lower bounds**.

Run `audit_mined.py` to reproduce the cross-tabulation; `data/audit_mined.json`
contains the full output including worked examples of each cell.

---

## Data files

| File | Content |
| --- | --- |
| `data/bidirectional.csv` | Three-state partition per taxon, all markers |
| `data/bidirectional_coi.csv` | The same, restricted to COI |
| `data/bcdm_census.csv` | Per-taxon census with COI-restricted counts and import dates |
| `data/audit_mined.json` | Provenance-criterion audit, with examples |
| `data/frame_counts.json` | Stratum sizes in the full package, used to reweight the sample |
| `data/lca_by_class.csv` | Per-class degradation under a pooled library, and the rank each falls to |
| `data/lca_summary.json` | The weighted estimates the figure is drawn from |

Key columns in `bidirectional.csv`:

| Column | Meaning |
| --- | --- |
| `imported_pct` | Ingested from INSDC |
| `deposited_pct` | Native to BOLD, carrying an INSDC accession |
| `exclusive_pct` | Native, no accession — what a BOLD query adds |
| `shared_with_insdc_pct` | imported + deposited: exposure to double counting |
| `top_native_share_of_total` | Share held by the largest non-imported contributor |

The source package is **not** redistributed here. It has its own stable DOI and
republishing it would only confuse provenance; cite it directly.

---

## Two cautions for anyone using these numbers

**Do not use the database-wide totals.** Across the whole of BOLD, 74% of records
appear exclusive to it. Insecta alone contributes 19.3 of 24 million records and
is exceptionally self-contained (17% shared), so any aggregate statistic about
BOLD is in practice a statistic about arthropod barcoding campaigns. Use the
per-class values.

**No mechanism is claimed, and one was tested and rejected.** An earlier version
of this work modelled the imported fraction against the share held by the largest
native contributor and obtained ρ = −0.653, R² = 0.42 over 95 classes. Both
quantities divide by the same total, and ratios sharing a denominator correlate
even when their numerators do not (Pearson, 1897). Null simulation — redrawing
each class's composition at random while preserving its record count — yields a
mean ρ of −0.483; re-expressing both without the shared denominator removes the
association entirely (ρ = −0.070, p = 0.50); alternative formulations reverse its
sign. The association is not reported as a finding. `null_test.py` reproduces all
three tests and is offered for reuse: compositional data of this kind are common
in biodiversity informatics, and the trap is easy to fall into.

---

## Reproducing the published figures

Every number in the accompanying Comment derives from the BOLD Public Data
Package of 30 June 2026 (DOI: doi.org/10.5883/DP-BOLD_Public.30-Jun-2026) via the scripts above, with default
parameters. The CSV files in `data/` are the outputs of exactly those commands
and are provided so that the figures can be checked without downloading 2.4 GB.

---

## Citation

> Patti, F. P. (2026). BOLDprovenance: census and independent verification of
> BOLD–INSDC overlap. Zenodo. https://doi.org/10.5281/zenodo.22178810

That is the concept DOI and always resolves to the current version. To cite the
exact version your numbers came from, use the version DOI shown on that record.

Please also cite the BOLD data package, which is the source of every count, and
the archives themselves if you use their data.

---

## References

- Meiklejohn, K. A., Damaso, N. & Robertson, J. M. *PLoS ONE* **14**, e0217084 (2019).
- Pentinsaari, M., Ratnasingham, S., Miller, S. E. & Hebert, P. D. N. *PLoS ONE* **15**, e0231814 (2020).
- Nakazato, T. & Jinbo, U. *Front. Ecol. Evol.* **10**, 966605 (2022).
- Weigand, H. et al. *Sci. Total Environ.* **678**, 499–524 (2019).
- Ratnasingham, S. & Hebert, P. D. N. *Mol. Ecol. Notes* **7**, 355–364 (2007).
- Arita, M., Karsch-Mizrachi, I. & Cochrane, G. *Nucleic Acids Res.* **49**, D121–D124 (2021).
- Huson, D. H., Auch, A. F., Qi, J. & Schuster, S. C. *Genome Res.* **17**, 377–386 (2007).

---

## Related tools by the same author

- [PhyloSuite](https://github.com/CyberTechSea/PhyloSuite) — phylogenetic analysis pipeline
- [PyGeoMorph](https://github.com/CyberTechSea/PyGeoMorph) — geometric morphometrics for marine invertebrates

---

## License

MIT — see [LICENSE](LICENSE).
