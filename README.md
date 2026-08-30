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

> Patti, F. P. (2026). BOLDprovenance: a record-level census of BOLD–INSDC
> repository overlap. Zenodo. https://doi.org/*to insert*

Please also cite the BOLD data package, which is the source of every count, and
the archives themselves if you use their data.

---

## References

- Meiklejohn, K. A., Damaso, N. & Robertson, J. M. *PLoS ONE* **14**, e0217084 (2019).
- Pentinsaari, M., Ratnasingham, S., Miller, S. E. & Hebert, P. D. N. *PLoS ONE* **15**, e0231814 (2020).
- Nakazato, T. & Jinbo, U. *Front. Ecol. Evol.* **10**, 966605 (2022).
- Weigand, H. et al. *Sci. Total Environ.* **678**, 499–524 (2019).
- Ratnasingham, S. & Hebert, P. D. N. *Mol. Ecol. Notes* **7**, 355–364 (2007).
- Sayers, E. W. et al. *Nucleic Acids Res.* **50**, D20–D26 (2022).

---

## Related tools by the same author

- [PhyloSuite](https://github.com/CyberTechSea/PhyloSuite) — phylogenetic analysis pipeline
- [PyGeoMorph](https://github.com/CyberTechSea/PyGeoMorph) — geometric morphometrics for marine invertebrates

---

## License

MIT — see [LICENSE](LICENSE).
