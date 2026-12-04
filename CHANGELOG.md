# Changelog

## v2.0.0 — December 2026

The census of v1 inferred BOLD–INSDC overlap from BOLD's own metadata. A
reviewer objected, correctly, that this measures what one archive says about
the relationship rather than the relationship. This release adds the
verification, and the consequence.

### Added

- `verification/` — a second module that queries INSDC directly.
  - `sample_accessions.py` draws a stratified sample from the data package.
  - `verify_insdc.py` resolves each accession at INSDC and compares organism,
    accession version, dates and sequence.
  - `recheck_sequences.py` repairs an existing run without re-querying all of it.
  - `report_insdc.py` describes the sample.
  - `estimate_weighted.py` reweights the sample to the frame.
  - `lca_assignment.py` computes what a pooled reference library returns under
    the lowest common ancestor rule.
  - `figure_lca.py` draws the figure from those outputs.
- `verification/build_lineage.py` — extracts BOLD's whole taxonomic ladder
  (phylum to subspecies, plus `identification_rank` and `taxid`) from the data
  package for the sampled records. The first pass carried four ranks and an
  empty genus column, so an INSDC label at subfamily or tribe had nothing to
  match against and was counted as unplaced. The reconciliation now matches
  against BOLD's own ladder, with the suffix rules as a fallback only, and
  reads how far BOLD identified a record from `identification_rank` instead of
  inferring it. Degradations to subfamily and phylum appear as a result, and
  the headline estimate rises from 15.18% to 15.49% on the broader rule.
- `verification/ncbi_lineage.py` — fetches NCBI's lineage for every taxid the
  verification returned, and `lca_assignment.py --ncbi` computes the ancestor
  from the two lineages instead of matching the INSDC label against BOLD's
  ladder. Matching on names alone is not a lowest common ancestor: two labels
  can disagree at every rank BOLD records and still share a family. The
  earlier route left 5.36% of records unplaced; with both lineages that falls
  to 0.02%, and the estimate rises from 15.07% to 18.37% on the identical-pair
  subset. Species names are compared on the binomial, because BOLD sometimes
  carries a trinomial where NCBI normalises the species rank.
- Per-class intervals are built on the logit scale: a symmetric interval put
  the lower limit of a class estimated at 1.4% below zero.
- `lca_by_class.csv` now carries `pct_weighted`, `ci_low` and `ci_high` beside the raw
  proportion: sampling fractions differ by stratum, so a raw within-class
  proportion is biased by the over-sampled strata. Figure 1b draws the weighted
  estimate with its interval.
- `data/frame_counts.json`, `data/lca_by_class.csv`, `data/lca_summary.json`
- `docs/fig_lca.png`
- `tests/test_verification.py` — tests for the verification module, no network required.

### Findings

- 99.95% (± 0.03) of BOLD's INSDC accessions resolve. The v1 census stands.
- `insdc_acs` holds five kinds of entry, not one: 147,468 records carry an
  accession marked `-SUPPRESSED`, which NCBI's own status field confirms in
  every sampled case.
- 18.37% (± 0.99) of overlapping records that BOLD identifies to species
  return below species level from a pooled library. That is the estimate over
  the 18,960 pairs whose sequences are identical, where a bit-score tie is
  exact and the mechanism applies without qualification; 15.49% (± 0.95) over
  the broader rule that also admits containment, and 13.13% (± 0.98) after
  excluding every flagged record. The unit of analysis is the record: the
  26,542 eligible records belong to 26,338 BOLD process identifiers.
- Per class, the affected share has a median of 5.0% and runs from 0% to 84.3%
  across the 89 classes with at least 100 eligible records.
- 0.25% (± 0.08) of INSDC records have been revised past their first version.
  A negative result, reported as one.

### Fixed

Both of these changed results silently rather than failing, which is why each
now has a regression test.

- **Sequence comparison ignored strand orientation.** A barcode held on the
  opposite strand was reported as a difference. Re-checking the affected
  records reclassified 1,448 of 5,748, of which 1,054 were reverse-complement
  matches. `tests/test_verification.py::test_reverse_complement_is_not_a_difference`
- **Sample membership was one overwritable field.** Because a processid recurs
  across markers, two different stratified rows could collide on the key and
  the second marked the first as belonging to both arms, inventing uniform
  members never drawn. The first run reported 5,770 uniform members for
  `--uniform 5000`, which is how it was caught. The arms are now independent
  sets drawing from separate random streams, with the invariant asserted at
  write time.
  `tests/test_verification.py::test_uniform_arm_never_exceeds_its_requested_size`

### Changed

- `requests` removed from `requirements.txt`: no script imports it. The
  verification module uses the standard library for HTTP.

### Note on estimates

Small strata are over-sampled by design, so an unweighted percentage over the
pooled sample is an artefact of that design and not a population estimate. Use
`estimate_weighted.py` or `lca_assignment.py` for any figure that leaves this
repository; `report_insdc.py` describes the sample only. The difference is not
small: the raw sequence-disagreement rate is 10.6% and the weighted estimate
2.79%.

## v1.0.1 — August 2026

Metadata corrections.

## v1.0.0 — August 2026

Initial release: provenance census over a BOLD public data package, the audit
adjudicating the provenance criterion, and the null simulation.
