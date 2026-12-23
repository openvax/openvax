# Shared Tumor Purity Evidence Record (`openvax2.purity_evidence.v1`)

This specification defines a specimen- and aliquot-level JSON interchange contract for tumor purity estimates produced by DNA callers (e.g. PURPLE, FACETS, PureCN, Sequenza), bulk/single-cell RNA expression estimators (e.g. [Trufflepig](https://github.com/pirl-unc/trufflepig), `pirl-unc/trufflepig#209`), and pathology review, and consumed by downstream tools such as [Vaxrank](https://github.com/openvax/vaxrank)'s direct DNA CCF estimator (`openvax/vaxrank#991`).

Estimation algorithms stay in their producer packages. This repository hosts the versioned JSON schema and example records below, while the stdlib-only Python validators, conflict surfacing, selection policy, and CLI live in [`magnetar/purity.py`](https://github.com/openvax/magnetar/blob/main/magnetar/purity.py) (see [Magnetar's purity and clonality guide](https://github.com/openvax/magnetar/blob/main/docs/clonality.md)).

## Core invariants

1. **Preserve specimen and aliquot/fraction identity.** Every estimate records `specimen_id`, optional `aliquot_id`, enrichment `fraction` (e.g. `unsorted_bulk` vs. `epcam_flow_sorted_tumor`), `collection_timepoint`, `anatomic_region`, `patient_id`, and `preservation`. Differently enriched aliquots from the same specimen are never conflated or averaged.
2. **Separate biological quantities and units.**
   - `dna_tumor_cell_fraction` (`modality="dna"`, `units="fraction_of_cells"`)
   - `rna_tumor_content_estimate` (`modality="rna"`, `units="fraction_of_rna_reference_calibrated"` or `"fraction_of_transcriptome"`)
   - `rna_malignant_cell_fraction` (`modality="rna"`, `units="fraction_of_barcoded_cells"`)
   - `pathology_tumor_cellularity` (`modality="pathology"`, `units="fraction_of_nuclei"`)
   Validators reject modality/quantity mismatches (e.g. tagging an RNA estimate as `dna_tumor_cell_fraction`).
3. **Never mistake a model range for a calibrated confidence interval.** `uncertainty` carries explicit `status`, `interval_type`, `confidence_level`, and `is_calibrated_ci`. Non-calibrated interval types (`model_range`, `method_spread`, `expert_range`, `uncalibrated_heuristic`) are forbidden from setting `is_calibrated_ci=true`.
4. **Never coerce missing estimates to `0.0`.** Unavailable estimates use `point_estimate: null` with `uncertainty.status: "unavailable"` (or `"not_applicable"`).
5. **Never silently average across assays or discordant callers.** Conflicts (`within_aliquot_dna_discordance`, `cross_aliquot_enrichment_difference`, `cross_assay_discordance`, `ambiguous_aliquot_mapping`) are explicitly surfaced and preserved.

## Consumer selection policy for DNA CCF (`select_purity_for_dna_ccf`)

1. **Matched DNA aliquot first:** Filter usable (`0 < point_estimate <= 1`, `qc.status != "fail"`) DNA estimates matching the requested `target_aliquot_id` / `target_fraction` / `target_timepoint` / `target_region`.
   - If multiple distinct aliquots/fractions match (e.g. unsorted bulk and flow-sorted tumor aliquots when `target_aliquot_id` was omitted), return `status="ambiguous"` with `ambiguous_aliquot_mapping`.
   - If multiple DNA callers on the same aliquot disagree by `>= discordance_threshold` (default `0.15`), return `status="ambiguous"` under `conflict_policy="fail_ambiguous"` (or pick by `preferred_dna_methods` under `conflict_policy="precedence"` while preserving the conflict).
   - If a DNA estimate exists only on a *different* aliquot, refuse to borrow it unless `allow_unmatched_dna_aliquot=True`.
2. **Explicit RNA-proxy fallback only:** When no usable matched DNA estimate exists and an RNA estimate is present:
   - Default (`allow_rna_proxy=False`): return `status="rna_proxy_requires_opt_in"` and refuse silent substitution.
   - Explicit opt-in (`allow_rna_proxy=True`): return `status="rna_proxy_fallback"`, preserve the RNA quantity, units, QC caveats, and `rna_proxy_requested_reason`, set `vaxrank_purity_modality="rna_proxy"` and `vaxrank_allow_rna_purity_proxy=True`, and attach **`ccf_sensitivity`** evaluating nuclear CCF across `(lower_purity, point_purity, upper_purity)` (using the estimate's interval when available, or a conservative `±0.15` fallback band matching `vaxrank.clonality.estimate_direct_dna_ccf`).
3. **Vaxrank direct-CCF handoff:** Call `selection.to_vaxrank_direct_ccf_kwargs()` to obtain the exact keyword arguments for `vaxrank.clonality.estimate_direct_dna_ccf(...)` (`tumor_purity`, `purity_ci`, `purity_modality`, `purity_source`, `allow_rna_purity_proxy`, `specimen_id`, `aliquot_id`).

## Producer & consumer integration

- **Trufflepig (`pirl-unc/trufflepig#209`):** Pass `trufflepig.estimate_tumor_purity(...)` output dicts into `purity_estimate_from_trufflepig_result(...)` (or emit the matching JSON directly from Trufflepig) to preserve `overall_estimate`, `overall_lower`/`overall_upper`, `reference_cancer_type`, `reference_expression_source`, component breakdown, integration/fallback path, and lineage/reference gating caveats.
- **Hartwig PURPLE:** Pass `*.purple.purity.tsv` into `purity_estimate_from_purple_tsv(...)` (automatically discovered by `magnetar assemble`).
- **Vaxrank (`openvax/vaxrank#991`):** Load a `purity_evidence.v1` JSON record, resolve via `select_purity_for_dna_ccf(...)`, and pass `result.to_vaxrank_direct_ccf_kwargs()` into `estimate_direct_dna_ccf(...)`.

## Schema and versioned examples

- JSON Schema: [purity_evidence.v1.schema.json](schemas/purity_evidence.v1.schema.json)
- Versioned examples (`docs/examples/purity_evidence/`):
  - [matched_dna.v1.json](examples/purity_evidence/matched_dna.v1.json) — Matched DNA WGS PURPLE estimate (`model_range`, `is_calibrated_ci: false`)
  - [rna_only.v1.json](examples/purity_evidence/rna_only.v1.json) — RNA-only Trufflepig estimate with FFPE caveats and CCF sensitivity on explicit proxy fallback
  - [conflicting_assays.v1.json](examples/purity_evidence/conflicting_assays.v1.json) — Matched DNA WGS (0.72), H&E pathology (0.55), and bulk RNA (0.41) with surfaced cross-assay conflict
  - [missing_estimates.v1.json](examples/purity_evidence/missing_estimates.v1.json) — Unavailable DNA and RNA estimates (`point_estimate: null`, `status: "unavailable"`)
  - [enriched_aliquots.v1.json](examples/purity_evidence/enriched_aliquots.v1.json) — Single specimen with unsorted bulk (0.34) and EpCAM+ flow-sorted (0.86) DNA aliquots

## CLI usage

Run through [`magnetar`](https://github.com/openvax/magnetar) directly (or via `openvax ngs purity ...`):

```bash
# Validate and inspect a purity evidence record
magnetar purity inspect docs/examples/purity_evidence/conflicting_assays.v1.json

# Select a matched DNA aliquot from differently enriched aliquots
magnetar purity select docs/examples/purity_evidence/enriched_aliquots.v1.json \
  --aliquot-id ALQ-EPCAM-SORTED-05 --json

# Explicit RNA-proxy fallback with CCF sensitivity across the input interval
magnetar purity select docs/examples/purity_evidence/rna_only.v1.json \
  --allow-rna-proxy --rna-proxy-reason "No matched DNA copy-number profile available" \
  --vaf 0.22 --vaf 0.35 --json
```
