# Changelog

## v1.3.2 — EHA-import integration and fit-QC diagnostics

- Added explicit compatibility/documentation for Elise McKean's browser-based **ARStat EHA Importer** (`https://elisemckean.github.io/eha-import/`). The importer remains a separate formatting/provenance tool; ARStat continues to perform the statistical analysis.
- Added per-fit QC fields to the IC50 table: tested positive-dose range, `IC50_within_tested_range`, Bottom/Top/Hill bound indicators, count of observed responses outside 0–1, observed mean response span, number of positive doses sampling the central 20–80% of the fitted response span, and an `OK`/`CHECK`/`REVIEW` status with plain-language flags.
- Added an explicit `REVIEW` warning when an IC50 is extrapolated outside the tested positive-dose range, Hill reaches a fitting bound, normalized observations extend outside 0–1, or the central response transition is not sampled by a positive dose.
- Strengthened normalized-input messaging: observations below 0% or above 100% remain un-clipped, but ARStat's fitted asymptotes stay bounded to 0–1; this can shift a midpoint relative to unconstrained Prism/drc fits.
- Clarified in the interface that optimizer convergence is not the same as a well-constrained biological midpoint.
- Added regression coverage for the EHA Importer output schema and the new fit-QC diagnostics. The suite now defines 48 tests (45 core + 3 Streamlit UI tests).
- **No change to the 4PL fitting equation, parameter bounds, weighting, zero-dose handling, or existing fitted values.**

## v1.3.1 — audit fixes (fitted values unchanged)

- **Sample-data provenance correction:** all three bundled `sample_data` examples are now labeled simulated/illustrative workflow demonstrations. Earlier documentation incorrectly described the bundled egg-hatch and larval-development example values as experimental; the empirical validation data remain the archived BCR experiments and published IDEA-ms motility data supplied with the manuscript supplement.
Every fitted IC50, asymptote, Hill slope, and bootstrap interval is bit-for-bit identical to v1.3.0. Analyses reported with v1.3.0 therefore reproduce exactly with this release. The changes below fix crashes, labels, and reporting.

- **Fixed normalized XY import with blank group or drug cells under pandas 2.x.** `astype(str)` turned blanks into a spurious group called `nan` or `None`, and the fallback-label warning never fired.
- **Fixed crashes on pandas 3 when a group label is missing.** Building plot labels, and the error message for a group without a zero-dose motility control, raised `TypeError: sequence item 0: expected str instance, float found`. The app now also warns before a run when strain or drug cells are blank.
- **Plot colours:** each group's points, fitted curve, and IC50 marker now share one colour. The IC50 lines were previously all drawn in the first palette colour.
- **Mann-Whitney output** now includes `n_group_1`, `n_group_2`, and `exact_min_p`, the smallest P value an exact test can return (0.10 for 3 versus 3 replicates). The app explains this limit when it applies.
- **Unsupported assay metadata:** the app warns when an `assay` column declares an assay ARStat does not support, such as a retired survival file.
- **Generated methods text** now states the parameter bounds and zero-dose handling, and describes normalized XY input as normalized replicate responses rather than raw measurements.
- **Statistical notes** in the app now flag estimates that sit on a parameter bound. When bootstrap intervals are requested, they also report the simulated coverage of those intervals.
- **Added `scripts/simulate_bootstrap_coverage.py`** and `benchmarks/bootstrap_coverage_summary.csv`. Nominal 95% bootstrap IC50 intervals had about 91–92% coverage in simulated egg hatch designs with 3–6 wells per concentration. Dose-stratified resampling was also evaluated with the same simulated data sets and rejected, because its coverage was lower (86% and 90%). The README and `docs/statistical_methods.md` now describe the intervals as approximate and document the fitting bounds, optimizer, and zero-dose handling.
- Added 6 regression tests; the suite now contains 44 tests (41 core + 3 Streamlit UI).

## v1.3.0 — validation safeguards and focused three-assay scope

- Removed the survival/mortality assay from the ARStat user interface and backend assay presets.
- Removed the illustrative survival sample dataset, survival template, simulated survival benchmark, validation outputs, and survival-specific tests.
- Updated benchmark and validation scripts so they generate only egg hatch, larval development, and motility outputs.
- Updated the README, user guide, statistical methods, validation plan, comparison documentation, and citation metadata to define ARStat around three supported workflows.
- Bundled examples are workflow demonstrations; v1.3.1 corrected their provenance labeling so all three are described as simulated/illustrative. The motility example is generated from a 4PL model with IC50 = 20 and 80 nM, Hill slope 1.2, asymptotes 0.02 and 0.95, and zero-dose mean ≈ 100 units.
- Deleted the retired survival files that were still present in the repository (`sample_data/survival_example.csv`, `templates/survival_template.csv`, and the survival outputs in `benchmarks/` and `validation_outputs/`).
- Added a root `conftest.py`, so `pytest -q` works from the repository root without `PYTHONPATH=.`.


- Verified the post-debug build independently and added two follow-up safeguards.
- Raised the declared minimum Streamlit version to 1.49.0 because `st.dataframe(..., width="stretch")` is not supported by Streamlit 1.43–1.48.
- Made uploaded-file state identity content-aware (including schema), so replacing a file with corrected data under the same filename and dimensions reruns assay/layout auto-detection instead of reusing stale state.
- Normalize equivalent molar unit labels such as `uM`, `μM`, and `µM` before mixed-unit validation.
- Uploaded-file parse failures now produce a clear in-app error instead of an uncaught exception.
- Added two core regression tests for content-aware data signatures and dose-unit normalization.
- CSVs saved by Excel on Windows (Windows-1252 encoding, where `µ` is not valid UTF-8) are now read correctly instead of being rejected as unreadable; files that are not text at all get a plain-language error. Added a regression test for this encoding path.
- Locked the assay type to the selected bundled example so the Example and Assay type selectors cannot disagree.
- Added raw-assay signature detection to block raw count/activity tables from being analyzed as normalized XY replicate input.
- Added preflight checks for nonnumeric and negative doses, nonnumeric response columns, reused column roles, mixed dose units, duplicate rows, and suspicious non-integer count values.
- Added assay-metadata and raw-column mismatch guards before model fitting.
- Automatically use and lock a single dose unit declared in the data, preventing example files in nM from being mislabeled as µM.
- Fixed a duplicated concentration-column phrase in generated Methods text.
- Fixed the normalized XY Dose/X column defaulting to the first column (e.g. `Group`) when the header is capitalized, which made the bundled multi-group XY template fail on upload. Column defaults for dose, strain/group, drug, and replicate are now matched case-insensitively.
- Disabled normalized XY for any long-form upload containing a `replicate` or `well` column, not only files with recognized measurement names. Previously a motility file with a column such as `thrashes` could be run as XY, with the replicate ID (1–4) silently analyzed as the response.
- Replicate, well, and experiment-ID columns are never offered as XY response columns. XY defaults are chosen only from `RepN`/`YN`-style headers.
- Blocked XY tables in which a dose repeats within the same group/drug, which previously pooled several curves or long-form rows without warning.
- Wide `RepN` tables now open in the normalized XY layout automatically.
- Duplicate column headers are now detected. pandas silently renames a second `L1` to `L1.1`, so the earlier exact-name check never triggered.
- Count columns that are really proportions (every row totals ≤ 1) now block the run instead of only producing a warning.
- An assay column that contradicts the measurement columns now gives one explicit error, and Assay type is pre-selected from the measurement columns.
- The raw motility measurement column now defaults to the first numeric, non-ID column when no `motility`/`activity` column exists.
- Regenerated `benchmarks/` and `validation_outputs/`, which were missing all motility outputs referenced in the docs.
- Added regression tests, including Streamlit AppTest UI tests for the Example → Assay type lock and for end-to-end runs of every example. After the v1.3.0 scope change, the suite contains 38 tests when Streamlit is installed (36 core tests plus 2 UI tests).

## v1.2.1 — normalized input and column-mapping safeguards

- Retain normalized replicate values below 0% or above 100% instead of clipping them before curve fitting.
- Improved automatic percentage-versus-fraction detection so a single modest outlier does not rescale an entire fractional dataset.
- Display automatic scale detection as an informational note rather than a warning in the Streamlit interface.
- Added a warning when only one normalized replicate column is selected.
- Added conservative assay-column aliases, including an LDA suggestion of `L3` as developed and `L1` as undeveloped, while requiring user confirmation.
- Prevented the same count column from being mapped to both assay outcomes.
- Elevated decreasing inhibition/mortality fits to an error requiring review and explained why complemented responses can retain a similar IC50 midpoint.
- Clarified that fewer than four unique dose levels prevents 4PL IC50 calculation rather than merely making it unstable.
- Automatically remove entirely empty upload columns, including blank `Unnamed:` spreadsheet-export columns.
- Added seven regression tests for these safeguards; the suite now contains 23 tests.

## v1.2.0 — motility IC50 workflow restored

- Restored motility as a fully supported fourth assay workflow while retaining survival/mortality.
- Added raw continuous motility/activity input with normalization to the mean zero-dose control within each fitted group.
- Added support for pre-normalized motility values supplied as 0–100 percentages or 0–1 fractions.
- Added explicit retained-motility versus motility-inhibition response direction handling.
- Added descending relative-motility plotting while fitting the increasing motility-inhibition response.
- Added replicate-level Mann-Whitney dose comparisons for motility data.
- Added a motility template, synthetic example dataset, simulated benchmark, validation outputs, tests, and documentation.
- Updated application and citation version metadata to v1.2.0.

## v1.1.1 — focused assay scope

- Focused ARStat on egg hatch, larval development, and survival/mortality assays.
- Removed the motility workflow, sample dataset, templates, benchmarks, tests, and documentation.

## v1.1.0 — multi-group normalized replicate input

- Added optional experimental-group and drug/compound column mapping for normalized XY replicate tables.
- Experimental groups can represent strains, isolates, genetic backgrounds, populations, or treatment groups.
- ARStat fits one curve per drug-by-group combination and retains reference-group fold-resistance calculations.
- Added single-dataset and multi-group normalized replicate templates.
- Normalized input continues to require individual replicate values; precomputed summary statistics are not accepted.

## 2026-07 normalized XY replicate import

- Added CSV/XLSX import for wide XY tables containing one dose column and individual replicate response columns.
- ARStat now calculates mean, standard deviation, and n from replicate values rather than requiring imported summary statistics.
- Added a normalized XY replicate template and vendor-neutral documentation.

## v1.0.0-rc3 plot display update

- Added a traditional raw-outcome IC50 plot display option, so hatch rate, development rate, and survival can be shown as descending curves while retaining the existing inhibition/mortality-based IC50 fitting.
- Added `survival_fraction` for survival assay display while preserving mortality/affected fraction as the fitted response.
- Included plot-display mode in result staleness detection, so toggling plot style prompts users to rerun instead of showing stale figures.
- Made plot captions conditional on the selected plot display mode.

## v1.0.0-rc2 audit fixes

- Corrected the larval development unit test so developed larvae are treated as the success count and undeveloped larvae as the failure count, matching the app presets and documentation.
- Added test assertions that larval-development inhibition increases at high dose and that fitted top values exceed fitted bottom values for the standard example.
- Improved fold-resistance bootstrap confidence intervals by using 10,000 ratio draws from stored IC50 bootstrap samples.
- Added a fit message when a converged 4PL model has a fitted top below the fitted bottom, which can indicate swapped columns, incorrect assay settings, or poor data quality.

## v1.0.0-rc1

Release-candidate package for public software testing and validation.

### Added

- Three supported assay workflows: egg hatch, larval development, and survival/mortality.
- Hookworm-style synthetic example datasets using *Ancylostoma caninum* WMD/KGR and assay-appropriate drugs.
- Simulated benchmark generator with known IC50 values.
- Example-validation script.
- Fold-resistance confidence interval columns.
- Benjamini-Hochberg and Bonferroni adjusted p-values for exploratory pairwise tests.
- Statistical notes and limitations page text.
- Documentation for validation, statistical methods, and workflow comparison.

### Fixed

- Zero-dose controls now display on log-scale plots at a symbolic tick labelled `0`; tick labels are applied after setting the log axis so Matplotlib does not overwrite them.
- Download buttons no longer trigger model refitting.
- Session-state handling protects against missing stored results.
- Deprecated Streamlit dataframe width arguments replaced.
