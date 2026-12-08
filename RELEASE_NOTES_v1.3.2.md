# ARStat v1.3.2 release notes

This release is a QC/usability update prompted by testing with real laboratory EHA spreadsheets and cross-platform 4PL comparisons.

## What changed

- Added first-class handoff messaging and documentation for Elise McKean's ARStat EHA Importer: https://elisemckean.github.io/eha-import/
- Added automatic recognition of the EHA Importer's ready-file schema.
- Added fit-level QC fields to the IC50 output table.
- Added explicit warnings for extrapolated IC50s, Hill values at a fitting bound, normalized observations outside 0-1, and unsampled central response transitions.
- Added visible Bottom/Top bound indicators and a `CHECK` status when an asymptote alone sits on a bound.
- Clarified that normalized observations outside 0-1 are retained but fitted asymptotes remain bounded to 0-1, which can explain differences from unconstrained Prism/drc fits.
- Added generated-methods wording describing the fit-QC diagnostics.
- Added regression tests for the companion-importer schema and fit-QC behavior.

## What did not change

The 4PL equation, parameter bounds, starting-value strategy, count weighting, normalized-XY weighting, bootstrap procedure, zero-dose handling, pairwise tests, and resistance-ratio calculations are unchanged from v1.3.1.

Regression comparisons against v1.3.1 confirmed identical IC50, Bottom, Top, and Hill estimates for all bundled benchmark and validation example fits.

## Test status

- 45 core tests pass in the build environment.
- 3 Streamlit AppTest UI tests remain defined and run when Streamlit is installed.
- Elise's separate `eha-import` prototype test suite also passes on its synthetic examples.
