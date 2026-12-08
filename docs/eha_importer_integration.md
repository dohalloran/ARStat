# ARStat EHA Importer integration

The companion ARStat EHA Importer is maintained separately at:

https://elisemckean.github.io/eha-import/

It converts laboratory-oriented egg-hatch assay spreadsheets into long-form raw-count data for ARStat. ARStat v1.3.2 recognizes the importer's ready-file schema directly:

- `assay`
- `group`
- `drug`
- `dose`
- `unit`
- `replicate`
- `eggs`
- `L1`

The importer and ARStat have deliberately separate responsibilities:

1. **Importer:** locate spreadsheet blocks, identify egg/L1 count columns, preserve raw counts, record user corrections/exclusions, and export an auditable ARStat-ready CSV.
2. **ARStat:** calculate hatch/development/motility responses, fit the 4PL model, calculate midpoint and resistance summaries, perform exploratory dose-level tests, and export analysis products.

ARStat does not import the EHA Importer's parsing code. This avoids coupling statistical analysis to laboratory-specific spreadsheet heuristics and lets the importer evolve independently.

## Why v1.3.2 added fit-QC diagnostics

Comparison of ARStat with existing GraphPad Prism analyses showed that control-normalized observations can exceed 100% and that unconstrained general-purpose 4PL fits can estimate plateaus outside the biological 0-100% range. ARStat retains the observations but constrains fitted effect asymptotes to 0-1. These different model specifications can shift the fitted midpoint when a plateau is not well constrained.

ARStat v1.3.2 therefore reports descriptive fit-level diagnostics without altering the fit:

- whether IC50 lies inside the tested positive-dose range;
- whether Bottom, Top, or Hill is on a fitting bound;
- how many fitted response observations lie outside 0-1;
- the observed dose-mean response span;
- whether any positive dose samples the central 20-80% of the fitted response span;
- an `OK`, `CHECK`, or `REVIEW` status with plain-language flags.

`converged = True` describes numerical optimizer convergence only. It is not a guarantee that the biological midpoint is well constrained.
