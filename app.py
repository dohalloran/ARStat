"""ARStat web app.

Run locally:
    streamlit run app.py
"""

from __future__ import annotations

from io import BytesIO
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import streamlit as st

from arstat_core import (
    ASSAY_PRESETS,
    INFO_PREFIX,
    assay_warnings,
    calculate_count_response,
    calculate_resistance_ratios,
    count_columns_look_like_proportions,
    dataframe_signature,
    drop_entirely_empty_columns,
    detect_long_form_layout,
    detect_raw_assay_types,
    detect_declared_assays,
    detect_unrecognized_assay_labels,
    find_column,
    find_duplicate_headers,
    infer_declared_assay,
    is_id_like_column,
    is_xy_replicate_column,
    looks_like_normalized_xy,
    looks_like_eha_importer_output,
    mostly_numeric,
    normalize_dose_unit,
    read_table_bytes,
    xy_repeated_dose_rows,
    fit_dose_response,
    four_parameter_logistic,
    pairwise_continuous_tests,
    pairwise_count_tests,
    prepare_motility_response,
    prepare_normalized_xy_response,
    suggest_count_columns,
    summarize_by_dose,
)

APP_DIR = Path(__file__).parent
SAMPLE_DIR = APP_DIR / "sample_data"
TEMPLATE_DIR = APP_DIR / "templates"

st.set_page_config(
    page_title="ARStat",
    page_icon="🪱",
    layout="wide",
    initial_sidebar_state="expanded",
)

st.title("ARStat")
st.caption("Reproducible statistical analysis and visualization of anthelmintic resistance dose-response assays")

with st.expander("What ARStat does", expanded=False):
    st.markdown(
        """
        ARStat turns raw assay counts or normalized replicate responses into standardized dose-response outputs.

        The bundled sample-data folder contains simulated/illustrative examples for egg hatch, larval development, and motility; empirical validation data are provided separately with the manuscript supplement.

        - assay-specific response calculations
        - input validation and warnings
        - four-parameter logistic IC50 estimation
        - optional bootstrap confidence intervals
        - fold-resistance estimates relative to a reference strain or isolate
        - fold-resistance confidence intervals when uncertainty estimates are available
        - per-dose pairwise tests with multiple-testing-adjusted p-values
        - downloadable CSV tables, Excel workbooks, and publication-ready PNG figures

        This version supports egg hatch, larval development, and motility assays.
        """
    )


def read_example(name: str) -> pd.DataFrame:
    return pd.read_csv(SAMPLE_DIR / name)


def read_uploaded_table(uploaded) -> pd.DataFrame:
    """Read a CSV or Excel worksheet uploaded through Streamlit."""
    name = getattr(uploaded, "name", "")
    raw = uploaded.getvalue() if hasattr(uploaded, "getvalue") else uploaded.read()
    return read_table_bytes(raw, name)


def dataframe_to_excel_bytes(tables: dict[str, pd.DataFrame]) -> bytes:
    output = BytesIO()
    with pd.ExcelWriter(output, engine="openpyxl") as writer:
        for sheet_name, table in tables.items():
            safe_name = sheet_name[:31]
            table.to_excel(writer, sheet_name=safe_name, index=False)
    return output.getvalue()


def csv_download(dataframe: pd.DataFrame) -> bytes:
    return dataframe.to_csv(index=False).encode("utf-8")


def png_plot_download(fig) -> bytes:
    output = BytesIO()
    fig.savefig(output, format="png", dpi=300, bbox_inches="tight")
    return output.getvalue()


def make_dose_response_plot(
    data: pd.DataFrame,
    fit_results: dict,
    group_cols: list[str],
    dose_col: str,
    response_col: str,
    y_label: str,
    dose_unit: str = "",
    plot_mode: str = "effect",
):
    """Create a publication-style dose-response plot using matplotlib.

    Zero-dose controls cannot be placed at x=0 on a logarithmic x-axis, so ARStat
    plots them at a symbolic left-edge position labelled "0". The fitted 4PL
    curve is still fit using the true dose values.
    """
    fig, ax = plt.subplots(figsize=(8, 5.5))

    label_col = "__plot_group"
    plot_data = data.copy()
    plot_data[dose_col] = pd.to_numeric(plot_data[dose_col], errors="coerce")
    # map(str) rather than astype(str): pandas 3 keeps missing values as NaN after astype(str).
    plot_data[label_col] = plot_data[group_cols].apply(lambda col: col.map(str)).agg(" | ".join, axis=1)

    positive_all = plot_data.loc[plot_data[dose_col] > 0, dose_col].dropna().astype(float)
    if positive_all.empty:
        zero_plot_dose = 1e-6
        x_max_global = 1.0
    else:
        zero_plot_dose = float(positive_all.min()) / 10.0
        x_max_global = float(positive_all.max()) * 2.0

    plot_data["__plot_dose"] = plot_data[dose_col].where(plot_data[dose_col] > 0, zero_plot_dose)

    # One explicit color per group so each group's points, fitted curve, and IC50
    # marker always match (Matplotlib keeps separate color cycles for scatter and plot).
    palette = plt.rcParams["axes.prop_cycle"].by_key().get("color", ["C0"])
    group_labels = list(dict.fromkeys(plot_data[label_col].tolist()))
    group_colors = {label: palette[i % len(palette)] for i, label in enumerate(group_labels)}

    # Raw points. Zero-dose controls are shown at a symbolic left-edge tick.
    for group_key, group_data in plot_data.groupby(label_col, dropna=False, sort=False):
        ax.scatter(
            group_data["__plot_dose"].astype(float),
            group_data[response_col].astype(float) * 100,
            alpha=0.75,
            color=group_colors.get(group_key),
            label=f"{group_key} raw",
        )

    # Fitted 4PL curves. The model is always fit to effect response
    # (inhibition/affected response). In traditional raw-outcome mode, display the
    # complementary raw outcome so the curves decline with increasing dose.
    for result_key, result in fit_results.items():
        if not result.converged:
            continue
        group_label = " | ".join(map(str, result_key))
        sub = data.copy()
        for col, value in zip(group_cols, result_key):
            sub = sub.loc[sub[col].map(str) == str(value)]
        positive_doses = sub.loc[sub[dose_col] > 0, dose_col].dropna().astype(float)
        if positive_doses.empty:
            continue
        x_min = max(float(positive_doses.min()) / 10.0, zero_plot_dose)
        x_max = float(positive_doses.max()) * 2.0
        x_curve = np.logspace(np.log10(x_min), np.log10(x_max), 250)
        y_curve = four_parameter_logistic(
            x_curve,
            result.bottom,
            result.top,
            result.log_ic50,
            result.hill,
        )
        if plot_mode == "raw_outcome":
            y_curve = 1 - y_curve
        color = group_colors.get(group_label)
        ax.plot(x_curve, y_curve * 100, color=color, label=f"{group_label} 4PL fit")
        ax.axvline(result.ic50, color=color, linestyle="--", alpha=0.35)

    # Show a true zero-dose label despite using a log-scaled axis.
    positive_ticks = sorted(pd.unique(positive_all))
    if len(positive_ticks) > 8:
        keep_idx = np.linspace(0, len(positive_ticks) - 1, 8).round().astype(int)
        positive_ticks = [positive_ticks[i] for i in sorted(set(keep_idx))]
    xticks = [zero_plot_dose] + [float(v) for v in positive_ticks]
    xticklabels = ["0"] + [f"{float(v):g}" for v in positive_ticks]
    # Set the log scale before custom ticks; otherwise Matplotlib
    # can reset the ticker/formatter and overwrite the symbolic "0" label.
    ax.set_xscale("log")
    ax.set_xlim(zero_plot_dose / 1.8, x_max_global)
    ax.set_xticks(xticks)
    ax.set_xticklabels(xticklabels)
    unit_text = f" ({dose_unit})" if dose_unit else ""
    ax.set_xlabel(f"Drug concentration{unit_text}; zero-dose controls shown at symbolic left tick")
    ax.set_ylabel(y_label)
    plotted_y = pd.to_numeric(plot_data[response_col], errors="coerce").dropna().to_numpy(dtype=float) * 100
    if plotted_y.size:
        lower = min(0.0, float(np.nanmin(plotted_y)))
        upper = max(100.0, float(np.nanmax(plotted_y)))
        padding = max(5.0, 0.05 * max(upper - lower, 1.0))
        ax.set_ylim(lower - padding if lower < 0 else 0, upper + padding)
    else:
        ax.set_ylim(0, 105)
    if plot_mode == "raw_outcome":
        ax.set_title("Traditional IC50 curve: raw outcome declines with dose")
    else:
        ax.set_title("Dose-response curve: inhibition / affected response")
    ax.legend(fontsize=8, loc="best")
    fig.tight_layout()
    return fig


def raw_plot_settings(assay_name: str) -> tuple[str, str]:
    """Return the column and y-axis label for traditional raw-outcome IC50 plots."""
    if assay_name == "Egg hatch":
        return "hatch_fraction", "Hatch rate (%)"
    if assay_name == "Larval development":
        return "development_fraction", "Development rate (%)"
    if assay_name == "Motility":
        return "motility_fraction", "Relative motility (%)"
    return "response_fraction", "Response (%)"


def make_method_text(
    assay_name: str,
    dose_col: str,
    group_cols: list[str],
    response_label: str,
    n_boot: int,
    dose_unit: str = "",
    continuous_response: bool = False,
    normalized_input: bool = False,
) -> str:
    bootstrap_sentence = (
        f"Bootstrap 95% percentile confidence intervals for IC50 were estimated from {n_boot} resamples of the replicate observations within each fitted curve. "
        "When available, fold-resistance confidence intervals were estimated from stored bootstrap IC50 samples; otherwise, approximate log-scale confidence intervals were calculated from IC50 confidence limits. "
        if n_boot > 0
        else "Bootstrap confidence intervals were not requested, so fold-resistance confidence intervals may be unavailable. "
    )
    unit_sentence = f" Doses were interpreted in {dose_unit}." if dose_unit else ""
    test_sentence = (
        "Dose-level pairwise tests were reported as exploratory Mann-Whitney U tests with Benjamini-Hochberg and Bonferroni adjusted p-values."
        if continuous_response
        else "Dose-level pairwise tests were reported as exploratory Fisher exact tests with Benjamini-Hochberg and Bonferroni adjusted p-values. Fisher exact tests pooled counts across replicate wells at each dose and therefore do not model replicate-to-replicate overdispersion."
    )
    input_description = "normalized replicate responses" if normalized_input else "raw measurements"
    return (
        f"Dose-response data were analyzed using ARStat. For the {assay_name.lower()} assay, "
        f"{input_description} were converted to {response_label.lower()} and modeled as a function of "
        f"the concentration column '{dose_col}'."
        f"{unit_sentence} Curves were fit separately for each combination of "
        f"{', '.join(group_cols)} using a four-parameter logistic model. IC50 values were estimated "
        "as the midpoint between the fitted lower and upper asymptotes of the model; therefore, IC50 is relative to the fitted response range and is not necessarily the dose giving 50% absolute response when the fitted top or bottom differs from 100% or 0%. "
        "The asymptotes were constrained to 0-1 and the Hill slope to 0.05-10, and zero-dose observations were evaluated at one-tenth of the lowest positive dose because log10(0) is undefined. "
        "Fit-level QC diagnostics identified midpoints outside the tested positive-dose range, parameters on fitting bounds, normalized observations outside 0-1, and dose series that did not sample the central 20-80% of the fitted response span; these diagnostics were treated as review flags rather than automatic fit exclusions. "
        f"{bootstrap_sentence}"
        "Fold resistance was calculated by dividing each IC50 estimate by the IC50 of the user-selected susceptible/reference group. "
        f"{test_sentence}"
    )

sample_options = {
    "Egg hatch example": "egg_hatch_example.csv",
    "Larval development example": "larval_development_example.csv",
    "Motility example": "motility_example.csv",
}

# Provenance shown when an example is loaded. All bundled examples are
# simulated/illustrative workflow demonstrations, not empirical validation data.
SAMPLE_PROVENANCE = {
    "Egg hatch example": "This bundled file contains simulated/illustrative egg-hatch count data; it is not an experimental validation dataset.",
    "Larval development example": "This bundled file contains simulated/illustrative larval-development count data; it is not an experimental validation dataset.",
    "Motility example": (
        "This bundled file contains simulated motility data generated from a known four-parameter logistic model "
        "(it demonstrates the raw-activity workflow and is not an experimental measurement)."
    ),
}

example_presets = {
    "Egg hatch example": {"assay": "Egg hatch", "reference": "WMD"},
    "Larval development example": {"assay": "Larval development", "reference": "WMD"},
    "Motility example": {"assay": "Motility", "reference": "WMD"},
}

template_files = {
    "Egg hatch template": "egg_hatch_template.csv",
    "Larval development template": "larval_development_template.csv",
    "Motility template": "motility_template.csv",
    "Normalized XY single-dataset template": "normalized_xy_replicates_template.csv",
    "Normalized XY multi-group template": "normalized_xy_multigroup_template.csv",
}


def choose_reference(values, preferred=None):
    """Pick a sensible reference group from the current dataset."""
    clean = [str(v) for v in values if pd.notna(v)]
    if preferred and str(preferred) in clean:
        return str(preferred)
    priority = ["WMD", "Susceptible", "susceptible", "Control", "control", "WT", "Wildtype", "N2"]
    for candidate in priority:
        if candidate in clean:
            return candidate
    return clean[0] if clean else ""


def show_download_library(location=st.sidebar):
    """Show download buttons for available sample and template CSV files."""
    available_samples = {
        label: filename
        for label, filename in sample_options.items()
        if (SAMPLE_DIR / filename).is_file()
    }
    available_templates = {
        label: filename
        for label, filename in template_files.items()
        if (TEMPLATE_DIR / filename).is_file()
    }

    if not available_samples and not available_templates:
        location.caption("No downloadable sample files are currently available.")
        return

    if available_samples:
        location.markdown("**Sample data**")
        location.caption(
            "All three bundled examples are simulated/illustrative workflow demonstrations, not empirical validation datasets."
        )
        for label, filename in available_samples.items():
            location.download_button(
                label=f"Download {label.lower()}",
                data=(SAMPLE_DIR / filename).read_bytes(),
                file_name=filename,
                mime="text/csv",
                key=f"sample-download-{filename}",
            )

    if available_templates:
        location.markdown("**Blank templates**")
        for label, filename in available_templates.items():
            location.download_button(
                label=f"Download {label.lower()}",
                data=(TEMPLATE_DIR / filename).read_bytes(),
                file_name=filename,
                mime="text/csv",
                key=f"template-download-{filename}",
            )


st.sidebar.header("Navigation")
page = st.sidebar.radio("Page", ["Analyze data", "How to / user guide", "Why ARStat / comparison"], index=0)

if page == "Why ARStat / comparison":
    st.header("Why ARStat?")
    st.markdown(
        """
        ARStat is being built for a specific gap: parasitology labs often collect raw count data
        from egg hatch, larval development, and motility assays,
        but the analysis is commonly performed with a mixture of spreadsheets, general dose-response tools,
        and manually edited figures.

        **The problem ARStat solves**

        ARStat converts raw assay measurements into a consistent, reproducible analysis workflow:

        - assay-specific response calculations, such as hatch inhibition, development inhibition, or motility inhibition
        - automatic data checks for missing controls, too few dose levels, zero counts, and non-numeric dose entries
        - IC50 estimation with a four-parameter logistic model
        - resistance ratios relative to a selected susceptible/control isolate
        - dose-level pairwise tests
        - downloadable prepared data, IC50 tables, Excel workbooks, figures, and methods text

        **How ARStat differs from general dose-response software**

        General tools can fit curves, but they usually expect users to calculate the biological response first.
        ARStat starts from raw parasitology assay counts or scores and applies assay-specific rules before fitting curves.

        | Tool type | Strength | Limitation that ARStat addresses |
        |---|---|---|
        | Commercial curve-fitting software | Excellent general curve fitting and figures | Usually requires users to structure and preprocess assay responses manually |
        | R drc / dr4pl | Powerful programmable dose-response modeling | Requires R coding and user-defined preprocessing |
        | General IC50 calculators | Simple and fast | Usually handle concentration/response pairs, not raw assay counts |
        | eggCounts / FECRT tools | Strong for fecal egg count reduction tests | Focused on FECRT rather than in vitro dose-response assays |
        | ARStat | Assay-aware, no-code, reproducible reports for anthelmintic phenotyping | Current version uses 4PL fitting; future versions may add replicate-aware beta-binomial or mixed-effects models |

        The main contribution is not that ARStat invents a new logistic equation. The main contribution is that
        it standardizes a messy, under-supported analysis workflow used in anthelmintic resistance phenotyping.
        """
    )
    st.stop()

if page == "How to / user guide":
    st.header("How to use ARStat")
    st.markdown(
        """
        ARStat is designed to take raw assay measurements and return a reproducible dose-response analysis.

        **Basic workflow**

        1. Choose an example dataset or upload your own CSV.
        2. Confirm the assay type. Example datasets automatically select the correct assay settings.
        3. Check that ARStat detected the correct strain, drug, dose, replicate, and count/score columns.
        4. Choose the reference strain or isolate for resistance-ratio calculations.
        5. Click **Run ARStat**.
        6. Inspect the fitted curve, IC50 table, dose summary, pairwise tests, and warnings.
        7. Download the Excel workbook and figure for your records or reports.

        **Important interpretation note**

        ARStat fits a four-parameter logistic curve to the assay effect. A right-shifted curve usually indicates reduced drug sensitivity.
        The fit should always be inspected visually, especially when there are few dose levels, no clear lower/upper plateau, or high replicate variability.
        """
    )

    st.subheader("Required columns")
    required = pd.DataFrame(
        [
            {"Assay": "Egg hatch", "Required measurements": "L1 and eggs", "Default response": "Hatch inhibition = 1 - L1/(L1 + eggs)"},
            {"Assay": "Larval development", "Required measurements": "developed and undeveloped", "Default response": "Development inhibition = 1 - developed/(developed + undeveloped)"},
            {"Assay": "Motility", "Required measurements": "One motility/activity value per replicate or well", "Default response": "Motility inhibition = 1 - measurement/mean zero-dose measurement"},
        ]
    )
    st.dataframe(required, width='stretch')

    st.subheader("Download sample data and blank templates")
    show_download_library(location=st)

    st.subheader("Recommended experimental design")
    st.markdown(
        """
        - Include a zero-dose or vehicle control for each strain/isolate and drug.
        - Use at least 4 dose levels; 6 to 8 is better for stable IC50 estimation.
        - Include at least 3 to 4 biological or technical replicates per dose.
        - Make sure the tested dose range spans both weak and strong response.
        - Use the same dose units within one uploaded file.
        """
    )
    st.stop()

st.sidebar.header("1. Data")
st.sidebar.markdown(
    "**Messy egg-hatch workbook?** "
    "[ARStat EHA Importer](https://elisemckean.github.io/eha-import/) converts common laboratory "
    "spreadsheet layouts to an ARStat-ready raw-count CSV. The importer runs locally in the browser "
    "and preserves the original counts for analysis."
)
source = st.sidebar.radio(
    "Data source",
    ["Use example data", "Upload CSV"],
    index=0,
    key="data_source",
)

if source == "Use example data":
    # Bundled examples are raw assay tables, so normalized XY is not a valid
    # alternative for this source.
    input_layout = "Raw assay measurements"
    st.session_state["input_layout"] = input_layout
    st.sidebar.caption("Bundled examples use raw assay measurements.")
    sample_label = st.sidebar.selectbox("Example", list(sample_options.keys()), key="sample_label")
    preset = example_presets.get(sample_label, {})
    # Example datasets define their assay. Keep Assay type synchronized on every
    # rerun so a stale widget value can never disagree with the selected example.
    st.session_state["assay_type"] = preset.get("assay", "Egg hatch")
    if st.session_state.get("last_sample_label") != sample_label:
        st.session_state["reference_group_select"] = preset.get("reference", "None") or "None"
        st.session_state["last_sample_label"] = sample_label
    df = read_example(sample_options[sample_label])
    data_identity = f"example:{sample_label}"
    example_assay_locked = True
    # Re-run upload auto-detection if the user returns to the same uploaded file.
    st.session_state.pop("assay_autoset_identity", None)
    st.session_state.pop("layout_autoset_identity", None)
else:
    uploaded = st.sidebar.file_uploader(
        "Upload CSV or Excel file",
        type=["csv", "xlsx"],
        key="data_upload",
        help="Upload either raw assay measurements or a normalized XY replicate table; ARStat checks the structure before analysis.",
    )
    if uploaded is None:
        st.session_state.pop("assay_autoset_identity", None)
        st.session_state.pop("layout_autoset_identity", None)
        st.info("Upload a CSV or Excel file, or switch to an example dataset.")
        st.stop()
    try:
        df = read_uploaded_table(uploaded)
    except Exception as exc:
        detail = str(exc).strip().rstrip(".") or type(exc).__name__
        st.sidebar.error(
            f"Could not read the uploaded file ({detail}). "
            "Check that it is a valid CSV or .xlsx workbook and try again."
        )
        st.stop()
    data_identity = f"upload:{getattr(uploaded, 'name', 'data')}:{dataframe_signature(df)}"
    sample_label = "uploaded"
    st.session_state["last_sample_label"] = None
    example_assay_locked = False

    preview_df, _ = drop_entirely_empty_columns(df)
    if looks_like_eha_importer_output(preview_df):
        st.sidebar.success(
            "Detected ARStat EHA Importer output. Raw egg-hatch columns will map automatically; "
            "confirm the group, drug, dose, replicate, eggs, and L1 selections before running."
        )
    preliminary_raw_assays = detect_raw_assay_types(preview_df)
    long_form_reason = detect_long_form_layout(preview_df)
    if preliminary_raw_assays or long_form_reason:
        input_layout = "Raw assay measurements"
        st.session_state["input_layout"] = input_layout
        st.sidebar.selectbox(
            "Input layout",
            ["Raw assay measurements"],
            key="input_layout",
            disabled=True,
            help=(
                "This file is laid out as raw, long-form assay data (one row per replicate or well), "
                "so the normalized XY layout is disabled for it."
            ),
        )
        if preliminary_raw_assays:
            st.sidebar.caption(
                f"Detected raw assay structure: **{', '.join(preliminary_raw_assays)}**. "
                "Normalized XY is disabled for this upload."
            )
        else:
            st.sidebar.caption(
                f"Normalized XY is disabled for this upload because {long_form_reason}. "
                "Map the measurement column below."
            )
    else:
        layout_options = ["Raw assay measurements", "Normalized XY replicate table"]
        # On a new upload, open wide RepN/YN tables directly in the XY layout.
        if st.session_state.get("layout_autoset_identity") != data_identity:
            st.session_state["input_layout"] = (
                "Normalized XY replicate table" if looks_like_normalized_xy(preview_df) else "Raw assay measurements"
            )
            st.session_state["layout_autoset_identity"] = data_identity
        if st.session_state.get("input_layout") not in layout_options:
            st.session_state["input_layout"] = "Raw assay measurements"
        input_layout = st.sidebar.radio(
            "Input layout",
            layout_options,
            key="input_layout",
            help=(
                "Raw measurements use assay-specific counts or scores. The normalized XY layout uses one dose column "
                "and adjacent columns containing individual replicate responses; ARStat calculates mean, SD, and n internally."
            ),
        )

df, upload_cleanup_notes = drop_entirely_empty_columns(df)

download_panel = st.sidebar.expander("Download sample data/templates", expanded=False)
show_download_library(location=download_panel)

cols = list(df.columns)
if df.empty:
    st.error("The selected dataset is empty. Upload a CSV with at least one data row.")
    st.stop()
duplicated_headers = sorted({str(c) for c in cols if cols.count(c) > 1}) or find_duplicate_headers(cols)
if duplicated_headers:
    # pandas renames a repeated header such as "L1" to "L1.1", so also catch that form.
    st.error(
        f"Duplicate column names detected in the file header: {', '.join(duplicated_headers)}. "
        "Rename or remove the duplicate columns before analysis so ARStat cannot read the wrong one."
    )
    st.stop()
if not cols:
    st.error("No usable columns remain after removing entirely empty columns.")
    st.stop()

detected_raw_assays = detect_raw_assay_types(df)
declared_assays = detect_declared_assays(df)
declared_assay = infer_declared_assay(df)
blocking_errors: list[str] = []
preflight_warnings: list[str] = []

# On a newly uploaded file, use strong metadata/column evidence to initialize
# the assay selector. Users can still inspect the detected choice before running.
if not example_assay_locked and st.session_state.get("assay_autoset_identity") != data_identity:
    # Measurement columns are the stronger signal; fall back to assay metadata.
    detected_assay = (detected_raw_assays[0] if len(detected_raw_assays) == 1 else None) or declared_assay
    if detected_assay:
        st.session_state["assay_type"] = detected_assay
    st.session_state["assay_autoset_identity"] = data_identity

if input_layout == "Normalized XY replicate table" and detected_raw_assays:
    blocking_errors.append(
        "This file contains assay-specific raw measurement columns "
        f"({', '.join(detected_raw_assays)}), so it should not be analyzed as a normalized XY replicate table. "
        "Switch Input layout to 'Raw assay measurements'."
    )

unrecognized_assay_labels = detect_unrecognized_assay_labels(df)
if unrecognized_assay_labels:
    preflight_warnings.append(
        "The assay metadata column contains value(s) ARStat does not support: "
        f"{', '.join(unrecognized_assay_labels)}. ARStat analyzes egg hatch, larval development, and motility assays only; "
        "confirm that the selected Assay type and column mapping are appropriate for these data."
    )

if len(declared_assays) > 1:
    blocking_errors.append(
        "The assay metadata column contains multiple recognized assay types "
        f"({', '.join(declared_assays)}). Analyze one assay type per uploaded file."
    )

# The file contradicts itself: its assay column names one assay but its
# measurement columns belong to another. No Assay type choice can fix that.
metadata_conflict = bool(
    declared_assay and len(detected_raw_assays) == 1 and detected_raw_assays[0] != declared_assay
)
if metadata_conflict:
    blocking_errors.append(
        f"The file's assay column says **{declared_assay}**, but its measurement columns are "
        f"**{detected_raw_assays[0]}** columns. Correct the assay column or the column names so they agree before running."
    )

if df.duplicated().any():
    preflight_warnings.append(
        f"The input contains {int(df.duplicated().sum())} completely duplicated row(s). Confirm these are intentional replicates."
    )

unit_col = next((c for c in cols if str(c).strip().lower() in {"unit", "dose_unit", "dose unit"}), None)
units: list[str] = []
if unit_col is not None:
    # Compare normalized labels so equivalent spellings such as uM / μM / µM
    # do not get misreported as mixed dose units.
    units = sorted({normalize_dose_unit(v) for v in df[unit_col].dropna() if str(v).strip()})
    if len(units) > 1:
        blocking_errors.append(
            f"Multiple dose units were detected in '{unit_col}': {', '.join(units)}. Convert doses to one common unit before analysis."
        )

detected_dose_unit = units[0] if len(units) == 1 else ""
if detected_dose_unit:
    st.session_state["dose_unit_input"] = detected_dose_unit
    st.session_state["dose_unit_identity"] = data_identity
elif st.session_state.get("dose_unit_identity") != data_identity:
    # A new file with no unit metadata should not silently inherit the previous
    # file's unit. Start from a visible, editable µM default instead.
    st.session_state["dose_unit_input"] = "µM"
    st.session_state["dose_unit_identity"] = data_identity

st.sidebar.header("2. Assay settings")
assay_names = list(ASSAY_PRESETS.keys())
default_assay = st.session_state.get("assay_type", "Egg hatch")
if default_assay not in assay_names:
    st.session_state["assay_type"] = "Egg hatch"
assay_name = st.sidebar.selectbox(
    "Assay type",
    assay_names,
    key="assay_type",
    disabled=example_assay_locked,
    help="Example datasets lock this setting to the matching assay so the two selectors cannot disagree.",
)
assay = ASSAY_PRESETS[assay_name]

if metadata_conflict:
    pass
elif declared_assay and declared_assay != assay_name:
    blocking_errors.append(
        f"The uploaded file declares assay '{declared_assay}', but Assay type is set to '{assay_name}'. "
        "Choose the assay that matches the file before running."
    )
elif declared_assay:
    st.sidebar.caption(f"Detected assay metadata: **{declared_assay}**")

if (not example_assay_locked and not metadata_conflict and input_layout == "Raw assay measurements"
        and len(detected_raw_assays) == 1 and assay_name != detected_raw_assays[0]):
    blocking_errors.append(
        f"The raw measurement columns look like a **{detected_raw_assays[0]}** assay, but Assay type is set to **{assay_name}**. "
        "Confirm the assay selection or column names before running."
    )

mapping_error = ""

def numeric_mapping_errors(data: pd.DataFrame, column: str, label: str, *, allow_missing: bool = True) -> list[str]:
    """Return blocking messages for cells that cannot be interpreted numerically."""
    series = data[column]
    text = series.astype(str).str.strip()
    supplied = series.notna() & text.ne("")
    numeric = pd.to_numeric(series, errors="coerce")
    bad = supplied & numeric.isna()
    messages = []
    if bad.any():
        examples = ", ".join(map(str, series.loc[bad].astype(str).head(3).tolist()))
        messages.append(f"{label} column '{column}' contains {int(bad.sum())} non-numeric value(s) (for example: {examples}).")
    if not allow_missing and numeric.isna().any():
        messages.append(f"{label} column '{column}' contains missing values.")
    return messages

STRAIN_NAMES = ["strain", "isolate", "group", "population", "genetic background"]
DOSE_NAMES = ["dose", "concentration", "conc", "dose x", "x"]
REPLICATE_NAMES = ["replicate", "rep", "replicate id", "well", "well id"]
DRUG_NAMES = ["drug", "compound"]

if input_layout == "Raw assay measurements":
    # Column names are matched case-insensitively so "Dose", "Strain", etc. map automatically.
    default_strain = find_column(cols, STRAIN_NAMES)
    default_dose = find_column(cols, DOSE_NAMES)
    default_replicate = find_column(cols, REPLICATE_NAMES)
    default_drug = find_column(cols, DRUG_NAMES)
    strain_col = st.sidebar.selectbox(
        "Strain / isolate column", cols, index=cols.index(default_strain) if default_strain else 0
    )
    dose_col = st.sidebar.selectbox(
        "Dose column", cols, index=cols.index(default_dose) if default_dose else min(1, len(cols) - 1)
    )
    replicate_col = st.sidebar.selectbox(
        "Replicate / well column", ["None"] + cols,
        index=(["None"] + cols).index(default_replicate) if default_replicate else 0,
    )
    drug_col = st.sidebar.selectbox(
        "Drug column", ["None"] + cols,
        index=(["None"] + cols).index(default_drug) if default_drug else 0,
    )
    include_drug_in_groups = drug_col != "None"
    group_cols = [drug_col, strain_col] if include_drug_in_groups else [strain_col]
    dose_unit = st.sidebar.text_input(
        "Dose unit",
        key="dose_unit_input",
        disabled=bool(detected_dose_unit),
        help=(
            "Used for plot labels and generated methods text. When a single unit is present in the uploaded data, "
            "ARStat uses that metadata automatically and locks this field."
        ),
    )
    if assay_name == "Motility":
        motility_default = find_column(cols, ["motility", "motility score", "activity", "activity score"])
        if motility_default is None:
            # Fall back to the first numeric column that is not an identifier or another mapped role,
            # e.g. "thrashes", "speed", or "counts".
            used = {strain_col, dose_col, replicate_col, drug_col}
            motility_default = next(
                (c for c in cols if c not in used and not is_id_like_column(c) and mostly_numeric(df[c])),
                None,
            )
        motility_col = st.sidebar.selectbox(
            assay.get("measurement_label", "Motility / activity measurement"),
            cols,
            index=cols.index(motility_default) if motility_default else 0,
        )
        motility_scale_label = st.sidebar.selectbox(
            "Motility value scale",
            [
                "Raw activity units (normalize to zero-dose control)",
                "0–100 percent",
                "0–1 fraction",
            ],
            index=0,
            help=(
                "Raw movement scores, velocities, distances, or instrument activity units are normalized "
                "to the mean zero-dose control within each drug-by-group curve."
            ),
        )
        motility_scale = {
            "Raw activity units (normalize to zero-dose control)": "raw",
            "0–100 percent": "percent",
            "0–1 fraction": "fraction",
        }[motility_scale_label]
        if motility_scale == "raw":
            motility_direction = "raw_outcome"
            st.sidebar.caption("Raw activity values are interpreted as motility that decreases with dose.")
        else:
            motility_direction_label = st.sidebar.radio(
                "Motility values represent",
                [
                    "Motility / activity (decreases with dose)",
                    "Motility inhibition / affected response (increases with dose)",
                ],
                index=0,
            )
            motility_direction = (
                "raw_outcome" if motility_direction_label.startswith("Motility / activity") else "effect"
            )
    else:
        success_default = assay.get("success_default", cols[0])
        failure_default = assay.get("failure_default", cols[0])
        suggested_success, suggested_failure = suggest_count_columns(cols, assay_name)
        success_choice = suggested_success or (success_default if success_default in cols else cols[0])
        if suggested_failure:
            failure_choice = suggested_failure
        elif failure_default in cols and failure_default != success_choice:
            failure_choice = failure_default
        else:
            failure_choice = next((c for c in cols if c != success_choice), success_choice)
        success_col = st.sidebar.selectbox(
            assay.get("success_label", "Success count"), cols,
            index=cols.index(success_choice),
        )
        failure_col = st.sidebar.selectbox(
            assay.get("failure_label", "Failure count"), cols,
            index=cols.index(failure_choice),
        )
        if assay_name == "Larval development" and suggested_success and suggested_failure:
            st.sidebar.caption(
                f"Suggested LDA mapping: **{suggested_success}** = developed and **{suggested_failure}** = undeveloped. "
                "Confirm this matches the experimental protocol before running."
            )
        if success_col == failure_col:
            mapping_error = (
                "Select different columns for the two assay outcomes. ARStat will not run while the same column "
                "is mapped to both measurements."
            )
    strain_values = sorted([str(v) for v in df[strain_col].dropna().unique()]) if strain_col in df.columns else []
    for column, label in ((strain_col, "Strain / isolate"), (drug_col, "Drug")):
        if column != "None" and column in df.columns:
            blank = df[column].isna() | df[column].astype("string").str.strip().eq("").fillna(False)
            if blank.any():
                preflight_warnings.append(
                    f"{label} column '{column}' has {int(blank.sum())} blank cell(s). These rows will be fitted as a "
                    "separate group labelled 'nan'; fill in the missing labels or remove those rows."
                )

    # Catch column-role mistakes before model fitting.
    if strain_col == dose_col:
        blocking_errors.append("Strain / isolate and dose must use different columns.")
    if replicate_col != "None" and replicate_col in {strain_col, dose_col}:
        blocking_errors.append("Replicate / well cannot use the same column as strain / isolate or dose.")
    if drug_col != "None" and drug_col in {strain_col, dose_col, replicate_col}:
        blocking_errors.append("Drug cannot reuse the strain, dose, or replicate column.")
    blocking_errors.extend(numeric_mapping_errors(df, dose_col, "Dose"))
    dose_numeric = pd.to_numeric(df[dose_col], errors="coerce")
    if (dose_numeric.dropna() < 0).any():
        blocking_errors.append("Dose values cannot be negative.")

    if assay_name == "Motility":
        if motility_col in {strain_col, dose_col, replicate_col, drug_col}:
            blocking_errors.append("The motility/activity measurement must use its own data column.")
        blocking_errors.extend(numeric_mapping_errors(df, motility_col, "Motility/activity"))
    else:
        if success_col in {strain_col, dose_col, replicate_col, drug_col} or failure_col in {strain_col, dose_col, replicate_col, drug_col}:
            blocking_errors.append("Assay count columns cannot reuse strain, dose, replicate, or drug columns.")
        looks_like_proportions = success_col != failure_col and count_columns_look_like_proportions(
            df, success_col, failure_col
        )
        if looks_like_proportions:
            blocking_errors.append(
                f"'{success_col}' and '{failure_col}' look like proportions, not counts: every row adds up to 1 or less. "
                "Count-based assays need the raw counts (for example, numbers of eggs and L1). If you only have "
                "percentages or fractions, enter them in the normalized XY template (one row per dose, one column per replicate)."
            )
        for column, label in ((success_col, "First assay count"), (failure_col, "Second assay count")):
            blocking_errors.extend(numeric_mapping_errors(df, column, label))
            numeric = pd.to_numeric(df[column], errors="coerce").dropna()
            if (numeric < 0).any():
                blocking_errors.append(f"Count column '{column}' contains negative values.")
            if not looks_like_proportions and ((numeric % 1).abs() > 1e-9).any():
                preflight_warnings.append(
                    f"Count column '{column}' contains non-integer values. Confirm these are intended counts rather than normalized responses."
                )
else:
    # Match "Dose", "dose", "Concentration", etc.; otherwise use the first mostly-numeric,
    # non-replicate column rather than blindly taking the first column (often a group label).
    default_xy_dose = find_column(cols, DOSE_NAMES) or next(
        (c for c in cols if mostly_numeric(df[c]) and not is_xy_replicate_column(c) and not is_id_like_column(c)),
        cols[0],
    )
    dose_col = st.sidebar.selectbox(
        "Dose / X column",
        cols,
        index=cols.index(default_xy_dose),
    )
    identifier_options = ["None"] + [c for c in cols if c != dose_col]
    detected_group = find_column([c for c in cols if c != dose_col], STRAIN_NAMES + ["treatment"]) or "None"
    group_col_input = st.sidebar.selectbox(
        "Experimental group column (optional)",
        identifier_options,
        index=identifier_options.index(detected_group),
        help="Examples include strain, isolate, genetic background, population, or treatment group.",
    )
    drug_options = ["None"] + [c for c in cols if c not in {dose_col, group_col_input}]
    detected_drug = find_column(drug_options[1:], DRUG_NAMES) or "None"
    drug_col_input = st.sidebar.selectbox(
        "Drug / compound column (optional)",
        drug_options,
        index=drug_options.index(detected_drug) if detected_drug in drug_options else 0,
    )
    excluded = {dose_col}
    if group_col_input != "None":
        excluded.add(group_col_input)
    if drug_col_input != "None":
        excluded.add(drug_col_input)
    available_y = [c for c in cols if c not in excluded]
    # Offer only predominantly numeric columns, and never identifier columns such as
    # replicate, well, or experiment ID even when they contain numbers.
    numeric_y = [c for c in available_y if mostly_numeric(df[c]) and not is_id_like_column(c)]
    likely_replicates = [c for c in numeric_y if is_xy_replicate_column(c)]
    replicate_cols = st.sidebar.multiselect(
        "Replicate / Y columns",
        numeric_y,
        default=likely_replicates or numeric_y,
        help=(
            "Only columns that are predominantly numeric are offered as Y responses; replicate, well, and ID "
            "columns are excluded. ARStat calculates mean, SD, and n internally."
        ),
    )
    dataset_label = st.sidebar.text_input(
        "Single-dataset group label",
        value="Dataset 1",
        help="Used only when no experimental group column is selected.",
    )
    drug_label = st.sidebar.text_input(
        "Single-dataset drug label",
        value="Drug",
        help="Used only when no drug/compound column is selected.",
    )
    normalized_group_col = None if group_col_input == "None" else group_col_input
    normalized_drug_col = None if drug_col_input == "None" else drug_col_input
    dose_unit = st.sidebar.text_input(
        "Dose unit",
        key="dose_unit_input",
        disabled=bool(detected_dose_unit),
        help="When a single unit is present in the uploaded data, ARStat uses it automatically.",
    )
    normalized_scale_label = st.sidebar.selectbox(
        "Response scale", ["Auto-detect", "0–100 percent", "0–1 fraction"], index=0
    )
    normalized_scale = {"Auto-detect": "auto", "0–100 percent": "percent", "0–1 fraction": "fraction"}[normalized_scale_label]
    raw_example = {
        "Egg hatch": "% hatched",
        "Larval development": "% developed",
        "Motility": "% motility",
    }.get(assay_name, "raw response")
    normalized_direction_label = st.sidebar.radio(
        "Imported response represents",
        [f"Raw outcome (e.g., {raw_example}; decreases with dose)", "Inhibition / affected response (increases with dose)"],
        index=0,
    )
    normalized_direction = "raw_outcome" if normalized_direction_label.startswith("Raw outcome") else "effect"
    strain_col = "strain"
    drug_col = "drug"
    replicate_col = "replicate"
    include_drug_in_groups = True
    group_cols = [drug_col, strain_col]
    if normalized_group_col:
        strain_values = sorted(str(v) for v in df[normalized_group_col].dropna().unique())
    else:
        strain_values = [dataset_label] if dataset_label else ["Dataset 1"]

    blocking_errors.extend(numeric_mapping_errors(df, dose_col, "Dose / X"))
    dose_numeric = pd.to_numeric(df[dose_col], errors="coerce")
    if (dose_numeric.dropna() < 0).any():
        blocking_errors.append("Dose / X values cannot be negative.")
    if not replicate_cols:
        blocking_errors.append("Select at least one replicate / Y column.")
    for column in replicate_cols:
        blocking_errors.extend(numeric_mapping_errors(df, column, "Replicate / Y"))
        numeric = pd.to_numeric(df[column], errors="coerce")
        if numeric.notna().sum() == 0:
            blocking_errors.append(f"Replicate / Y column '{column}' contains no numeric response values.")

    # A normalized XY table has exactly one row per dose within each group/drug.
    repeated = xy_repeated_dose_rows(df, dose_col, normalized_group_col, normalized_drug_col)
    if repeated:
        if normalized_group_col is None and normalized_drug_col is None:
            hint = (
                "If the file contains several strains/groups or drugs, select those columns so each gets its own curve. "
                "If each row is one replicate or well, this is long-form data: switch Input layout to 'Raw assay measurements'."
            )
        else:
            hint = (
                "Replicates belong in separate columns (Rep1, Rep2, ...), not separate rows. If each row is one "
                "replicate or well, this is long-form data: switch Input layout to 'Raw assay measurements'."
            )
        blocking_errors.append(
            f"{repeated} row(s) repeat a dose already listed for the same group/drug. A normalized XY table has one row "
            f"per dose for each group/drug. {hint}"
        )

st.sidebar.header("3. Model settings")
n_boot = st.sidebar.select_slider(
    "Bootstrap IC50 confidence intervals",
    options=[0, 50, 100, 250, 500],
    value=0,
    help="More bootstrap resamples give more stable CIs but run more slowly.",
)

plot_display = st.sidebar.radio(
    "Dose-response plot display",
    [
        "Traditional raw outcome (descending IC50 curve)",
        "Inhibition / affected response (ascending curve)",
    ],
    index=0,
    help="The IC50 model is fit to inhibition/affected response. The traditional view displays the complementary raw assay outcome, such as hatch rate, development, or motility, so the curve declines with increasing dose.",
)

preferred_ref = st.session_state.get("reference_group_select", None)
default_ref = "" if input_layout == "Normalized XY replicate table" else choose_reference(strain_values, preferred=preferred_ref)
reference_options = ["None"] + strain_values
if default_ref and default_ref not in reference_options:
    reference_options.append(default_ref)

# Keep the widget state valid when switching examples or uploading new files, but
# do not also pass an explicit default index to the selectbox. Passing both a
# widget default and a Session State value causes Streamlit's warning:
# "widget ... was created with a default value but also had its value set".
if st.session_state.get("reference_group_select") not in reference_options:
    st.session_state["reference_group_select"] = default_ref if default_ref in reference_options else "None"

reference_group = st.sidebar.selectbox(
    "Reference strain / isolate for resistance ratios",
    reference_options,
    key="reference_group_select",
    help="Choose the susceptible/control strain when calculating resistance ratios.",
)
if reference_group == "None":
    reference_group = ""

if not reference_group and len(strain_values) > 1:
    st.sidebar.info("Select a susceptible/control reference strain to calculate fold resistance.")

if mapping_error:
    blocking_errors.append(mapping_error)
for message in dict.fromkeys(blocking_errors):
    st.sidebar.error(message)
for message in dict.fromkeys(preflight_warnings):
    st.sidebar.warning(message)
run_button = st.sidebar.button(
    "Run ARStat",
    key="run_arstat_btn",
    type="primary",
    disabled=bool(blocking_errors),
)
if st.sidebar.button("Clear stored results", key="clear_results_btn"):
    st.session_state.pop("arstat_results", None)
    st.session_state.pop("arstat_config", None)
    st.rerun()

# A stable, content-aware signature lets ARStat know whether the displayed
# results match the current inputs. It is also used above to ensure a corrected
# re-upload with the same filename and dimensions is treated as new data.
current_config = {
    "input_layout": input_layout,
    "data_source": source,
    "sample_label": sample_label if source == "Use example data" else "uploaded",
    "data_signature": dataframe_signature(df),
    "assay_name": assay_name,
    "dose_col": dose_col,
    "dose_unit": dose_unit,
    "reference_group": reference_group,
    "n_boot": n_boot,
    "plot_display": plot_display,
}
if input_layout == "Raw assay measurements":
    current_config.update({
        "strain_col": strain_col,
        "replicate_col": replicate_col,
        "drug_col": drug_col,
        "include_drug_in_groups": include_drug_in_groups,
        "group_cols": group_cols,
    })
    if assay_name == "Motility":
        current_config.update({
            "motility_col": motility_col,
            "motility_scale": motility_scale,
            "motility_direction": motility_direction,
        })
    else:
        current_config["success_col"] = success_col
        current_config["failure_col"] = failure_col
else:
    current_config.update({
        "replicate_cols": tuple(replicate_cols),
        "normalized_group_col": normalized_group_col,
        "normalized_drug_col": normalized_drug_col,
        "dataset_label": dataset_label,
        "drug_label": drug_label,
        "normalized_scale": normalized_scale,
        "normalized_direction": normalized_direction,
    })

st.subheader("Input preview")
st.caption(f"Loaded {len(df):,} rows and {len(df.columns):,} columns. Confirm column mappings in the sidebar before running the analysis.")
for cleanup_note in upload_cleanup_notes:
    st.info(cleanup_note)
if source == "Use example data":
    provenance = SAMPLE_PROVENANCE.get(sample_label, "")
    st.success(f"Loaded {sample_label}. Assay type is locked to **{assay_name}** for this example. {provenance}")
st.dataframe(df.head(20), width='stretch')


def compute_arstat_results():
    """Run the analysis once and return display-ready results.

    The returned dict is stored in Streamlit Session State. Download buttons
    still trigger Streamlit reruns, but reruns reuse this dict rather than
    refitting the model.
    """
    working = df.copy()
    working[dose_col] = pd.to_numeric(working[dose_col], errors="coerce")

    continuous_response = input_layout == "Normalized XY replicate table" or assay_name == "Motility"

    if input_layout == "Normalized XY replicate table":
        analysis_df, response_warnings = prepare_normalized_xy_response(
            working,
            dose_col=dose_col,
            replicate_cols=replicate_cols,
            assay_name=assay_name,
            group_col=normalized_group_col,
            drug_col=normalized_drug_col,
            dataset_label=dataset_label,
            drug_label=drug_label,
            unit=dose_unit,
            value_scale=normalized_scale,
            response_direction=normalized_direction,
        )
        analysis_dose_col = "dose"
    elif assay_name == "Motility":
        analysis_df, response_warnings = prepare_motility_response(
            working,
            dose_col=dose_col,
            motility_col=motility_col,
            group_cols=group_cols,
            value_scale=motility_scale,
            response_direction=motility_direction,
        )
        analysis_dose_col = dose_col
    else:
        analysis_df, response_warnings = calculate_count_response(
            working,
            success_col=success_col,
            failure_col=failure_col,
            assay_name=assay_name,
        )
        analysis_dose_col = dose_col

    response_notes = [
        message[len(INFO_PREFIX):]
        for message in response_warnings
        if str(message).startswith(INFO_PREFIX)
    ]
    response_warnings = [
        message for message in response_warnings if not str(message).startswith(INFO_PREFIX)
    ]
    validation_warnings = assay_warnings(analysis_df, group_cols=group_cols, dose_col=analysis_dose_col)
    all_warnings = response_warnings + validation_warnings
    all_errors: list[str] = []

    statistical_notes = [
        "Zero-dose controls are included in model fitting and summary tables. Because log-scale plots cannot display a true dose of 0, zero-dose controls are shown at a symbolic left-edge tick labelled 0.",
        "Pairwise dose-level tests are exploratory. Raw p-values are reported together with Benjamini-Hochberg and Bonferroni adjusted p-values.",
    ]
    if not continuous_response:
        statistical_notes.append(
            "For count-based assays, Fisher exact tests pool replicate counts at each dose. This approach does not model replicate-to-replicate overdispersion and may be anticonservative when wells are highly variable."
        )
    else:
        statistical_notes.append(
            "Continuous replicate responses are compared at each dose using exploratory Mann-Whitney U tests. For raw motility measurements, each value is normalized to its fitted group's mean zero-dose control before analysis."
        )
    statistical_notes.append(
        "IC50 values are estimated from the fitted dose-response curve and represent the dose corresponding to the midpoint between the fitted lower and upper asymptotes. Therefore, if the maximum fitted response is below 100%, the IC50 is not necessarily the dose producing an absolute 50% response."
    )
    statistical_notes.append(
        "The IC50 table includes automatic fit-QC diagnostics for an IC50 outside the tested positive-dose range, "
        "parameters on fitting bounds, observations outside the 0-1 response range, and absence of a positive dose "
        "within the central 20-80% of the fitted response span. These are review flags rather than automatic fit rejections. "
        "Optimizer convergence alone does not establish that an IC50 is biologically well constrained."
    )
    if n_boot > 0:
        statistical_notes.append(
            "Bootstrap IC50 intervals resample replicate rows within each curve and ignore plate, day, and experiment structure. "
            "In simulations with 3 to 6 wells per concentration, nominal 95% intervals contained the true IC50 in about 91-92% of data sets, "
            "so treat them as approximate."
        )

    fit_summary, fit_results = fit_dose_response(
        analysis_df,
        group_cols=group_cols,
        dose_col=analysis_dose_col,
        response_col="response_fraction",
        total_col=("total_count" if not continuous_response else None),
        n_boot=n_boot,
    )

    if "message" in fit_summary.columns:
        decreasing_fit_messages = fit_summary.loc[
            fit_summary["message"].astype(str).str.contains("fitted top is below fitted bottom", na=False),
            group_cols + ["message"],
        ]
        for _, row in decreasing_fit_messages.iterrows():
            label = ", ".join(str(row[col]) for col in group_cols)
            all_errors.append(
                f"{label}: the fitted inhibition/affected-response curve decreases with dose. This commonly means "
                "the response columns or response direction are reversed. A complemented response can produce nearly "
                "the same IC50 midpoint, so do not interpret this IC50 until the mapping is corrected. Technical detail: "
                f"{row['message']}"
            )

    if {"fit_qc_status", "fit_qc_flags"}.issubset(fit_summary.columns):
        qc_review = fit_summary.loc[fit_summary["fit_qc_status"].astype(str).eq("REVIEW")]
        for _, row in qc_review.iterrows():
            label = ", ".join(str(row[col]) for col in group_cols)
            all_warnings.append(
                f"{label}: fit QC review — {row['fit_qc_flags']}. "
                "Optimizer convergence does not by itself mean that the biological midpoint is well constrained."
            )

    dose_summary = summarize_by_dose(
        analysis_df,
        group_cols=group_cols,
        dose_col=analysis_dose_col,
        response_col="response_fraction",
    )

    rr_table = pd.DataFrame()
    rr_message = ""
    if reference_group:
        try:
            rr_table = calculate_resistance_ratios(
                fit_summary,
                group_col=strain_col,
                reference_group=reference_group,
                fit_results=fit_results,
                group_cols=group_cols,
            )
        except Exception as exc:
            rr_message = f"Resistance ratios could not be calculated: {exc}"

    try:
        if continuous_response:
            test_table = pairwise_continuous_tests(
                analysis_df,
                comparison_col=strain_col,
                dose_col=analysis_dose_col,
                response_col="response_fraction",
                stratify_cols=[drug_col] if include_drug_in_groups else [],
            )
        else:
            test_table = pairwise_count_tests(
                analysis_df,
                comparison_col=strain_col,
                dose_col=analysis_dose_col,
                stratify_cols=[drug_col] if include_drug_in_groups else [],
            )
        test_message = ""
    except Exception as exc:
        test_table = pd.DataFrame({"message": [f"Pairwise tests unavailable: {exc}"]})
        test_message = test_table.loc[0, "message"]

    if plot_display.startswith("Traditional raw outcome"):
        plot_response_col, response_label = raw_plot_settings(assay_name)
        plot_mode = "raw_outcome"
    else:
        plot_response_col = "response_fraction"
        response_label = assay.get("effect_label", "Response") + " (%)"
        plot_mode = "effect"

    fig = make_dose_response_plot(
        analysis_df,
        fit_results=fit_results,
        group_cols=group_cols,
        dose_col=analysis_dose_col,
        response_col=plot_response_col,
        y_label=response_label,
        dose_unit=dose_unit,
        plot_mode=plot_mode,
    )
    plot_png = png_plot_download(fig)
    plt.close(fig)

    methods_text = make_method_text(
        assay_name=assay_name,
        dose_col=analysis_dose_col,
        group_cols=group_cols,
        response_label=assay.get("effect_label", "response"),
        n_boot=n_boot,
        dose_unit=dose_unit,
        continuous_response=continuous_response,
        normalized_input=input_layout == "Normalized XY replicate table",
    )
    if input_layout == "Normalized XY replicate table":
        methods_text += (
            " Normalized responses were imported from a wide XY replicate table containing one dose column, "
            "optional experimental-group and drug columns, and individual replicate response columns. ARStat "
            "reshaped the table to long format, fitted one curve per drug-by-group combination, and calculated "
            "dose-level means, standard deviations, and sample sizes from the replicate values."
        )
    elif assay_name == "Motility":
        if motility_scale == "raw":
            methods_text += (
                " Raw motility/activity measurements were normalized separately within each fitted drug-by-group "
                "combination by dividing each replicate value by the mean zero-dose control. Motility inhibition "
                "was calculated as one minus relative motility."
            )
        else:
            methods_text += (
                " Motility responses were supplied as normalized replicate-level values and converted to motility "
                "inhibition according to the selected response direction."
            )

    all_tables = {
        "prepared_data": analysis_df,
        "dose_summary": dose_summary,
        "ic50_summary": fit_summary,
        "resistance_ratios": rr_table if not rr_table.empty else pd.DataFrame(),
        "pairwise_tests": test_table,
    }
    excel_bytes = dataframe_to_excel_bytes(all_tables)

    converged_count = int(fit_summary["converged"].sum()) if "converged" in fit_summary else 0

    return {
        "analysis_df": analysis_df,
        "fit_summary": fit_summary,
        "dose_summary": dose_summary,
        "rr_table": rr_table,
        "rr_message": rr_message,
        "test_table": test_table,
        "test_message": test_message,
        "all_warnings": all_warnings,
        "all_errors": all_errors,
        "response_notes": response_notes,
        "statistical_notes": statistical_notes,
        "methods_text": methods_text,
        "plot_png": plot_png,
        "excel_bytes": excel_bytes,
        "converged_count": converged_count,
        "fit_group_count": len(fit_summary),
        "rows_analyzed": len(analysis_df),
        "dose_levels": analysis_df[analysis_dose_col].nunique(),
        "response_label": response_label,
        "plot_mode": plot_mode,
        "continuous_response": continuous_response,
    }


def render_arstat_results(results: dict):
    if results.get("response_notes"):
        with st.expander("Input interpretation notes", expanded=False):
            for note in results["response_notes"]:
                st.info(note)

    if results.get("all_errors"):
        with st.expander("Errors requiring review", expanded=True):
            for error in results["all_errors"]:
                st.error(error)

    if results["all_warnings"]:
        with st.expander("Data checks and warnings", expanded=True):
            for warning in results["all_warnings"]:
                st.warning(warning)

    if results.get("statistical_notes"):
        with st.expander("Statistical notes and limitations", expanded=True):
            for note in results["statistical_notes"]:
                st.info(note)

    st.subheader("Results")
    c1, c2, c3 = st.columns(3)
    c1.metric("Groups fitted", f"{results['converged_count']}/{results['fit_group_count']}")
    c2.metric("Rows analyzed", results["rows_analyzed"])
    c3.metric("Dose levels", results["dose_levels"])

    if results.get("plot_mode") == "raw_outcome":
        plot_caption = (
            "Dose-response curve. In traditional raw-outcome mode, the fitted "
            "inhibition/affected-response model is displayed as the complementary raw "
            "assay outcome, so curves decline with increasing dose. Zero-dose "
            "controls are shown at the symbolic left tick labelled 0 because "
            "log-scaled axes cannot display x=0."
        )
    else:
        plot_caption = (
            "Dose-response curve. In inhibition/affected-response mode, the "
            "fitted response increases with dose. Zero-dose controls are shown "
            "at the symbolic left tick labelled 0 because log-scaled axes cannot "
            "display x=0."
        )
    st.image(results["plot_png"], caption=plot_caption)

    st.markdown("### IC50 estimates")
    st.caption(
        "fit_qc_status = CHECK means only a fitted asymptote is on a bound. REVIEW means ARStat found a stronger "
        "condition that deserves inspection (for example an extrapolated IC50, Hill on a fitting bound, out-of-range "
        "normalized observations, or a sparsely sampled transition). The fit may still be useful; neither status is an "
        "automatic rejection."
    )
    st.dataframe(results["fit_summary"], width='stretch')

    if results["rr_message"]:
        st.warning(results["rr_message"])
    elif not results["rr_table"].empty:
        st.markdown("### Fold resistance vs reference")
        st.info("Fold resistance = IC50 of each group divided by the IC50 of the selected reference group. Confidence intervals are reported when bootstrap IC50 samples or IC50 confidence limits are available.")
        st.dataframe(results["rr_table"], width='stretch')

    st.markdown("### Dose-level summary")
    st.dataframe(results["dose_summary"], width='stretch')

    st.markdown("### Pairwise per-dose tests")
    if results.get("continuous_response"):
        st.info(
            "These tests are exploratory Mann-Whitney U comparisons of replicate responses at each dose. "
            "Use the adjusted p-values for multiple comparisons."
        )
    else:
        st.info(
            "These tests are exploratory. Use the adjusted p-values for multiple comparisons. "
            "For count-based assays, Fisher exact tests pool replicate wells at each dose and do not model overdispersion."
        )
    test_table = results["test_table"]
    if (
        results.get("continuous_response")
        and "exact_min_p" in test_table.columns
        and (pd.to_numeric(test_table["exact_min_p"], errors="coerce") > 0.05).any()
    ):
        st.info(
            "Some comparisons have so few replicates that an exact two-sided Mann-Whitney test cannot reach P < 0.05 "
            "(see the exact_min_p column; for 3 versus 3 replicates the minimum is 0.10). A non-significant result in "
            "these rows is not evidence of no difference."
        )
    if results["test_message"]:
        st.info(results["test_message"])
    st.dataframe(results["test_table"], width='stretch')

    st.markdown("### Suggested methods text")
    st.text_area("Copy/edit this for a methods section", value=results["methods_text"], height=130)

    st.download_button(
        "Download methods text",
        data=results["methods_text"].encode("utf-8"),
        file_name="arstat_methods_text.txt",
        mime="text/plain",
        key="download-methods-text",
        on_click="ignore",
    )

    st.subheader("Downloads")
    c1, c2, c3, c4 = st.columns(4)
    c1.download_button(
        "Prepared data CSV",
        data=csv_download(results["analysis_df"]),
        file_name="arstat_prepared_data.csv",
        mime="text/csv",
        key="download-prepared-data-csv",
        on_click="ignore",
    )
    c2.download_button(
        "IC50 table CSV",
        data=csv_download(results["fit_summary"]),
        file_name="arstat_ic50_summary.csv",
        mime="text/csv",
        key="download-ic50-table-csv",
        on_click="ignore",
    )
    c3.download_button(
        "All tables Excel",
        data=results["excel_bytes"],
        file_name="arstat_results.xlsx",
        mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        key="download-all-tables-excel",
        on_click="ignore",
    )
    c4.download_button(
        "Plot PNG",
        data=results["plot_png"],
        file_name="arstat_dose_response_plot.png",
        mime="image/png",
        key="download-plot-png",
        on_click="ignore",
    )


if run_button:
    try:
        with st.spinner("Running ARStat..."):
            st.session_state["arstat_results"] = compute_arstat_results()
            st.session_state["arstat_config"] = current_config
    except Exception as exc:
        st.error(f"Could not run ARStat: {exc}")
        st.stop()

stored_results = st.session_state.get("arstat_results")
stored_config = st.session_state.get("arstat_config")

if stored_results is None:
    st.info("Adjust the settings in the sidebar and click **Run ARStat**.")
    st.stop()

if stored_config != current_config:
    st.warning(
        "The input data or settings have changed since the displayed results were generated. "
        "Click **Run ARStat** again to update the results."
    )
    st.stop()

if stored_results is not None:
    render_arstat_results(stored_results)

st.caption("ARStat v1.3.2. Bundled examples are simulated/illustrative workflow demonstrations; downloads reuse stored results.")
