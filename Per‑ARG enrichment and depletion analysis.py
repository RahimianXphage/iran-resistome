
"""
Per-ARG enrichment and depletion analysis
==========================================

Separate analyses:
    1. Isolate genomes (primary analysis)
    2. MAGs (supplementary analysis)

Statistical framework:
    - Binary ARG presence/absence per genome.
    - Minimum ARG prevalence: >= 5 genomes, applied separately.
    - Global Pearson chi-square test across isolation sources.
    - Global screening threshold: P < 0.10.
    - One-vs-rest Fisher's exact tests.
    - Haldane correction (+0.5) for odds ratios.
    - Woolf log-normal 95% confidence intervals.
    - Benjamini-Hochberg FDR correction across all post-hoc
      tests within each genome-type analysis.

Input:
    Result1/ARG_burden_analysis_results.xlsx

Required columns:
    Bacteria
    Source
    Genome type
    ARG_list

Outputs:
    Result1/Per_ARG_Enrichment/
        Isolate_genomes/
            Per_ARG_Enrichment_Results.xlsx
            Figure_4_Isolate_ARG_Enrichment_Heatmap.png
            Figure_4_Isolate_ARG_Enrichment_Heatmap.svg
            Figure_4_Isolate_ARG_Enrichment_Heatmap.pdf

        MAGs/
            Per_ARG_Enrichment_Results.xlsx
            Figure_4_MAG_ARG_Enrichment_Heatmap.png
            Figure_4_MAG_ARG_Enrichment_Heatmap.svg
            Figure_4_MAG_ARG_Enrichment_Heatmap.pdf

Python compatibility:
    Python 3.8+
"""

import os
import re
import math
import warnings

import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

from scipy.stats import chi2_contingency
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests


# ============================================================
# 1. PATHS
# ============================================================

BASE_DIR = (
    r"D:\Projects\Iran native\Iran AMR\perfect merged excells"
)

RESULT_DIR = os.path.join(
    BASE_DIR,
    "Result1"
)

INPUT_FILE = os.path.join(
    RESULT_DIR,
    "ARG_burden_analysis_results.xlsx"
)

INPUT_SHEET = "Genome_level"

OUTPUT_BASE_DIR = os.path.join(
    RESULT_DIR,
    "Per_ARG_Enrichment"
)

os.makedirs(
    OUTPUT_BASE_DIR,
    exist_ok=True
)


# ============================================================
# 2. ANALYSIS PARAMETERS
# ============================================================

EXPECTED_TOTAL_N = 585

EXPECTED_ISOLATE_N = 478

EXPECTED_MAG_N = 107

MIN_ARG_PREVALENCE = 5

GLOBAL_SCREENING_P = 0.10

FDR_THRESHOLD = 0.05

Z_VALUE = 1.96

FIG_DPI = 600


# ============================================================
# 3. SOURCE ORDER
# ============================================================

SOURCE_ORDER = [
    "Human infectious",
    "Livestock microbiome",
    "Plant-associated",
    "Soil & rhizosphere",
    "Water",
    "Animal-associated",
    "Groundwater",
    "Mushroom-related",
    "Food-associated",
    "Oil-contaminated sites"
]


# ============================================================
# 4. GENOME TYPE DEFINITIONS
# ============================================================

GENOME_TYPE_MAP = {
    "isolate genome": "Isolate genome",
    "isolate": "Isolate genome",
    "isolate genomes": "Isolate genome",

    "metagenome-assembled genome": "MAG",
    "metagenome assembled genome": "MAG",
    "mag": "MAG",
    "mags": "MAG"
}


# ============================================================
# 5. GENERAL FUNCTIONS
# ============================================================

def normalize_text(value):

    if pd.isna(value):
        return ""

    value = str(value).strip()

    value = re.sub(
        r"\s+",
        " ",
        value
    )

    return value


def normalize_arg(value):

    value = normalize_text(value)

    if not value:
        return ""

    value = value.replace(
        "_",
        "-"
    )

    return value


def normalize_genome_type(value):

    value = normalize_text(value).lower()

    return GENOME_TYPE_MAP.get(
        value,
        ""
    )


def parse_arg_list(value):

    """
    Convert ARG_list into a unique set of ARG names.

    Supported separators:
        ;
        |
        ,
        newline
    """

    if pd.isna(value):
        return set()

    value = str(value).strip()

    if not value:
        return set()

    value = value.replace(
        "\n",
        ";"
    )

    value = value.replace(
        "|",
        ";"
    )

    value = value.replace(
        ",",
        ";"
    )

    pieces = value.split(";")

    args = set()

    for piece in pieces:

        arg = normalize_arg(piece)

        if arg:
            args.add(arg)

    return args


def haldane_or_ci(a, b, c, d):

    """
    Calculate Haldane-corrected OR and Woolf 95% CI.

                  ARG+     ARG-

    Focal source     a        b
    Other sources    c        d
    """

    a2 = a + 0.5
    b2 = b + 0.5
    c2 = c + 0.5
    d2 = d + 0.5

    odds_ratio = (
        (a2 * d2)
        /
        (b2 * c2)
    )

    log_or = math.log(odds_ratio)

    se_log_or = math.sqrt(
        (1.0 / a2)
        +
        (1.0 / b2)
        +
        (1.0 / c2)
        +
        (1.0 / d2)
    )

    lower = math.exp(
        log_or - Z_VALUE * se_log_or
    )

    upper = math.exp(
        log_or + Z_VALUE * se_log_or
    )

    return (
        odds_ratio,
        lower,
        upper
    )


def significance_symbol(q_value):

    if pd.isna(q_value):
        return ""

    if q_value < 0.001:
        return "***"

    if q_value < 0.01:
        return "**"

    if q_value < 0.05:
        return "*"

    return ""


def classify_result(row):

    if pd.isna(row["FDR_q"]):
        return "Not tested"

    if row["FDR_q"] >= FDR_THRESHOLD:
        return "Not significant"

    if row["OR_Haldane"] > 1:
        return "Enriched"

    if row["OR_Haldane"] < 1:
        return "Depleted"

    return "No effect"


# ============================================================
# 6. CREATE HEATMAP
# ============================================================

def create_heatmap(
    posthoc_df,
    screened_args,
    significant_results,
    output_dir,
    prefix
):

    if len(posthoc_df) == 0:

        print(
            "No post-hoc results available for heatmap."
        )

        return

    heatmap_or = posthoc_df.pivot(
        index="ARG",
        columns="Source",
        values="OR_Haldane"
    )

    heatmap_log2_or = np.log2(
        heatmap_or
    )

    heatmap_q = posthoc_df.pivot(
        index="ARG",
        columns="Source",
        values="FDR_q"
    )

    # Show significant ARGs if available.
    # Otherwise show all globally screened ARGs.

    if len(significant_results) > 0:

        heatmap_args = (
            significant_results["ARG"]
            .drop_duplicates()
            .tolist()
        )

    elif len(screened_args) > 0:

        heatmap_args = screened_args

    else:

        print(
            "No ARGs passed global screening."
        )

        return

    heatmap_data = heatmap_log2_or.reindex(
        heatmap_args
    )

    heatmap_q_data = heatmap_q.reindex(
        heatmap_args
    )

    heatmap_data = heatmap_data.dropna(
        how="all"
    )

    if heatmap_data.empty:
        return

    heatmap_q_data = heatmap_q_data.reindex(
        heatmap_data.index
    )

    # Order ARGs by strongest absolute effect size.

    ranking = (
        heatmap_data
        .abs()
        .max(axis=1)
        .sort_values(ascending=False)
        .index
    )

    heatmap_data = heatmap_data.loc[
        ranking
    ]

    heatmap_q_data = heatmap_q_data.loc[
        ranking
    ]

    # Create annotations.

    annotation_matrix = heatmap_data.copy().astype(object)

    for arg in heatmap_data.index:

        for source in heatmap_data.columns:

            value = heatmap_data.loc[
                arg,
                source
            ]

            q_value = heatmap_q_data.loc[
                arg,
                source
            ]

            if pd.isna(value):

                annotation_matrix.loc[
                    arg,
                    source
                ] = ""

            elif pd.isna(q_value):

                annotation_matrix.loc[
                    arg,
                    source
                ] = "{:.2f}".format(value)

            elif q_value < 0.001:

                annotation_matrix.loc[
                    arg,
                    source
                ] = "{:.2f}***".format(value)

            elif q_value < 0.01:

                annotation_matrix.loc[
                    arg,
                    source
                ] = "{:.2f}**".format(value)

            elif q_value < 0.05:

                annotation_matrix.loc[
                    arg,
                    source
                ] = "{:.2f}*".format(value)

            else:

                annotation_matrix.loc[
                    arg,
                    source
                ] = "{:.2f}".format(value)

    # Figure dimensions.

    height = max(
        5.5,
        0.38 * len(heatmap_data) + 2
    )

    width = max(
        13,
        1.15 * len(heatmap_data.columns)
    )

    fig, ax = plt.subplots(
        figsize=(
            width,
            height
        )
    )

    sns.heatmap(
        heatmap_data,
        ax=ax,
        cmap="RdBu_r",
        center=0,
        annot=annotation_matrix,
        fmt="",
        linewidths=0.5,
        linecolor="white",
        cbar_kws={
            "label": "log2(Haldane-corrected odds ratio)"
        }
    )

    if prefix == "Isolate":

        title = (
            "Per-ARG enrichment and depletion "
            "across isolation sources (Isolate genomes)"
        )

    else:

        title = (
            "Per-ARG enrichment and depletion "
            "across isolation sources (MAGs)"
        )

    ax.set_title(
        title,
        fontsize=14,
        fontweight="bold",
        pad=15
    )

    ax.set_xlabel(
        "Isolation source",
        fontsize=11
    )

    ax.set_ylabel(
        "ARG",
        fontsize=11
    )

    plt.xticks(
        rotation=45,
        ha="right"
    )

    plt.yticks(
        rotation=0
    )

    fig.text(
        0.5,
        0.01,
        "Global screening: P < 0.10; "
        "post-hoc Fisher's exact tests; "
        "Benjamini-Hochberg FDR q < 0.05. "
        "* q < 0.05, ** q < 0.01, *** q < 0.001.",
        ha="center",
        fontsize=8
    )

    plt.tight_layout(
        rect=[
            0,
            0.04,
            1,
            1
        ]
    )

    png_path = os.path.join(
        output_dir,
        "Figure_4_{}_ARG_Enrichment_Heatmap.png".format(
            prefix
        )
    )

    svg_path = os.path.join(
        output_dir,
        "Figure_4_{}_ARG_Enrichment_Heatmap.svg".format(
            prefix
        )
    )

    pdf_path = os.path.join(
        output_dir,
        "Figure_4_{}_ARG_Enrichment_Heatmap.pdf".format(
            prefix
        )
    )

    fig.savefig(
        png_path,
        dpi=FIG_DPI,
        bbox_inches="tight"
    )

    fig.savefig(
        svg_path,
        bbox_inches="tight"
    )

    fig.savefig(
        pdf_path,
        bbox_inches="tight"
    )

    plt.close(fig)

    print("\nHeatmap files saved:")

    print(png_path)
    print(svg_path)
    print(pdf_path)

    return (
        heatmap_data,
        heatmap_q_data
    )


# ============================================================
# 7. ANALYSIS FUNCTION
# ============================================================

def run_analysis(
    df,
    genome_type,
    prefix
):

    """
    Run the complete enrichment/depletion workflow
    independently for one genome type.
    """

    print("\n\n")
    print("=" * 80)
    print("ANALYSIS:", genome_type.upper())
    print("=" * 80)

    # --------------------------------------------------------
    # Output directory
    # --------------------------------------------------------

    output_dir = os.path.join(
        OUTPUT_BASE_DIR,
        prefix
    )

    os.makedirs(
        output_dir,
        exist_ok=True
    )

    # --------------------------------------------------------
    # Check subset
    # --------------------------------------------------------

    df = df.copy().reset_index(drop=True)

    n_genomes = len(df)

    print(
        "\nNumber of genomes:",
        n_genomes
    )

    if n_genomes == 0:

        print(
            "No genomes available. Analysis skipped."
        )

        return

    # --------------------------------------------------------
    # Source categories
    # --------------------------------------------------------

    observed_sources = (
        df["Source"]
        .value_counts()
    )

    actual_source_order = [
        source
        for source in SOURCE_ORDER
        if source in observed_sources.index
    ]

    for source in observed_sources.index:

        if source not in actual_source_order:

            actual_source_order.append(source)

    print("\nSource distribution:")

    print(
        observed_sources.to_string()
    )

    if len(actual_source_order) < 2:

        raise ValueError(
            "At least two isolation-source categories "
            "are required for the global source-association analysis."
        )

    # --------------------------------------------------------
    # Parse ARG lists
    # --------------------------------------------------------

    df["ARG_set"] = (
        df["ARG_list"]
        .apply(parse_arg_list)
    )

    df["ARG_number_parsed"] = (
        df["ARG_set"]
        .apply(len)
    )

    all_args = sorted(
        set().union(
            *df["ARG_set"].tolist()
        )
    )

    print(
        "\nTotal unique ARGs detected:",
        len(all_args)
    )

    # --------------------------------------------------------
    # ARG prevalence
    # --------------------------------------------------------

    arg_prevalence_rows = []

    for arg in all_args:

        count = sum(
            arg in arg_set
            for arg_set in df["ARG_set"]
        )

        arg_prevalence_rows.append(
            {
                "ARG": arg,
                "Number of genomes": count,
                "Overall prevalence (%)": (
                    count / n_genomes * 100
                )
            }
        )

    arg_prevalence = pd.DataFrame(
        arg_prevalence_rows,
        columns=[
            "ARG",
            "Number of genomes",
            "Overall prevalence (%)"
        ]
    )

    if len(arg_prevalence) > 0:

        arg_prevalence[
            "Overall prevalence (%)"
        ] = (
            arg_prevalence[
                "Overall prevalence (%)"
            ].round(2)
        )

        arg_prevalence = (
            arg_prevalence
            .sort_values(
                [
                    "Number of genomes",
                    "ARG"
                ],
                ascending=[
                    False,
                    True
                ]
            )
            .reset_index(drop=True)
        )

    # --------------------------------------------------------
    # Minimum prevalence filter
    # --------------------------------------------------------

    retained_args = (
        arg_prevalence[
            arg_prevalence[
                "Number of genomes"
            ] >= MIN_ARG_PREVALENCE
        ]["ARG"].tolist()
    )

    excluded_args = (
        arg_prevalence[
            arg_prevalence[
                "Number of genomes"
            ] < MIN_ARG_PREVALENCE
        ].copy()
    )

    print(
        "\nTotal unique ARGs:",
        len(arg_prevalence)
    )

    print(
        "ARGs retained (>= {} genomes):".format(
            MIN_ARG_PREVALENCE
        ),
        len(retained_args)
    )

    print(
        "ARGs excluded:",
        len(excluded_args)
    )

    # --------------------------------------------------------
    # Binary ARG matrix
    # --------------------------------------------------------

    binary_data = {}

    for arg in retained_args:

        binary_data[arg] = (
            df["ARG_set"]
            .apply(
                lambda x, target=arg:
                int(target in x)
            )
        )

    binary_arg_df = pd.DataFrame(
        binary_data,
        index=df.index
    )

    print(
        "\nBinary ARG matrix:",
        binary_arg_df.shape
    )

    # --------------------------------------------------------
    # Global chi-square tests
    # --------------------------------------------------------

    global_results = []

    for arg in retained_args:

        table = pd.crosstab(
            df["Source"],
            binary_arg_df[arg]
        )

        # Ensure both presence and absence columns exist.

        if 0 not in table.columns:
            table[0] = 0

        if 1 not in table.columns:
            table[1] = 0

        table = table[
            [0, 1]
        ]

        table = table.reindex(
            actual_source_order,
            fill_value=0
        )

        # A test cannot assess association if the ARG has
        # no variation in the subset.

        if (
            table[0].sum() == 0
            or
            table[1].sum() == 0
        ):

            global_results.append(
                {
                    "ARG": arg,
                    "Chi-square": np.nan,
                    "df": np.nan,
                    "Global_P": 1.0,
                    "Minimum_expected_frequency": np.nan,
                    "Expected_cells_below_5_percent": np.nan,
                    "Global_screened": False,
                    "Global_test_status": (
                        "Not tested: no presence/absence variation"
                    )
                }
            )

            continue

        chi2, p_value, dof, expected = (
            chi2_contingency(
                table.values,
                correction=False
            )
        )

        expected_below_5 = (
            (expected < 5).sum()
            /
            expected.size
            *
            100
        )

        global_results.append(
            {
                "ARG": arg,
                "Chi-square": chi2,
                "df": dof,
                "Global_P": p_value,
                "Minimum_expected_frequency": expected.min(),
                "Expected_cells_below_5_percent": (
                    expected_below_5
                ),
                "Global_screened": (
                    p_value < GLOBAL_SCREENING_P
                ),
                "Global_test_status": "Tested"
            }
        )

    global_results_df = pd.DataFrame(
        global_results
    )

    if len(global_results_df) > 0:

        global_results_df = (
            global_results_df
            .sort_values(
                "Global_P"
            )
            .reset_index(drop=True)
        )

    screened_args = (
        global_results_df[
            global_results_df[
                "Global_screened"
            ]
        ]["ARG"].tolist()
        if len(global_results_df) > 0
        else []
    )

    print(
        "\nARGs passing global P < {}:".format(
            GLOBAL_SCREENING_P
        ),
        len(screened_args)
    )

    # --------------------------------------------------------
    # Chi-square diagnostic
    # --------------------------------------------------------

    if len(global_results_df) > 0:

        tested_global = global_results_df[
            global_results_df["Global_test_status"] == "Tested"
        ]

        if len(tested_global) > 0:

            warning_count = (
                tested_global[
                    "Expected_cells_below_5_percent"
                ] > 20
            ).sum()

            print(
                "\nGlobal chi-square diagnostic:"
            )

            print(
                "ARGs with >20% expected cells below 5:",
                int(warning_count)
            )

            if warning_count > 0:

                print(
                    "WARNING: Some global chi-square tests "
                    "have sparse expected frequencies. "
                    "Interpret their screening results cautiously."
                )

    # --------------------------------------------------------
    # Post-hoc Fisher tests
    # --------------------------------------------------------

    posthoc_results = []

    for arg in screened_args:

        arg_present = (
            binary_arg_df[arg]
            .astype(int)
        )

        for source in actual_source_order:

            focal = (
                df["Source"] == source
            )

            a = int(
                (
                    focal
                    &
                    (arg_present == 1)
                ).sum()
            )

            b = int(
                (
                    focal
                    &
                    (arg_present == 0)
                ).sum()
            )

            c = int(
                (
                    (~focal)
                    &
                    (arg_present == 1)
                ).sum()
            )

            d = int(
                (
                    (~focal)
                    &
                    (arg_present == 0)
                ).sum()
            )

            raw_table = np.array(
                [
                    [a, b],
                    [c, d]
                ],
                dtype=int
            )

            fisher_or, fisher_p = (
                fisher_exact(
                    raw_table,
                    alternative="two-sided"
                )
            )

            odds_ratio, ci_lower, ci_upper = (
                haldane_or_ci(
                    a,
                    b,
                    c,
                    d
                )
            )

            posthoc_results.append(
                {
                    "ARG": arg,
                    "Source": source,

                    "Present_focal": a,
                    "Absent_focal": b,

                    "Present_other": c,
                    "Absent_other": d,

                    "Fisher_OR_raw": fisher_or,
                    "Fisher_P": fisher_p,

                    "OR_Haldane": odds_ratio,
                    "CI95_lower": ci_lower,
                    "CI95_upper": ci_upper
                }
            )

    posthoc_columns = [
        "ARG",
        "Source",
        "Present_focal",
        "Absent_focal",
        "Present_other",
        "Absent_other",
        "Fisher_OR_raw",
        "Fisher_P",
        "OR_Haldane",
        "CI95_lower",
        "CI95_upper"
    ]

    posthoc_df = pd.DataFrame(
        posthoc_results,
        columns=posthoc_columns
    )

    # --------------------------------------------------------
    # Benjamini-Hochberg FDR
    # --------------------------------------------------------

    if len(posthoc_df) > 0:

        reject, q_values, _, _ = multipletests(
            posthoc_df["Fisher_P"].values,
            alpha=FDR_THRESHOLD,
            method="fdr_bh"
        )

        posthoc_df["FDR_q"] = q_values

        posthoc_df["FDR_significant"] = reject

    else:

        posthoc_df["FDR_q"] = pd.Series(dtype=float)

        posthoc_df["FDR_significant"] = pd.Series(dtype=bool)

    # --------------------------------------------------------
    # Classification
    # --------------------------------------------------------

    posthoc_df["Classification"] = (
        posthoc_df.apply(
            classify_result,
            axis=1
        )
    )

    posthoc_df["Significance"] = (
        posthoc_df["FDR_q"].apply(
            significance_symbol
        )
    )

    # --------------------------------------------------------
    # Add global P values
    # --------------------------------------------------------

    if len(posthoc_df) > 0:

        posthoc_df = posthoc_df.merge(
            global_results_df[
                [
                    "ARG",
                    "Chi-square",
                    "df",
                    "Global_P"
                ]
            ],
            on="ARG",
            how="left"
        )

        posthoc_df = (
            posthoc_df
            .sort_values(
                [
                    "FDR_q",
                    "ARG",
                    "Source"
                ]
            )
            .reset_index(drop=True)
        )

    else:

        for column in [
            "Chi-square",
            "df",
            "Global_P"
        ]:
            posthoc_df[column] = pd.Series(dtype=float)

    # --------------------------------------------------------
    # Significant results
    # --------------------------------------------------------

    significant_results = posthoc_df[
        posthoc_df["FDR_q"] < FDR_THRESHOLD
    ].copy()

    enriched_results = significant_results[
        significant_results["OR_Haldane"] > 1
    ].copy()

    depleted_results = significant_results[
        significant_results["OR_Haldane"] < 1
    ].copy()

    print(
        "\nSignificant source-specific associations:",
        len(significant_results)
    )

    print(
        "Enriched:",
        len(enriched_results)
    )

    print(
        "Depleted:",
        len(depleted_results)
    )

    # --------------------------------------------------------
    # Source x ARG prevalence
    # --------------------------------------------------------

    source_arg_prevalence_rows = []

    source_arg_counts = []

    for arg in retained_args:

        for source in actual_source_order:

            focal = (
                df["Source"] == source
            )

            n_source = int(
                focal.sum()
            )

            n_present = int(
                (
                    focal
                    &
                    (binary_arg_df[arg] == 1)
                ).sum()
            )

            prevalence = (
                n_present / n_source * 100
                if n_source > 0
                else np.nan
            )

            source_arg_prevalence_rows.append(
                {
                    "ARG": arg,
                    "Source": source,
                    "Source_genomes": n_source,
                    "ARG_positive_genomes": n_present,
                    "Prevalence (%)": round(
                        prevalence,
                        2
                    )
                }
            )

            source_arg_counts.append(
                {
                    "ARG": arg,
                    "Source": source,
                    "ARG_positive": n_present,
                    "ARG_negative": n_source - n_present,
                    "Total": n_source
                }
            )

    source_arg_prevalence_df = pd.DataFrame(
        source_arg_prevalence_rows
    )

    source_arg_counts_df = pd.DataFrame(
        source_arg_counts
    )

    # --------------------------------------------------------
    # Heatmap
    # --------------------------------------------------------

    heatmap_results = create_heatmap(
        posthoc_df=posthoc_df,
        screened_args=screened_args,
        significant_results=significant_results,
        output_dir=output_dir,
        prefix=prefix
    )

    if heatmap_results is not None:

        heatmap_data, heatmap_q_data = heatmap_results

    else:

        heatmap_data = pd.DataFrame()

        heatmap_q_data = pd.DataFrame()

    # --------------------------------------------------------
    # Compact significant results
    # --------------------------------------------------------

    significant_columns = [
        "ARG",
        "Source",
        "Present_focal",
        "Absent_focal",
        "Present_other",
        "Absent_other",
        "OR_Haldane",
        "CI95_lower",
        "CI95_upper",
        "Fisher_P",
        "FDR_q",
        "Classification",
        "Chi-square",
        "df",
        "Global_P"
    ]

    if len(significant_results) > 0:

        significant_export = significant_results[
            significant_columns
        ].copy()

    else:

        significant_export = pd.DataFrame(
            columns=significant_columns
        )

    # --------------------------------------------------------
    # Binary matrix export
    # --------------------------------------------------------

    binary_export = binary_arg_df.copy()

    binary_export.insert(
        0,
        "Genome type",
        df["Genome type"]
    )

    binary_export.insert(
        0,
        "Source",
        df["Source"]
    )

    binary_export.insert(
        0,
        "Bacteria",
        df["Bacteria"]
    )

    # --------------------------------------------------------
    # Analysis parameters
    # --------------------------------------------------------

    parameters = pd.DataFrame(
        {
            "Parameter": [
                "Genome type",
                "Total genomes",
                "Number of isolation sources",
                "Minimum ARG prevalence",
                "Global screening P",
                "FDR threshold",
                "Confidence level",
                "Post-hoc test",
                "Global test",
                "OR correction",
                "CI method",
                "FDR method",
                "FDR correction scope"
            ],

            "Value": [
                genome_type,
                n_genomes,
                len(actual_source_order),
                MIN_ARG_PREVALENCE,
                GLOBAL_SCREENING_P,
                FDR_THRESHOLD,
                0.95,
                "Fisher's exact test",
                "Pearson chi-square",
                "Haldane +0.5",
                "Woolf log-normal",
                "Benjamini-Hochberg",
                "All post-hoc ARG-source tests within this genome type"
            ]
        }
    )

    # --------------------------------------------------------
    # Save Excel workbook
    # --------------------------------------------------------

    output_excel = os.path.join(
        output_dir,
        "Per_ARG_Enrichment_Results.xlsx"
    )

    with pd.ExcelWriter(
        output_excel,
        engine="openpyxl"
    ) as writer:

        arg_prevalence.to_excel(
            writer,
            sheet_name="ARG_prevalence",
            index=False
        )

        excluded_args.to_excel(
            writer,
            sheet_name="Excluded_ARGs",
            index=False
        )

        global_results_df.to_excel(
            writer,
            sheet_name="Global_chi_square",
            index=False
        )

        posthoc_df.to_excel(
            writer,
            sheet_name="Posthoc_Fisher_all",
            index=False
        )

        significant_export.to_excel(
            writer,
            sheet_name="Significant_results",
            index=False
        )

        enriched_results.to_excel(
            writer,
            sheet_name="Enriched_ARGs",
            index=False
        )

        depleted_results.to_excel(
            writer,
            sheet_name="Depleted_ARGs",
            index=False
        )

        source_arg_prevalence_df.to_excel(
            writer,
            sheet_name="Source_ARG_prevalence",
            index=False
        )

        source_arg_counts_df.to_excel(
            writer,
            sheet_name="Source_ARG_counts",
            index=False
        )

        binary_export.to_excel(
            writer,
            sheet_name="Binary_ARG_matrix",
            index=False
        )

        if not heatmap_data.empty:

            heatmap_data.to_excel(
                writer,
                sheet_name="Heatmap_log2_OR"
            )

        if not heatmap_q_data.empty:

            heatmap_q_data.to_excel(
                writer,
                sheet_name="Heatmap_FDR_q"
            )

        parameters.to_excel(
            writer,
            sheet_name="Analysis_parameters",
            index=False
        )

    print("\nResults saved:")

    print(output_excel)

    # --------------------------------------------------------
    # Final report
    # --------------------------------------------------------

    print("\n")
    print("-" * 80)

    print(
        "FINAL REPORT:",
        genome_type
    )

    print("-" * 80)

    print(
        "Total genomes:",
        n_genomes
    )

    print(
        "Total unique ARGs:",
        len(arg_prevalence)
    )

    print(
        "ARGs retained:",
        len(retained_args)
    )

    print(
        "ARGs passing global screening:",
        len(screened_args)
    )

    print(
        "Post-hoc tests:",
        len(posthoc_df)
    )

    print(
        "Significant associations:",
        len(significant_results)
    )

    print(
        "Enriched associations:",
        len(enriched_results)
    )

    print(
        "Depleted associations:",
        len(depleted_results)
    )

    return {
        "genome_type": genome_type,
        "n_genomes": n_genomes,
        "n_ARGs": len(arg_prevalence),
        "n_retained": len(retained_args),
        "n_screened": len(screened_args),
        "n_posthoc": len(posthoc_df),
        "n_significant": len(significant_results),
        "n_enriched": len(enriched_results),
        "n_depleted": len(depleted_results),
        "output_excel": output_excel
    }


# ============================================================
# 8. MAIN WORKFLOW
# ============================================================

def main():

    print("=" * 80)
    print("PER-ARG ENRICHMENT AND DEPLETION ANALYSIS")
    print("SEPARATE ISOLATE AND MAG ANALYSES")
    print("=" * 80)

    # --------------------------------------------------------
    # Load workbook
    # --------------------------------------------------------

    if not os.path.exists(INPUT_FILE):

        raise FileNotFoundError(
            "Input workbook not found:\n{}".format(
                INPUT_FILE
            )
        )

    df = pd.read_excel(
        INPUT_FILE,
        sheet_name=INPUT_SHEET
    )

    print(
        "\nRows loaded:",
        len(df)
    )

    # --------------------------------------------------------
    # Required columns
    # --------------------------------------------------------

    required_columns = [
        "Bacteria",
        "Source",
        "Genome type",
        "ARG_list"
    ]

    missing_columns = [
        col
        for col in required_columns
        if col not in df.columns
    ]

    if missing_columns:

        raise ValueError(
            "Missing required columns: {}".format(
                missing_columns
            )
        )

    # --------------------------------------------------------
    # Check total number of genomes
    # --------------------------------------------------------

    if len(df) != EXPECTED_TOTAL_N:

        warnings.warn(
            "Expected {} genomes, but found {}.".format(
                EXPECTED_TOTAL_N,
                len(df)
            )
        )

    else:

        print(
            "Confirmed total genome count:",
            EXPECTED_TOTAL_N
        )

    # --------------------------------------------------------
    # Normalize genome type
    # --------------------------------------------------------

    df["Genome_type_original"] = (
        df["Genome type"]
        .apply(normalize_text)
    )

    df["Genome type"] = (
        df["Genome type"]
        .apply(normalize_genome_type)
    )

    unknown_types = df[
        df["Genome type"] == ""
    ]["Genome_type_original"].value_counts()

    if len(unknown_types) > 0:

        print("\nUnrecognized genome-type values:")

        print(
            unknown_types.to_string()
        )

        raise ValueError(
            "Some genome-type values could not be classified. "
            "Check the Genome type column and update "
            "GENOME_TYPE_MAP before continuing."
        )

    print("\nGenome type distribution:")

    print(
        df["Genome type"].value_counts().to_string()
    )

    # --------------------------------------------------------
    # Normalize sources
    # --------------------------------------------------------

    df["Source"] = (
        df["Source"]
        .apply(normalize_text)
    )

    if (df["Source"] == "").any():

        raise ValueError(
            "Missing isolation-source values were detected."
        )

    # --------------------------------------------------------
    # Check expected genome-type counts
    # --------------------------------------------------------

    observed_isolate_n = int(
        (df["Genome type"] == "Isolate genome").sum()
    )

    observed_mag_n = int(
        (df["Genome type"] == "MAG").sum()
    )

    print("\nGenome-type count validation:")

    print(
        "Isolate genomes:",
        observed_isolate_n,
        "(expected {})".format(EXPECTED_ISOLATE_N)
    )

    print(
        "MAGs:",
        observed_mag_n,
        "(expected {})".format(EXPECTED_MAG_N)
    )

    if observed_isolate_n != EXPECTED_ISOLATE_N:

        warnings.warn(
            "The isolate genome count differs from the expected count."
        )

    if observed_mag_n != EXPECTED_MAG_N:

        warnings.warn(
            "The MAG count differs from the expected count."
        )

    if observed_isolate_n + observed_mag_n != len(df):

        raise ValueError(
            "Genome-type counts do not sum to the total dataset size."
        )

    # --------------------------------------------------------
    # Run isolate analysis
    # --------------------------------------------------------

    isolate_df = df[
        df["Genome type"] == "Isolate genome"
    ].copy()

    isolate_summary = run_analysis(
        df=isolate_df,
        genome_type="Isolate genome",
        prefix="Isolate_genomes"
    )

    # --------------------------------------------------------
    # Run MAG analysis
    # --------------------------------------------------------

    mag_df = df[
        df["Genome type"] == "MAG"
    ].copy()

    mag_summary = run_analysis(
        df=mag_df,
        genome_type="MAG",
        prefix="MAGs"
    )

    # --------------------------------------------------------
    # Combined summary
    # --------------------------------------------------------

    summary_rows = [
        isolate_summary,
        mag_summary
    ]

    summary_df = pd.DataFrame(
        summary_rows
    )

    summary_file = os.path.join(
        OUTPUT_BASE_DIR,
        "Genome_Type_Analysis_Summary.xlsx"
    )

    summary_df.to_excel(
        summary_file,
        index=False
    )

    # --------------------------------------------------------
    # Final message
    # --------------------------------------------------------

    print("\n\n")
    print("=" * 80)
    print("BOTH ANALYSES COMPLETED")
    print("=" * 80)

    print("\nIsolate analysis:")
    print(
        isolate_summary["output_excel"]
        if isolate_summary is not None
        else "Not completed"
    )

    print("\nMAG analysis:")
    print(
        mag_summary["output_excel"]
        if mag_summary is not None
        else "Not completed"
    )

    print("\nCombined analysis summary:")
    print(summary_file)

    print("\nOutput directory:")
    print(OUTPUT_BASE_DIR)

    print("\nDONE")


# ============================================================
# 9. EXECUTION
# ============================================================

if __name__ == "__main__":

    main()
