# =============================================================================
# ARG CO-OCCURRENCE NETWORK ANALYSIS
# =============================================================================
#
# Purpose
# -------
# Analyze ARG co-occurrence without pooling isolate genomes and
# metagenome-assembled genomes (MAGs).
#
# PRIMARY ANALYSIS
# ----------------
# 478 isolate genomes only.
#
# SENSITIVITY ANALYSIS
# --------------------
# 107 MAGs analyzed separately.
#
# No isolate + MAG pooled network is used as a primary result.
#
# Statistical framework
# ---------------------
# - Binary ARG presence/absence
# - ARG prevalence threshold applied separately within each genome type
# - Pairwise Fisher's exact tests
# - Odds ratio
# - Phi coefficient
# - Jaccard similarity
# - Co-occurrence enrichment
# - Benjamini-Hochberg FDR correction
# - Network edge:
#       FDR < 0.05
#       OR > 1
#       co-occurrence >= minimum threshold
#
# Outputs
# -------
# ARG_cooccurrence_network/
#
#   Primary isolate network:
#       01_isolate_ARG_binary_matrix.xlsx
#       02_isolate_pairwise_statistics.xlsx
#       03_isolate_significant_edges.xlsx
#       04_isolate_node_statistics.xlsx
#       05_isolate_ARG_cooccurrence_network.graphml
#       06_isolate_ARG_cooccurrence_network.png
#       07_isolate_ARG_cooccurrence_network.svg
#       08_isolate_ARG_cooccurrence_network.pdf
#
#   MAG sensitivity network:
#       09_MAG_ARG_binary_matrix.xlsx
#       10_MAG_pairwise_statistics.xlsx
#       11_MAG_significant_edges.xlsx
#       12_MAG_node_statistics.xlsx
#       13_MAG_ARG_cooccurrence_network.graphml
#       14_MAG_ARG_cooccurrence_network.png
#       15_MAG_ARG_cooccurrence_network.svg
#       16_MAG_ARG_cooccurrence_network.pdf
#
#   Cross-analysis:
#       17_network_edge_comparison.xlsx
#       18_network_summary.xlsx
#       19_README_summary.txt
#
# =============================================================================


# =============================================================================
# 1. IMPORTS
# =============================================================================

import os
import re
import math
import warnings
from itertools import combinations

import numpy as np
import pandas as pd

from scipy.stats import fisher_exact

import networkx as nx

import matplotlib.pyplot as plt


warnings.filterwarnings("ignore")


# =============================================================================
# 2. USER SETTINGS
# =============================================================================

INPUT_FILE = (
    r"D:\Projects\Iran native\Iran AMR\perfect merged excells"
    r"\Result1\ARG_burden_analysis_results.xlsx"
)

SHEET_NAME = "Genome_level"

OUTPUT_DIR = os.path.join(
    os.path.dirname(INPUT_FILE),
    "ARG_cooccurrence_network"
)

# -------------------------------------------------------------------------
# ARG prevalence threshold
# -------------------------------------------------------------------------
#
# Applied separately to:
#   1. isolate genomes
#   2. MAGs
#
# This prevents an ARG from being retained merely because it is common
# in the other genome type.
#
MIN_ARG_PREVALENCE = 5


# -------------------------------------------------------------------------
# Statistical threshold
# -------------------------------------------------------------------------

ALPHA = 0.05


# -------------------------------------------------------------------------
# Minimum observed co-occurrence required for a network edge
# -------------------------------------------------------------------------
#
# This prevents statistically significant edges supported by only one
# or two genomes from entering the network.
#
MIN_CO_OCCURRENCE = 3


# -------------------------------------------------------------------------
# Random seed
# -------------------------------------------------------------------------

RANDOM_SEED = 42


# -------------------------------------------------------------------------
# Figure resolution
# -------------------------------------------------------------------------

DPI = 600


# -------------------------------------------------------------------------
# Expected dataset structure
# -------------------------------------------------------------------------

EXPECTED_TOTAL_GENOMES = 585
EXPECTED_ISOLATES = 478
EXPECTED_MAGS = 107


# =============================================================================
# 3. CREATE OUTPUT DIRECTORY
# =============================================================================

os.makedirs(OUTPUT_DIR, exist_ok=True)

print("=" * 80)
print("ARG CO-OCCURRENCE NETWORK ANALYSIS")
print("ISOLATES AND MAGs ANALYZED SEPARATELY")
print("=" * 80)
print()

print("Input file:")
print(INPUT_FILE)
print()

print("Output directory:")
print(OUTPUT_DIR)
print()


# =============================================================================
# 4. HELPER FUNCTIONS
# =============================================================================

def normalize_arg_name(x):
    """
    Normalize ARG names without changing their biological identity.

    Only surrounding whitespace is removed.

    Examples:
        ' blaTEM ' -> 'blaTEM'
        'AcrF'     -> 'AcrF'
        'acrF'     -> 'acrF'

    Case is preserved intentionally.
    """

    if pd.isna(x):
        return None

    x = str(x).strip()

    if x == "":
        return None

    return x


# -----------------------------------------------------------------------------


def parse_arg_list(value):
    """
    Parse ARG_list into a set of ARG names.

    Supported delimiters:
        ;
        ,
        |
        newline
        tab

    Python-list-like strings are also accepted.

    Biological ARG labels are not harmonized automatically.
    Case is preserved.
    """

    if pd.isna(value):
        return set()

    text = str(value).strip()

    if not text:
        return set()

    text = text.replace("[", "")
    text = text.replace("]", "")
    text = text.replace("'", "")
    text = text.replace('"', "")

    parts = re.split(r"[;,|\n\t]+", text)

    args = set()

    for part in parts:

        part = normalize_arg_name(part)

        if part is not None:
            args.add(part)

    return args


# -----------------------------------------------------------------------------


def bh_fdr(pvalues):
    """
    Benjamini-Hochberg FDR correction.
    """

    pvalues = np.asarray(pvalues, dtype=float)

    n = len(pvalues)

    if n == 0:
        return np.array([])

    order = np.argsort(pvalues)

    ranked = pvalues[order]

    adjusted = np.empty(n, dtype=float)

    cumulative = 1.0

    for i in range(n - 1, -1, -1):

        rank = i + 1

        value = ranked[i] * n / rank

        cumulative = min(cumulative, value)

        adjusted[i] = cumulative

    result = np.empty(n, dtype=float)

    result[order] = adjusted

    return np.clip(result, 0, 1)


# -----------------------------------------------------------------------------


def calculate_phi(a, b, c, d):
    """
    Phi coefficient for a 2x2 table.

                  B=1     B=0

        A=1        a       b
        A=0        c       d
    """

    denominator = math.sqrt(
        (a + b) *
        (c + d) *
        (a + c) *
        (b + d)
    )

    if denominator == 0:
        return np.nan

    return ((a * d) - (b * c)) / denominator


# -----------------------------------------------------------------------------


def calculate_jaccard(a, b, c):
    """
    Jaccard similarity.

    a = both present
    b = A present / B absent
    c = A absent / B present
    """

    denominator = a + b + c

    if denominator == 0:
        return np.nan

    return a / denominator


# -----------------------------------------------------------------------------


def calculate_corrected_or(a, b, c, d):
    """
    Haldane-Anscombe corrected odds ratio.

    The correction is used only for stable OR reporting.

    Fisher's exact test is performed on the original
    uncorrected 2x2 table.
    """

    aa = a + 0.5
    bb = b + 0.5
    cc = c + 0.5
    dd = d + 0.5

    return (aa * dd) / (bb * cc)


# -----------------------------------------------------------------------------


def safe_float(x):

    try:

        value = float(x)

        if np.isfinite(value):
            return value

        return np.nan

    except Exception:

        return np.nan


# =============================================================================
# 5. LOAD DATA
# =============================================================================

print("Loading workbook...")

df = pd.read_excel(
    INPUT_FILE,
    sheet_name=SHEET_NAME
)

print("Rows loaded:", len(df))
print()


# =============================================================================
# 6. STRUCTURAL CHECKS
# =============================================================================

required_columns = [
    "Bacteria",
    "Accession number",
    "Genome type",
    "Size (Mb)",
    "Source",
    "ARG_list"
]

missing_columns = [
    col
    for col in required_columns
    if col not in df.columns
]

if missing_columns:

    raise ValueError(
        "The following required columns are missing:\n"
        + "\n".join(missing_columns)
    )


if len(df) != EXPECTED_TOTAL_GENOMES:

    print(
        "WARNING: Expected 585 genomes, but found:",
        len(df)
    )

else:

    print(
        "Confirmed:",
        EXPECTED_TOTAL_GENOMES,
        "curated genomes detected."
    )


print()


# =============================================================================
# 7. CLEAN GENOME TYPE
# =============================================================================

df["Genome_type_clean"] = (
    df["Genome type"]
    .fillna("")
    .astype(str)
    .str.strip()
)


print("Genome-type distribution:")

print(
    df["Genome_type_clean"]
    .value_counts(dropna=False)
)

print()


# =============================================================================
# 8. EXPLICITLY IDENTIFY ISOLATES AND MAGs
# =============================================================================

isolate_mask = (
    df["Genome_type_clean"]
    .str.casefold()
    .eq("isolate genome")
)

mag_mask = (
    df["Genome_type_clean"]
    .str.casefold()
    .eq("metagenome-assembled genome")
)


n_isolates = int(isolate_mask.sum())

n_mags = int(mag_mask.sum())


print("=" * 80)
print("GENOME-TYPE PARTITION")
print("=" * 80)

print("Total genomes:", len(df))
print("Isolate genomes:", n_isolates)
print("MAGs:", n_mags)

print()


if n_isolates != EXPECTED_ISOLATES:

    print(
        "WARNING: Expected",
        EXPECTED_ISOLATES,
        "isolates but detected",
        n_isolates
    )


if n_mags != EXPECTED_MAGS:

    print(
        "WARNING: Expected",
        EXPECTED_MAGS,
        "MAGs but detected",
        n_mags
    )


if n_isolates + n_mags != len(df):

    print()
    print(
        "WARNING: Some genomes have an unrecognized Genome type."
    )

    print(
        df.loc[
            ~(isolate_mask | mag_mask),
            ["Bacteria", "Accession number", "Genome type"]
        ].to_string(index=False)
    )


print()


# =============================================================================
# 9. PARSE ARG LIST
# =============================================================================

print("Parsing ARG_list...")

df["_ARG_SET"] = (
    df["ARG_list"]
    .apply(parse_arg_list)
)

print("ARG parsing completed.")

print()


# =============================================================================
# 10. ALL ARG PREVALENCE
# =============================================================================

all_args = sorted(
    set().union(
        *df["_ARG_SET"].tolist()
    )
)


print(
    "Total unique ARG labels before prevalence filtering:",
    len(all_args)
)

print()


# =============================================================================
# 11. CORE ANALYSIS FUNCTION
# =============================================================================

def run_network_analysis(
    input_df,
    analysis_label,
    binary_matrix_filename,
    pairwise_filename,
    edges_filename,
    node_filename,
    graphml_filename,
    png_filename,
    svg_filename,
    pdf_filename
):
    """
    Run ARG co-occurrence network analysis on one genome-type subset.

    This function is deliberately independent for isolates and MAGs.
    """

    print()
    print("=" * 80)
    print(
        "RUNNING NETWORK:",
        analysis_label
    )
    print("=" * 80)
    print()

    n_genomes = len(input_df)

    print(
        "Genomes included:",
        n_genomes
    )

    if n_genomes == 0:

        print(
            "No genomes available. Analysis skipped."
        )

        return {
            "label": analysis_label,
            "n_genomes": 0,
            "retained_args": [],
            "pairwise": pd.DataFrame(),
            "edges": pd.DataFrame(),
            "node_stats": pd.DataFrame(),
            "graph": nx.Graph()
        }


    # -------------------------------------------------------------------------
    # ARG prevalence
    # -------------------------------------------------------------------------

    arg_prevalence = {}

    for arg in all_args:

        count = sum(
            arg in arg_set
            for arg_set in input_df["_ARG_SET"]
        )

        arg_prevalence[arg] = count


    prevalence_table = (
        pd.DataFrame(
            {
                "ARG": list(arg_prevalence.keys()),
                "Genome_count": list(
                    arg_prevalence.values()
                )
            }
        )
        .sort_values(
            ["Genome_count", "ARG"],
            ascending=[False, True]
        )
        .reset_index(drop=True)
    )


    # -------------------------------------------------------------------------
    # Prevalence filter
    # -------------------------------------------------------------------------

    retained_args = sorted(
        [
            arg
            for arg, count in arg_prevalence.items()
            if count >= MIN_ARG_PREVALENCE
        ]
    )


    excluded_args = sorted(
        [
            arg
            for arg, count in arg_prevalence.items()
            if count < MIN_ARG_PREVALENCE
        ]
    )


    print(
        "ARGs retained:",
        len(retained_args)
    )

    print(
        "ARGs excluded:",
        len(excluded_args)
    )

    print()


    if len(retained_args) < 2:

        print(
            "Fewer than two ARGs passed the prevalence threshold."
        )

        return {
            "label": analysis_label,
            "n_genomes": n_genomes,
            "retained_args": retained_args,
            "pairwise": pd.DataFrame(),
            "edges": pd.DataFrame(),
            "node_stats": pd.DataFrame(),
            "graph": nx.Graph()
        }


    # -------------------------------------------------------------------------
    # Binary ARG matrix
    # -------------------------------------------------------------------------

    arg_matrix = pd.DataFrame(
        {
            arg: input_df["_ARG_SET"].apply(
                lambda x, a=arg: int(a in x)
            )
            for arg in retained_args
        },
        index=input_df.index
    )


    binary_metadata_columns = [
        "Bacteria",
        "Accession number",
        "BioProject accession",
        "BioSample accession",
        "Assembly level",
        "Sample",
        "Location",
        "Host",
        "Genome type",
        "Size (Mb)",
        "CheckM completeness",
        "CheckM contamination",
        "Source"
    ]


    available_metadata_columns = [
        col
        for col in binary_metadata_columns
        if col in input_df.columns
    ]


    binary_matrix = pd.concat(
        [
            input_df[
                available_metadata_columns
            ].reset_index(drop=True),

            arg_matrix.reset_index(drop=True)
        ],
        axis=1
    )


    binary_matrix.to_excel(
        os.path.join(
            OUTPUT_DIR,
            binary_matrix_filename
        ),
        index=False
    )


    # -------------------------------------------------------------------------
    # Pairwise Fisher exact tests
    # -------------------------------------------------------------------------

    print("Running pairwise Fisher exact tests...")

    pair_results = []

    for arg_a, arg_b in combinations(
        retained_args,
        2
    ):

        A = arg_matrix[arg_a].values

        B = arg_matrix[arg_b].values


        # 2x2 table
        #
        #                 B=1      B=0
        # A=1              a        b
        # A=0              c        d
        #

        a = int(
            np.sum(
                (A == 1) &
                (B == 1)
            )
        )

        b = int(
            np.sum(
                (A == 1) &
                (B == 0)
            )
        )

        c = int(
            np.sum(
                (A == 0) &
                (B == 1)
            )
        )

        d = int(
            np.sum(
                (A == 0) &
                (B == 0)
            )
        )


        contingency = [
            [a, b],
            [c, d]
        ]


        # Fisher exact test
        fisher_or, p_value = fisher_exact(
            contingency,
            alternative="two-sided"
        )


        # Corrected OR
        corrected_or = calculate_corrected_or(
            a,
            b,
            c,
            d
        )


        # Phi
        phi = calculate_phi(
            a,
            b,
            c,
            d
        )


        # Jaccard
        jaccard = calculate_jaccard(
            a,
            b,
            c
        )


        # Expected co-occurrence
        expected_cooccurrence = (
            (a + b) *
            (a + c)
        ) / n_genomes


        if expected_cooccurrence > 0:

            cooccurrence_enrichment = (
                a /
                expected_cooccurrence
            )

        else:

            cooccurrence_enrichment = np.nan


        prevalence_a = int(A.sum())

        prevalence_b = int(B.sum())


        pair_results.append(
            {
                "Genome_set": analysis_label,

                "ARG_A": arg_a,

                "ARG_B": arg_b,

                "ARG_A_prevalence":
                    prevalence_a,

                "ARG_B_prevalence":
                    prevalence_b,

                "Co_occurrence":
                    a,

                "A_only":
                    b,

                "B_only":
                    c,

                "Neither":
                    d,

                "Expected_cooccurrence":
                    expected_cooccurrence,

                "Co_occurrence_enrichment":
                    cooccurrence_enrichment,

                "Jaccard":
                    jaccard,

                "Phi":
                    phi,

                "OR_Fisher":
                    fisher_or,

                "OR_corrected":
                    corrected_or,

                "P_value":
                    p_value
            }
        )


    pairwise = pd.DataFrame(
        pair_results
    )


    # -------------------------------------------------------------------------
    # BH correction
    # -------------------------------------------------------------------------

    pairwise["FDR_BH"] = bh_fdr(
        pairwise["P_value"].values
    )


    pairwise["Significant_FDR"] = (
        pairwise["FDR_BH"] < ALPHA
    )


    pairwise["Positive_association"] = (
        pairwise["OR_corrected"] > 1
    )


    pairwise["Network_edge"] = (
        (pairwise["FDR_BH"] < ALPHA)
        &
        (pairwise["OR_corrected"] > 1)
        &
        (
            pairwise["Co_occurrence"]
            >= MIN_CO_OCCURRENCE
        )
    )


    pairwise = pairwise.sort_values(
        [
            "Network_edge",
            "FDR_BH",
            "P_value",
            "Co_occurrence"
        ],
        ascending=[
            False,
            True,
            True,
            False
        ]
    ).reset_index(drop=True)


    # -------------------------------------------------------------------------
    # Save pairwise table
    # -------------------------------------------------------------------------

    pairwise.to_excel(
        os.path.join(
            OUTPUT_DIR,
            pairwise_filename
        ),
        index=False
    )


    # -------------------------------------------------------------------------
    # Significant network edges
    # -------------------------------------------------------------------------

    significant_edges = (
        pairwise[
            pairwise["Network_edge"]
        ]
        .copy()
        .sort_values(
            [
                "FDR_BH",
                "Co_occurrence"
            ],
            ascending=[
                True,
                False
            ]
        )
    )


    significant_edges.to_excel(
        os.path.join(
            OUTPUT_DIR,
            edges_filename
        ),
        index=False
    )


    # -------------------------------------------------------------------------
    # Build network
    # -------------------------------------------------------------------------

    G = nx.Graph()


    # All retained ARGs are nodes, including isolated nodes.
    for arg in retained_args:

        prevalence = int(
            arg_prevalence[arg]
        )

        # IMPORTANT:
        #
        # arg_prevalence was calculated for the current subset.
        #
        # Therefore nodes represent only the genome set being analyzed.

        G.add_node(
            arg,
            prevalence=prevalence,
            prevalence_fraction=(
                prevalence /
                n_genomes
            )
        )


    # Add statistically supported positive edges
    for _, row in significant_edges.iterrows():

        G.add_edge(
            row["ARG_A"],
            row["ARG_B"],

            cooccurrence=int(
                row["Co_occurrence"]
            ),

            expected_cooccurrence=float(
                row["Expected_cooccurrence"]
            ),

            cooccurrence_enrichment=float(
                row["Co_occurrence_enrichment"]
            ),

            jaccard=float(
                row["Jaccard"]
            ),

            phi=float(
                row["Phi"]
            ),

            odds_ratio=float(
                row["OR_corrected"]
            ),

            fisher_or=float(
                row["OR_Fisher"]
            ),

            p_value=float(
                row["P_value"]
            ),

            fdr=float(
                row["FDR_BH"]
            )
        )


    # -------------------------------------------------------------------------
    # Node statistics
    # -------------------------------------------------------------------------

    node_rows = []


    for node in G.nodes():

        neighbors = list(
            G.neighbors(node)
        )

        degree = G.degree(node)

        weighted_degree_phi = 0.0


        for neighbor in neighbors:

            edge_data = G.get_edge_data(
                node,
                neighbor
            )

            if edge_data is not None:

                phi_value = edge_data.get(
                    "phi",
                    0
                )

                if np.isfinite(phi_value):

                    weighted_degree_phi += abs(
                        phi_value
                    )


        node_rows.append(
            {
                "Genome_set":
                    analysis_label,

                "ARG":
                    node,

                "Genome_count":
                    int(
                        arg_prevalence[node]
                    ),

                "Prevalence_percent":
                    (
                        100 *
                        arg_prevalence[node] /
                        n_genomes
                    ),

                "Degree":
                    degree,

                "Weighted_degree_abs_phi":
                    weighted_degree_phi
            }
        )


    node_stats = (
        pd.DataFrame(node_rows)
        .sort_values(
            [
                "Degree",
                "Genome_count"
            ],
            ascending=[
                False,
                False
            ]
        )
        .reset_index(drop=True)
    )


    node_stats.to_excel(
        os.path.join(
            OUTPUT_DIR,
            node_filename
        ),
        index=False
    )


    # -------------------------------------------------------------------------
    # GraphML
    # -------------------------------------------------------------------------

    nx.write_graphml(
        G,
        os.path.join(
            OUTPUT_DIR,
            graphml_filename
        )
    )


    # -------------------------------------------------------------------------
    # Network figure
    # -------------------------------------------------------------------------

    print("Drawing network...")

    fig = plt.figure(
        figsize=(14, 12)
    )


    if G.number_of_edges() > 0:

        pos = nx.spring_layout(
            G,
            seed=RANDOM_SEED,
            k=1.3 /
              math.sqrt(
                  max(
                      G.number_of_nodes(),
                      1
                  )
              ),
            iterations=500
        )


        # Node size based on ARG prevalence
        node_sizes = []

        for node in G.nodes():

            prevalence = (
                arg_prevalence[node]
            )

            size = (
                350
                +
                1800 *
                math.sqrt(
                    prevalence /
                    n_genomes
                )
            )

            node_sizes.append(
                size
            )


        # Edge width based on absolute phi
        edge_widths = []

        for u, v, data in G.edges(
            data=True
        ):

            phi_value = abs(
                data.get(
                    "phi",
                    0
                )
            )

            width = (
                1.0
                +
                5.0 *
                phi_value
            )

            edge_widths.append(
                width
            )


        nx.draw_networkx_nodes(
            G,
            pos,

            node_size=node_sizes,

            alpha=0.90,

            linewidths=1.0,

            edgecolors="black"
        )


        nx.draw_networkx_edges(
            G,
            pos,

            width=edge_widths,

            alpha=0.65
        )


        nx.draw_networkx_labels(
            G,
            pos,

            font_size=8,

            font_weight="bold"
        )


    else:

        plt.text(
            0.5,
            0.5,

            (
                "No statistically supported "
                "ARG co-occurrence edges"
            ),

            ha="center",
            va="center",

            fontsize=16
        )


    plt.title(
        (
            "ARG Co-occurrence Network — "
            + analysis_label
        ),

        fontsize=18,

        fontweight="bold"
    )


    plt.axis("off")

    plt.tight_layout()


    # -------------------------------------------------------------------------
    # PNG
    # -------------------------------------------------------------------------

    plt.savefig(
        os.path.join(
            OUTPUT_DIR,
            png_filename
        ),

        dpi=DPI,

        bbox_inches="tight"
    )


    # -------------------------------------------------------------------------
    # SVG
    # -------------------------------------------------------------------------
    #
    # SVG is vector format and is therefore preferred for manuscript
    # figures and subsequent editing in Illustrator/Inkscape.
    #

    plt.savefig(
        os.path.join(
            OUTPUT_DIR,
            svg_filename
        ),

        format="svg",

        bbox_inches="tight"
    )


    # -------------------------------------------------------------------------
    # PDF
    # -------------------------------------------------------------------------

    plt.savefig(
        os.path.join(
            OUTPUT_DIR,
            pdf_filename
        ),

        format="pdf",

        bbox_inches="tight"
    )


    plt.close(fig)


    # -------------------------------------------------------------------------
    # Console summary
    # -------------------------------------------------------------------------

    print()
    print(
        "Network:",
        analysis_label
    )

    print(
        "Genomes:",
        n_genomes
    )

    print(
        "ARGs retained:",
        len(retained_args)
    )

    print(
        "ARG pairs tested:",
        len(pairwise)
    )

    print(
        "FDR-significant pairs:",
        int(
            pairwise[
                "Significant_FDR"
            ].sum()
        )
    )

    print(
        "Primary network edges:",
        int(
            pairwise[
                "Network_edge"
            ].sum()
        )
    )

    print(
        "Network nodes:",
        G.number_of_nodes()
    )

    print(
        "Network connected edges:",
        G.number_of_edges()
    )

    print()


    return {
        "label": analysis_label,

        "n_genomes":
            n_genomes,

        "retained_args":
            retained_args,

        "pairwise":
            pairwise,

        "edges":
            significant_edges,

        "node_stats":
            node_stats,

        "graph":
            G
    }


# =============================================================================
# 12. CREATE ISOLATE AND MAG DATASETS
# =============================================================================

isolates = (
    df.loc[isolate_mask]
    .copy()
    .reset_index(drop=True)
)

mags = (
    df.loc[mag_mask]
    .copy()
    .reset_index(drop=True)
)


# =============================================================================
# 13. PRIMARY ANALYSIS — ISOLATE GENOMES
# =============================================================================
#
# This is the manuscript primary network.
#
# MAGs are explicitly excluded.
#
# =============================================================================

isolate_results = run_network_analysis(
    input_df=isolates,

    analysis_label="Isolate genomes",

    binary_matrix_filename=
        "01_isolate_ARG_binary_matrix.xlsx",

    pairwise_filename=
        "02_isolate_pairwise_statistics.xlsx",

    edges_filename=
        "03_isolate_significant_edges.xlsx",

    node_filename=
        "04_isolate_node_statistics.xlsx",

    graphml_filename=
        "05_isolate_ARG_cooccurrence_network.graphml",

    png_filename=
        "06_isolate_ARG_cooccurrence_network.png",

    svg_filename=
        "07_isolate_ARG_cooccurrence_network.svg",

    pdf_filename=
        "08_isolate_ARG_cooccurrence_network.pdf"
)


# =============================================================================
# 14. SENSITIVITY ANALYSIS — MAGs ONLY
# =============================================================================
#
# MAGs are analyzed independently.
#
# This is NOT a pooled isolate+MAG analysis.
#
# =============================================================================

mag_results = run_network_analysis(
    input_df=mags,

    analysis_label="MAGs",

    binary_matrix_filename=
        "09_MAG_ARG_binary_matrix.xlsx",

    pairwise_filename=
        "10_MAG_pairwise_statistics.xlsx",

    edges_filename=
        "11_MAG_significant_edges.xlsx",

    node_filename=
        "12_MAG_node_statistics.xlsx",

    graphml_filename=
        "13_MAG_ARG_cooccurrence_network.graphml",

    png_filename=
        "14_MAG_ARG_cooccurrence_network.png",

    svg_filename=
        "15_MAG_ARG_cooccurrence_network.svg",

    pdf_filename=
        "16_MAG_ARG_cooccurrence_network.pdf"
)


# =============================================================================
# 15. COMPARE ISOLATE AND MAG NETWORK EDGES
# =============================================================================

print("=" * 80)
print("COMPARING ISOLATE AND MAG NETWORKS")
print("=" * 80)
print()


isolate_edges = isolate_results["edges"].copy()

mag_edges = mag_results["edges"].copy()


def make_edge_key(row):

    return tuple(
        sorted(
            [
                str(row["ARG_A"]),
                str(row["ARG_B"])
            ]
        )
    )


isolate_edge_keys = set()

for _, row in isolate_edges.iterrows():

    isolate_edge_keys.add(
        make_edge_key(row)
    )


mag_edge_keys = set()

for _, row in mag_edges.iterrows():

    mag_edge_keys.add(
        make_edge_key(row)
    )


shared_edges = (
    isolate_edge_keys &
    mag_edge_keys
)

isolate_specific_edges = (
    isolate_edge_keys -
    mag_edge_keys
)

mag_specific_edges = (
    mag_edge_keys -
    isolate_edge_keys
)


comparison_rows = []


all_edge_keys = sorted(
    isolate_edge_keys |
    mag_edge_keys
)


for edge_key in all_edge_keys:

    arg_a = edge_key[0]

    arg_b = edge_key[1]


    isolate_row = isolate_edges[
        (
            isolate_edges["ARG_A"].astype(str)
            .combine(
                isolate_edges["ARG_B"].astype(str),
                lambda x, y:
                    tuple(sorted([x, y]))
            )
            == edge_key
        )
    ]


    mag_row = mag_edges[
        (
            mag_edges["ARG_A"].astype(str)
            .combine(
                mag_edges["ARG_B"].astype(str),
                lambda x, y:
                    tuple(sorted([x, y]))
            )
            == edge_key
        )
    ]


    isolate_fdr = np.nan

    isolate_or = np.nan

    isolate_cooccurrence = np.nan


    if len(isolate_row) > 0:

        isolate_fdr = float(
            isolate_row.iloc[0]["FDR_BH"]
        )

        isolate_or = float(
            isolate_row.iloc[0]["OR_corrected"]
        )

        isolate_cooccurrence = int(
            isolate_row.iloc[0]["Co_occurrence"]
        )


    mag_fdr = np.nan

    mag_or = np.nan

    mag_cooccurrence = np.nan


    if len(mag_row) > 0:

        mag_fdr = float(
            mag_row.iloc[0]["FDR_BH"]
        )

        mag_or = float(
            mag_row.iloc[0]["OR_corrected"]
        )

        mag_cooccurrence = int(
            mag_row.iloc[0]["Co_occurrence"]
        )


    if edge_key in shared_edges:

        classification = "Shared"

    elif edge_key in isolate_specific_edges:

        classification = "Isolate-specific"

    else:

        classification = "MAG-specific"


    comparison_rows.append(
        {
            "ARG_A":
                arg_a,

            "ARG_B":
                arg_b,

            "Classification":
                classification,

            "Isolate_cooccurrence":
                isolate_cooccurrence,

            "Isolate_OR":
                isolate_or,

            "Isolate_FDR":
                isolate_fdr,

            "MAG_cooccurrence":
                mag_cooccurrence,

            "MAG_OR":
                mag_or,

            "MAG_FDR":
                mag_fdr
        }
    )


edge_comparison = pd.DataFrame(
    comparison_rows
)


edge_comparison.to_excel(
    os.path.join(
        OUTPUT_DIR,
        "17_network_edge_comparison.xlsx"
    ),
    index=False
)


# =============================================================================
# 16. NETWORK SUMMARY
# =============================================================================

summary_rows = [
    {
        "Genome_set":
            "All curated genomes",

        "Genome_count":
            len(df),

        "ARGs_retained":
            np.nan,

        "ARG_pairs_tested":
            np.nan,

        "FDR_significant_pairs":
            np.nan,

        "Network_edges":
            np.nan
    },

    {
        "Genome_set":
            "Isolate genomes — PRIMARY",

        "Genome_count":
            isolate_results["n_genomes"],

        "ARGs_retained":
            len(
                isolate_results["retained_args"]
            ),

        "ARG_pairs_tested":
            len(
                isolate_results["pairwise"]
            ),

        "FDR_significant_pairs":
            int(
                isolate_results["pairwise"][
                    "Significant_FDR"
                ].sum()
            ),

        "Network_edges":
            len(
                isolate_results["edges"]
            )
    },

    {
        "Genome_set":
            "MAGs — SENSITIVITY",

        "Genome_count":
            mag_results["n_genomes"],

        "ARGs_retained":
            len(
                mag_results["retained_args"]
            ),

        "ARG_pairs_tested":
            len(
                mag_results["pairwise"]
            ),

        "FDR_significant_pairs":
            int(
                mag_results["pairwise"][
                    "Significant_FDR"
                ].sum()
            ),

        "Network_edges":
            len(
                mag_results["edges"]
            )
    }
]


network_summary = pd.DataFrame(
    summary_rows
)


network_summary.to_excel(
    os.path.join(
        OUTPUT_DIR,
        "18_network_summary.xlsx"
    ),
    index=False
)


# =============================================================================
# 17. README / METHODS SUMMARY
# =============================================================================

summary_lines = []

summary_lines.append(
    "ARG CO-OCCURRENCE NETWORK ANALYSIS"
)

summary_lines.append(
    "=" * 70
)

summary_lines.append("")

summary_lines.append(
    "Dataset"
)

summary_lines.append(
    "Total curated genomes: {}".format(
        len(df)
    )
)

summary_lines.append(
    "Isolate genomes: {}".format(
        n_isolates
    )
)

summary_lines.append(
    "MAGs: {}".format(
        n_mags
    )
)

summary_lines.append("")

summary_lines.append(
    "Primary analysis"
)

summary_lines.append(
    "The primary ARG co-occurrence network was constructed "
    "using isolate genomes only."
)

summary_lines.append(
    "MAGs were excluded from the primary network and "
    "were not pooled with isolate genomes."
)

summary_lines.append("")

summary_lines.append(
    "MAG sensitivity analysis"
)

summary_lines.append(
    "MAGs were analyzed separately as an independent "
    "sensitivity network."
)

summary_lines.append("")

summary_lines.append(
    "Statistical framework"
)

summary_lines.append(
    "Binary ARG presence/absence"
)

summary_lines.append(
    "Minimum ARG prevalence: {}".format(
        MIN_ARG_PREVALENCE
    )
)

summary_lines.append(
    "Pairwise Fisher exact tests"
)

summary_lines.append(
    "Benjamini-Hochberg FDR correction"
)

summary_lines.append(
    "Network criterion: FDR < 0.05, OR > 1, "
    "and co-occurrence >= {}".format(
        MIN_CO_OCCURRENCE
    )
)

summary_lines.append("")

summary_lines.append(
    "Primary isolate network"
)

summary_lines.append(
    "ARGs retained: {}".format(
        len(
            isolate_results["retained_args"]
        )
    )
)

summary_lines.append(
    "Pairs tested: {}".format(
        len(
            isolate_results["pairwise"]
        )
    )
)

summary_lines.append(
    "FDR-significant pairs: {}".format(
        int(
            isolate_results["pairwise"][
                "Significant_FDR"
            ].sum()
        )
    )
)

summary_lines.append(
    "Network edges: {}".format(
        len(
            isolate_results["edges"]
        )
    )
)

summary_lines.append("")

summary_lines.append(
    "MAG sensitivity network"
)

summary_lines.append(
    "ARGs retained: {}".format(
        len(
            mag_results["retained_args"]
        )
    )
)

summary_lines.append(
    "Pairs tested: {}".format(
        len(
            mag_results["pairwise"]
        )
    )
)

summary_lines.append(
    "FDR-significant pairs: {}".format(
        int(
            mag_results["pairwise"][
                "Significant_FDR"
            ].sum()
        )
    )
)

summary_lines.append(
    "Network edges: {}".format(
        len(
            mag_results["edges"]
        )
    )
)

summary_lines.append("")

summary_lines.append(
    "Network interpretation"
)

summary_lines.append(
    "Edges represent statistically supported positive "
    "ARG associations based on pairwise Fisher exact tests."
)

summary_lines.append(
    "The network does NOT demonstrate physical linkage, "
    "co-localization, plasmid carriage, horizontal transfer, "
    "or a shared mobile genetic element."
)

summary_lines.append(
    "The MAG network is a separate sensitivity analysis "
    "and should not be interpreted as a pooled estimate "
    "with isolate genomes."
)

summary_lines.append("")

summary_lines.append(
    "SVG figures"
)

summary_lines.append(
    "The isolate and MAG networks were exported as SVG "
    "vector graphics for manuscript preparation."
)


summary_text = "\n".join(
    summary_lines
)


with open(
    os.path.join(
        OUTPUT_DIR,
        "19_README_summary.txt"
    ),
    "w",
    encoding="utf-8"
) as f:

    f.write(
        summary_text
    )


# =============================================================================
# 18. FINAL CONSOLE OUTPUT
# =============================================================================

print()
print("=" * 80)
print("ANALYSIS COMPLETE")
print("=" * 80)
print()

print(summary_text)

print()

print("Output directory:")
print(OUTPUT_DIR)

print()

print("Primary figure:")
print(
    os.path.join(
        OUTPUT_DIR,
        "07_isolate_ARG_cooccurrence_network.svg"
    )
)

print()

print("MAG sensitivity figure:")
print(
    os.path.join(
        OUTPUT_DIR,
        "15_MAG_ARG_cooccurrence_network.svg"
    )
)

print()

print("=" * 80)
print("IMPORTANT")
print("=" * 80)

print(
    """
The primary ARG co-occurrence network uses isolate genomes only.

MAGs are analyzed independently in a separate sensitivity network.

Therefore, no ARG co-occurrence estimate in the primary network
is based on pooling isolate genomes and MAGs.

Network edges represent statistical ARG associations only.
They do not demonstrate physical linkage, co-localization,
plasmid carriage, horizontal transfer, or a common mobile
genetic element.
"""
)

print()
print("Done.")
