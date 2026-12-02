
"""
Taxonomy- and BioProject-restricted Indicator ARG Analysis (IndVal)
===================================================================

Primary analysis:
    Isolate genomes (expected n = 478)

Supplementary analysis:
    MAGs (expected n = 107)

Reviewer-related methodological change:
    Source labels are permuted only within species x BioProject strata.
    This preserves the observed source composition within each
    species-BioProject combination.

IndVal for binary ARG data:
    Specificity = source-specific ARG prevalence /
                  sum of source-specific ARG prevalences

    Fidelity = source-specific ARG prevalence

    IndVal = Specificity x Fidelity x 100

Statistical testing:
    4,999 restricted permutations
    Maximum IndVal across sources calculated for each ARG
    One permutation-derived P value per ARG
    Benjamini-Hochberg FDR correction across ARGs
    P and q values assigned only to the source with maximum
    observed IndVal for that ARG

No minimum ARG prevalence filter is applied.

Python compatibility:
    Python 3.8+

Required packages:
    pandas, numpy, matplotlib, openpyxl
"""

import os
import re
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# 1. USER SETTINGS
# ============================================================

INPUT_FILE = (
    r"D:\Projects\Iran native\Iran AMR\perfect merged excells"
    r"\Result1\ARG_burden_analysis_results.xlsx"
)

INPUT_SHEET = "Genome_level"

OUTPUT_DIR = (
    r"D:\Projects\Iran native\Iran AMR\perfect merged excells"
    r"\Result1\IndVal_Analysis"
)

# Dataset columns
ARG_COLUMN = "ARG_list"
SOURCE_COLUMN = "Source"
GENOME_TYPE_COLUMN = "Genome type"
TAXONOMY_COLUMN = "Bacteria"
BIOPROJECT_COLUMN = "BioProject accession"
ACCESSION_COLUMN = "Accession number"

# Expected genome numbers
EXPECTED_TOTAL = 585
EXPECTED_ISOLATES = 478
EXPECTED_MAGS = 107

# IndVal settings
N_PERMUTATIONS = 4999
RANDOM_SEED = 42
FDR_THRESHOLD = 0.05

# IndVal is calculated for every detected ARG.
# No minimum prevalence filter is applied.

# Figure settings
FIGURE_DPI = 300
FIGURE_FORMATS = ["png", "svg", "pdf"]

# Output directories
ISOLATE_DIR = os.path.join(
    OUTPUT_DIR,
    "Isolate_genomes"
)

MAG_DIR = os.path.join(
    OUTPUT_DIR,
    "MAGs"
)


# ============================================================
# 2. GENERAL FUNCTIONS
# ============================================================

def create_directory(path):

    if not os.path.exists(path):
        os.makedirs(path)


def save_figure(fig, output_prefix):

    for extension in FIGURE_FORMATS:

        fig.savefig(
            output_prefix + "." + extension,
            dpi=FIGURE_DPI,
            bbox_inches="tight"
        )

    plt.close(fig)


def normalize_genome_type(value):

    if pd.isna(value):
        return None

    value = str(value).strip().lower()

    mapping = {

        "isolate genome": "Isolate genome",
        "isolate genomes": "Isolate genome",
        "isolate": "Isolate genome",

        "metagenome-assembled genome": "MAG",
        "metagenome assembled genome": "MAG",
        "metagenome-assembled genomes": "MAG",
        "metagenome assembled genomes": "MAG",
        "mag": "MAG",
        "mags": "MAG"
    }

    return mapping.get(value)


def parse_arg_list(value):

    """
    Convert an ARG_list cell into a set of unique ARG identifiers.

    Each ARG is counted once per genome.

    Original ARG names are preserved.
    """

    if pd.isna(value):
        return set()

    value = str(value).strip()

    if not value:
        return set()

    entries = re.split(r"[;|,\n\r]+", value)

    return set(
        gene.strip()
        for gene in entries
        if gene.strip()
    )


# ============================================================
# 3. SPECIES IDENTIFICATION
# ============================================================

def derive_species(value):

    """
    Extract a species-level taxonomic label from the Bacteria column.

    For binomial names:
        Escherichia coli strain K-12 -> Escherichia coli

    For Candidatus names:
        Candidatus Liberibacter asiaticus -> 
        Candidatus Liberibacter asiaticus

    Unresolved labels such as:
        Acinetobacter sp.
        Pseudomonas spp.
        Uncultured bacterium

    are flagged as unresolved.

    Unresolved taxa are assigned genome-specific permutation strata
    later, so unrelated unidentified organisms are not treated as
    the same species.
    """

    if pd.isna(value):

        return "Unresolved_taxon", False

    text = re.sub(
        r"\s+",
        " ",
        str(value).strip()
    )

    if not text:

        return "Unresolved_taxon", False

    tokens = text.split()

    if len(tokens) >= 3 and tokens[0].lower() == "candidatus":

        species = " ".join(tokens[:3])

        return species, True

    if len(tokens) >= 2:

        genus = tokens[0]
        second = tokens[1].rstrip(".")

        if second.lower() in [
            "sp",
            "spp",
            "bacterium",
            "bacteria",
            "uncultured"
        ]:

            label = genus + " " + second

            return label, False

        genus = genus[0].upper() + genus[1:].lower()
        species = second.lower()

        return genus + " " + species, True

    return tokens[0], False


# ============================================================
# 4. BENJAMINI-HOCHBERG CORRECTION
# ============================================================

def benjamini_hochberg(p_values):

    """
    Benjamini-Hochberg FDR correction.

    Returns adjusted q values in the original order.
    """

    p_values = np.asarray(
        p_values,
        dtype=float
    )

    number = len(p_values)

    if number == 0:

        return np.array([])

    order = np.argsort(p_values)

    sorted_p = p_values[order]

    ranks = np.arange(
        1,
        number + 1
    )

    adjusted = (
        sorted_p * number / ranks
    )

    adjusted = np.minimum.accumulate(
        adjusted[::-1]
    )[::-1]

    adjusted = np.clip(
        adjusted,
        0,
        1
    )

    q_values = np.empty(number)

    q_values[order] = adjusted

    return q_values


# ============================================================
# 5. LOAD AND VALIDATE DATA
# ============================================================

def load_dataset():

    print("\nLoading dataset...")

    if not os.path.exists(INPUT_FILE):

        raise FileNotFoundError(
            "Input workbook not found:\n{}".format(INPUT_FILE)
        )

    df = pd.read_excel(
        INPUT_FILE,
        sheet_name=INPUT_SHEET
    )

    required_columns = [
        ARG_COLUMN,
        SOURCE_COLUMN,
        GENOME_TYPE_COLUMN,
        TAXONOMY_COLUMN,
        BIOPROJECT_COLUMN
    ]

    for column in required_columns:

        if column not in df.columns:

            raise ValueError(
                "Required column is missing: {}".format(column)
            )

    if df.empty:

        raise ValueError(
            "The input sheet contains no rows."
        )

    df = df.copy().reset_index(drop=True)

    df["_Original_row"] = np.arange(len(df))

    df["Genome_type_standardized"] = (
        df[GENOME_TYPE_COLUMN].apply(normalize_genome_type)
    )

    unknown_types = (
        df.loc[
            df["Genome_type_standardized"].isna(),
            GENOME_TYPE_COLUMN
        ]
        .drop_duplicates()
        .tolist()
    )

    if unknown_types:

        raise ValueError(
            "Unknown or missing genome types: {}".format(
                unknown_types
            )
        )

    isolate_count = int(
        (df["Genome_type_standardized"] == "Isolate genome").sum()
    )

    mag_count = int(
        (df["Genome_type_standardized"] == "MAG").sum()
    )

    print("Total genomes:", len(df))
    print("Isolate genomes:", isolate_count)
    print("MAGs:", mag_count)

    if len(df) != EXPECTED_TOTAL:

        warnings.warn(
            "Expected {} genomes, found {}."
            .format(EXPECTED_TOTAL, len(df))
        )

    if isolate_count != EXPECTED_ISOLATES:

        warnings.warn(
            "Expected {} isolates, found {}."
            .format(EXPECTED_ISOLATES, isolate_count)
        )

    if mag_count != EXPECTED_MAGS:

        warnings.warn(
            "Expected {} MAGs, found {}."
            .format(EXPECTED_MAGS, mag_count)
        )

    return df


# ============================================================
# 6. PREPARE ONE GENOME GROUP
# ============================================================

def prepare_genome_group(df, group_name):

    """
    Prepare one genome group.

    Rows with missing Source values cannot contribute to IndVal
    and are excluded with an explicit record.

    Missing BioProject values are assigned genome-specific
    project strata. This prevents genomes with unknown study
    provenance from being permuted together.
    """

    subset = df[
        df["Genome_type_standardized"] == group_name
    ].copy()

    subset = subset.reset_index(drop=True)

    if subset.empty:

        raise ValueError(
            "No genomes found for {}".format(group_name)
        )

    subset["_Genome_ID"] = [
        "Genome_{}".format(i + 1)
        for i in range(len(subset))
    ]

    if ACCESSION_COLUMN in subset.columns:

        accession_values = (
            subset[ACCESSION_COLUMN]
            .fillna("")
            .astype(str)
            .str.strip()
        )

        subset["_Genome_ID"] = [
            accession if accession else "Genome_{}".format(i + 1)
            for i, accession in enumerate(accession_values)
        ]

    # Identify missing source labels.
    source_values = (
        subset[SOURCE_COLUMN]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    valid_source = source_values != ""

    excluded_rows = subset.loc[
        ~valid_source
    ].copy()

    if not excluded_rows.empty:

        excluded_rows["Exclusion_reason"] = (
            "Missing isolation source"
        )

    subset = subset.loc[
        valid_source
    ].copy().reset_index(drop=True)

    if subset.empty:

        raise ValueError(
            "No genomes with valid source labels in {}".format(
                group_name
            )
        )

    subset["_Source"] = (
        subset[SOURCE_COLUMN]
        .astype(str)
        .str.strip()
    )

    # Derive species labels.
    species_results = subset[TAXONOMY_COLUMN].apply(
        derive_species
    )

    subset["_Species_label"] = [
        result[0]
        for result in species_results
    ]

    subset["_Species_resolved"] = [
        result[1]
        for result in species_results
    ]

    # Create unique identifiers for unresolved species.
    # These genomes remain in the observed IndVal calculation,
    # but cannot be permuted as if they belonged to a known species.

    species_strata = []

    for i, row in subset.iterrows():

        if row["_Species_resolved"]:

            species_key = row["_Species_label"]

        else:

            species_key = (
                "UNRESOLVED_TAXON::" + row["_Genome_ID"]
            )

        species_strata.append(species_key)

    subset["_Species_stratum"] = species_strata

    # Prepare BioProject strata.
    project_values = (
        subset[BIOPROJECT_COLUMN]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    project_strata = []

    for i, project in enumerate(project_values):

        if project:

            project_strata.append(project)

        else:

            project_strata.append(
                "MISSING_PROJECT::" + subset.loc[i, "_Genome_ID"]
            )

    subset["_BioProject_stratum"] = project_strata

    # Combined species x BioProject permutation stratum.
    subset["_Permutation_stratum"] = list(
        zip(
            subset["_Species_stratum"],
            subset["_BioProject_stratum"]
        )
    )

    print("\nGenome group:", group_name)
    print("Genomes with valid source:", len(subset))
    print(
        "Unresolved species labels:",
        int((~subset["_Species_resolved"]).sum())
    )
    print(
        "Missing BioProject values:",
        int(project_values.eq("").sum())
    )

    return subset, excluded_rows


# ============================================================
# 7. BUILD BINARY ARG MATRIX
# ============================================================

def build_arg_matrix(subset):

    print("\nBuilding binary ARG matrix...")

    parsed_lists = subset[ARG_COLUMN].apply(
        parse_arg_list
    )

    all_genes = sorted(
        set().union(*parsed_lists.tolist())
    )

    if not all_genes:

        raise ValueError(
            "No ARGs detected in this genome group. "
            "Inspect ARG_list and its delimiters."
        )

    matrix = np.zeros(
        (len(subset), len(all_genes)),
        dtype=np.float32
    )

    gene_to_index = {
        gene: index
        for index, gene in enumerate(all_genes)
    }

    for row_index, genes in enumerate(parsed_lists):

        for gene in genes:

            matrix[
                row_index,
                gene_to_index[gene]
            ] = 1.0

    matrix_df = pd.DataFrame(
        matrix.astype(np.int8),
        columns=all_genes
    )

    matrix_df.insert(
        0,
        "Genome_ID",
        subset["_Genome_ID"].values
    )

    if ACCESSION_COLUMN in subset.columns:

        matrix_df.insert(
            1,
            ACCESSION_COLUMN,
            subset[ACCESSION_COLUMN].values
        )

    if TAXONOMY_COLUMN in subset.columns:

        matrix_df.insert(
            2,
            TAXONOMY_COLUMN,
            subset[TAXONOMY_COLUMN].values
        )

    print("Number of genomes:", len(subset))
    print("Number of unique ARGs:", len(all_genes))

    return matrix, matrix_df, all_genes


# ============================================================
# 8. CALCULATE STANDARD BINARY INDVAL
# ============================================================

def calculate_indval_matrix(
    binary_matrix,
    source_codes,
    number_of_sources
):

    """
    Calculate source-specific IndVal for all ARGs.

    For binary presence/absence data:

        Source prevalence = ARG-positive genomes in source /
                           total genomes in source

        Specificity = source prevalence /
                      sum of source prevalences across sources

        Fidelity = source prevalence

        IndVal = Specificity x Fidelity x 100

    Returns:
        IndVal matrix
        Specificity matrix
        Fidelity matrix
        Source prevalence matrix
    """

    number_of_genomes = binary_matrix.shape[0]

    number_of_args = binary_matrix.shape[1]

    one_hot = np.zeros(
        (number_of_sources, number_of_genomes),
        dtype=np.float32
    )

    one_hot[
        source_codes,
        np.arange(number_of_genomes)
    ] = 1.0

    source_counts = one_hot.sum(axis=1)

    group_occurrences = (
        one_hot @ binary_matrix
    )

    source_prevalence = (
        group_occurrences /
        source_counts[:, None]
    )

    prevalence_sum = source_prevalence.sum(axis=0)

    specificity = np.divide(
        source_prevalence,
        prevalence_sum[None, :],
        out=np.zeros_like(source_prevalence),
        where=prevalence_sum[None, :] > 0
    )

    fidelity = source_prevalence.copy()

    indval = (
        specificity * fidelity * 100.0
    )

    return (
        indval,
        specificity,
        fidelity,
        source_prevalence
    )


# ============================================================
# 9. IDENTIFY PERMUTABLE STRATA
# ============================================================

def identify_permutable_strata(subset):

    """
    Identify species x BioProject strata containing at least
    two different source categories.

    Only these strata can contribute to restricted permutations.

    Strata containing one source category remain unchanged.
    """

    grouped = subset.groupby(
        "_Permutation_stratum",
        sort=False
    ).indices

    permutable_strata = []

    stratum_records = []

    for stratum, indices in grouped.items():

        indices = np.asarray(
            indices,
            dtype=int
        )

        source_values = subset.iloc[
            indices
        ]["_Source"]

        source_counts = source_values.value_counts()

        number_of_sources = len(source_counts)

        is_permutable = (
            len(indices) > 1 and
            number_of_sources > 1
        )

        if is_permutable:

            permutable_strata.append(indices)

        stratum_records.append({

            "Species_stratum": stratum[0],

            "BioProject_stratum": stratum[1],

            "Number_of_genomes": len(indices),

            "Number_of_sources": number_of_sources,

            "Source_distribution": "; ".join(
                "{}={}".format(source, count)
                for source, count in source_counts.items()
            ),

            "Permutable": bool(is_permutable)

        })

    stratum_df = pd.DataFrame(
        stratum_records
    )

    if stratum_df.empty:

        stratum_df = pd.DataFrame(
            columns=[
                "Species_stratum",
                "BioProject_stratum",
                "Number_of_genomes",
                "Number_of_sources",
                "Source_distribution",
                "Permutable"
            ]
        )

    number_permutable_strata = len(
        permutable_strata
    )

    if number_permutable_strata > 0:

        permutable_genomes = int(
            sum(
                len(indices)
                for indices in permutable_strata
            )
        )

    else:

        permutable_genomes = 0

    diagnostics = {

        "Total_permutation_strata": len(grouped),

        "Permutable_strata": number_permutable_strata,

        "Nonpermutable_strata": (
            len(grouped) - number_permutable_strata
        ),

        "Genomes_in_permutable_strata": permutable_genomes,

        "Percentage_genomes_permutable": (
            permutable_genomes / len(subset) * 100
        )

    }

    return (
        permutable_strata,
        stratum_df,
        diagnostics
    )


# ============================================================
# 10. TAXONOMY- AND BIOPROJECT-RESTRICTED PERMUTATION TEST
# ============================================================

def restricted_indval_permutation(
    binary_matrix,
    observed_indval,
    source_codes,
    number_of_sources,
    permutable_strata,
    number_of_permutations,
    random_seed
):

    """
    Restricted permutation test.

    Source labels are shuffled only within the same:

        Species x BioProject

    stratum.

    The observed source counts within every stratum are preserved.

    For each ARG:
        - Calculate maximum observed IndVal across sources.
        - Calculate maximum IndVal across sources in each permutation.
        - Compare permuted maxima with observed maxima.

    P-value:
        (number of permuted maxima >= observed maximum + 1) /
        (number of permutations + 1)

    If no permutable strata exist, P = 1 for all ARGs.
    """

    number_of_args = binary_matrix.shape[1]

    observed_max = observed_indval.max(axis=0)

    if len(permutable_strata) == 0:

        warnings.warn(
            "No mixed-source species x BioProject strata were found. "
            "Restricted permutations cannot be performed. "
            "All permutation-derived P values will equal 1."
        )

        return (
            np.ones(number_of_args, dtype=float),
            observed_max,
            0
        )

    rng = np.random.RandomState(
        random_seed
    )

    exceedances = np.zeros(
        number_of_args,
        dtype=np.int64
    )

    print("\nStarting restricted IndVal permutations...")

    print(
        "Permutable strata:",
        len(permutable_strata)
    )

    print(
        "Number of permutations:",
        number_of_permutations
    )

    original_codes = source_codes.copy()

    for permutation_number in range(
        number_of_permutations
    ):

        permuted_codes = original_codes.copy()

        # Shuffle labels only within eligible strata.
        for indices in permutable_strata:

            permuted_codes[indices] = rng.permutation(
                original_codes[indices]
            )

        permuted_indval, _, _, _ = calculate_indval_matrix(
            binary_matrix,
            permuted_codes,
            number_of_sources
        )

        permuted_max = permuted_indval.max(
            axis=0
        )

        exceedances += (
            permuted_max >= observed_max - 1e-12
        ).astype(np.int64)

        if (
            (permutation_number + 1) % 500 == 0
            or permutation_number + 1 == number_of_permutations
        ):

            print(
                "Completed {}/{} permutations".format(
                    permutation_number + 1,
                    number_of_permutations
                )
            )

    p_values = (
        exceedances + 1
    ) / float(
        number_of_permutations + 1
    )

    return (
        p_values,
        observed_max,
        number_of_permutations
    )


# ============================================================
# 11. CREATE ARG-LEVEL INDVAL RESULTS
# ============================================================

def create_arg_level_results(
    genes,
    source_names,
    indval,
    specificity,
    fidelity,
    p_values
):

    """
    Create one row per ARG.

    The P and q values test the maximum IndVal across all sources.

    The winning source is the source with the highest observed
    IndVal for that ARG.
    """

    maximum_source_indices = np.argmax(
        indval,
        axis=0
    )

    maximum_values = indval.max(
        axis=0
    )

    number_of_ties = np.isclose(
        indval,
        maximum_values[None, :],
        rtol=0,
        atol=1e-12
    ).sum(axis=0)

    arg_indices = np.arange(
        len(genes)
    )

    winning_specificity = specificity[
        maximum_source_indices,
        arg_indices
    ]

    winning_fidelity = fidelity[
        maximum_source_indices,
        arg_indices
    ]

    q_values = benjamini_hochberg(
        p_values
    )

    results = pd.DataFrame({

        "ARG": genes,

        "Maximum_IndVal_source": [
            source_names[index]
            for index in maximum_source_indices
        ],

        "Maximum_IndVal": maximum_values,

        "Specificity": winning_specificity,

        "Fidelity": winning_fidelity,

        "P_value": p_values,

        "FDR_q_value": q_values,

        "Number_of_tied_maximum_sources": number_of_ties

    })

    results["Significant"] = (
        results["FDR_q_value"] < FDR_THRESHOLD
    )

    results = results.sort_values(
        ["FDR_q_value", "Maximum_IndVal"],
        ascending=[True, False]
    ).reset_index(drop=True)

    return results


# ============================================================
# 12. CREATE ALL SOURCE-SPECIFIC INDVAL RESULTS
# ============================================================

def create_source_specific_results(
    genes,
    source_names,
    indval,
    specificity,
    fidelity,
    arg_level_results
):

    """
    Create a table containing every ARG x source combination.

    P and q values are assigned only to the source where the ARG
    achieves its maximum observed IndVal.

    Other source-specific values remain without P and q values.
    """

    winner_mapping = dict(
        zip(
            arg_level_results["ARG"],
            arg_level_results["Maximum_IndVal_source"]
        )
    )

    p_mapping = dict(
        zip(
            arg_level_results["ARG"],
            arg_level_results["P_value"]
        )
    )

    q_mapping = dict(
        zip(
            arg_level_results["ARG"],
            arg_level_results["FDR_q_value"]
        )
    )

    rows = []

    for source_index, source in enumerate(source_names):

        for gene_index, gene in enumerate(genes):

            is_winner = (
                winner_mapping[gene] == source
            )

            rows.append({

                "ARG": gene,

                "Source": source,

                "IndVal": float(
                    indval[source_index, gene_index]
                ),

                "Specificity": float(
                    specificity[source_index, gene_index]
                ),

                "Fidelity": float(
                    fidelity[source_index, gene_index]
                ),

                "Is_maximum_IndVal_source": is_winner,

                "P_value": (
                    p_mapping[gene]
                    if is_winner else np.nan
                ),

                "FDR_q_value": (
                    q_mapping[gene]
                    if is_winner else np.nan
                )

            })

    results = pd.DataFrame(rows)

    results["Rank_within_source"] = (
        results.groupby("Source")["IndVal"]
        .rank(
            method="min",
            ascending=False
        )
        .astype(int)
    )

    return results


# ============================================================
# 13. CREATE SOURCE AND TAXONOMY DIAGNOSTICS
# ============================================================

def create_diagnostic_tables(
    subset,
    stratum_df,
    permutation_diagnostics
):

    source_counts = (
        subset["_Source"]
        .value_counts()
        .rename_axis("Source")
        .reset_index(name="Genome_count")
    )

    species_source_overlap = pd.crosstab(
        subset["_Species_label"],
        subset["_Source"]
    )

    species_source_overlap.index.name = "Species"

    bioproject_source_overlap = pd.crosstab(
        subset[BIOPROJECT_COLUMN].fillna(
            "Missing_BioProject"
        ),
        subset["_Source"]
    )

    bioproject_source_overlap.index.name = "BioProject"

    diagnostics = []

    for key, value in permutation_diagnostics.items():

        diagnostics.append({

            "Parameter": key,

            "Value": value

        })

    diagnostics.extend([

        {
            "Parameter": "Genome_count",
            "Value": len(subset)
        },

        {
            "Parameter": "Number_of_sources",
            "Value": subset["_Source"].nunique()
        },

        {
            "Parameter": "Number_of_resolved_species",
            "Value": subset.loc[
                subset["_Species_resolved"],
                "_Species_label"
            ].nunique()
        },

        {
            "Parameter": "Number_of_unique_ARGs",
            "Value": None
        }

    ])

    diagnostics_df = pd.DataFrame(
        diagnostics
    )

    return (
        source_counts,
        species_source_overlap,
        bioproject_source_overlap,
        diagnostics_df
    )


# ============================================================
# 14. CREATE SIGNIFICANT INDICATOR PLOT
# ============================================================

def plot_significant_indicators(
    arg_results,
    group_name,
    output_dir
):

    significant = arg_results[
        arg_results["FDR_q_value"] < FDR_THRESHOLD
    ].copy()

    fig, ax = plt.subplots(
        figsize=(10, 7)
    )

    if significant.empty:

        ax.text(
            0.5,
            0.5,
            "No significant indicator ARGs\n(FDR q < 0.05)",
            ha="center",
            va="center",
            transform=ax.transAxes,
            fontsize=13
        )

        ax.set_axis_off()

    else:

        for source in sorted(
            significant["Maximum_IndVal_source"].unique()
        ):

            group = significant[
                significant["Maximum_IndVal_source"] == source
            ]

            y_values = -np.log10(
                group["FDR_q_value"].clip(lower=1e-300)
            )

            ax.scatter(
                group["Maximum_IndVal"],
                y_values,
                label=source,
                alpha=0.8,
                s=45
            )

        ax.set_xlabel("Maximum IndVal")

        ax.set_ylabel("-log10(FDR q-value)")

        ax.legend(
            title="Maximum IndVal source",
            bbox_to_anchor=(1.02, 1),
            loc="upper left"
        )

        ax.grid(
            linestyle=":",
            alpha=0.4
        )

    ax.set_title(
        "Significant indicator ARGs: {}".format(group_name)
    )

    fig.tight_layout()

    save_figure(
        fig,
        os.path.join(
            output_dir,
            "Significant_Indicator_ARGs"
        )
    )


# ============================================================
# 15. SIGNIFICANT INDICATOR COUNTS BY SOURCE
# ============================================================

def plot_significant_counts(
    arg_results,
    source_names,
    group_name,
    output_dir
):

    significant = arg_results[
        arg_results["FDR_q_value"] < FDR_THRESHOLD
    ]

    counts = (
        significant["Maximum_IndVal_source"]
        .value_counts()
        .reindex(
            source_names,
            fill_value=0
        )
    )

    fig, ax = plt.subplots(
        figsize=(11, 6)
    )

    bars = ax.bar(
        counts.index.astype(str),
        counts.values,
        edgecolor="black"
    )

    for bar in bars:

        height = bar.get_height()

        ax.text(
            bar.get_x() + bar.get_width() / 2,
            height,
            str(int(height)),
            ha="center",
            va="bottom"
        )

    ax.set_ylabel(
        "Number of significant indicator ARGs"
    )

    ax.set_xlabel("Isolation source")

    ax.set_title(
        "Significant indicator ARGs by source: {}".format(
            group_name
        )
    )

    ax.tick_params(
        axis="x",
        rotation=45
    )

    ax.grid(
        axis="y",
        linestyle=":",
        alpha=0.4
    )

    fig.tight_layout()

    save_figure(
        fig,
        os.path.join(
            output_dir,
            "Significant_Indicator_Counts_by_Source"
        )
    )


# ============================================================
# 16. SAVE GROUP RESULTS
# ============================================================

def save_group_results(
    group_name,
    output_dir,
    arg_results,
    source_results,
    significant_results,
    source_counts,
    species_source_overlap,
    bioproject_source_overlap,
    stratum_df,
    diagnostics_df,
    matrix_df,
    subset,
    excluded_rows
):

    output_file = os.path.join(
        output_dir,
        "IndVal_Results.xlsx"
    )

    # Source-specific rankings.
    source_rankings = source_results.sort_values(
        ["Source", "IndVal"],
        ascending=[True, False]
    ).copy()

    # Genome metadata used for this analysis.
    metadata_columns = [
        "_Genome_ID",
        SOURCE_COLUMN,
        "_Source",
        TAXONOMY_COLUMN,
        "_Species_label",
        "_Species_resolved",
        BIOPROJECT_COLUMN,
        "_Species_stratum",
        "_BioProject_stratum"
    ]

    if ACCESSION_COLUMN in subset.columns:

        metadata_columns.insert(
            1,
            ACCESSION_COLUMN
        )

    metadata_columns = [
        column
        for column in metadata_columns
        if column in subset.columns
    ]

    genome_metadata = subset[
        metadata_columns
    ].copy()

    parameters = pd.DataFrame({

        "Parameter": [

            "Genome group",

            "Number of genomes",

            "Number of source categories",

            "Permutation method",

            "Permutation strata",

            "Number of permutations",

            "Random seed",

            "Specificity formula",

            "Fidelity formula",

            "IndVal formula",

            "Maximum IndVal test",

            "Multiple testing correction",

            "FDR significance threshold",

            "Minimum ARG prevalence filter"

        ],

        "Value": [

            group_name,

            len(subset),

            subset["_Source"].nunique(),

            "Restricted permutation",

            "Species x BioProject",

            N_PERMUTATIONS,

            RANDOM_SEED,

            "Source prevalence / sum of source prevalences",

            "ARG prevalence within source",

            "Specificity x Fidelity x 100",

            "Maximum IndVal across all sources for each ARG",

            "Benjamini-Hochberg across ARGs",

            FDR_THRESHOLD,

            "None"

        ]

    })

    with pd.ExcelWriter(
        output_file,
        engine="openpyxl"
    ) as writer:

        arg_results.to_excel(
            writer,
            sheet_name="ARG_IndVal",
            index=False
        )

        source_results.to_excel(
            writer,
            sheet_name="All_Source_IndVal",
            index=False
        )

        significant_results.to_excel(
            writer,
            sheet_name="Significant_Indicators",
            index=False
        )

        source_rankings.to_excel(
            writer,
            sheet_name="Source_Rankings",
            index=False
        )

        source_counts.to_excel(
            writer,
            sheet_name="Source_Counts",
            index=False
        )

        species_source_overlap.to_excel(
            writer,
            sheet_name="Species_Source_Overlap"
        )

        bioproject_source_overlap.to_excel(
            writer,
            sheet_name="BioProject_Source_Overlap"
        )

        stratum_df.to_excel(
            writer,
            sheet_name="Permutation_Strata",
            index=False
        )

        diagnostics_df.to_excel(
            writer,
            sheet_name="Analysis_Diagnostics",
            index=False
        )

        genome_metadata.to_excel(
            writer,
            sheet_name="Genome_Metadata",
            index=False
        )

        matrix_df.to_excel(
            writer,
            sheet_name="Binary_ARG_Matrix",
            index=False
        )

        parameters.to_excel(
            writer,
            sheet_name="Analysis_Parameters",
            index=False
        )

        if excluded_rows is not None and not excluded_rows.empty:

            excluded_rows.to_excel(
                writer,
                sheet_name="Excluded_Rows",
                index=False
            )

    print("\nExcel results saved:")
    print(output_file)

    return output_file


# ============================================================
# 17. RUN INDVAL ANALYSIS FOR ONE GENOME GROUP
# ============================================================

def run_indval_analysis(
    df,
    group_name,
    output_dir
):

    print("\n")
    print("=" * 65)
    print("INDVAL ANALYSIS:", group_name)
    print("=" * 65)

    create_directory(output_dir)

    # --------------------------------------------------------
    # Prepare genome group.
    # --------------------------------------------------------

    subset, excluded_rows = prepare_genome_group(
        df,
        group_name
    )

    # --------------------------------------------------------
    # Build binary ARG matrix.
    # --------------------------------------------------------

    binary_matrix, matrix_df, genes = build_arg_matrix(
        subset
    )

    # --------------------------------------------------------
    # Identify source categories.
    # --------------------------------------------------------

    source_names = sorted(
        subset["_Source"].unique().tolist()
    )

    source_to_code = {
        source: index
        for index, source in enumerate(source_names)
    }

    source_codes = np.array(
        [
            source_to_code[source]
            for source in subset["_Source"]
        ],
        dtype=int
    )

    number_of_sources = len(source_names)

    print("\nSource categories:")

    for source in source_names:

        print(
            "{}: {}".format(
                source,
                int((subset["_Source"] == source).sum())
            )
        )

    # --------------------------------------------------------
    # Calculate observed IndVal.
    # --------------------------------------------------------

    print("\nCalculating observed IndVal...")

    (
        observed_indval,
        observed_specificity,
        observed_fidelity,
        source_prevalence
    ) = calculate_indval_matrix(
        binary_matrix,
        source_codes,
        number_of_sources
    )

    # --------------------------------------------------------
    # Identify eligible permutation strata.
    # --------------------------------------------------------

    (
        permutable_strata,
        stratum_df,
        permutation_diagnostics
    ) = identify_permutable_strata(
        subset
    )

    print("\nPermutation diagnostics:")

    for key, value in permutation_diagnostics.items():

        print("{}: {}".format(key, value))

    # --------------------------------------------------------
    # Restricted permutation test.
    # --------------------------------------------------------

    (
        p_values,
        observed_max,
        actual_permutations
    ) = restricted_indval_permutation(
        binary_matrix=binary_matrix,
        observed_indval=observed_indval,
        source_codes=source_codes,
        number_of_sources=number_of_sources,
        permutable_strata=permutable_strata,
        number_of_permutations=N_PERMUTATIONS,
        random_seed=RANDOM_SEED
    )

    permutation_diagnostics[
        "Actual_permutations_performed"
    ] = actual_permutations

    # --------------------------------------------------------
    # ARG-level results and FDR correction.
    # --------------------------------------------------------

    arg_results = create_arg_level_results(
        genes,
        source_names,
        observed_indval,
        observed_specificity,
        observed_fidelity,
        p_values
    )

    # --------------------------------------------------------
    # All ARG-source combinations.
    # --------------------------------------------------------

    source_results = create_source_specific_results(
        genes,
        source_names,
        observed_indval,
        observed_specificity,
        observed_fidelity,
        arg_results
    )

    significant_results = arg_results[
        arg_results["FDR_q_value"] < FDR_THRESHOLD
    ].copy()

    # --------------------------------------------------------
    # Diagnostic tables.
    # --------------------------------------------------------

    (
        source_counts,
        species_source_overlap,
        bioproject_source_overlap,
        diagnostics_df
    ) = create_diagnostic_tables(
        subset,
        stratum_df,
        permutation_diagnostics
    )

    diagnostics_df = pd.concat(
        [
            diagnostics_df,
            pd.DataFrame([
                {
                    "Parameter": "Actual_permutations_performed",
                    "Value": actual_permutations
                },
                {
                    "Parameter": "Number_of_unique_ARGs",
                    "Value": len(genes)
                },
                {
                    "Parameter": "Number_of_significant_ARGs",
                    "Value": len(significant_results)
                }
            ])
        ],
        ignore_index=True
    )

    # --------------------------------------------------------
    # Generate figures.
    # --------------------------------------------------------

    plot_significant_indicators(
        arg_results,
        group_name,
        output_dir
    )

    plot_significant_counts(
        arg_results,
        source_names,
        group_name,
        output_dir
    )

    # --------------------------------------------------------
    # Save results.
    # --------------------------------------------------------

    output_file = save_group_results(
        group_name=group_name,
        output_dir=output_dir,
        arg_results=arg_results,
        source_results=source_results,
        significant_results=significant_results,
        source_counts=source_counts,
        species_source_overlap=species_source_overlap,
        bioproject_source_overlap=bioproject_source_overlap,
        stratum_df=stratum_df,
        diagnostics_df=diagnostics_df,
        matrix_df=matrix_df,
        subset=subset,
        excluded_rows=excluded_rows
    )

    # --------------------------------------------------------
    # Print final summary.
    # --------------------------------------------------------

    print("\n")
    print("-" * 65)
    print("INDVAL SUMMARY:", group_name)
    print("-" * 65)

    print("Number of genomes:", len(subset))

    print("Number of ARGs:", len(genes))

    print(
        "Number of source categories:",
        number_of_sources
    )

    print(
        "Number of significant indicator ARGs:",
        len(significant_results)
    )

    print("\nSignificant indicators by source:")

    if significant_results.empty:

        print("No ARGs passed FDR q < 0.05.")

    else:

        print(
            significant_results[
                [
                    "ARG",
                    "Maximum_IndVal_source",
                    "Maximum_IndVal",
                    "Specificity",
                    "Fidelity",
                    "P_value",
                    "FDR_q_value"
                ]
            ].to_string(index=False)
        )

    if len(permutable_strata) == 0:

        print("\nWARNING:")
        print(
            "No source-label permutations were possible within "
            "species x BioProject strata."
        )

        print(
            "The resulting P values are all 1 and cannot identify "
            "conditional source-associated indicators."
        )

    print("\nCompleted:", group_name)

    return {

        "group_name": group_name,

        "genome_count": len(subset),

        "arg_results": arg_results,

        "source_results": source_results,

        "significant_results": significant_results,

        "source_counts": source_counts,

        "diagnostics": diagnostics_df,

        "output_file": output_file

    }


# ============================================================
# 18. COMBINED SUMMARY
# ============================================================

def save_combined_summary(
    isolate_results,
    mag_results
):

    isolate_summary = isolate_results[
        "arg_results"
    ].copy()

    isolate_summary["Genome_group"] = (
        "Isolate genome"
    )

    mag_summary = mag_results[
        "arg_results"
    ].copy()

    mag_summary["Genome_group"] = "MAG"

    combined_arg_results = pd.concat(
        [
            isolate_summary,
            mag_summary
        ],
        ignore_index=True
    )

    summary_rows = []

    for result in [
        isolate_results,
        mag_results
    ]:

        summary_rows.append({

            "Genome_group": result["group_name"],

            "Genome_count": result["genome_count"],

            "Number_of_ARGs": len(
                result["arg_results"]
            ),

            "Significant_indicator_ARGs": len(
                result["significant_results"]
            )

        })

    summary_df = pd.DataFrame(
        summary_rows
    )

    output_file = os.path.join(
        OUTPUT_DIR,
        "Combined_IndVal_Summary.xlsx"
    )

    with pd.ExcelWriter(
        output_file,
        engine="openpyxl"
    ) as writer:

        summary_df.to_excel(
            writer,
            sheet_name="Overall_Summary",
            index=False
        )

        combined_arg_results.to_excel(
            writer,
            sheet_name="ARG_IndVal",
            index=False
        )

    print("\nCombined summary saved:")
    print(output_file)


# ============================================================
# 19. MAIN FUNCTION
# ============================================================

def main():

    print("\n")
    print("=" * 65)
    print("TAXONOMY- AND BIOPROJECT-RESTRICTED INDVAL ANALYSIS")
    print("=" * 65)

    create_directory(OUTPUT_DIR)
    create_directory(ISOLATE_DIR)
    create_directory(MAG_DIR)

    # Load the curated 585-genome dataset.
    df = load_dataset()

    # Primary analysis: isolate genomes.
    isolate_results = run_indval_analysis(
        df=df,
        group_name="Isolate genome",
        output_dir=ISOLATE_DIR
    )

    # Supplementary analysis: MAGs.
    mag_results = run_indval_analysis(
        df=df,
        group_name="MAG",
        output_dir=MAG_DIR
    )

    # Combined summary.
    save_combined_summary(
        isolate_results,
        mag_results
    )

    print("\n")
    print("=" * 65)
    print("ALL INDVAL ANALYSES COMPLETED")
    print("=" * 65)

    print("\nOutput directory:")
    print(OUTPUT_DIR)


# ============================================================
# 20. EXECUTION
# ============================================================

if __name__ == "__main__":

    main()
