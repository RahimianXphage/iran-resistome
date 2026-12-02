===============================================================================
RESISTOME ORDINATION AND COMPOSITIONAL ANALYSIS
===============================================================================

Reviewer-aligned analysis of binary ARG presence/absence profiles.

Primary analysis:
    478 isolate genomes only.

Sensitivity analysis:
    107 metagenome-assembled genomes (MAGs), analysed separately.

The isolate and MAG datasets are never pooled for source-level inference.

Methods:
    - Parse ARG_list as binary presence/absence.
    - Retain ARGs detected in >= 5 of all 585 genomes.
      This common feature set is used in both genome-type strata.
    - Jaccard dissimilarity.
    - Classical PCoA. Axis percentages are calculated over positive
      eigenvalues and should be interpreted as positive-eigenvalue
      proportions, not as ordinary Euclidean variance fractions.
    - One-factor PERMANOVA with 999 unrestricted permutations.
    - Centroid-based PERMDISP on Lingoes-corrected PCoA coordinates,
      with 999 label permutations and small-sample bias adjustment.
    - Source-level ARG prevalence and pairwise mean Jaccard distances.
    - Spearman correlations of PCoA axes with ARG richness and genome size.
    - Optional assembly-level sensitivity analysis within isolates.

Important:
    Source-level PERMANOVA is an unadjusted association test. It does not
    establish a taxonomy-independent or causal source effect. Source and
    species may be confounded. PERMDISP is reported alongside PERMANOVA.

Python 3.8+
Required: pandas, numpy, scipy, matplotlib, openpyxl
===============================================================================
"""

import os
import re
import warnings
from itertools import combinations

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.spatial.distance import pdist, squareform
from scipy.linalg import eigh
from scipy.stats import spearmanr

# ----------------------------- USER SETTINGS --------------------------------

INPUT_FILE = (
    r"D:\Projects\Iran native\Iran AMR\perfect merged excells"
    r"\Result1\ARG_burden_analysis_results.xlsx"
)
SHEET_NAME = "Genome_level"

OUTPUT_DIR = os.path.join(
    os.path.dirname(INPUT_FILE),
    "ARG_resistome_ordination"
)

EXPECTED_TOTAL = 585
EXPECTED_ISOLATES = 478
EXPECTED_MAGS = 107

MIN_ARG_PREVALENCE_GLOBAL = 5
N_PERMUTATIONS = 999
RANDOM_SEED = 42
DPI = 600
ALPHA = 0.05

ISOLATE_LABELS = {
    "isolate genome",
    "isolate genomes",
    "isolate",
}
MAG_LABELS = {
    "metagenome-assembled genome",
    "metagenome assembled genome",
    "mag",
    "mags",
}

# -----------------------------------------------------------------------------


def normalize_text(value):
    if pd.isna(value):
        return ""
    return str(value).strip()


def normalize_genome_type(value):
    return re.sub(r"\s+", " ", normalize_text(value)).casefold()


def parse_arg_list(value):
    """Parse ARG_list without changing ARG case or merging case variants."""
    if pd.isna(value):
        return set()

    s = str(value).strip()
    if not s or s.casefold() in {"nan", "none", "null", "[]"}:
        return set()

    # Remove only outer list-like brackets and quote characters.
    s = s.strip().strip("[]{}()")
    s = s.replace('"', "").replace("'", "")

    parts = re.split(r"[;,\|\n\r\t]+", s)
    return set(x.strip() for x in parts if x.strip())


def bh_fdr(pvalues):
    p = np.asarray(pvalues, dtype=float)
    out = np.full(p.shape, np.nan, dtype=float)
    valid = np.isfinite(p)
    if not valid.any():
        return out

    pv = p[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    n = len(ranked)

    adjusted = np.empty(n, dtype=float)
    running = 1.0
    for i in range(n - 1, -1, -1):
        running = min(running, ranked[i] * n / float(i + 1))
        adjusted[i] = running

    restored = np.empty(n, dtype=float)
    restored[order] = np.clip(adjusted, 0, 1)
    out[valid] = restored
    return out


def safe_filename(text):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", str(text)).strip("_")


def save_figure(fig, prefix):
    for ext in ("png", "pdf", "svg"):
        path = prefix + "." + ext
        if ext == "png":
            fig.savefig(path, dpi=DPI, bbox_inches="tight")
        else:
            fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def make_binary_matrix(arg_sets, retained_args):
    if not retained_args:
        raise ValueError("No ARGs passed the prevalence threshold.")
    arr = np.zeros((len(arg_sets), len(retained_args)), dtype=np.uint8)
    col_index = {a: i for i, a in enumerate(retained_args)}
    for row_i, aset in enumerate(arg_sets):
        for arg in aset:
            j = col_index.get(arg)
            if j is not None:
                arr[row_i, j] = 1
    return arr


def jaccard_distance_matrix(binary):
    """Jaccard distance; two all-zero profiles are assigned distance zero."""
    binary = np.asarray(binary, dtype=np.uint8)
    if binary.ndim != 2:
        raise ValueError("Binary ARG matrix must be two-dimensional.")
    if binary.shape[0] < 2:
        raise ValueError("At least two genomes are required.")

    # scipy's Jaccard metric handles binary vectors. Replace any undefined
    # values defensively (notably for all-zero versus all-zero comparisons).
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        condensed = pdist(binary, metric="jaccard")
    condensed = np.nan_to_num(condensed, nan=0.0, posinf=1.0, neginf=0.0)
    D = squareform(condensed)
    np.fill_diagonal(D, 0.0)
    return D


def gower_matrix(D):
    D = np.asarray(D, dtype=float)
    n = D.shape[0]
    J = np.eye(n) - np.ones((n, n), dtype=float) / float(n)
    return -0.5 * J.dot(D ** 2).dot(J)


def pcoa(D):
    """Classical PCoA; retain positive axes and report positive-eigenvalue %."""
    B = gower_matrix(D)
    vals, vecs = eigh(B)
    order = np.argsort(vals)[::-1]
    vals = vals[order]
    vecs = vecs[:, order]

    tol = max(1e-12, np.max(np.abs(vals)) * 1e-10)
    positive = vals > tol
    pos_vals = vals[positive]
    pos_vecs = vecs[:, positive]

    if len(pos_vals) == 0:
        raise ValueError("PCoA produced no positive eigenvalues.")

    coords = pos_vecs * np.sqrt(pos_vals)[None, :]
    explained = 100.0 * pos_vals / pos_vals.sum()

    eigen_df = pd.DataFrame({
        "Axis": ["PCoA{}".format(i + 1) for i in range(len(pos_vals))],
        "Eigenvalue": pos_vals,
        "Explained_percent_positive_eigenvalues": explained,
        "Cumulative_percent": np.cumsum(explained),
    })
    diagnostics = {
        "negative_eigenvalue_count": int(np.sum(vals < -tol)),
        "most_negative_eigenvalue": float(np.min(vals)),
        "positive_eigenvalue_sum": float(pos_vals.sum()),
        "all_eigenvalue_sum": float(vals.sum()),
    }
    return coords, eigen_df, diagnostics


def permanova(D, groups, n_permutations=999, seed=42):
    """
    One-factor distance-based PERMANOVA using Gower-centred sums of squares.
    Permutes labels while preserving group sizes.
    """
    D = np.asarray(D, dtype=float)
    groups = np.asarray(groups, dtype=object)

    valid = pd.notna(groups)
    D = D[np.ix_(valid, valid)]
    groups = groups[valid]

    levels, codes = np.unique(groups.astype(str), return_inverse=True)
    n = len(codes)
    k = len(levels)
    if k < 2 or n <= k:
        raise ValueError("PERMANOVA requires >=2 groups and residual df > 0.")

    B = gower_matrix(D)
    total_ss = float(np.trace(B))

    def get_f(labels):
        # H = X(X'X)^-1X'; trace(HB) = sum_g n_g * centroid_g' B centroid_g
        ss_between = 0.0
        unique_codes = np.unique(labels)
        for g in unique_codes:
            idx = np.where(labels == g)[0]
            ng = len(idx)
            if ng:
                # SS for this group = (1 / n_g) * 1' B_g 1
                ss_between += float(np.sum(B[np.ix_(idx, idx)])) / float(ng)
        # The expression above equals sum_g 1/ng * 1_g' B 1_g.
        ss_within = total_ss - ss_between
        df_between = k - 1
        df_within = n - k
        msb = ss_between / df_between
        msw = ss_within / df_within
        F = np.inf if msw <= 0 else msb / msw
        return F, ss_between, ss_within

    observed_f, ssb, ssw = get_f(codes)
    rng = np.random.RandomState(seed)
    perm_f = np.empty(n_permutations, dtype=float)

    for i in range(n_permutations):
        perm_f[i] = get_f(rng.permutation(codes))[0]

    p_value = (1.0 + np.sum(perm_f >= observed_f)) / (n_permutations + 1.0)
    r2 = np.nan if total_ss == 0 else ssb / total_ss

    group_sizes = {
        str(levels[g]): int(np.sum(codes == g))
        for g in range(k)
    }
    return {
        "N": n,
        "Groups": k,
        "Pseudo_F": float(observed_f),
        "R2": float(r2),
        "SS_total": total_ss,
        "SS_between": float(ssb),
        "SS_within": float(ssw),
        "df_between": k - 1,
        "df_within": n - k,
        "P_value": float(p_value),
        "Permutations": int(n_permutations),
        "Group_sizes": group_sizes,
    }


def lingoes_corrected_pcoa(D):
    """
    Lingoes correction: d'ij = sqrt(dij^2 + 2c), i != j,
    where c = max(0, -minimum eigenvalue of the original Gower matrix).
    This produces a Euclidean representation for dispersion calculations.
    """
    D = np.asarray(D, dtype=float)
    B0 = gower_matrix(D)
    eig_min = float(np.min(np.linalg.eigvalsh(B0)))
    c = max(0.0, -eig_min)

    D2 = D ** 2
    corrected_sq = D2.copy()
    n = D.shape[0]
    offdiag = ~np.eye(n, dtype=bool)
    corrected_sq[offdiag] = corrected_sq[offdiag] + 2.0 * c
    corrected = np.sqrt(np.maximum(corrected_sq, 0.0))
    np.fill_diagonal(corrected, 0.0)

    coords, _, diag = pcoa(corrected)
    return coords, c, diag


def permdisp_centroid(D, groups, n_permutations=999, seed=42):
    """
    Centroid-based PERMDISP permutation test.

    Uses Lingoes-corrected PCoA coordinates, Euclidean distances to group
    centroids, and the small-sample adjustment sqrt(n_g/(n_g-1)).
    This is a centroid-based implementation; it is not the spatial-median
    variant of vegan::betadisper.
    """
    D = np.asarray(D, dtype=float)
    groups = np.asarray(groups, dtype=object)
    valid = pd.notna(groups)
    D = D[np.ix_(valid, valid)]
    groups = groups[valid].astype(str)

    levels, codes = np.unique(groups, return_inverse=True)
    n = len(codes)
    k = len(levels)
    if k < 2 or n <= k:
        raise ValueError("PERMDISP requires >=2 groups and residual df > 0.")
    if np.any(np.bincount(codes) < 2):
        raise ValueError("PERMDISP requires at least two observations per group.")

    coords, lingoes_c, _ = lingoes_corrected_pcoa(D)

    def distances_to_centroids(labels):
        distances = np.zeros(len(labels), dtype=float)
        for g in np.unique(labels):
            idx = np.where(labels == g)[0]
            center = np.mean(coords[idx, :], axis=0)
            d = np.sqrt(np.sum((coords[idx, :] - center) ** 2, axis=1))
            if len(idx) > 1:
                d *= np.sqrt(len(idx) / float(len(idx) - 1))
            distances[idx] = d
        return distances

    def anova_f(distances, labels):
        grand = np.mean(distances)
        ssb = 0.0
        ssw = 0.0
        for g in np.unique(labels):
            idx = np.where(labels == g)[0]
            vals = distances[idx]
            ssb += len(idx) * (np.mean(vals) - grand) ** 2
            ssw += np.sum((vals - np.mean(vals)) ** 2)
        dfb = k - 1
        dfw = n - k
        msb = ssb / dfb
        msw = ssw / dfw
        return np.inf if msw <= 0 else msb / msw

    observed_dist = distances_to_centroids(codes)
    observed_f = anova_f(observed_dist, codes)

    rng = np.random.RandomState(seed)
    perm_f = np.empty(n_permutations, dtype=float)
    for i in range(n_permutations):
        perm_labels = rng.permutation(codes)
        perm_dist = distances_to_centroids(perm_labels)
        perm_f[i] = anova_f(perm_dist, perm_labels)

    p_value = (1.0 + np.sum(perm_f >= observed_f)) / (n_permutations + 1.0)

    group_rows = []
    for g, label in enumerate(levels):
        idx = np.where(codes == g)[0]
        group_rows.append({
            "Group": str(label),
            "N": int(len(idx)),
            "Mean_distance_to_centroid": float(np.mean(observed_dist[idx])),
            "SD_distance_to_centroid": float(np.std(observed_dist[idx], ddof=1)),
        })

    return {
        "N": n,
        "Groups": k,
        "F": float(observed_f),
        "P_value": float(p_value),
        "Permutations": int(n_permutations),
        "Lingoes_constant": float(lingoes_c),
        "Group_dispersion": pd.DataFrame(group_rows),
    }


def pairwise_mean_jaccard(D, groups):
    groups = np.asarray(groups, dtype=object)
    valid = pd.notna(groups)
    D = D[np.ix_(valid, valid)]
    groups = groups[valid].astype(str)
    levels = sorted(pd.unique(groups))
    rows = []
    for a, b in combinations(levels, 2):
        ia = np.where(groups == a)[0]
        ib = np.where(groups == b)[0]
        block = D[np.ix_(ia, ib)]
        rows.append({
            "Group_A": a,
            "Group_B": b,
            "N_A": len(ia),
            "N_B": len(ib),
            "Mean_Jaccard_distance": float(np.mean(block)),
            "Median_Jaccard_distance": float(np.median(block)),
        })
    return pd.DataFrame(rows)


def source_composition(binary, metadata, args):
    temp = pd.DataFrame(binary, columns=args)
    temp.insert(0, "Source", metadata["Source"].values)
    temp = temp[temp["Source"].notna() & (temp["Source"].astype(str).str.strip() != "")]
    means = temp.groupby("Source")[args].mean() * 100.0
    counts = temp.groupby("Source").size().rename("N").to_frame()
    return means, counts


def plot_pcoa(coords, eigen_df, metadata, prefix, title, group_col):
    """Plot first two axes; no dependence on a fragile column-name lookup."""
    if coords.shape[1] < 2:
        raise ValueError("At least two positive PCoA axes are required for plotting.")

    plot_df = metadata.copy().reset_index(drop=True)
    plot_df["PCoA1"] = coords[:, 0]
    plot_df["PCoA2"] = coords[:, 1]
    plot_df[group_col] = plot_df[group_col].fillna("Unknown").astype(str)

    pc1 = float(eigen_df.loc[0, "Explained_percent_positive_eigenvalues"])
    pc2 = float(eigen_df.loc[1, "Explained_percent_positive_eigenvalues"])

    fig, ax = plt.subplots(figsize=(10, 8))
    groups = sorted(plot_df[group_col].unique())
    for group in groups:
        sub = plot_df[plot_df[group_col] == group]
        ax.scatter(
            sub["PCoA1"], sub["PCoA2"],
            s=35, alpha=0.72, label="{} (n={})".format(group, len(sub))
        )

    ax.axhline(0, linewidth=0.7, alpha=0.5)
    ax.axvline(0, linewidth=0.7, alpha=0.5)
    ax.set_xlabel("PCoA1 ({:.2f}% of positive eigenvalue sum)".format(pc1))
    ax.set_ylabel("PCoA2 ({:.2f}% of positive eigenvalue sum)".format(pc2))
    ax.set_title(title)
    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False, fontsize=8)
    fig.tight_layout()
    save_figure(fig, prefix)


def plot_source_heatmap(composition, prefix, title):
    if composition.empty:
        return
    fig_w = max(12, min(24, 0.28 * composition.shape[1] + 5))
    fig_h = max(5, 0.55 * composition.shape[0] + 3)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    im = ax.imshow(composition.values, aspect="auto", interpolation="nearest")
    ax.set_yticks(np.arange(len(composition.index)))
    ax.set_yticklabels(composition.index)
    ax.set_xticks(np.arange(len(composition.columns)))
    ax.set_xticklabels(composition.columns, rotation=90, fontsize=7)
    ax.set_title(title)
    ax.set_xlabel("ARG")
    ax.set_ylabel("Source")
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("Genomes carrying ARG (%)")
    fig.tight_layout()
    save_figure(fig, prefix)


def run_stratum(data, binary, retained_args, label, seed_offset=0):
    """Run all analyses within one genome-type stratum."""
    outdir = os.path.join(OUTPUT_DIR, label)
    os.makedirs(outdir, exist_ok=True)

    data = data.copy().reset_index(drop=True)
    binary = np.asarray(binary, dtype=np.uint8)

    if len(data) != binary.shape[0]:
        raise ValueError("Metadata and binary matrix row counts do not match.")

    print("\n" + "=" * 78)
    print("{} ANALYSIS".format(label.upper()))
    print("=" * 78)
    print("Genomes:", len(data))
    print("ARG features:", len(retained_args))
    print("\nSource counts:")
    print(data["Source"].fillna("Missing").value_counts().to_string())

    # Attach richness calculated from the common retained feature set.
    data["ARG_richness_retained"] = binary.sum(axis=1).astype(int)

    # Export binary matrix with explicit metadata.
    matrix_df = pd.DataFrame(binary, columns=retained_args)
    matrix_out = pd.concat(
        [data[["Genome_ID", "Bacteria", "Accession number", "Genome type",
               "Source", "Assembly level", "Year of isolation", "Size (Mb)"]].reset_index(drop=True),
         matrix_df],
        axis=1
    )
    matrix_out.to_excel(os.path.join(outdir, "01_binary_ARG_matrix.xlsx"), index=False)

    # Prevalence within this stratum.
    prev = pd.DataFrame({
        "ARG": retained_args,
        "Genome_count": binary.sum(axis=0).astype(int),
    })
    prev["Prevalence_percent"] = 100.0 * prev["Genome_count"] / float(len(data))
    prev.sort_values(["Genome_count", "ARG"], ascending=[False, True]).to_excel(
        os.path.join(outdir, "02_ARG_prevalence_within_stratum.xlsx"), index=False
    )

    # Jaccard and PCoA.
    print("Calculating Jaccard distance matrix...")
    D = jaccard_distance_matrix(binary)
    distance_df = pd.DataFrame(D, index=data["Genome_ID"], columns=data["Genome_ID"])
    distance_df.to_excel(os.path.join(outdir, "03_Jaccard_distance_matrix.xlsx"))

    print("Running PCoA...")
    coords, eigen_df, pcoa_diag = pcoa(D)
    coord_df = data.copy()
    for j in range(coords.shape[1]):
        coord_df["PCoA{}".format(j + 1)] = coords[:, j]
    coord_df.to_excel(os.path.join(outdir, "04_PCoA_coordinates.xlsx"), index=False)
    eigen_df.to_excel(os.path.join(outdir, "05_PCoA_eigenvalues.xlsx"), index=False)

    pd.DataFrame([{
        "N_genomes": len(data),
        "N_ARG_features": len(retained_args),
        "Negative_eigenvalue_count": pcoa_diag["negative_eigenvalue_count"],
        "Most_negative_eigenvalue": pcoa_diag["most_negative_eigenvalue"],
        "Positive_eigenvalue_sum": pcoa_diag["positive_eigenvalue_sum"],
        "Interpretation": "Axis percentages use the sum of positive eigenvalues."
    }]).to_excel(os.path.join(outdir, "06_PCoA_diagnostics.xlsx"), index=False)

    # PCoA figure coloured by source.
    plot_pcoa(
        coords, eigen_df, data,
        os.path.join(outdir, "Fig1_PCoA_by_source"),
        "{}: PCoA of ARG profiles (Jaccard)".format(label),
        "Source"
    )

    # Source-level tests: exclude missing source and groups with n < 2.
    source = data["Source"].astype(object)
    source_counts = source.value_counts(dropna=True)
    eligible_sources = source_counts[source_counts >= 2].index.tolist()
    keep = source.notna() & source.isin(eligible_sources)
    source_data = data.loc[keep].reset_index(drop=True)
    source_binary = binary[np.asarray(keep)]
    source_D = D[np.ix_(np.asarray(keep), np.asarray(keep))]
    source_labels = source_data["Source"].astype(str).values

    source_count_df = source_data["Source"].value_counts().rename_axis("Source").reset_index(name="N")
    source_count_df.to_excel(os.path.join(outdir, "07_source_group_counts_tested.xlsx"), index=False)

    if source_data["Source"].nunique() >= 2 and len(source_data) > source_data["Source"].nunique():
        print("Running source PERMANOVA ({} permutations)...".format(N_PERMUTATIONS))
        perma = permanova(
            source_D, source_labels, N_PERMUTATIONS, RANDOM_SEED + seed_offset
        )
        pd.DataFrame([{k: v for k, v in perma.items() if k != "Group_sizes"}]).to_excel(
            os.path.join(outdir, "08_PERMANOVA_source.xlsx"), index=False
        )
        pd.DataFrame([{"Source": k, "N": v} for k, v in perma["Group_sizes"].items()]).to_excel(
            os.path.join(outdir, "08b_PERMANOVA_group_sizes.xlsx"), index=False
        )

        print("Running centroid-based PERMDISP ({} permutations)...".format(N_PERMUTATIONS))
        disp = permdisp_centroid(
            source_D, source_labels, N_PERMUTATIONS, RANDOM_SEED + seed_offset
        )
        disp_summary = {k: v for k, v in disp.items() if k != "Group_dispersion"}
        pd.DataFrame([disp_summary]).to_excel(
            os.path.join(outdir, "09_PERMDISP_source.xlsx"), index=False
        )
        disp["Group_dispersion"].to_excel(
            os.path.join(outdir, "09b_PERMDISP_group_dispersion.xlsx"), index=False
        )

        pairwise_mean_jaccard(source_D, source_labels).to_excel(
            os.path.join(outdir, "10_pairwise_mean_Jaccard_by_source.xlsx"), index=False
        )
    else:
        pd.DataFrame([{
            "Status": "Not run: fewer than two eligible source groups or insufficient residual degrees of freedom."
        }]).to_excel(os.path.join(outdir, "08_PERMANOVA_source.xlsx"), index=False)
        pd.DataFrame([{
            "Status": "Not run: fewer than two eligible source groups or insufficient residual degrees of freedom."
        }]).to_excel(os.path.join(outdir, "09_PERMDISP_source.xlsx"), index=False)

    # Source-level ARG prevalence (descriptive).
    comp, comp_n = source_composition(binary, data, retained_args)
    comp.to_excel(os.path.join(outdir, "11_source_ARG_composition_percent.xlsx"))
    comp_n.to_excel(os.path.join(outdir, "11b_source_sample_sizes.xlsx"))
    plot_source_heatmap(
        comp, os.path.join(outdir, "Fig2_source_ARG_prevalence_heatmap"),
        "{}: source-level ARG prevalence".format(label)
    )

    # Correlation of PCoA axes with richness and genome size.
    corr_rows = []
    n_axes = min(10, coords.shape[1])
    genome_size = pd.to_numeric(data["Size (Mb)"], errors="coerce")
    for j in range(n_axes):
        axis = coords[:, j]
        for var_name, values in [
            ("ARG_richness_retained", data["ARG_richness_retained"].astype(float).values),
            ("Genome_size_Mb", genome_size.values.astype(float)),
        ]:
            valid = np.isfinite(axis) & np.isfinite(values)
            if valid.sum() >= 3 and np.unique(values[valid]).size > 1:
                rho, pval = spearmanr(axis[valid], values[valid])
            else:
                rho, pval = np.nan, np.nan
            corr_rows.append({
                "Axis": "PCoA{}".format(j + 1),
                "Variable": var_name,
                "N": int(valid.sum()),
                "Spearman_rho": rho,
                "P_value": pval,
            })
    corr_df = pd.DataFrame(corr_rows)
    corr_df["FDR_BH"] = bh_fdr(corr_df["P_value"].values)
    corr_df["Significant_FDR_0.05"] = corr_df["FDR_BH"] < ALPHA
    corr_df.to_excel(os.path.join(outdir, "12_PCoA_axis_correlations.xlsx"), index=False)

    return {
        "label": label,
        "n": len(data),
        "n_args": len(retained_args),
        "outdir": outdir,
        "pcoa_eigenvalues": eigen_df,
    }


def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    print("=" * 78)
    print("2.3.6. RESISTOME ORDINATION AND COMPOSITIONAL ANALYSIS")
    print("=" * 78)
    print("Input:", INPUT_FILE)

    if not os.path.isfile(INPUT_FILE):
        raise FileNotFoundError("Input workbook not found: " + INPUT_FILE)

    df = pd.read_excel(INPUT_FILE, sheet_name=SHEET_NAME)
    print("\nRows loaded:", len(df))

    required = [
        "Bacteria", "Accession number", "Genome type", "Source",
        "ARG_list", "Size (Mb)"
    ]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError("Missing required columns: {}".format(", ".join(missing)))

    if len(df) != EXPECTED_TOTAL:
        print("WARNING: expected {} rows; observed {}.".format(EXPECTED_TOTAL, len(df)))

    # Normalize and classify genome types.
    df["Genome_type_normalized"] = df["Genome type"].apply(normalize_genome_type)
    isolate_mask = df["Genome_type_normalized"].isin(ISOLATE_LABELS)
    mag_mask = df["Genome_type_normalized"].isin(MAG_LABELS)
    other_mask = ~(isolate_mask | mag_mask)

    print("\nGenome type counts:")
    print("  Isolate genomes:", int(isolate_mask.sum()))
    print("  MAGs:", int(mag_mask.sum()))
    print("  Other/unknown:", int(other_mask.sum()))

    if other_mask.any():
        unknown = sorted(df.loc[other_mask, "Genome type"].fillna("Missing").astype(str).unique())
        raise ValueError(
            "Unclassified genome types were found. Please resolve them explicitly: {}".format(unknown)
        )

    if int(isolate_mask.sum()) != EXPECTED_ISOLATES or int(mag_mask.sum()) != EXPECTED_MAGS:
        print(
            "WARNING: observed isolate/MAG counts differ from the expected "
            "{} / {}. The script will use the observed classifications.".format(
                EXPECTED_ISOLATES, EXPECTED_MAGS
            )
        )

    # Stable row identifier; retain accession as a separate field.
    accessions = df["Accession number"].fillna("").astype(str).str.strip()
    bacteria = df["Bacteria"].fillna("Unknown").astype(str).str.strip()
    ids = []
    seen = {}
    for i in range(len(df)):
        base = accessions.iloc[i] if accessions.iloc[i] else bacteria.iloc[i]
        seen[base] = seen.get(base, 0) + 1
        ids.append(base if seen[base] == 1 else "{}__row{}".format(base, i + 1))
    df["Genome_ID"] = ids

    print("\nParsing ARG_list...")
    arg_sets = df["ARG_list"].apply(parse_arg_list).tolist()
    all_args = sorted(set().union(*arg_sets))
    prevalence = {a: sum(a in s for s in arg_sets) for a in all_args}

    prevalence_df = pd.DataFrame({
        "ARG": list(prevalence.keys()),
        "Genome_count": list(prevalence.values()),
    })
    if not prevalence_df.empty:
        prevalence_df["Prevalence_percent_all_585"] = (
            100.0 * prevalence_df["Genome_count"] / float(len(df))
        )
        prevalence_df.sort_values(
            ["Genome_count", "ARG"], ascending=[False, True], inplace=True
        )
    prevalence_df.to_excel(os.path.join(OUTPUT_DIR, "00_global_ARG_prevalence.xlsx"), index=False)

    retained_args = sorted([
        a for a, n in prevalence.items()
        if n >= MIN_ARG_PREVALENCE_GLOBAL
    ])
    print("Unique ARGs:", len(all_args))
    print(
        "Retained ARGs (>= {} of all genomes): {}".format(
            MIN_ARG_PREVALENCE_GLOBAL, len(retained_args)
        )
    )
    if not retained_args:
        raise ValueError("No ARGs met the global prevalence threshold.")

    # One common ARG feature space, defined once across the full curated set.
    binary_all = make_binary_matrix(arg_sets, retained_args)

    # Save global binary matrix and the exact feature list.
    global_meta_cols = [
        "Genome_ID", "Bacteria", "Accession number", "Genome type",
        "Source", "Assembly level", "Year of isolation", "Size (Mb)"
    ]
    for col in global_meta_cols:
        if col not in df.columns:
            df[col] = np.nan
    global_matrix = pd.concat(
        [df[global_meta_cols].reset_index(drop=True),
         pd.DataFrame(binary_all, columns=retained_args)],
        axis=1
    )
    global_matrix.to_excel(os.path.join(OUTPUT_DIR, "00_global_binary_ARG_matrix.xlsx"), index=False)

    # Primary analysis: isolates only.
    isolate_indices = np.where(isolate_mask.values)[0]
    isolate_df = df.iloc[isolate_indices].copy().reset_index(drop=True)
    isolate_binary = binary_all[isolate_indices, :]
    isolate_result = run_stratum(
        isolate_df, isolate_binary, retained_args, "01_Isolates_primary", 0
    )

    # MAG sensitivity analysis: separate, not pooled.
    mag_indices = np.where(mag_mask.values)[0]
    mag_df = df.iloc[mag_indices].copy().reset_index(drop=True)
    mag_binary = binary_all[mag_indices, :]
    mag_result = run_stratum(
        mag_df, mag_binary, retained_args, "02_MAGs_sensitivity", 100
    )

    # Assembly-level sensitivity within isolate genomes only.
    if "Assembly level" in isolate_df.columns:
        assembly = isolate_df["Assembly level"].fillna("").astype(str).str.strip()
        counts = assembly[ assembly != "" ].value_counts()
        eligible = counts[counts >= 2].index.tolist()
        keep = assembly.isin(eligible).values
        if keep.sum() >= 3 and len(set(assembly[keep])) >= 2:
            asm_dir = os.path.join(OUTPUT_DIR, "03_Isolate_assembly_sensitivity")
            os.makedirs(asm_dir, exist_ok=True)
            asm_D = jaccard_distance_matrix(isolate_binary[keep, :])
            asm_groups = assembly[keep].astype(str).values
            asm_perma = permanova(
                asm_D, asm_groups, N_PERMUTATIONS, RANDOM_SEED + 300
            )
            pd.DataFrame([{k: v for k, v in asm_perma.items() if k != "Group_sizes"}]).to_excel(
                os.path.join(asm_dir, "PERMANOVA_assembly_level.xlsx"), index=False
            )
            asm_disp = permdisp_centroid(
                asm_D, asm_groups, N_PERMUTATIONS, RANDOM_SEED + 300
            )
            pd.DataFrame([{k: v for k, v in asm_disp.items() if k != "Group_dispersion"}]).to_excel(
                os.path.join(asm_dir, "PERMDISP_assembly_level.xlsx"), index=False
            )
            asm_disp["Group_dispersion"].to_excel(
                os.path.join(asm_dir, "PERMDISP_group_dispersion.xlsx"), index=False
            )
        else:
            with open(os.path.join(OUTPUT_DIR, "03_Isolate_assembly_sensitivity_NOT_RUN.txt"), "w", encoding="utf-8") as handle:
                handle.write("Not run: fewer than two assembly categories had at least two isolate genomes each.\n")

    # Run-level summary.
    summary_rows = [
        {
            "Dataset": "All curated genomes (feature selection only)",
            "N_genomes": len(df),
            "N_ARG_features_used": len(retained_args),
            "Role": "Defines common ARG feature set; no pooled source inference."
        },
        {
            "Dataset": "Isolate genomes",
            "N_genomes": len(isolate_df),
            "N_ARG_features_used": len(retained_args),
            "Role": "Primary source-level analysis."
        },
        {
            "Dataset": "MAGs",
            "N_genomes": len(mag_df),
            "N_ARG_features_used": len(retained_args),
            "Role": "Separate sensitivity analysis."
        },
    ]
    pd.DataFrame(summary_rows).to_excel(
        os.path.join(OUTPUT_DIR, "04_overall_analysis_summary.xlsx"), index=False
    )

    report_path = os.path.join(OUTPUT_DIR, "05_analysis_summary.txt")
    with open(report_path, "w", encoding="utf-8") as handle:
        handle.write("RESISTOME ORDINATION AND COMPOSITIONAL ANALYSIS\n")
        handle.write("=" * 60 + "\n")
        handle.write("Input: {}\n".format(INPUT_FILE))
        handle.write("Total genomes: {}\n".format(len(df)))
        handle.write("Isolate genomes: {}\n".format(len(isolate_df)))
        handle.write("MAGs: {}\n".format(len(mag_df)))
        handle.write("Unique ARGs: {}\n".format(len(all_args)))
        handle.write("Globally retained ARGs (prevalence >= {}): {}\n".format(
            MIN_ARG_PREVALENCE_GLOBAL, len(retained_args)
        ))
        handle.write("Permutations: {}\n".format(N_PERMUTATIONS))
        handle.write("\nDESIGN\n")
        handle.write(
            "Isolates were analysed as the primary dataset. MAGs were analysed "
            "separately as a sensitivity dataset. The two genome types were not "
            "pooled for source-level PERMANOVA/PERMDISP.\n"
        )
        handle.write(
            "\nThe ARG feature set was selected globally (>=5 of all curated genomes) "
            "and then held constant across isolate and MAG analyses.\n"
        )
        handle.write(
            "\nPERMANOVA tests association between source labels and multivariate "
            "ARG composition. It is not a causal or taxonomy-adjusted source effect.\n"
        )
        handle.write(
            "\nPERMDISP is centroid-based, uses Lingoes-corrected PCoA coordinates, "
            "and applies a small-sample distance adjustment. It is not the "
            "spatial-median version of vegan::betadisper.\n"
        )
        handle.write(
            "\nPCoA axis percentages are proportions of the sum of positive "
            "eigenvalues; Jaccard dissimilarities can be non-Euclidean.\n"
        )

    print("\n" + "=" * 78)
    print("ANALYSIS COMPLETE")
    print("=" * 78)
    print("Output directory:", OUTPUT_DIR)
    print("Primary isolate results:", isolate_result["outdir"])
    print("MAG sensitivity results:", mag_result["outdir"])
    print("Summary:", report_path)
    print("\nAll figures are exported as PNG, PDF, and SVG.")


if __name__ == "__main__":
    main()
