"""
Indicator ARG Analysis (IndVal)
--------------------------------
- Calculates Indicator Value (IndVal) for each ARG across isolation sources
- IndVal = Specificity × Fidelity
- Significance assessed by permutation testing (4999 permutations)
- FDR correction applied
- p-values assigned only to the source with maximum IndVal per ARG
- Exports results to Excel and generates visualisations
"""

import pandas as pd
import numpy as np
import os
import glob
import re
import matplotlib.pyplot as plt
import seaborn as sns
from statsmodels.stats.multitest import multipletests
import warnings
warnings.filterwarnings('ignore')

# =============================================================================
# 0. Reproducibility
# =============================================================================
np.random.seed(42)

# =============================================================================
# 1. Configuration
# =============================================================================
folder = r"D:\Projects\Iran native\Iran AMR\stats\Indicator"
output_folder = os.path.join(folder, "Indicator_analysis_results")
os.makedirs(output_folder, exist_ok=True)
print(f"Output folder: {output_folder}")

N_PERMUTATIONS = 4999  # increased for stable p-values

# =============================================================================
# 2. Read files and map categories
# =============================================================================
all_excel = glob.glob(os.path.join(folder, "*.xlsx"))

print("All Excel files found:")
for f in all_excel:
    print("  " + os.path.basename(f))

def extract_category(filename):
    base = os.path.splitext(filename)[0].strip()
    general_patterns = [r'^Inf_', r'^Inf ', r'^Inf-', r'^General_', r'^General ']
    is_general = False
    cat = base
    for pat in general_patterns:
        if re.match(pat, base, re.IGNORECASE):
            cat = re.sub(pat, '', base, flags=re.IGNORECASE)
            is_general = True
            break
    if not is_general:
        arg_suffixes = ['_ARG', ' ARG', '_arg', ' arg']
        for suf in arg_suffixes:
            if base.endswith(suf):
                cat = base[:-len(suf)]
                break
    cat = cat.strip().strip('_').strip()
    return cat, is_general

arg_files = []
general_files = []
for f in all_excel:
    cat, is_gen = extract_category(os.path.basename(f))
    if is_gen:
        general_files.append((cat, f))
    else:
        if "Indicator_analysis_results" in os.path.basename(f) or "~$" in os.path.basename(f):
            continue
        arg_files.append((cat, f))

arg_dict = dict(arg_files)
gen_dict = dict(general_files)
categories = sorted(set(arg_dict.keys()) & set(gen_dict.keys()))
print(f"\nMatched categories: {categories}")
if not categories:
    raise ValueError("No matching categories found.")

# =============================================================================
# 3. Clean strain names
# =============================================================================
def clean_strain_name(name):
    if not isinstance(name, str):
        return name
    name = name.strip()
    name = re.sub(r'\s+strain\s*', ' ', name, flags=re.IGNORECASE)
    name = re.sub(r'\s+sp\.?\s*', ' ', name, flags=re.IGNORECASE)
    name = re.sub(r'\s+', ' ', name)
    name = name.strip(' .')
    return name.lower()

# =============================================================================
# 4. Read general files: strain -> category, get total strains per source
# =============================================================================
strain_to_cat = {}
cat_strain_count = {}
for cat in categories:
    gen_path = gen_dict[cat]
    gen_df = pd.read_excel(gen_path)
    strain_col = None
    for col in ['Bacteria', 'Strain', 'Name', 'Organism']:
        if col in gen_df.columns:
            strain_col = col
            break
    if strain_col is None:
        strain_col = gen_df.columns[0]
    for s in gen_df[strain_col].dropna():
        clean_s = clean_strain_name(s)
        strain_to_cat[clean_s] = cat
    cat_strain_count[cat] = len(gen_df)

total_strains = sum(cat_strain_count.values())
print(f"\nTotal strains across all categories: {total_strains}")
all_strains = set(strain_to_cat.keys())

# =============================================================================
# 5. Read ARG files: build strain -> set of ARGs
# =============================================================================
arg_occurrences = {}  # strain -> set of ARGs
for cat in categories:
    arg_path = arg_dict[cat]
    arg_df = pd.read_excel(arg_path)
    if 'Bacteria' not in arg_df.columns:
        for col in ['Bacteria', 'Strain', 'Name', 'Organism']:
            if col in arg_df.columns:
                arg_df.rename(columns={col: 'Bacteria'}, inplace=True)
                break
        else:
            arg_df.rename(columns={arg_df.columns[0]: 'Bacteria'}, inplace=True)
    if 'ARG' not in arg_df.columns:
        possible_arg_cols = ['ARG', 'Gene', 'Resistance gene', 'Name']
        found = None
        for col in possible_arg_cols:
            if col in arg_df.columns:
                found = col
                break
        if found is None:
            raise ValueError(f"No ARG column found in {arg_path}")
        arg_df.rename(columns={found: 'ARG'}, inplace=True)

    for row in arg_df.itertuples(index=False):
        strain = clean_strain_name(getattr(row, 'Bacteria'))
        if strain not in all_strains:
            continue
        arg = str(getattr(row, 'ARG')).strip()
        if strain not in arg_occurrences:
            arg_occurrences[strain] = set()
        arg_occurrences[strain].add(arg)

# =============================================================================
# 6. Build presence matrix: strains x ARGs
# =============================================================================
strains_sorted = sorted(all_strains)
all_args = sorted(set().union(*arg_occurrences.values()))
print(f"Number of strains: {len(strains_sorted)}")
print(f"Number of ARGs: {len(all_args)}")

# Build matrix
arg_to_idx = {arg: i for i, arg in enumerate(all_args)}
presence_matrix = np.zeros((len(strains_sorted), len(all_args)), dtype=int)
for i, strain in enumerate(strains_sorted):
    for arg in arg_occurrences.get(strain, set()):
        if arg in arg_to_idx:
            presence_matrix[i, arg_to_idx[arg]] = 1

# Get source for each strain
strain_sources = [strain_to_cat[s] for s in strains_sorted]

# =============================================================================
# 7. Calculate IndVal for each ARG
# =============================================================================
def calculate_indval(presence_matrix, strain_sources, categories):
    """
    Calculate Indicator Value (IndVal) for each ARG.
    IndVal = Specificity × Fidelity × 100
    """
    n_strains, n_args = presence_matrix.shape
    n_cats = len(categories)
    cat_indices = {cat: [i for i, s in enumerate(strain_sources) if s == cat] for cat in categories}
    
    results = []
    for arg_idx in range(n_args):
        arg_presence = presence_matrix[:, arg_idx]
        total_occurrences = arg_presence.sum()
        
        if total_occurrences == 0:
            continue
        
        # Calculate for each category
        for cat in categories:
            idx_list = cat_indices[cat]
            if len(idx_list) == 0:
                continue
            
            # Occurrences in this category
            cat_occurrences = arg_presence[idx_list].sum()
            
            # Specificity (A): proportion of occurrences in this category
            A = cat_occurrences / total_occurrences
            
            # Fidelity (B): proportion of strains in this category carrying the ARG
            B = cat_occurrences / len(idx_list)
            
            # IndVal
            indval = A * B * 100
            
            results.append({
                'ARG': all_args[arg_idx],
                'Source': cat,
                'Specificity': A,
                'Fidelity': B,
                'IndVal': indval,
                'Occurrence': total_occurrences,
                'Occurrence_in_source': cat_occurrences,
                'Total_strains_in_source': len(idx_list)
            })
    
    return pd.DataFrame(results)

# Calculate observed IndVal
df_indval = calculate_indval(presence_matrix, strain_sources, categories)

# =============================================================================
# 8. Identify maximum IndVal per ARG (for permutation p-value assignment)
# =============================================================================
# We will assign the permutation p-value only to the source with max IndVal
max_indval_per_arg = df_indval.loc[df_indval.groupby('ARG')['IndVal'].idxmax()]
max_indval_dict = {row['ARG']: row['IndVal'] for _, row in max_indval_per_arg.iterrows()}
max_source_dict = {row['ARG']: row['Source'] for _, row in max_indval_per_arg.iterrows()}

# =============================================================================
# 9. Permutation test for significance (only for max IndVal per ARG)
# =============================================================================
print(f"\nPerforming permutation test ({N_PERMUTATIONS} permutations)...")

# For each permutation, recalculate IndVal and get max per ARG
perm_max_indvals = {arg: [] for arg in all_args}
for perm in range(N_PERMUTATIONS):
    if (perm + 1) % 500 == 0:
        print(f"  Permutation {perm + 1}/{N_PERMUTATIONS}")
    # Shuffle source labels
    shuffled_sources = np.random.permutation(strain_sources)
    # Calculate IndVal on shuffled data
    perm_df = calculate_indval(presence_matrix, shuffled_sources, categories)
    # Get max IndVal per ARG
    for arg in all_args:
        sub = perm_df[perm_df['ARG'] == arg]
        if len(sub) > 0:
            max_val = sub['IndVal'].max()
            perm_max_indvals[arg].append(max_val)

# Calculate p-values for each ARG (based on max IndVal)
p_values = []
for arg in all_args:
    obs = max_indval_dict.get(arg, 0)
    null_dist = perm_max_indvals.get(arg, [0])
    # p-value = proportion of permutations with max IndVal >= observed
    p = (np.sum(np.array(null_dist) >= obs) + 1) / (len(null_dist) + 1)
    p_values.append({
        'ARG': arg,
        'max_IndVal': obs,
        'max_source': max_source_dict.get(arg, None),
        'p_value': p
    })

df_pvals = pd.DataFrame(p_values)

# FDR correction on p-values (only for max IndVal per ARG)
valid_p = df_pvals['p_value'].notna()
if valid_p.sum() > 0:
    p_vals = df_pvals.loc[valid_p, 'p_value'].values
    _, p_adj, _, _ = multipletests(p_vals, alpha=0.05, method='fdr_bh')
    df_pvals.loc[valid_p, 'p_adj'] = p_adj
    df_pvals.loc[valid_p, 'significant'] = p_adj < 0.05

# =============================================================================
# 10. Merge p-values back to main IndVal results (only for max source)
# =============================================================================
# Create a column for p_value and p_adj, initially NA
df_indval['p_value'] = np.nan
df_indval['p_adj'] = np.nan
df_indval['significant'] = False

# For each ARG, assign p-values only to the row with the max IndVal
for _, row in df_pvals.iterrows():
    arg = row['ARG']
    # Find the row in df_indval where ARG == arg and Source == max_source
    mask = (df_indval['ARG'] == arg) & (df_indval['Source'] == row['max_source'])
    df_indval.loc[mask, 'p_value'] = row['p_value']
    df_indval.loc[mask, 'p_adj'] = row['p_adj']
    df_indval.loc[mask, 'significant'] = row.get('significant', False)

# =============================================================================
# 11. Add rank within source (for supplementary tables)
# =============================================================================
df_indval['Rank_within_source'] = df_indval.groupby('Source')['IndVal'].rank(ascending=False, method='min')

# =============================================================================
# 12. Export results to Excel
# =============================================================================
excel_file = os.path.join(output_folder, "indicator_ARG_results.xlsx")
with pd.ExcelWriter(excel_file, engine='openpyxl') as writer:
    df_indval.to_excel(writer, sheet_name='All_IndVal_results', index=False)
    
    # Summary per source
    source_summary = df_indval.groupby('Source').agg({
        'IndVal': ['max', 'mean', 'std'],
        'significant': 'sum'
    }).reset_index()
    source_summary.columns = ['Source', 'Max_IndVal', 'Mean_IndVal', 'Std_IndVal', 'Significant_count']
    source_summary.to_excel(writer, sheet_name='Source_Summary', index=False)
    
    # Significant indicators only (for easy viewing)
    sig_df = df_indval[df_indval['significant'] == True].copy()
    if len(sig_df) > 0:
        sig_df.to_excel(writer, sheet_name='Significant_Indicators', index=False)
        
        # Top 5 per source
        top5 = sig_df.groupby('Source').head(5)
        top5.to_excel(writer, sheet_name='Top5_per_Source', index=False)

print(f"\nResults exported to: {excel_file}")

# =============================================================================
# 13. Print summary
# =============================================================================
print("\n" + "="*60)
print("INDICATOR ARG ANALYSIS SUMMARY")
print("="*60)

total_args = df_indval['ARG'].nunique()
sig_args = df_indval[df_indval['significant'] == True]['ARG'].nunique()
print(f"\nTotal ARGs analysed: {total_args}")
print(f"Significant indicator ARGs (FDR < 0.05): {sig_args}")

print("\nTop indicator ARGs by source (significant only):")
for source in categories:
    sub = df_indval[(df_indval['Source'] == source) & (df_indval['significant'] == True)]
    if len(sub) > 0:
        top = sub.nlargest(3, 'IndVal')
        print(f"\n  {source}:")
        for _, row in top.iterrows():
            print(f"    {row['ARG']}: IndVal = {row['IndVal']:.1f}%, p_adj = {row['p_adj']:.4f}")

# =============================================================================
# 14. Visualisation: Dot plot (improved: size = IndVal, colour = -log10(FDR))
# =============================================================================
sig_df = df_indval[df_indval['significant'] == True].copy()
if len(sig_df) > 0:
    # For each source, take top 5 (or all if fewer)
    top_plot = sig_df.groupby('Source').apply(lambda x: x.nlargest(5, 'IndVal')).reset_index(drop=True)
    top_plot['neglog_padj'] = -np.log10(top_plot['p_adj'] + 1e-300)
    top_plot['label'] = top_plot['ARG'] + " (" + top_plot['Source'] + ")"
    
    fig, ax = plt.subplots(figsize=(12, max(6, len(top_plot)*0.4)))
    
    # Scatter: size = IndVal, colour = -log10(FDR)
    scatter = ax.scatter(top_plot['IndVal'], 
                         np.arange(len(top_plot)),
                         s=top_plot['IndVal']*3 + 10,  # size scaling
                         c=top_plot['neglog_padj'],
                         cmap='viridis',
                         alpha=0.8,
                         edgecolors='black',
                         linewidth=0.5)
    
    ax.set_yticks(np.arange(len(top_plot)))
    ax.set_yticklabels(top_plot['label'], fontsize=8)
    ax.set_xlabel('Indicator Value (IndVal)', fontsize=12)
    ax.set_title('Top Indicator ARGs per Source (FDR < 0.05)', fontsize=14, weight='bold')
    ax.axvline(x=50, linestyle='--', color='gray', alpha=0.5, label='IndVal = 50')
    ax.grid(True, axis='x', alpha=0.3)
    
    cbar = plt.colorbar(scatter, ax=ax)
    cbar.set_label('-log10(FDR)', fontsize=10)
    
    ax.legend()
    plt.tight_layout()
    
    for ext in ['svg', 'png']:
        fig.savefig(os.path.join(output_folder, f"top_indicator_dotplot.{ext}"),
                    format=ext, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"\nDot plot saved to: {output_folder}")

# =============================================================================
# 15. Visualisation: Heatmap of significant indicators
# =============================================================================
if len(sig_df) > 0:
    # Pivot table: ARG x Source, value = IndVal
    pivot = sig_df.pivot_table(index='ARG', columns='Source', values='IndVal', fill_value=0)
    # Sort by total IndVal
    pivot['total'] = pivot.sum(axis=1)
    pivot = pivot.sort_values('total', ascending=False).drop('total', axis=1)
    
    if len(pivot) > 0:
        fig, ax = plt.subplots(figsize=(12, max(6, len(pivot)*0.3)))
        sns.heatmap(pivot, cmap='Blues', annot=True, fmt='.1f',
                    cbar_kws={'label': 'Indicator Value (IndVal)'},
                    ax=ax, linewidths=0.5, square=True)
        ax.set_title('Significant Indicator ARGs by Source (FDR < 0.05)', fontsize=14)
        plt.tight_layout()
        for ext in ['svg', 'png']:
            fig.savefig(os.path.join(output_folder, f"indicator_heatmap.{ext}"),
                        format=ext, dpi=300, bbox_inches='tight')
        plt.close()
        print(f"Heatmap saved to: {output_folder}")

print("\nIndicator ARG analysis complete.")
