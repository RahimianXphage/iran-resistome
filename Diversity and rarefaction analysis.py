"""
ARG Richness and Rarefaction Analysis
--------------------------------------
- ARG richness (unique ARGs per genome) as primary alpha diversity metric
- True rarefaction with independent sampling at each sample size (1000 iterations)
- Kruskal-Wallis + Dunn's post-hoc with Cliff's delta effect sizes
- Rarefied richness at standardised sampling depth (20 genomes)
- Observed source-level richness (descriptive, supplementary only)
- Exports to Excel and generates publication-ready figures
"""

import pandas as pd
import numpy as np
import os
import glob
import re
import matplotlib.pyplot as plt
from scipy.stats import kruskal
from statsmodels.stats.multitest import multipletests
import warnings
warnings.filterwarnings('ignore')

import scikit_posthocs as sp

# =============================================================================
# 0. Reproducibility
# =============================================================================
np.random.seed(42)  # fixed seed for reproducible rarefaction

# =============================================================================
# 1. Configuration
# =============================================================================
folder = r"D:\Projects\Iran native\Iran AMR\stats\Diversity"
output_folder = os.path.join(folder, "Diversity_analysis_results")
os.makedirs(output_folder, exist_ok=True)
print(f"Output folder: {output_folder}")

# Rarefaction parameters
N_PERMUTATIONS = 1000
RAREFACTION_STEPS = 30
RAREFY_TO = 20  # standardise to 20 genomes for fair comparison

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
        if "Diversity_analysis_results" in os.path.basename(f) or "~$" in os.path.basename(f):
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
# 4. Read general files: strain -> category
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

print(f"Number of strains with at least one ARG: {len(arg_occurrences)}")

# =============================================================================
# 6. Calculate ARG richness per strain
# =============================================================================
diversity_data = []
for strain in all_strains:
    args = arg_occurrences.get(strain, set())
    diversity_data.append({
        'strain': strain,
        'source': strain_to_cat[strain],
        'arg_richness': len(args),
        'has_arg': len(args) > 0
    })

df_diversity = pd.DataFrame(diversity_data)

# =============================================================================
# 7. Observed source-level richness (descriptive only)
# =============================================================================
source_richness_obs = []
for cat in categories:
    source_strains = [s for s, c in strain_to_cat.items() if c == cat]
    source_args = set()
    for strain in source_strains:
        source_args.update(arg_occurrences.get(strain, set()))
    source_richness_obs.append({
        'source': cat,
        'observed_unique_ARGs': len(source_args),
        'strain_count': len(source_strains)
    })
df_source_richness_obs = pd.DataFrame(source_richness_obs)

# =============================================================================
# 8. TRUE RAREFACTION (independent sampling at each sample size)
# =============================================================================
def true_rarefaction(cat_strains, n_perm=1000, n_steps=30, max_samples=None, target_size=None):
    """
    Compute true rarefaction curve with independent sampling.
    At each sample size k, randomly sample k strains independently (n_perm times).
    """
    if max_samples is None:
        max_samples = len(cat_strains)
    
    # Generate sample sizes using np.linspace for even spacing
    steps = np.linspace(1, max_samples, n_steps, dtype=int)
    steps = sorted(set(steps))
    if target_size is not None and target_size not in steps and target_size <= max_samples:
        steps.append(target_size)
    steps = sorted(set(steps))
    
    results = {s: [] for s in steps}
    
    for _ in range(n_perm):
        for k in steps:
            # Independently sample k strains
            subset = np.random.choice(cat_strains, size=k, replace=False)
            # Count unique ARGs
            unique_args = set()
            for strain in subset:
                unique_args.update(arg_occurrences.get(strain, set()))
            results[k].append(len(unique_args))
    
    rarefaction_df = []
    for sample_size, vals in results.items():
        rarefaction_df.append({
            'sample_size': sample_size,
            'mean': np.mean(vals),
            'ci_lower': np.percentile(vals, 2.5),
            'ci_upper': np.percentile(vals, 97.5),
            'std': np.std(vals)
        })
    return pd.DataFrame(rarefaction_df)

print("\nComputing rarefaction curves (1000 permutations, independent sampling)...")
rarefaction_data = []
for cat in categories:
    strains = [s for s, c in strain_to_cat.items() if c == cat]
    if len(strains) < 3:
        print(f"  {cat}: too few strains ({len(strains)}), skipping rarefaction.")
        continue
    print(f"  {cat}...")
    curve = true_rarefaction(strains, n_perm=N_PERMUTATIONS, n_steps=RAREFACTION_STEPS, target_size=RAREFY_TO)
    curve['source'] = cat
    rarefaction_data.append(curve)

df_rarefaction = pd.concat(rarefaction_data, ignore_index=True)

# =============================================================================
# 9. Rarefied richness at RAREFY_TO (exact extraction)
# =============================================================================
rarefied_richness = []
for cat in categories:
    strains = [s for s, c in strain_to_cat.items() if c == cat]
    if len(strains) < RAREFY_TO:
        print(f"  {cat}: fewer than {RAREFY_TO} strains, skipping rarefied richness.")
        continue
    curve = df_rarefaction[df_rarefaction['source'] == cat]
    row = curve[curve['sample_size'] == RAREFY_TO]
    if len(row) == 0:
        idx = (curve['sample_size'] - RAREFY_TO).abs().idxmin()
        row = curve.loc[[idx]]
    rarefied_richness.append({
        'source': cat,
        'rarefied_to_strains': RAREFY_TO,
        'mean_richness': row.iloc[0]['mean'],
        'ci_lower': row.iloc[0]['ci_lower'],
        'ci_upper': row.iloc[0]['ci_upper'],
        'std': row.iloc[0]['std']
    })

df_rarefied = pd.DataFrame(rarefied_richness)

# =============================================================================
# 10. Statistical tests: Kruskal-Wallis + Dunn's post-hoc on richness
# =============================================================================
cats = sorted(df_diversity['source'].unique())
groups = [df_diversity[df_diversity['source'] == cat]['arg_richness'].values for cat in cats]
valid_groups = [(cat, g) for cat, g in zip(cats, groups) if len(g) > 0]
cats_valid = [cat for cat, _ in valid_groups]
groups_valid = [g for _, g in valid_groups]

# Kruskal-Wallis
h_stat, p_val = kruskal(*groups_valid)

# Effect size: epsilon-squared
n_total = sum(len(g) for g in groups_valid)
k = len(groups_valid)
epsilon_sq = (h_stat - k + 1) / (n_total - k) if n_total > k else 0

print(f"\nKruskal-Wallis on ARG richness: H = {h_stat:.3f}, p = {p_val:.6f}, ε² = {epsilon_sq:.3f}")

# Dunn's post-hoc with FDR
df_dunn = df_diversity[['arg_richness', 'source']].copy()
dunn_result = sp.posthoc_dunn(df_dunn, val_col='arg_richness', group_col='source', p_adjust='fdr_bh')

# Extract significant pairs (keep only group1 < group2)
dunn_long = dunn_result.reset_index().melt(id_vars='index', var_name='group2', value_name='adj_p')
dunn_long.rename(columns={'index': 'group1'}, inplace=True)
dunn_long = dunn_long[dunn_long['group1'] < dunn_long['group2']]
dunn_sig = dunn_long[dunn_long['adj_p'] < 0.05]

# =============================================================================
# 11. Cliff's delta effect sizes for significant pairwise comparisons
# =============================================================================
def cliff_delta(x, y):
    n_x = len(x)
    n_y = len(y)
    if n_x == 0 or n_y == 0:
        return 0
    greater = 0
    less = 0
    for xi in x:
        for yj in y:
            if xi > yj:
                greater += 1
            elif xi < yj:
                less += 1
    delta = (greater - less) / (n_x * n_y)
    return delta

if dunn_sig is not None and len(dunn_sig) > 0:
    cliff_results = []
    for _, row in dunn_sig.iterrows():
        g1 = row['group1']
        g2 = row['group2']
        x = df_diversity[df_diversity['source'] == g1]['arg_richness'].values
        y = df_diversity[df_diversity['source'] == g2]['arg_richness'].values
        delta = cliff_delta(x, y)
        cliff_results.append({
            'group1': g1,
            'group2': g2,
            'adj_p': row['adj_p'],
            'cliff_delta': delta
        })
    df_cliff = pd.DataFrame(cliff_results)

# =============================================================================
# 12. Summary statistics per source
# =============================================================================
summary_stats = df_diversity.groupby('source')['arg_richness'].agg([
    ('n', 'count'),
    ('mean', 'mean'),
    ('median', 'median'),
    ('std', 'std'),
    ('min', 'min'),
    ('max', 'max'),
    ('q1', lambda x: x.quantile(0.25)),
    ('q3', lambda x: x.quantile(0.75))
]).reset_index()
summary_stats['iqr'] = summary_stats['q3'] - summary_stats['q1']
summary_stats['range'] = summary_stats['max'] - summary_stats['min']

# =============================================================================
# 13. Export results to Excel
# =============================================================================
excel_file = os.path.join(output_folder, "alpha_diversity_results.xlsx")
with pd.ExcelWriter(excel_file, engine='openpyxl') as writer:
    summary_stats.to_excel(writer, sheet_name='Summary_Statistics', index=False)
    df_diversity.to_excel(writer, sheet_name='Per_Strain_Richness', index=False)
    df_source_richness_obs.to_excel(writer, sheet_name='Observed_Source_Richness', index=False)
    df_rarefied.to_excel(writer, sheet_name='Rarefied_Richness', index=False)
    df_rarefaction.to_excel(writer, sheet_name='Rarefaction_Curves', index=False)
    
    kw_df = pd.DataFrame([{
        'Metric': 'ARG_Richness',
        'H_statistic': h_stat,
        'p_value': p_val,
        'effect_size_epsilon_sq': epsilon_sq,
        'significant': p_val < 0.05
    }])
    kw_df.to_excel(writer, sheet_name='Kruskal_Wallis', index=False)
    
    dunn_result.to_excel(writer, sheet_name='Dunn_posthoc_matrix')
    if dunn_sig is not None and len(dunn_sig) > 0:
        dunn_sig.to_excel(writer, sheet_name='Dunn_significant_pairs', index=False)
    if 'df_cliff' in locals() and len(df_cliff) > 0:
        df_cliff.to_excel(writer, sheet_name='Cliff_delta_effect_sizes', index=False)

print(f"\nResults exported to: {excel_file}")

# =============================================================================
# 14. Print summary
# =============================================================================
print("\n" + "="*60)
print("DIVERSITY SUMMARY")
print("="*60)
print(f"\nARG Richness Kruskal-Wallis: H = {h_stat:.3f}, p = {p_val:.6f}, ε² = {epsilon_sq:.3f}")

if dunn_sig is not None and len(dunn_sig) > 0:
    print("\nSignificant pairwise differences (FDR < 0.05):")
    for _, row in dunn_sig.iterrows():
        print(f"  {row['group1']} vs {row['group2']}: adj p = {row['adj_p']:.4f}")

if 'df_cliff' in locals() and len(df_cliff) > 0:
    print("\nEffect sizes (Cliff's delta):")
    for _, row in df_cliff.iterrows():
        print(f"  {row['group1']} vs {row['group2']}: δ = {row['cliff_delta']:.3f}")

print("\nSource-level richness summary:")
print(summary_stats.to_string(index=False))

# =============================================================================
# 15. Visualisations
# =============================================================================
# 15a. Boxplot of ARG richness (without mean)
fig, ax = plt.subplots(figsize=(10, 6))
data = [df_diversity[df_diversity['source'] == cat]['arg_richness'].values for cat in cats]
bp = ax.boxplot(data, labels=cats, patch_artist=True)
colors = plt.cm.Set3(np.linspace(0, 1, len(cats)))
for patch, color in zip(bp['boxes'], colors):
    patch.set_facecolor(color)
ax.set_xlabel('Source', fontsize=12)
ax.set_ylabel('ARG Richness (unique ARGs per genome)', fontsize=12)
ax.set_title('ARG Richness by Isolation Source', fontsize=14, weight='bold')
ax.tick_params(axis='x', rotation=45)
ax.grid(True, alpha=0.3)
plt.tight_layout()
for ext in ['svg', 'png']:
    fig.savefig(os.path.join(output_folder, f"arg_richness_boxplot.{ext}"),
                format=ext, dpi=300, bbox_inches='tight')
plt.close()

# 15b. Rarefaction curves with 95% CI
fig, ax = plt.subplots(figsize=(10, 6))
for source in df_rarefaction['source'].unique():
    sub = df_rarefaction[df_rarefaction['source'] == source]
    ax.plot(sub['sample_size'], sub['mean'], label=source, linewidth=2)
    ax.fill_between(sub['sample_size'], sub['ci_lower'], sub['ci_upper'], alpha=0.2)
ax.set_xlabel('Number of strains sampled', fontsize=12)
ax.set_ylabel('Cumulative unique ARGs', fontsize=12)
ax.set_title('Rarefaction Curves (1000 permutations, 95% CI)', fontsize=14, weight='bold')
ax.legend(loc='lower right')
ax.grid(True, alpha=0.3)
plt.tight_layout()
for ext in ['svg', 'png']:
    fig.savefig(os.path.join(output_folder, f"rarefaction_curves.{ext}"),
                format=ext, dpi=300, bbox_inches='tight')
plt.close()

# 15c. Rarefied richness bar plot (main figure)
if len(df_rarefied) > 0:
    fig, ax = plt.subplots(figsize=(10, 6))
    df_rarefied_sorted = df_rarefied.sort_values('mean_richness', ascending=False)
    bars = ax.bar(df_rarefied_sorted['source'], df_rarefied_sorted['mean_richness'],
                  yerr=[df_rarefied_sorted['mean_richness'] - df_rarefied_sorted['ci_lower'],
                        df_rarefied_sorted['ci_upper'] - df_rarefied_sorted['mean_richness']],
                  capsize=5, color='steelblue')
    ax.set_xlabel('Source', fontsize=12)
    ax.set_ylabel(f'Rarefied ARG richness (rarefied to {RAREFY_TO} strains)', fontsize=12)
    ax.set_title(f'Rarefied Source-Level ARG Richness', fontsize=14, weight='bold')
    ax.tick_params(axis='x', rotation=45)
    ax.grid(True, axis='y', alpha=0.3)
    for bar, row in zip(bars, df_rarefied_sorted.itertuples()):
        ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.5,
                f'{row.mean_richness:.1f}', ha='center', va='bottom', fontsize=9)
    plt.tight_layout()
    for ext in ['svg', 'png']:
        fig.savefig(os.path.join(output_folder, f"rarefied_source_richness_barplot.{ext}"),
                    format=ext, dpi=300, bbox_inches='tight')
    plt.close()

# 15d. Observed source richness bar plot (supplementary)
fig, ax = plt.subplots(figsize=(10, 6))
df_source_sorted = df_source_richness_obs.sort_values('observed_unique_ARGs', ascending=False)
bars = ax.bar(df_source_sorted['source'], df_source_sorted['observed_unique_ARGs'], color='lightgray')
ax.set_xlabel('Source', fontsize=12)
ax.set_ylabel('Observed unique ARGs in source', fontsize=12)
ax.set_title('Observed Source-Level ARG Richness (descriptive only)', fontsize=14, weight='bold')
ax.tick_params(axis='x', rotation=45)
ax.grid(True, axis='y', alpha=0.3)
for bar, val in zip(bars, df_source_sorted['observed_unique_ARGs']):
    ax.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 1, str(val),
            ha='center', va='bottom', fontsize=9)
plt.tight_layout()
for ext in ['svg', 'png']:
    fig.savefig(os.path.join(output_folder, f"observed_source_richness_barplot_supp.{ext}"),
                format=ext, dpi=300, bbox_inches='tight')
plt.close()

print(f"\nFigures saved to: {output_folder}")
print("\nAlpha diversity analysis complete.")
