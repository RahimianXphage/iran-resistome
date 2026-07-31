import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os
import glob
import re
from datetime import datetime
import scipy.stats as stats
from scipy.stats import sem, t

try:
    import scikit_posthocs as sp
except ImportError:
    import subprocess
    subprocess.check_call(['pip', 'install', 'scikit-posthocs'])
    import scikit_posthocs as sp

# =============================================================================
# 0. Display names mapping
# =============================================================================
display_names = {
    'Animal': 'Animal‑associated',
    'Food': 'Food‑associated',
    'Ground water': 'Groundwater',
    'Infectious': 'Human infectious',
    'Microbiome': 'Livestock microbiome',
    'Mushroom': 'Mushroom‑associated',
    'Oil': 'Oil‑contaminated sites',
    'Plant': 'Plant‑associated',
    'Soil and rhizosphere': 'Soil & Rhizosphere',
    'Water': 'Water'
}

# =============================================================================
# 1. Folder and file matching
# =============================================================================
folder = r"D:\Projects\Iran native\Iran AMR\stats\Mean and median"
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
        if "ARG_stats_output" in os.path.basename(f) or "~$" in os.path.basename(f):
            continue
        arg_files.append((cat, f))

arg_dict = dict(arg_files)
gen_dict = dict(general_files)
categories = sorted(set(arg_dict.keys()) & set(gen_dict.keys()))
print(f"\nMatched categories: {categories}")
if not categories:
    raise ValueError("No matching categories found.")

# =============================================================================
# 2. Cleaning function (improved: remove trailing periods)
# =============================================================================
def clean_strain_name(name):
    if not isinstance(name, str):
        return name
    name = name.strip()
    name = re.sub(r'\s+', ' ', name)
    name = name.strip(' .')   # remove trailing spaces and dots
    return name.lower()

# =============================================================================
# 3. Build per‑strain ARG counts (UNION)
# =============================================================================
master_data = []
total_arg_rows = 0

for cat in categories:
    arg_path = arg_dict[cat]
    gen_path = gen_dict[cat]

    gen_df = pd.read_excel(gen_path)
    strain_col = None
    for col in ['Bacteria', 'Strain', 'Name', 'Organism']:
        if col in gen_df.columns:
            strain_col = col
            break
    if strain_col is None:
        strain_col = gen_df.columns[0]

    arg_df = pd.read_excel(arg_path)
    if 'Bacteria' not in arg_df.columns:
        for col in ['Bacteria', 'Strain', 'Name', 'Organism']:
            if col in arg_df.columns:
                arg_df.rename(columns={col: 'Bacteria'}, inplace=True)
                break
        else:
            arg_df.rename(columns={arg_df.columns[0]: 'Bacteria'}, inplace=True)

    gen_df['_clean'] = gen_df[strain_col].apply(clean_strain_name)
    arg_df['_clean'] = arg_df['Bacteria'].apply(clean_strain_name)

    arg_counts = arg_df.groupby('_clean').size().reset_index(name='ARG_count')

    gen_set = set(gen_df['_clean'])
    arg_set = set(arg_counts['_clean'])
    all_set = gen_set | arg_set

    name_map = {}
    for _, row in gen_df.iterrows():
        name_map[row['_clean']] = row[strain_col]
    for _, row in arg_df.iterrows():
        if row['_clean'] not in name_map:
            name_map[row['_clean']] = row['Bacteria']

    rows = []
    for s in all_set:
        count = arg_counts[arg_counts['_clean'] == s]['ARG_count'].sum()
        if pd.isna(count):
            count = 0
        rows.append({
            'Bacteria': name_map.get(s, s),
            'Category': cat,
            'ARG_count': int(count),
            '_clean': s,
            'In_General': s in gen_set,
            'In_ARG': s in arg_set
        })
    sub_df = pd.DataFrame(rows)

    print(f"\n--- Category: {cat} ---")
    print(f"  General strains: {len(gen_set)}")
    print(f"  ARG strains: {len(arg_set)}")
    print(f"  Union: {len(all_set)}")
    print(f"  Only in general: {len(gen_set - arg_set)}")
    print(f"  Only in ARG: {len(arg_set - gen_set)}")
    if len(arg_set - gen_set) > 0:
        print("    Examples (cleaned):", list(arg_set - gen_set)[:5])
    print(f"  Total ARG rows in file: {len(arg_df)}")
    print(f"  Sum of ARG_count (union): {sub_df['ARG_count'].sum()}")

    master_data.append(sub_df)
    total_arg_rows += len(arg_df)

master_df = pd.concat(master_data, ignore_index=True)

print(f"\nTotal ARG rows in all ARG files: {total_arg_rows}")
print(f"Sum of ARG_count in master_df (all): {master_df['ARG_count'].sum()}")
if total_arg_rows == master_df['ARG_count'].sum():
    print("✓ All ARGs counted.")
else:
    print("✗ Mismatch – check cleaning.")

# =============================================================================
# 4. Filter to general‑only strains (the 874 isolates)
# =============================================================================
gen_only_df = master_df[master_df['In_General'] == True].copy()
print(f"\nNumber of strains in general files: {len(gen_only_df)} (should be 874)")

# =============================================================================
# 5. Statistics (including IQR and 95% CI)
# =============================================================================
overall = gen_only_df['ARG_count']
overall_stats = {
    'Category': 'Overall',
    'Mean': overall.mean(),
    'Median': overall.median(),
    'StdDev': overall.std(ddof=1),
    'Q1': overall.quantile(0.25),
    'Q3': overall.quantile(0.75),
    'IQR': overall.quantile(0.75) - overall.quantile(0.25),
    'Range': overall.max() - overall.min(),
    'Count': len(overall)
}
# 95% CI
ci = sem(overall) * t.ppf(0.975, len(overall)-1)
overall_stats['CI_lower'] = overall.mean() - ci
overall_stats['CI_upper'] = overall.mean() + ci

cat_stats_list = []
for cat in categories:
    x = gen_only_df[gen_only_df['Category'] == cat]['ARG_count']
    if len(x) == 0:
        continue
    ci_cat = sem(x) * t.ppf(0.975, len(x)-1) if len(x) > 1 else 0
    cat_stats_list.append({
        'Category': cat,
        'Mean': x.mean(),
        'Median': x.median(),
        'StdDev': x.std(ddof=1),
        'Q1': x.quantile(0.25),
        'Q3': x.quantile(0.75),
        'IQR': x.quantile(0.75) - x.quantile(0.25),
        'min': x.min(),
        'max': x.max(),
        'Range': x.max() - x.min(),
        'Count': len(x),
        'CI_lower': x.mean() - ci_cat,
        'CI_upper': x.mean() + ci_cat
    })

cat_stats_df = pd.DataFrame(cat_stats_list)
# Ensure the order matches the categories list
cat_stats_df = cat_stats_df.set_index('Category').reindex(categories).reset_index()
# Combine with overall
stat_df = pd.concat([cat_stats_df, pd.DataFrame([overall_stats])], ignore_index=True)

# =============================================================================
# 6. Export Excel (with improved sheet handling)
# =============================================================================
excel_output = os.path.join(folder, "ARG_stats_output.xlsx")
try:
    with pd.ExcelWriter(excel_output, engine='openpyxl', mode='w') as writer:
        master_df.to_excel(writer, sheet_name='All_strains_union', index=False)
        gen_only_df.to_excel(writer, sheet_name='General_only_strains', index=False)
        stat_df.to_excel(writer, sheet_name='Summary_statistics', index=False)
    print(f"\nExported statistics to {excel_output}")
except PermissionError:
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    new_name = f"ARG_stats_output_{timestamp}.xlsx"
    excel_output = os.path.join(folder, new_name)
    with pd.ExcelWriter(excel_output, engine='openpyxl') as writer:
        master_df.to_excel(writer, sheet_name='All_strains_union', index=False)
        gen_only_df.to_excel(writer, sheet_name='General_only_strains', index=False)
        stat_df.to_excel(writer, sheet_name='Summary_statistics', index=False)
    print(f"\nFile was locked – saved as {new_name}")

print("\n=== Summary Statistics (including IQR and 95% CI) ===")
print(stat_df.round(3).to_string(index=False))

# =============================================================================
# 7. Statistical comparison (Kruskal-Wallis + Dunn's post-hoc)
# =============================================================================
print("\n" + "="*60)
print("STATISTICAL COMPARISON OF ARG ABUNDANCE AMONG SOURCES")
print("="*60)

# Check that each group has at least one observation
cat_order_stat = sorted(gen_only_df['Category'].unique())
groups = []
for cat in cat_order_stat:
    g = gen_only_df[gen_only_df['Category'] == cat]['ARG_count'].values
    if len(g) == 0:
        raise ValueError(f"Category '{cat}' has no observations.")
    groups.append(g)

# Kruskal-Wallis
h_stat, p_value = stats.kruskal(*groups)
n_total = len(gen_only_df)
k = len(groups)

# Correct epsilon-squared formula: (H - k + 1) / (n - k)
epsilon_sq = (h_stat - k + 1) / (n_total - k)

print(f"Kruskal-Wallis H-statistic: {h_stat:.4f}")
if p_value < 0.001:
    print("Overall p-value: p < 0.001")
else:
    print(f"Overall p-value: {p_value:.3f}")
print(f"Epsilon-squared effect size: {epsilon_sq:.4f} (small=0.01, medium=0.06, large=0.14)")
print("-"*60)

if p_value < 0.05:
    print("Significant differences detected. Performing Dunn's post-hoc test with Benjamini-Hochberg correction...\n")
    posthoc_df = sp.posthoc_dunn(
        gen_only_df, 
        val_col='ARG_count', 
        group_col='Category', 
        p_adjust='fdr_bh'
    )
    print("Pairwise adjusted p-values (matrix):")
    print(posthoc_df.round(4))
    print("-"*60)
    
    # Extract significant pairs using upper triangle
    cats_list = list(posthoc_df.index)
    sig_pairs = []
    for i in range(len(cats_list)):
        for j in range(i+1, len(cats_list)):
            c1 = cats_list[i]
            c2 = cats_list[j]
            p = posthoc_df.loc[c1, c2]
            if p < 0.05:
                sig_pairs.append((c1, c2, p))
    
    if sig_pairs:
        print("Significant pairwise differences (adjusted p < 0.05):")
        for c1, c2, p in sig_pairs:
            disp_c1 = display_names.get(c1, c1)
            disp_c2 = display_names.get(c2, c2)
            print(f"  {disp_c1} vs {disp_c2}: adj p = {p:.4f}")
    else:
        print("No pairwise differences significant after correction.")
    
    # Append post-hoc results to Excel with safe handling
    posthoc_long = posthoc_df.reset_index().melt(id_vars='index', var_name='Category2', value_name='adj_p')
    posthoc_long.rename(columns={'index': 'Category1'}, inplace=True)
    try:
        with pd.ExcelWriter(excel_output, engine='openpyxl', mode='a', if_sheet_exists='replace') as writer:
            posthoc_df.to_excel(writer, sheet_name='Dunn_posthoc_matrix')
            posthoc_long.to_excel(writer, sheet_name='Dunn_posthoc_long', index=False)
        print(f"\nPost-hoc results appended to {os.path.basename(excel_output)}")
    except Exception as e:
        print(f"Could not save post-hoc to Excel: {e}")
else:
    print("No significant overall difference (p > 0.05). No post-hoc test performed.")
    try:
        with pd.ExcelWriter(excel_output, engine='openpyxl', mode='a', if_sheet_exists='replace') as writer:
            pd.DataFrame({'Message': ['Kruskal-Wallis p > 0.05, no post-hoc']}).to_excel(writer, sheet_name='Dunn_posthoc', index=False)
    except:
        pass

print("="*60)

# =============================================================================
# 8. Visualization: Boxplot with mean overlay (using display names)
# =============================================================================
# Order categories by mean for clarity
cat_order = cat_stats_df.sort_values('Mean', ascending=True)['Category'].tolist()

# Use display names for labels
cat_labels = [display_names.get(cat, cat) for cat in cat_order]

# Prepare data in the same order
data_to_plot = [gen_only_df[gen_only_df['Category'] == cat]['ARG_count'].values for cat in cat_order]

fig, ax = plt.subplots(figsize=(10, 6))

bp = ax.boxplot(data_to_plot, labels=cat_labels, patch_artist=True,
                showmeans=True, meanprops={'marker': 'D', 'markerfacecolor': 'red', 'markersize': 8},
                medianprops={'color': 'black', 'linewidth': 2},
                whiskerprops={'linestyle': '--'},
                capprops={'linewidth': 1.5})

# Colour boxes
for patch in bp['boxes']:
    patch.set_facecolor('#2E86AB')

# Overall mean line
overall_mean = overall_stats['Mean']
ax.axhline(y=overall_mean, color='red', linestyle='--', linewidth=1.5,
           label=f'Overall mean = {overall_mean:.2f}')

# Annotate mean values using data‑scaled offset (5% of overall range)
offset = 0.05 * (overall.max() - overall.min())
for i, cat in enumerate(cat_order):
    mean_val = cat_stats_df[cat_stats_df['Category'] == cat]['Mean'].values[0]
    ax.text(i + 1, mean_val + offset, f'{mean_val:.2f}', ha='center', fontsize=8, color='red')

ax.set_ylabel('Number of ARGs per genome', fontsize=12)
ax.set_xlabel('Isolation source', fontsize=12)
ax.set_title('Distribution of ARG burden by isolation source', fontsize=14, weight='bold')
ax.legend()
plt.tight_layout()

# Save figures
svg_path = os.path.join(folder, "ARG_burden_boxplot.svg")
png_path = os.path.join(folder, "ARG_burden_boxplot.png")
plt.savefig(svg_path, format='svg', dpi=300, bbox_inches='tight')
plt.savefig(png_path, format='png', dpi=300, bbox_inches='tight')
print(f"\nBoxplot figures saved to:\n  {svg_path}\n  {png_path}")
plt.close()

print("\n✅ Analysis complete.")
