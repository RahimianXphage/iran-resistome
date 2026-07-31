import pandas as pd
import numpy as np
import os
import glob
import re
from scipy.stats import fisher_exact, chi2_contingency
from statsmodels.stats.multitest import multipletests
from scipy.stats import norm

# =============================================================================
# 0. Configuration
# =============================================================================
MIN_OVERALL_COUNT = 5          # exclude ARGs with overall prevalence < this
GLOBAL_ALPHA = 0.1             # screening threshold for global chi‑square
FDR_ALPHA = 0.05               # false discovery rate for post‑hoc tests

# =============================================================================
# 1. Folder and file matching
# =============================================================================
folder = r"D:\Projects\Iran native\Iran AMR\stats\Individual ARGs"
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
        if "ARG_prevalence_enrichment_results" in os.path.basename(f) or "~$" in os.path.basename(f):
            continue
        arg_files.append((cat, f))

arg_dict = dict(arg_files)
gen_dict = dict(general_files)
categories = sorted(set(arg_dict.keys()) & set(gen_dict.keys()))
print(f"\nMatched categories: {categories}")
if not categories:
    raise ValueError("No matching categories found.")

# =============================================================================
# 2. Helper function to clean strain names (aggressive)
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
# 3. Read general files: build strain->category mapping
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

category_sets = {cat: {s for s, c in strain_to_cat.items() if c == cat} for cat in categories}
all_strains = set(strain_to_cat.keys())

# =============================================================================
# 4. Read ARG files: build presence (strain -> set of ARGs)
# =============================================================================
arg_occurrences = {}
arg_strains_not_in_general = {cat: set() for cat in categories}
total_arg_rows = 0
unique_arg_pairs = set()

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
    
    for _, row in arg_df.iterrows():
        total_arg_rows += 1
        strain = clean_strain_name(row['Bacteria'])
        arg = str(row['ARG']).strip()
        if strain in all_strains:
            unique_arg_pairs.add((strain, arg))
            if strain not in arg_occurrences:
                arg_occurrences[strain] = set()
            arg_occurrences[strain].add(arg)
        else:
            arg_strains_not_in_general[cat].add(strain)

print(f"\nTotal ARG rows across all ARG files: {total_arg_rows}")
print(f"Unique (strain, ARG) pairs from strains in general set: {len(unique_arg_pairs)}")
print(f"Number of strains with ARGs (from the 874 general strains): {len(arg_occurrences)}")

print("\n=== Mismatched strains (in ARG but not in general files) ===")
total_mismatch = 0
for cat, strains in arg_strains_not_in_general.items():
    if strains:
        print(f"  {cat}: {len(strains)} strains missing")
        print(f"    Examples: {list(strains)[:5]}")
        total_mismatch += len(strains)
print(f"Total mismatched strains: {total_mismatch}")

# Collect all ARG names
all_args = set()
for s, arg_set in arg_occurrences.items():
    all_args.update(arg_set)
all_args = sorted(all_args)
print(f"Total unique ARGs (from strains in the 874 set): {len(all_args)}")

arg_to_strains = {arg: set() for arg in all_args}
for strain, arg_set in arg_occurrences.items():
    for arg in arg_set:
        arg_to_strains[arg].add(strain)

# =============================================================================
# 5. Filter rare ARGs
# =============================================================================
filtered_args = [arg for arg in all_args if len(arg_to_strains[arg]) >= MIN_OVERALL_COUNT]
print(f"ARGs retained (overall count >= {MIN_OVERALL_COUNT}): {len(filtered_args)}")
print(f"ARGs filtered out: {len(all_args) - len(filtered_args)}")

# =============================================================================
# 6. Odds ratio and CI with Haldane correction
# =============================================================================
def odds_ratio_haldane(a, b, c, d):
    a_ = a + 0.5
    b_ = b + 0.5
    c_ = c + 0.5
    d_ = d + 0.5
    return (a_ * d_) / (b_ * c_)

def odds_ratio_ci(a, b, c, d, alpha=0.05):
    a_ = a + 0.5
    b_ = b + 0.5
    c_ = c + 0.5
    d_ = d + 0.5
    or_ = (a_ * d_) / (b_ * c_)
    se = np.sqrt(1/a_ + 1/b_ + 1/c_ + 1/d_)
    z = norm.ppf(1 - alpha/2)
    log_or = np.log(or_)
    lower = np.exp(log_or - z * se)
    upper = np.exp(log_or + z * se)
    return lower, upper

# =============================================================================
# 7. Analyse each ARG
# =============================================================================
results = []

for arg in filtered_args:
    strains_with_arg = arg_to_strains[arg]
    overall_count = len(strains_with_arg)
    overall_percent = (overall_count / total_strains) * 100
    
    row = {
        'ARG': arg,
        'overall_count': overall_count,
        'overall_percent': overall_percent
    }
    
    # Global contingency table
    global_table = []
    cat_counts = {}
    for cat in categories:
        cat_strains = category_sets[cat]
        present = len(strains_with_arg.intersection(cat_strains))
        absent = len(cat_strains) - present
        cat_counts[cat] = (present, absent)
        global_table.append([present, absent])
    
    # Global chi-square test
    # Relaxed expected-counts check: we still run the test, but add a warning flag
    try:
        chi2, p_global, dof, expected = chi2_contingency(global_table, correction=False)
        row['global_chi2'] = chi2
        row['global_p'] = p_global
        # Check for low expected counts (warning only, not blocking)
        if (expected < 5).any():
            row['global_warning'] = 'Some expected counts < 5'
        else:
            row['global_warning'] = ''
    except Exception as e:
        row['global_chi2'] = np.nan
        row['global_p'] = 1.0
        row['global_warning'] = str(e)
        p_global = 1.0
    
    # Proceed to one‑vs‑rest if global p < screening threshold
    # Even if expected counts are low, we proceed (Fisher is exact and handles sparse data)
    if p_global < GLOBAL_ALPHA:
        for cat in categories:
            total_cat = cat_strain_count[cat]
            a = cat_counts[cat][0]
            b = total_cat - a
            not_cat_strains = all_strains - category_sets[cat]
            not_cat_with_arg = strains_with_arg - category_sets[cat]
            c = len(not_cat_with_arg)
            d = len(not_cat_strains) - c
            
            table = [[a, b], [c, d]]
            try:
                oddsratio, p = fisher_exact(table, alternative='two-sided')
            except ValueError:
                oddsratio = np.nan
                p = 1.0
            
            or_haldane = odds_ratio_haldane(a, b, c, d)
            ci_low, ci_high = odds_ratio_ci(a, b, c, d)
            percent_cat = (a / total_cat) * 100 if total_cat > 0 else np.nan
            
            row[f'{cat}_count'] = a
            row[f'{cat}_total'] = total_cat
            row[f'{cat}_percent'] = percent_cat
            row[f'{cat}_p'] = p
            row[f'{cat}_oddsratio'] = or_haldane
            row[f'{cat}_ci_lower'] = ci_low
            row[f'{cat}_ci_upper'] = ci_high
    else:
        # Global test not significant; fill NaN
        for cat in categories:
            row[f'{cat}_count'] = np.nan
            row[f'{cat}_total'] = cat_strain_count[cat]
            row[f'{cat}_percent'] = np.nan
            row[f'{cat}_p'] = np.nan
            row[f'{cat}_oddsratio'] = np.nan
            row[f'{cat}_ci_lower'] = np.nan
            row[f'{cat}_ci_upper'] = np.nan
    
    results.append(row)

df_results = pd.DataFrame(results)

# =============================================================================
# 8. FDR correction across all one‑vs‑rest p‑values
# =============================================================================
p_vals = []
positions = []
for i, row in df_results.iterrows():
    for cat in categories:
        p = row.get(f'{cat}_p')
        if pd.notna(p) and p <= 1:
            p_vals.append(p)
            positions.append((i, cat))

print(f"\nTotal p-values collected for FDR correction: {len(p_vals)}")

if p_vals:
    reject, p_adj, _, _ = multipletests(p_vals, alpha=FDR_ALPHA, method='fdr_bh')
    for (i, cat), padj in zip(positions, p_adj):
        df_results.at[i, f'{cat}_adj_p'] = padj
        df_results.at[i, f'{cat}_significant'] = padj < FDR_ALPHA
        if padj < FDR_ALPHA:
            or_val = df_results.at[i, f'{cat}_oddsratio']
            if pd.notna(or_val):
                if or_val > 1:
                    df_results.at[i, f'{cat}_direction'] = 'enriched'
                elif or_val < 1:
                    df_results.at[i, f'{cat}_direction'] = 'depleted'
                else:
                    df_results.at[i, f'{cat}_direction'] = 'ns'
            else:
                df_results.at[i, f'{cat}_direction'] = 'ns'
        else:
            df_results.at[i, f'{cat}_direction'] = 'ns'
else:
    for cat in categories:
        df_results[f'{cat}_adj_p'] = np.nan
        df_results[f'{cat}_significant'] = False
        df_results[f'{cat}_direction'] = 'ns'

# Ensure columns exist
for cat in categories:
    for col_suffix in ['_adj_p', '_significant', '_direction']:
        col = f'{cat}{col_suffix}'
        if col not in df_results.columns:
            if col_suffix == '_significant':
                df_results[col] = False
            else:
                df_results[col] = np.nan

# =============================================================================
# 9. Reorder columns
# =============================================================================
base_cols = ['ARG', 'overall_count', 'overall_percent', 'global_chi2', 'global_p', 'global_warning']
cat_cols = []
for cat in categories:
    cat_cols.extend([
        f'{cat}_count', f'{cat}_total', f'{cat}_percent',
        f'{cat}_p', f'{cat}_adj_p', f'{cat}_significant',
        f'{cat}_oddsratio', f'{cat}_ci_lower', f'{cat}_ci_upper',
        f'{cat}_direction'
    ])
final_cols = base_cols + cat_cols
final_cols = [c for c in final_cols if c in df_results.columns]
df_results = df_results[final_cols]
df_results = df_results.sort_values('overall_count', ascending=False)

# =============================================================================
# 10. Final diagnostic
# =============================================================================
retained_pairs = set()
for arg in filtered_args:
    for strain in arg_to_strains[arg]:
        retained_pairs.add((strain, arg))

print(f"\n=== FINAL DIAGNOSTIC ===")
print(f"Unique (strain, ARG) pairs from all ARG files (strains in general): {len(unique_arg_pairs)}")
print(f"Unique pairs represented by retained ARGs (count >= {MIN_OVERALL_COUNT}): {len(retained_pairs)}")
if len(retained_pairs) == len(unique_arg_pairs):
    print("✓ All unique pairs are represented (rare ARGs excluded by design).")
else:
    print(f"Note: {len(unique_arg_pairs) - len(retained_pairs)} pairs are from rare ARGs (count < {MIN_OVERALL_COUNT}) and are excluded.")

# =============================================================================
# 11. Summary of significant ARG–category pairs
# =============================================================================
print("\n=== Diagnostic: number of significant ARG-category pairs per category ===")
for cat in categories:
    sig_col = f'{cat}_significant'
    if sig_col in df_results.columns:
        sig_count = df_results[sig_col].fillna(False).astype(bool).sum()
        print(f"  {cat}: {sig_count} significant pairs")
    else:
        print(f"  {cat}: column missing")

sig_summary = []
for cat in categories:
    sig_col = f'{cat}_significant'
    if sig_col in df_results.columns:
        sig_series = df_results[sig_col].fillna(False).astype(bool)
        total_sig = sig_series.sum()
        enriched = df_results[sig_series & (df_results[f'{cat}_direction'] == 'enriched')].shape[0]
        depleted = df_results[sig_series & (df_results[f'{cat}_direction'] == 'depleted')].shape[0]
        sig_summary.append({
            'Category': cat,
            'total_significant': int(total_sig),
            'enriched': enriched,
            'depleted': depleted
        })
    else:
        sig_summary.append({'Category': cat, 'total_significant': 0, 'enriched': 0, 'depleted': 0})
df_sig_summary = pd.DataFrame(sig_summary)

# =============================================================================
# 12. Long format of significant pairs
# =============================================================================
long_rows = []
for _, row in df_results.iterrows():
    arg = row['ARG']
    for cat in categories:
        sig_col = f'{cat}_significant'
        if sig_col in row and row[sig_col]:
            long_rows.append({
                'ARG': arg,
                'Category': cat,
                'Direction': row.get(f'{cat}_direction', 'ns'),
                'Adjusted_p': row.get(f'{cat}_adj_p', np.nan),
                'Percent_in_cat': row.get(f'{cat}_percent', np.nan),
                'Odds_ratio': row.get(f'{cat}_oddsratio', np.nan),
                'CI_lower': row.get(f'{cat}_ci_lower', np.nan),
                'CI_upper': row.get(f'{cat}_ci_upper', np.nan)
            })
df_long = pd.DataFrame(long_rows) if long_rows else pd.DataFrame()

# =============================================================================
# 13. Export to Excel
# =============================================================================
output_file = os.path.join(folder, "ARG_prevalence_enrichment_results.xlsx")
with pd.ExcelWriter(output_file, engine='openpyxl') as writer:
    df_results.to_excel(writer, sheet_name='ARG_enrichment_table', index=False)
    df_sig_summary.to_excel(writer, sheet_name='Significant_summary', index=False)
    if not df_long.empty:
        df_long.to_excel(writer, sheet_name='Significant_pairs', index=False)

print(f"\nResults exported to: {output_file}")
print("\n=== Summary of significant ARGs per category ===")
print(df_sig_summary.to_string(index=False))
