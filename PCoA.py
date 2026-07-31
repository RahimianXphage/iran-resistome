"""
Final ARG Analysis Pipeline (no null model)
-------------------------------------------
- Co-occurrence networks (per source + overall)
  - association = log2(OR_haldane)
  - distance = 1 / OR_haldane (for shortest paths)
  - weighted diameter using Dijkstra
  - shared_genomes >= 2 required
  - network centralisation computed
  - component sizes exported
- PCoA with Jaccard distance (fallback if skbio missing)
- PERMANOVA and PERMDISP (if skbio available)
- Confidence ellipses (95% using chi2)
- Axis correlations (ARG contributions)
- Degree distribution, edge-weight distribution, top hubs
"""

import pandas as pd
import numpy as np
import os
import glob
import re
import networkx as nx
import matplotlib.pyplot as plt
from scipy.stats import fisher_exact, norm, chi2
from statsmodels.stats.multitest import multipletests
from itertools import combinations
from scipy.spatial.distance import pdist, squareform
import warnings
warnings.filterwarnings('ignore')

# Try to import skbio
try:
    from skbio.stats.ordination import pcoa
    from skbio import DistanceMatrix
    from skbio.stats.distance import permanova, permdisp
    SKBIO_AVAILABLE = True
except ImportError:
    SKBIO_AVAILABLE = False
    print("scikit-bio not installed. Using fallback PCoA and skipping PERMANOVA.")

# =============================================================================
# 0. Configuration
# =============================================================================
MIN_OCC_GLOBAL = 5          # 1.2% of 874 strains – justified as rare ARG filter
MIN_OCC_SUB = 3
FDR_ALPHA = 0.05
MIN_STRAINS_SOURCE = 10
MIN_SHARED_GENOMES = 2      # minimum co‑occurrence count for an edge

# =============================================================================
# 1. Folder and file matching
# =============================================================================
folder = r"D:\Projects\Iran native\Iran AMR\stats\PCA"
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
        if "network_metrics" in os.path.basename(f) or "~$" in os.path.basename(f) or "pcoa" in os.path.basename(f).lower() or "top_hubs" in os.path.basename(f):
            continue
        arg_files.append((cat, f))

arg_dict = dict(arg_files)
gen_dict = dict(general_files)
categories = sorted(set(arg_dict.keys()) & set(gen_dict.keys()))
print(f"\nMatched categories: {categories}")
if not categories:
    raise ValueError("No matching categories found.")

# =============================================================================
# 2. Clean strain names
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
# 3. Read general files: strain → category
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
print(f"Total unique strains: {len(all_strains)}")

# =============================================================================
# 4. Read ARG files: build strain → set of ARGs
# =============================================================================
arg_occurrences = {}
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

arg_to_strains = {}
for strain, args in arg_occurrences.items():
    for arg in args:
        arg_to_strains.setdefault(arg, set()).add(strain)

print(f"Number of strains with ARG: {len(arg_occurrences)}")
print(f"Number of unique ARGs: {len(arg_to_strains)}")

# Filter ARGs with overall count >= MIN_OCC_GLOBAL
args_global = [arg for arg, strains in arg_to_strains.items() if len(strains) >= MIN_OCC_GLOBAL]
print(f"ARGs retained (occ >= {MIN_OCC_GLOBAL}): {len(args_global)}")
arg_to_strains_global = {arg: arg_to_strains[arg] for arg in args_global}

# =============================================================================
# 5. Helper functions for odds ratio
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
# 6. Build co-occurrence network (with MIN_SHARED_GENOMES threshold)
# =============================================================================
def build_cooccurrence_network(arg_to_strains_full, strain_set,
                               min_occ=5, fdr_alpha=0.05,
                               min_shared=2,
                               network_name="Network"):
    arg_sub = {}
    for arg, strains in arg_to_strains_full.items():
        intersect = strains.intersection(strain_set)
        if len(intersect) >= min_occ:
            arg_sub[arg] = intersect

    args = sorted(arg_sub.keys())
    if len(args) < 2:
        print(f"  {network_name}: Too few ARGs ({len(args)}). Skipping.")
        return nx.Graph(), {}, []

    n_strains = len(strain_set)
    print(f"  {network_name}: {len(args)} ARGs, {n_strains} strains")

    presence = {arg: arg_sub[arg] for arg in args}
    edges_data = []
    p_vals = []

    for a1, a2 in combinations(args, 2):
        set1, set2 = presence[a1], presence[a2]
        a = len(set1 & set2)
        b = len(set1 - set2)
        c = len(set2 - set1)
        d = n_strains - a - b - c

        # Require at least min_shared co-occurrences
        if a < min_shared:
            continue

        table = [[a, b], [c, d]]
        try:
            or_val, p = fisher_exact(table, alternative='greater')
        except ValueError:
            continue

        or_haldane = odds_ratio_haldane(a, b, c, d)
        if or_haldane <= 1:
            continue

        ci_low, ci_high = odds_ratio_ci(a, b, c, d)
        log_or = np.log2(or_haldane)
        weight = log_or if log_or > 0 else 0

        edges_data.append({
            'ARG1': a1,
            'ARG2': a2,
            'shared_genomes': a,
            'OR_raw': or_val,
            'OR_haldane': or_haldane,
            'log2_OR': weight,
            'CI_lower': ci_low,
            'CI_upper': ci_high,
            'p_value': p
        })
        p_vals.append(p)

    if not p_vals:
        print(f"  {network_name}: No significant pairs (min_shared={min_shared}).")
        return nx.Graph(), {}, []

    reject, p_adj, _, _ = multipletests(p_vals, alpha=fdr_alpha, method='fdr_bh')

    G = nx.Graph()
    for arg in args:
        G.add_node(arg, prevalence=len(presence[arg]) / n_strains)

    sig_edges = []
    for i, (edge_dict, p_adj_val, rejected) in enumerate(zip(edges_data, p_adj, reject)):
        if rejected:
            a1, a2 = edge_dict['ARG1'], edge_dict['ARG2']
            association = edge_dict['log2_OR']
            distance = 1 / edge_dict['OR_haldane']
            G.add_edge(a1, a2,
                       association=association,
                       distance=distance,
                       shared_genomes=edge_dict['shared_genomes'],
                       OR_haldane=edge_dict['OR_haldane'],
                       CI_lower=edge_dict['CI_lower'],
                       CI_upper=edge_dict['CI_upper'],
                       p_adj=p_adj_val)
            sig_edges.append(edge_dict)
            edge_dict['p_adj'] = p_adj_val

    print(f"  {network_name}: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")
    return G, presence, sig_edges

# =============================================================================
# 7. Compute network metrics (with centralisation and component sizes)
# =============================================================================
def compute_network_metrics(G):
    if G.number_of_nodes() == 0:
        return {}, {}

    G_connected = G.copy()
    isolates = list(nx.isolates(G_connected))
    G_connected.remove_nodes_from(isolates)

    deg = dict(G.degree())
    if G.edges():
        wdeg = {n: sum(G[n][nb]['association'] for nb in G[n]) for n in G.nodes()}
    else:
        wdeg = {n: 0 for n in G.nodes()}

    # Centrality
    betweenness = nx.betweenness_centrality(G, weight='distance') if G.edges() else {n: 0 for n in G.nodes()}
    degree_centrality = nx.degree_centrality(G)
    closeness_centrality = nx.closeness_centrality(G, distance='distance') if G.edges() else {n: 0 for n in G.nodes()}
    eigenvector_centrality = nx.eigenvector_centrality(G, weight='association') if G.edges() else {n: 0 for n in G.nodes()}

    # Network centralisation (degree-based)
    if G.edges() and len(G.nodes()) > 1:
        max_deg = max(degree_centrality.values())
        centralisation = sum(max_deg - v for v in degree_centrality.values()) / (len(G.nodes()) - 1)
    else:
        centralisation = 0

    # Clustering (association)
    clust = nx.clustering(G, weight='association') if G.edges() else {n: 0 for n in G.nodes()}

    # Modularity
    if G.number_of_edges() == 0:
        mod = 0
        comm = {n: 0 for n in G.nodes()}
        num_communities = 1
    else:
        try:
            import community.community_louvain as community_louvain
            partition = community_louvain.best_partition(G, weight='association')
            mod = community_louvain.modularity(partition, G, weight='association')
            comm = partition
            num_communities = len(set(comm.values()))
        except ImportError:
            try:
                from networkx.algorithms.community import greedy_modularity_communities
                communities = list(greedy_modularity_communities(G, weight='association'))
                mod = nx.algorithms.community.modularity(G, communities, weight='association')
                comm = {}
                for i, comm_set in enumerate(communities):
                    for node in comm_set:
                        comm[node] = i
                num_communities = len(communities)
            except Exception:
                mod = 0
                comm = {n: 0 for n in G.nodes()}
                num_communities = 1

    # Component sizes
    components = list(nx.connected_components(G))
    component_sizes = sorted([len(c) for c in components], reverse=True)

    # Largest component
    largest_cc = max(components, key=len) if components else set()
    Gcc = G.subgraph(largest_cc).copy() if largest_cc else nx.Graph()

    # Average shortest path (distance)
    avg_shortest_path = nx.average_shortest_path_length(Gcc, weight='distance') if (len(largest_cc) > 1 and Gcc.number_of_edges() > 0) else np.nan

    # Weighted diameter using Dijkstra
    if len(largest_cc) > 1 and Gcc.number_of_edges() > 0:
        lengths = dict(nx.all_pairs_dijkstra_path_length(Gcc, weight='distance'))
        max_len = 0
        for u in lengths:
            for v in lengths[u]:
                if v != u and lengths[u][v] > max_len:
                    max_len = lengths[u][v]
        diameter = max_len
    else:
        diameter = np.nan

    density_full = nx.density(G)
    density_connected = nx.density(G_connected) if G_connected.number_of_nodes() > 0 else 0

    global_metrics = {
        'num_nodes': G.number_of_nodes(),
        'num_edges': G.number_of_edges(),
        'density_full': density_full,
        'density_connected': density_connected,
        'avg_degree': np.mean(list(deg.values())) if deg else 0,
        'avg_weighted_degree': np.mean(list(wdeg.values())) if wdeg else 0,
        'modularity': mod,
        'num_communities': num_communities,
        'connected_components': len(components),
        'largest_component_size': len(largest_cc),
        'component_sizes': component_sizes,
        'avg_clustering': nx.average_clustering(G, weight='association') if G.edges() else 0,
        'avg_shortest_path': avg_shortest_path,
        'diameter': diameter,
        'centralisation': centralisation
    }

    node_metrics = {
        'degree': deg,
        'weighted_degree': wdeg,
        'degree_centrality': degree_centrality,
        'betweenness': betweenness,
        'closeness': closeness_centrality,
        'eigenvector': eigenvector_centrality,
        'clustering': clust,
        'community': comm,
        'prevalence': {n: G.nodes[n].get('prevalence', 0) for n in G.nodes()}
    }

    return global_metrics, node_metrics

# =============================================================================
# 8. Build networks (per source + overall)
# =============================================================================
print("\n" + "="*60)
print("BUILDING NETWORKS")
print("="*60)

source_networks = {}
for cat in categories:
    cat_strains = {s for s, c in strain_to_cat.items() if c == cat}
    if len(cat_strains) < MIN_STRAINS_SOURCE:
        print(f"\n{cat}: Too few strains ({len(cat_strains)}). Skipping.")
        continue
    print(f"\n--- {cat} ---")
    G, presence, sig_edges = build_cooccurrence_network(
        arg_to_strains_global, cat_strains,
        min_occ=MIN_OCC_SUB,
        fdr_alpha=FDR_ALPHA,
        min_shared=MIN_SHARED_GENOMES,
        network_name=cat
    )
    source_networks[cat] = {
        'graph': G,
        'edges': sig_edges,
        'strains': cat_strains
    }

print("\n--- Overall Network ---")
G_overall, _, edges_overall = build_cooccurrence_network(
    arg_to_strains_global, all_strains,
    min_occ=MIN_OCC_GLOBAL,
    fdr_alpha=FDR_ALPHA,
    min_shared=MIN_SHARED_GENOMES,
    network_name="Overall"
)

# =============================================================================
# 9. Compute metrics
# =============================================================================
print("\n" + "="*60)
print("COMPUTING NETWORK METRICS")
print("="*60)

all_global_metrics = {}
all_node_metrics = {}

for cat, net_dict in source_networks.items():
    G = net_dict['graph']
    if G.number_of_nodes() > 0:
        global_m, node_m = compute_network_metrics(G)
        all_global_metrics[cat] = global_m
        all_node_metrics[cat] = node_m

if G_overall.number_of_nodes() > 0:
    global_m, node_m = compute_network_metrics(G_overall)
    all_global_metrics['Overall'] = global_m
    all_node_metrics['Overall'] = node_m

# =============================================================================
# 10. Export network metrics to Excel
# =============================================================================
excel_file = os.path.join(folder, 'network_metrics_final.xlsx')
print(f"\nExporting network metrics to: {excel_file}")

with pd.ExcelWriter(excel_file, engine='openpyxl') as writer:
    df_global = pd.DataFrame(all_global_metrics).T.reset_index()
    df_global.rename(columns={'index': 'Network'}, inplace=True)
    # Expand component_sizes column for readability (convert to string)
    if 'component_sizes' in df_global.columns:
        df_global['component_sizes'] = df_global['component_sizes'].apply(lambda x: str(x) if isinstance(x, list) else x)
    df_global.to_excel(writer, sheet_name='Global_Metrics', index=False)

    for name, node_m in all_node_metrics.items():
        if not node_m:
            continue
        df_nodes = pd.DataFrame({
            'Node': list(node_m['degree'].keys()),
            'Degree': list(node_m['degree'].values()),
            'Weighted_Degree': list(node_m['weighted_degree'].values()),
            'Degree_Centrality': list(node_m['degree_centrality'].values()),
            'Betweenness': list(node_m['betweenness'].values()),
            'Closeness': list(node_m['closeness'].values()),
            'Eigenvector': list(node_m['eigenvector'].values()),
            'Clustering': list(node_m['clustering'].values()),
            'Community': [node_m['community'].get(n, -1) for n in node_m['degree'].keys()],
            'Prevalence': [node_m['prevalence'].get(n, 0) for n in node_m['degree'].keys()]
        })
        df_nodes = df_nodes.sort_values('Degree', ascending=False)
        # Add rank by weighted degree
        df_nodes['WeightedDegree_Rank'] = df_nodes['Weighted_Degree'].rank(ascending=False, method='min').astype(int)
        sheet_name = name[:31]
        df_nodes.to_excel(writer, sheet_name=f'NodeMetrics_{sheet_name}', index=False)

    all_edge_dicts = {}
    for cat, net_dict in source_networks.items():
        if net_dict['edges']:
            all_edge_dicts[f'{cat}_edges'] = net_dict['edges']
    if edges_overall:
        all_edge_dicts['Overall_edges'] = edges_overall

    for name, edges in all_edge_dicts.items():
        if edges:
            df_edges = pd.DataFrame(edges)
            for col in ['OR_raw', 'OR_haldane', 'log2_OR', 'CI_lower', 'CI_upper', 'p_value', 'p_adj']:
                if col in df_edges.columns:
                    df_edges[col] = df_edges[col].round(4)
            sheet_name = name[:31]
            df_edges.to_excel(writer, sheet_name=sheet_name, index=False)

print(f"  Done.")

# =============================================================================
# 11. PCoA with Jaccard (fallback if skbio missing)
# =============================================================================
print("\n" + "="*60)
print("PCoA WITH JACCARD DISTANCE")
print("="*60)

strains_sorted = sorted(all_strains)
args_retained = sorted(args_global)
arg_to_idx = {arg: i for i, arg in enumerate(args_retained)}
X_mat = np.zeros((len(strains_sorted), len(args_retained)), dtype=int)
for i, strain in enumerate(strains_sorted):
    for arg in arg_occurrences.get(strain, set()):
        if arg in arg_to_idx:
            X_mat[i, arg_to_idx[arg]] = 1

print(f"Matrix shape: {X_mat.shape}")

dist_matrix = pdist(X_mat, metric='jaccard')
dist_matrix = squareform(dist_matrix)
print(f"Distance matrix shape: {dist_matrix.shape}")

# Initialise variables
coords = None
explained = None

if SKBIO_AVAILABLE:
    dm = DistanceMatrix(dist_matrix, ids=strains_sorted)
    pcoa_result = pcoa(dm)
    coords = pcoa_result.samples[['PC1', 'PC2']].values
    explained = pcoa_result.proportion_explained
    print(f"Explained: PC1 = {explained[0]:.3f}, PC2 = {explained[1]:.3f}")

    # PERMANOVA and PERMDISP
    groups = [strain_to_cat[s] for s in strains_sorted]
    perm_result = permanova(dm, grouping=groups, permutations=999)
    disp_result = permdisp(dm, grouping=groups, permutations=999)
    print(f"PERMANOVA: pseudo-F = {perm_result['test_statistic']:.4f}, p = {perm_result['p_value']:.4f}")
    print(f"PERMDISP: F = {disp_result['test_statistic']:.4f}, p = {disp_result['p_value']:.4f}")

    # Save PERMANOVA/PERMDISP results (R² note)
    perm_df = pd.DataFrame({
        'Test': ['PERMANOVA', 'PERMDISP'],
        'Statistic': [perm_result['test_statistic'], disp_result['test_statistic']],
        'p_value': [perm_result['p_value'], disp_result['p_value']],
        'R2': [np.nan, np.nan]
    })
    perm_file = os.path.join(folder, 'permutation_tests.xlsx')
    perm_df.to_excel(perm_file, index=False)
    print(f"Permutation test results saved to {perm_file}")
    print("  (Note: R² for PERMANOVA is not directly available from scikit-bio.)")
else:
    # Fallback: classical PCoA
    print("scikit-bio not available. Using fallback PCoA.")
    n = dist_matrix.shape[0]
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ dist_matrix**2 @ J
    eigvals, eigvecs = np.linalg.eigh(B)
    # Sort descending
    idx = np.argsort(eigvals)[::-1]
    eigvals = eigvals[idx]
    eigvecs = eigvecs[:, idx]
    # Keep only positive eigenvalues
    pos = eigvals > 0
    eigvals = eigvals[pos]
    eigvecs = eigvecs[:, pos]
    if len(eigvals) < 2:
        print("  Warning: fewer than 2 positive eigenvalues. Using PC1 only.")
        coords = np.zeros((n, 2))
        if len(eigvals) > 0:
            coords[:, 0] = eigvecs[:, 0] * np.sqrt(eigvals[0])
        explained = np.array([eigvals[0] / eigvals.sum(), 0]) if len(eigvals) > 0 else np.array([1, 0])
    else:
        coords = eigvecs[:, :2] * np.sqrt(eigvals[:2])
        explained = eigvals[:2] / eigvals.sum()
    print(f"Explained: PC1 = {explained[0]:.3f}, PC2 = {explained[1]:.3f}")

# =============================================================================
# 12. Axis correlations (only if coords is defined)
# =============================================================================
if coords is not None:
    axis_corrs = []
    for i, arg in enumerate(args_retained):
        corr1 = np.corrcoef(X_mat[:, i], coords[:, 0])[0, 1] if len(coords) > 0 else np.nan
        corr2 = np.corrcoef(X_mat[:, i], coords[:, 1])[0, 1] if coords.shape[1] > 1 else np.nan
        axis_corrs.append((arg, corr1, corr2))
    df_axis = pd.DataFrame(axis_corrs, columns=['ARG', 'PC1_corr', 'PC2_corr'])
    df_axis = df_axis.sort_values('PC1_corr', ascending=False)
    axis_file = os.path.join(folder, 'pcoa_axis_correlations.xlsx')
    df_axis.to_excel(axis_file, index=False)
    print(f"Axis correlations saved to {axis_file}")
else:
    print("PCoA failed; axis correlations not computed.")

# =============================================================================
# 13. Additional summaries (degree distribution, edge-weight distribution, top hubs)
# =============================================================================
if G_overall.number_of_nodes() > 0:
    degrees = [d for n, d in G_overall.degree()]
    plt.figure(figsize=(6,4))
    plt.hist(degrees, bins=20, edgecolor='black')
    plt.xlabel('Degree')
    plt.ylabel('Frequency')
    plt.title('Degree distribution (Overall network)')
    plt.tight_layout()
    plt.savefig(os.path.join(folder, 'degree_distribution.svg'), format='svg')
    plt.savefig(os.path.join(folder, 'degree_distribution.png'), dpi=300)
    plt.close()

    assoc_weights = [G_overall[u][v]['association'] for u, v in G_overall.edges()]
    plt.figure(figsize=(6,4))
    plt.hist(assoc_weights, bins=20, edgecolor='black')
    plt.xlabel('Association weight (log2 OR)')
    plt.ylabel('Frequency')
    plt.title('Edge-weight distribution (Overall network)')
    plt.tight_layout()
    plt.savefig(os.path.join(folder, 'edge_weight_distribution.svg'), format='svg')
    plt.savefig(os.path.join(folder, 'edge_weight_distribution.png'), dpi=300)
    plt.close()

    node_metrics_overall = all_node_metrics.get('Overall', {})
    if node_metrics_overall:
        df_hubs = pd.DataFrame({
            'Node': list(node_metrics_overall['degree'].keys()),
            'Degree': list(node_metrics_overall['degree'].values()),
            'Weighted_Degree': list(node_metrics_overall['weighted_degree'].values()),
            'Betweenness': list(node_metrics_overall['betweenness'].values())
        })
        df_hubs['WeightedDegree_Rank'] = df_hubs['Weighted_Degree'].rank(ascending=False, method='min').astype(int)
        top_degree = df_hubs.nlargest(20, 'Degree')
        top_weighted = df_hubs.nlargest(20, 'Weighted_Degree')
        top_betweenness = df_hubs.nlargest(20, 'Betweenness')
        with pd.ExcelWriter(os.path.join(folder, 'top_hubs.xlsx')) as writer:
            top_degree.to_excel(writer, sheet_name='Top20_Degree', index=False)
            top_weighted.to_excel(writer, sheet_name='Top20_WeightedDegree', index=False)
            top_betweenness.to_excel(writer, sheet_name='Top20_Betweenness', index=False)
        print("Top hub ARGs exported to top_hubs.xlsx")

# =============================================================================
# 14. PCoA plot with 95% confidence ellipses (if coords exists)
# =============================================================================
if coords is not None and explained is not None:
    from matplotlib.patches import Ellipse
    from scipy.stats import chi2

    def confidence_ellipse(x, y, ax, n_std=2.4477, edgecolor='red', **kwargs):
        """n_std = sqrt(chi2.ppf(0.95, 2)) ≈ 2.4477 for 95% bivariate normal ellipse"""
        if len(x) < 3:
            return
        cov = np.cov(x, y)
        mean_x, mean_y = np.mean(x), np.mean(y)
        eigvals, eigvecs = np.linalg.eigh(cov)
        idx = np.argsort(eigvals)[::-1]
        eigvals = eigvals[idx]
        eigvecs = eigvecs[:, idx]
        angle = np.degrees(np.arctan2(eigvecs[1, 0], eigvecs[0, 0]))
        width, height = 2 * n_std * np.sqrt(eigvals)
        ellipse = Ellipse(xy=(mean_x, mean_y), width=width, height=height, angle=angle,
                          facecolor='none', edgecolor=edgecolor, linewidth=2, **kwargs)
        ax.add_patch(ellipse)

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

    strain_categories_display = [display_names.get(strain_to_cat[s], strain_to_cat[s]) for s in strains_sorted]
    unique_cats = sorted(set(strain_categories_display))
    colors = plt.cm.tab20(np.linspace(0, 1, len(unique_cats)))
    cat_to_color = {cat: colors[i] for i, cat in enumerate(unique_cats)}

    fig, ax = plt.subplots(figsize=(10, 8))

    for cat in unique_cats:
        mask = [c == cat for c in strain_categories_display]
        xs, ys = coords[mask, 0], coords[mask, 1]
        ax.scatter(xs, ys, label=cat, color=cat_to_color[cat], alpha=0.6, s=35)
        if len(xs) > 2:
            confidence_ellipse(xs, ys, ax, n_std=np.sqrt(chi2.ppf(0.95, 2)),
                               edgecolor=cat_to_color[cat], alpha=0.5)

    ax.set_xlabel(f'PCo1 ({explained[0]*100:.1f}%)', fontsize=12)
    ax.set_ylabel(f'PCo2 ({explained[1]*100:.1f}%)', fontsize=12)
    ax.set_title('PCoA of ARG presence-absence (Jaccard distance)', fontsize=14, weight='bold')
    ax.legend(loc='center left', bbox_to_anchor=(1, 0.5), fontsize=9)
    ax.grid(True, alpha=0.3)
    plt.tight_layout()

    for ext in ['svg', 'png']:
        outfile = os.path.join(folder, f'pcoa_arg_profiles.{ext}')
        plt.savefig(outfile, format=ext, dpi=300, bbox_inches='tight')
        print(f"Saved: {outfile}")
    plt.close()
else:
    print("PCoA plot skipped because coordinates not available.")

print("\n" + "="*60)
print("ANALYSIS COMPLETE")
print("="*60)
print(f"\nAll output files saved to: {folder}")
print("  - network_metrics_final.xlsx")
print("  - pcoa_axis_correlations.xlsx (if PCoA succeeded)")
print("  - permutation_tests.xlsx (if skbio available)")
print("  - top_hubs.xlsx")
print("  - degree_distribution.svg/png")
print("  - edge_weight_distribution.svg/png")
print("  - pcoa_arg_profiles.svg/png (if PCoA succeeded)")
