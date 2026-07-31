"""
ARG Co‑occurrence Network Analysis
----------------------------------
For each isolation source (and for all sources combined), this script:
1. Builds a binary presence matrix (strain × ARG)
2. Tests all pairs of ARGs for significant co‑occurrence using Fisher's exact test
3. Applies FDR correction (Benjamini‑Hochberg)
4. Constructs a weighted network where edges represent significant co‑occurrence
5. Computes global and node‑level network metrics
6. Exports results to an Excel file and generates network plots + community heatmaps
"""

import pandas as pd
import numpy as np
import os
import glob
import re
import networkx as nx
import matplotlib.pyplot as plt
from scipy.stats import fisher_exact, norm
from statsmodels.stats.multitest import multipletests
from itertools import combinations
import warnings
# Suppress only specific warnings
warnings.filterwarnings('ignore', category=DeprecationWarning)
warnings.filterwarnings('ignore', category=UserWarning)

# =============================================================================
# 0. Configuration
# =============================================================================
MIN_OCC_GLOBAL = 5      # minimum overall occurrence for an ARG to be considered
MIN_OCC_SUB = 3         # minimum occurrence within a sub‑set (source) to be considered
FDR_ALPHA = 0.05        # false discovery rate threshold
MIN_STRAINS_SOURCE = 10 # minimum number of strains to build a source‑specific network

# =============================================================================
# 1. Folder and file matching
# =============================================================================
folder = r"D:\Projects\Iran native\Iran AMR\stats\network"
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
        if "network_metrics" in os.path.basename(f) or "~$" in os.path.basename(f):
            continue
        arg_files.append((cat, f))

arg_dict = dict(arg_files)
gen_dict = dict(general_files)
categories = sorted(set(arg_dict.keys()) & set(gen_dict.keys()))
print(f"\nMatched categories: {categories}")
if not categories:
    raise ValueError("No matching categories found. Check file names.")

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
# 3. Read general (Inf) files: build strain → category mapping
# =============================================================================
strain_to_cat = {}
cat_strain_count = {}
for cat in categories:
    gen_path = gen_dict[cat]
    gen_df = pd.read_excel(gen_path)
    # Identify the column containing strain names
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
# 4. Read ARG files: build strain → set of ARGs (presence matrix)
# =============================================================================
arg_occurrences = {}  # strain -> set of ARGs (only for strains in all_strains)
for cat in categories:
    arg_path = arg_dict[cat]
    arg_df = pd.read_excel(arg_path)
    # Ensure 'Bacteria' column
    if 'Bacteria' not in arg_df.columns:
        for col in ['Bacteria', 'Strain', 'Name', 'Organism']:
            if col in arg_df.columns:
                arg_df.rename(columns={col: 'Bacteria'}, inplace=True)
                break
        else:
            arg_df.rename(columns={arg_df.columns[0]: 'Bacteria'}, inplace=True)
    # Ensure 'ARG' column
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

# Build reverse mapping: ARG -> set of strains
arg_to_strains = {}
for strain, args in arg_occurrences.items():
    for arg in args:
        arg_to_strains.setdefault(arg, set()).add(strain)

print(f"Number of strains with at least one ARG: {len(arg_occurrences)}")
print(f"Number of unique ARGs: {len(arg_to_strains)}")

# Filter ARGs with overall count >= MIN_OCC_GLOBAL
args_global = [arg for arg, strains in arg_to_strains.items() if len(strains) >= MIN_OCC_GLOBAL]
print(f"ARGs with >= {MIN_OCC_GLOBAL} occurrences: {len(args_global)}")
arg_to_strains_global = {arg: arg_to_strains[arg] for arg in args_global}

# =============================================================================
# 5. Helper functions for Haldane‑corrected odds ratio and CI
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
# 6. Core function: build co‑occurrence network for a given set of strains
# =============================================================================
def build_cooccurrence_network(arg_to_strains_full, strain_set,
                               min_occ=5, fdr_alpha=0.05,
                               network_name="Network"):
    """
    Build a weighted co‑occurrence network for strains in strain_set.
    Returns: networkx.Graph, dict of presence sets, list of significant edge dicts.
    """
    # Subset ARGs to those present in at least min_occ strains of this set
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

    # Test all pairs using combinations
    for a1, a2 in combinations(args, 2):
        set1, set2 = presence[a1], presence[a2]
        a = len(set1 & set2)          # both
        b = len(set1 - set2)          # only a1
        c = len(set2 - set1)          # only a2
        d = n_strains - a - b - c     # neither
        if a == 0:
            continue  # no co‑occurrence, cannot be significant
        table = [[a, b], [c, d]]
        try:
            or_val, p = fisher_exact(table, alternative='greater')
        except ValueError:
            continue
        
        or_haldane = odds_ratio_haldane(a, b, c, d)
        
        # IMPORTANT: Filter out OR <= 1 (negative or zero association)
        # This ensures all edges represent positive co‑occurrence
        if or_haldane <= 1:
            continue
        
        ci_low, ci_high = odds_ratio_ci(a, b, c, d)
        log_or = np.log2(or_haldane)
        # Ensure weight is positive (should be, since OR > 1)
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
        print(f"  {network_name}: No co‑occurring pairs found (or all OR <= 1).")
        return nx.Graph(), {}, []

    # FDR correction
    reject, p_adj, _, _ = multipletests(p_vals, alpha=fdr_alpha, method='fdr_bh')

    # Build graph
    G = nx.Graph()
    for arg in args:
        G.add_node(arg, prevalence=len(presence[arg]) / n_strains)

    sig_edges = []
    for i, (edge_dict, p_adj_val, rejected) in enumerate(zip(edges_data, p_adj, reject)):
        if rejected:
            a1, a2 = edge_dict['ARG1'], edge_dict['ARG2']
            weight = edge_dict['log2_OR']
            # Edge attributes:
            # - weight: log2(OR) for strength (used for spring layout and clustering)
            # - distance: 1/weight for shortest‑path metrics
            #   (NetworkX interprets smaller distances as closer)
            distance = 1 / weight if weight > 0 else float('inf')
            G.add_edge(a1, a2,
                       weight=weight,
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
# 7. Function to compute network metrics (handles graphs with zero edges)
# =============================================================================
def compute_network_metrics(G):
    if G.number_of_nodes() == 0:
        return {}, {}

    # Create a copy without isolated nodes for connected metrics
    G_connected = G.copy()
    isolates = list(nx.isolates(G_connected))
    G_connected.remove_nodes_from(isolates)

    deg = dict(G.degree())
    if G.edges():
        wdeg = {n: sum(G[n][nb]['weight'] for nb in G[n]) for n in G.nodes()}
    else:
        wdeg = {n: 0 for n in G.nodes()}

    # Betweenness centrality: use distance (1/weight) so stronger edges = shorter paths
    bet = nx.betweenness_centrality(G, weight='distance') if G.edges() else {n: 0 for n in G.nodes()}
    clust = nx.clustering(G, weight='weight') if G.edges() else {n: 0 for n in G.nodes()}

    # Modularity and communities
    if G.number_of_edges() == 0:
        mod = 0
        comm = {n: 0 for n in G.nodes()}
        num_communities = 1
    else:
        try:
            import community.community_louvain as community_louvain
            partition = community_louvain.best_partition(G, weight='weight')
            mod = community_louvain.modularity(partition, G, weight='weight')
            comm = partition
            num_communities = len(set(comm.values()))
        except ImportError:
            try:
                from networkx.algorithms.community import greedy_modularity_communities
                communities = list(greedy_modularity_communities(G, weight='weight'))
                mod = nx.algorithms.community.modularity(G, communities, weight='weight')
                comm = {}
                for i, comm_set in enumerate(communities):
                    for node in comm_set:
                        comm[node] = i
                num_communities = len(communities)
            except Exception:
                mod = 0
                comm = {n: 0 for n in G.nodes()}
                num_communities = 1

    # Largest connected component (using distance for shortest paths)
    largest_cc = max(nx.connected_components(G), key=len) if G.nodes() else set()
    Gcc = G.subgraph(largest_cc).copy() if largest_cc else nx.Graph()
    
    # Average shortest path: use distance (1/weight)
    avg_shortest_path = nx.average_shortest_path_length(Gcc, weight='distance') if (len(largest_cc) > 1 and Gcc.number_of_edges() > 0) else np.nan
    # Diameter: use distance (1/weight)
    diameter = nx.diameter(Gcc, weight='distance') if (len(largest_cc) > 1 and Gcc.number_of_edges() > 0) else np.nan

    # Density of full graph (including isolates)
    density_full = nx.density(G)
    # Density of connected graph (excluding isolates)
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
        'connected_components': nx.number_connected_components(G),
        'largest_component_size': len(largest_cc),
        'avg_clustering': nx.average_clustering(G, weight='weight') if G.edges() else 0,
        'avg_shortest_path': avg_shortest_path,
        'diameter': diameter
    }

    node_metrics = {
        'degree': deg,
        'weighted_degree': wdeg,
        'betweenness': bet,
        'clustering': clust,
        'community': comm,
        'prevalence': {n: G.nodes[n].get('prevalence', 0) for n in G.nodes()}
    }

    return global_metrics, node_metrics

# =============================================================================
# 8. Visualisation functions
# =============================================================================
def plot_network(G, title, output_file, node_size_scale=50, edge_width_scale=2):
    # Remove isolated nodes for cleaner plot
    G_plot = G.copy()
    isolates = [n for n in G_plot.nodes() if G_plot.degree(n) == 0]
    G_plot.remove_nodes_from(isolates)
    if G_plot.number_of_nodes() == 0:
        print(f"  {title}: No edges to plot.")
        return
    fig, ax = plt.subplots(figsize=(14, 10))
    prevalences = [G_plot.nodes[n].get('prevalence', 0.01) for n in G_plot.nodes()]
    max_pre = max(prevalences) if prevalences else 0.01
    node_sizes = [100 + node_size_scale * (p / max_pre) for p in prevalences]
    weights = [G_plot[u][v]['weight'] for u, v in G_plot.edges()]
    max_w = max(weights) if weights else 1
    edge_widths = [0.5 + edge_width_scale * (w / max_w) for w in weights]
    # Use weight for spring layout (strength, not distance)
    pos = nx.spring_layout(G_plot, weight='weight', k=0.5, iterations=200, seed=42)
    nx.draw_networkx_nodes(G_plot, pos, node_size=node_sizes,
                           node_color='lightblue', edgecolors='darkblue', linewidths=1)
    nx.draw_networkx_edges(G_plot, pos, width=edge_widths, alpha=0.6, edge_color='gray')
    nx.draw_networkx_labels(G_plot, pos, font_size=7, font_weight='bold')
    plt.title(title, fontsize=14, weight='bold')
    plt.axis('off')
    plt.tight_layout()
    plt.savefig(output_file, format='png', dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  Network plot saved: {output_file}")

def community_heatmap(G, output_file, title="Adjacency matrix ordered by community"):
    if G.number_of_nodes() == 0 or G.number_of_edges() == 0:
        print("  Graph empty or no edges, skipping heatmap.")
        return
    try:
        import community.community_louvain as community_louvain
        partition = community_louvain.best_partition(G, weight='weight')
    except ImportError:
        from networkx.algorithms.community import greedy_modularity_communities
        communities = list(greedy_modularity_communities(G, weight='weight'))
        partition = {}
        for i, comm_set in enumerate(communities):
            for node in comm_set:
                partition[node] = i
    nodes = sorted(G.nodes(), key=lambda n: partition.get(n, 0))
    adj = nx.to_numpy_array(G, nodelist=nodes, weight='weight')
    fig, ax = plt.subplots(figsize=(10, 8))
    im = ax.imshow(adj, cmap='Blues', interpolation='none')
    if nodes:
        current_comm = partition.get(nodes[0], 0)
        boundaries = []
        for i, node in enumerate(nodes):
            comm = partition.get(node, 0)
            if comm != current_comm:
                boundaries.append(i)
                current_comm = comm
        for b in boundaries:
            ax.axhline(y=b-0.5, color='red', linewidth=2)
            ax.axvline(x=b-0.5, color='red', linewidth=2)
    plt.colorbar(im, label='Edge weight (log2 OR)')
    ax.set_title(title, fontsize=14)
    plt.tight_layout()
    plt.savefig(output_file, format='png', dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  Community heatmap saved: {output_file}")

# =============================================================================
# 9. Build networks: one per source, plus overall (all sources combined)
# =============================================================================
print("\n" + "="*60)
print("BUILDING NETWORKS FOR EACH SOURCE CATEGORY")
print("="*60)

source_networks = {}
for cat in categories:
    cat_strains = {s for s, c in strain_to_cat.items() if c == cat}
    if len(cat_strains) < MIN_STRAINS_SOURCE:
        print(f"\n{cat}: Too few strains ({len(cat_strains)}). Skipping network.")
        continue
    print(f"\n--- {cat} ---")
    G, presence, sig_edges = build_cooccurrence_network(
        arg_to_strains_global, cat_strains,
        min_occ=MIN_OCC_SUB, fdr_alpha=FDR_ALPHA, network_name=cat
    )
    source_networks[cat] = {
        'graph': G,
        'presence': presence,
        'edges': sig_edges,
        'strains': cat_strains
    }

print("\n" + "="*60)
print("BUILDING OVERALL NETWORK (ALL SOURCES COMBINED)")
print("="*60)
G_overall, presence_overall, edges_overall = build_cooccurrence_network(
    arg_to_strains_global, all_strains,
    min_occ=MIN_OCC_GLOBAL, fdr_alpha=FDR_ALPHA, network_name="Overall"
)

# =============================================================================
# 10. Compute metrics for all networks
# =============================================================================
print("\n" + "="*60)
print("COMPUTING NETWORK METRICS")
print("="*60)

all_global_metrics = {}
all_node_metrics = {}

# Source networks
for cat, net_dict in source_networks.items():
    G = net_dict['graph']
    if G.number_of_nodes() > 0:
        global_m, node_m = compute_network_metrics(G)
        all_global_metrics[cat] = global_m
        all_node_metrics[cat] = node_m

# Overall network
if G_overall.number_of_nodes() > 0:
    global_m, node_m = compute_network_metrics(G_overall)
    all_global_metrics['Overall'] = global_m
    all_node_metrics['Overall'] = node_m

# =============================================================================
# 11. Export all results to an Excel file
# =============================================================================
excel_file = os.path.join(folder, 'network_metrics.xlsx')
print(f"\nExporting metrics to: {excel_file}")

with pd.ExcelWriter(excel_file, engine='openpyxl') as writer:
    # Global metrics
    df_global = pd.DataFrame(all_global_metrics).T.reset_index()
    df_global.rename(columns={'index': 'Network'}, inplace=True)
    df_global.to_excel(writer, sheet_name='Global_Metrics', index=False)

    # Node metrics per network
    for name, node_m in all_node_metrics.items():
        if not node_m:
            continue
        df_nodes = pd.DataFrame({
            'Node': list(node_m['degree'].keys()),
            'Degree': list(node_m['degree'].values()),
            'Weighted_Degree': list(node_m['weighted_degree'].values()),
            'Betweenness': list(node_m['betweenness'].values()),
            'Clustering': list(node_m['clustering'].values()),
            'Community': [node_m['community'].get(n, -1) for n in node_m['degree'].keys()],
            'Prevalence': [node_m['prevalence'].get(n, 0) for n in node_m['degree'].keys()]
        })
        df_nodes = df_nodes.sort_values('Degree', ascending=False)
        sheet_name = name[:31]
        df_nodes.to_excel(writer, sheet_name=f'NodeMetrics_{sheet_name}', index=False)

    # Edge lists for all networks that have edges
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
# 12. Generate visualisations
# =============================================================================
print("\n" + "="*60)
print("GENERATING VISUALISATIONS")
print("="*60)

# Source networks
for cat, net_dict in source_networks.items():
    G = net_dict['graph']
    if G.number_of_nodes() > 0:
        plot_network(G, f'ARG Co-occurrence Network: {cat}',
                     os.path.join(folder, f'network_{cat}.png'))
        community_heatmap(G, os.path.join(folder, f'heatmap_{cat}.png'),
                          title=f'Weighted adjacency matrix: {cat}')

# Overall network
if G_overall.number_of_nodes() > 0:
    plot_network(G_overall, 'ARG Co-occurrence Network: Overall (all sources)',
                 os.path.join(folder, 'network_Overall.png'))
    community_heatmap(G_overall, os.path.join(folder, 'heatmap_Overall.png'),
                      title='Weighted adjacency matrix: Overall (all sources)')

print("\n" + "="*60)
print("ANALYSIS COMPLETE")
print("="*60)
print(f"\nOutput files are in: {folder}")
print("  - network_metrics.xlsx (all metrics and edge lists)")
print("  - network_*.png (network plots)")
print("  - heatmap_*.png (community heatmaps)")
