import scanpy as sc
import pandas as pd
import numpy as np
import gseapy as gp
import os

adata = sc.read_h5ad('path_to_your_data.h5ad')

# Define the gene set libraries for Drosophila
FLY_GENE_SETS = ['GO_Biological_Process_2023', 'KEGG_2021_Drosophila'] 
OUTPUT_BASE_DIR = 'test_meiP26_wMel_gseapy_prerank_results_all_clusters'
os.makedirs(OUTPUT_BASE_DIR, exist_ok=True) # Create main output directory

# Get all unique cluster identifiers
cluster_ids = adata.obs['leiden'].unique().categories # Use .categories for categorical data

print(f"Starting GSEA for {len(cluster_ids)} clusters...")

# Loop through each cluster ID
for cluster_id in cluster_ids:
    print(f"\n--- Processing Cluster {cluster_id} ---")
    
    # 1. Run Differential Expression (One vs Rest)
    DE_KEY = f'rank_genes_{cluster_id}_vs_rest'
    sc.tl.rank_genes_groups(adata, 
                            groupby='leiden', 
                            groups=[cluster_id],        
                            reference='rest', 
                            method='wilcoxon',          
                            key_added=DE_KEY,
                            n_genes=adata.shape[1] # Get all genes
                           )
    
    # 2. Extract Results and Create a Ranked Metric
    de_results_df = sc.get.rank_genes_groups_df(adata, group=cluster_id, key=DE_KEY)
    
    # Handle potential issues with 0 adjusted p-values
    min_nonzero_pval = np.min(de_results_df['pvals_adj'][de_results_df['pvals_adj'] > 0])
    de_results_df['pvals_adj'] = de_results_df['pvals_adj'].replace(0, min_nonzero_pval)

    # Calculate combined ranking metric: sign(logFC) * -log10(adjusted p-value)
    de_results_df['rank_score'] = np.sign(de_results_df['logfoldchanges']) * \
                                  (-np.log10(de_results_df['pvals_adj']))

    # Sort and format for GSEApy
    rnk_df = de_results_df[['names', 'rank_score']].sort_values(by='rank_score', ascending=False)
    ranked_gene_series = pd.Series(rnk_df['rank_score'].values, index=rnk_df['names'].values)
    ranked_gene_series = ranked_gene_series.loc[~ranked_gene_series.index.duplicated(keep='first')]

    # 3. Run GSEApy prerank
    cluster_outdir = os.path.join(OUTPUT_BASE_DIR, f'cluster_{cluster_id}_results')
    
    print(f"Running GSEApy prerank for Cluster {cluster_id}...")
    prerank_results = gp.prerank(rnk=ranked_gene_series,
                                 gene_sets=FLY_GENE_SETS,
                                 organism='Fly',
                                 outdir=cluster_outdir, # Saves results to a unique folder
                                 seed=42,
                                 threads=4,
                                 figsize=[6, 5]
                                )
    
    # 4. Save main results table for all pathways
    if not prerank_results.res2d.empty:
        results_path = os.path.join(cluster_outdir, f'GSEApy_results_summary_cluster_{cluster_id}.csv')
        prerank_results.res2d.to_csv(results_path)
        print(f"Results saved to {results_path}")
    else:
        print(f"No significant results found for Cluster {cluster_id}")

print("\n--- All GSEA analyses complete. ---")
