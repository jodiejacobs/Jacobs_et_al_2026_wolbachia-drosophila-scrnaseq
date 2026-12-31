import os
import scanpy as sc
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from glob import glob
import argparse
import scipy.sparse
import re
import anndata as ad
import bbknn
import harmonypy
import warnings
import seaborn as sns

# Set plotting settings
sc.settings.set_figure_params(dpi=100, frameon=False)

def integrate(files, out_path, fig_dir, sample, batch_key, min_cells, min_genes, calculate_titer=True, n_pcs=30):
    """
    files: list of h5ad file paths
    """
    # Make output directory if it doesn't exist
    os.makedirs(fig_dir, exist_ok=True)

    # Load all files
    adatas = []
    for file_path in files:
        adata = sc.read_h5ad(file_path)
        # Add batch information based on filename
        batch_name = os.path.splitext(os.path.basename(file_path))[0]
        adata.obs[batch_key] = batch_name
        adatas.append(adata)

    # Set output directory for figures
    sc.settings.figdir = fig_dir

    combined = ad.concat(adatas, join='inner', merge='same', index_unique='-')

    print(f"Combined data shape for {sample}: {combined.shape}")
    print(combined)
    print(f"Data range: {combined.X.min():.3f} to {combined.X.max():.3f}")
    print(combined.X)
    
    # Filter out bacterial genes
    bacteria_genes = ['GQX67_00940', 'GQX67_00945','GQX67_05945'] + [gene for gene in combined.var_names if gene.startswith('16S_')]
    
    bacteria_mask = combined.var_names.isin(bacteria_genes)

    combined = combined[:, ~bacteria_mask]

    # Add log1P_wolbachia_titer if wolbachia_titer exists
    if 'wolbachia_titer' in combined.obs.columns:
        t = combined.obs['wolbachia_titer'].astype(float).to_numpy()
        # log10, not log1p: for a ratio, log1p(x) ~= x below about 0.1, so it
        # leaves the early timepoints compressed, which is the range of
        # interest. Carried over from the filter step when already present.
        if 'log10_wolbachia_titer' not in combined.obs.columns:
            with np.errstate(divide='ignore', invalid='ignore'):
                combined.obs['log10_wolbachia_titer'] = np.where(
                    t > 0, np.log10(np.where(t > 0, t, 1.0)), np.nan)

    # Basic preprocessing
    print("Performing basic preprocessing...")
    combined.X = np.nan_to_num(combined.X, nan=0.0)  # Replace NaN with 0

    sc.pp.filter_cells(combined, min_genes=min_genes)
    sc.pp.filter_genes(combined, min_cells=min_cells)
    
    # Find highly variable genes
    print("Finding highly variable genes...")
    print(f"Data shape before HVG: {combined.shape}")
    print(f"Data range: {combined.X.min():.3f} to {combined.X.max():.3f}")

    # Use seurat method which is more robust
    sc.pp.highly_variable_genes(combined, flavor='seurat', n_top_genes=2000)
    combined = combined[:, combined.var.highly_variable]
        
    # Run PCA
    print("Running PCA...")
    sc.pp.pca(combined, n_comps=n_pcs)
    
    # Save a copy of the unintegrated data for comparison
    combined_unintegrated = combined.copy()
    sc.pp.neighbors(combined_unintegrated, n_pcs=n_pcs)
    sc.tl.umap(combined_unintegrated)
    sc.pl.umap(combined_unintegrated, color=batch_key, save=f'_{sample}_before_batch_correction.pdf')

    bbknn.bbknn(combined, batch_key=batch_key, n_pcs=n_pcs, neighbors_within_batch=5)
            
    # Run UMAP and clustering
    print("Running UMAP and Leiden clustering...")
    sc.tl.umap(combined)
    sc.tl.leiden(combined, resolution=0.8)
    
    # Save the integrated object
    print(f"Saving integrated object for {sample} to {out_path}")
    combined.write(out_path)
    
    # Generate diagnostic plots
    print("Generating diagnostic plots...")
    sc.pl.umap(combined, color=batch_key, save=f'_{sample}_bbknn.pdf')
    sc.pl.umap(combined, color='leiden', save=f'_{sample}_bbknn_leiden.pdf')
    
    # If wolbachia_titer exists, plot it too
    if 'wolbachia_titer' in combined.obs.columns:
        # Scale to the data, not a fixed cap. The titer was previously capped
        # at 0.5 by a double-counted denominator; it now spans [0, 1], so a
        # hardcoded vmax=0.50 would saturate the colour scale.
        titer_vmax = float(combined.obs['wolbachia_titer'].quantile(0.99))
        if not np.isfinite(titer_vmax) or titer_vmax <= 0:
            titer_vmax = 1.0
        sc.pl.umap(combined, color='wolbachia_titer', vmin=0.0, vmax=titer_vmax,
                   save=f'_{sample}_bbknn_titer.pdf')
        sc.pl.umap(combined, color='log10_wolbachia_titer',
                   save=f'_{sample}_log10_bbknn_titer.pdf')
        
        # Create a violin plot of titer by batch
        sc.pl.violin(combined, 'wolbachia_titer', groupby=batch_key, save=f'_{sample}_wolbachia_titer_by_rep.pdf')
        
        # Create a violin plot of titer by cluster
        sc.pl.violin(combined, 'wolbachia_titer', groupby='leiden', save=f'_{sample}_wolbachia_titer_by_cluster.pdf')

        # Get the leiden cluster colors from scanpy
        if 'leiden_colors' in combined.uns:
            leiden_colors = combined.uns['leiden_colors']
        else:
            # If colors haven't been set, generate them (scanpy will do this automatically)
            n_clusters = len(combined.obs['leiden'].unique())
            leiden_colors = plt.cm.tab20(range(n_clusters))
        
        # Create a box plot of titer by cluster with individual points
        fig, ax = plt.subplots(figsize=(12, 6))

        # Prepare data
        plot_data = combined.obs[['leiden', 'wolbachia_titer']].copy()
        plot_data = plot_data.sort_values('leiden')
        
        clusters = sorted(plot_data['leiden'].unique())
        
        # Plot individual points first (so they appear under the boxes)
        sns.stripplot(data=plot_data, x='leiden', y='wolbachia_titer', 
                    color='black', alpha=0.3, size=2, ax=ax)
        
        # Plot box plot with leiden colors
        box_parts = ax.boxplot([plot_data[plot_data['leiden'] == cluster]['wolbachia_titer'].values 
                                for cluster in clusters],
                                positions=range(len(clusters)),
                                widths=0.6,
                                patch_artist=True,
                                whiskerprops=dict(alpha=0.7),
                                capprops=dict(alpha=0.7),
                                medianprops=dict(color='black', linewidth=2))
        
        # Color each box with its corresponding leiden color
        for patch, color in zip(box_parts['boxes'], leiden_colors):
            patch.set_facecolor(color)
            patch.set_alpha(0.7)
        
        ax.set_xlabel('Leiden Cluster')
        ax.set_ylabel('Wolbachia Titer')
        ax.set_xticklabels(clusters)
        plt.tight_layout()
        plt.savefig(f'results/combined/{sample}/boxplot_{sample}_wolbachia_titer_by_cluster.pdf', bbox_inches='tight')
        plt.close()
    
    print(f"Integration complete for sample type {sample}!")
    
    # Print summary for this sample type
    print(f"Summary of integrated data for {sample}:")
    print(f"Number of cells: {combined.n_obs}")
    print(f"Number of genes: {combined.n_vars}")
    print(f"Number of batches: {combined.obs[batch_key].nunique()}")
    print(f"Number of clusters: {combined.obs['leiden'].nunique()}")
    
    if 'wolbachia_titer' in combined.obs.columns:
        # Calculate percentage of infected cells
        n_infected = np.sum(combined.obs['wolbachia_titer'] > 0)
        print(f"Number of cells with Wolbachia: {n_infected} ({n_infected/combined.n_obs*100:.2f}%)")
        
        # Calculate average titer
        mean_titer = np.nanmean(combined.obs['wolbachia_titer'])
        median_titer = np.nanmedian(combined.obs['wolbachia_titer'])
        print(f"Average Wolbachia titer: mean={mean_titer:.4f}, median={median_titer:.4f}")
        
        # Calculate titer by batch
        for batch in combined.obs[batch_key].unique():
            batch_cells = combined[combined.obs[batch_key] == batch]
            n_batch_infected = np.sum(batch_cells.obs['wolbachia_titer'] > 0)
            mean_batch_titer = np.nanmean(batch_cells.obs['wolbachia_titer'])
            print(f"  {batch}: {n_batch_infected}/{batch_cells.n_obs} cells infected ({n_batch_infected/batch_cells.n_obs*100:.2f}%), mean titer={mean_batch_titer:.4f}")


def main():
    parser = argparse.ArgumentParser(description='Integrate h5ad files by sample type with batch correction')

    parser.add_argument('--files', required=True, nargs='+', type=str,
                        help='List of h5ad files to integrate')
    parser.add_argument('--sample', type=str, default='NA',
                        help='Sample type (e.g., Infected, Uninfected)')
    parser.add_argument('--batch_key', type=str, default='batch',
                        help='Key in .obs to use for batch information')
    parser.add_argument('--min_cells', type=int, default=3,
                        help='Minimum cells per gene for filtering')
    parser.add_argument('--min_genes', type=int, default=200,
                        help='Minimum genes per cell for filtering')  
    parser.add_argument('--out_path', type=str, default='test_integrated.h5ad',
                        help='Path to save the integrated h5ad file')      
    parser.add_argument('--fig_dir', type=str, default='figures',
                        help='Directory to save figures')    

    args = parser.parse_args()
    
    # Run the integration with list of files
    integrate(
        files=args.files,  # Pass the list of files
        out_path=args.out_path,
        fig_dir=args.fig_dir,
        sample=args.sample, 
        batch_key=args.batch_key,
        min_cells=args.min_cells,
        min_genes=args.min_genes,
    )

if __name__ == "__main__":
    main()