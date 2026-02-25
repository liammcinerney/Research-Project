"""
FGSEA Pathway Analysis
Cancer Drug Sensitivity Prediction from Metabolomic Profiles
Author: Liam McInerney
Date: 2024
"""

import pandas as pd
import numpy as np
import gseapy as gp
from gseapy import GSEA
import matplotlib.pyplot as plt
import seaborn as sns
from tqdm import tqdm
import warnings
warnings.filterwarnings('ignore')

# =============================================================================
# SECTION 1: SETUP AND CONFIGURATION
# =============================================================================
# Copy your setup code from Colab here
# Example:
# import pandas as pd
# import numpy as np
# import gseapy as gp
# from gseapy import GSEA

# =============================================================================
# SECTION 2: LOAD DATA
# =============================================================================
# Copy your data loading code from Colab here
# Example:
# correlation_data = pd.read_csv('/content/drive/MyDrive/path/to/correlation_data.csv')

def load_data():
    """Load data for pathway analysis"""
    print("Loading data for pathway analysis...")
    
    correlation_data = pd.read_csv("../ML/combined_spearman_values_classes.csv")
    
    print(f"Correlation data shape: {correlation_data.shape}")
    print(f"Cancer types: {correlation_data['cancer_type'].unique()}")
    
    return correlation_data

# =============================================================================
# SECTION 3: PREPARE DATA FOR FGSEA
# =============================================================================
# Copy your data preparation code from Colab here
# This might include:
# - Creating ranked lists
# - Preparing gene sets
# - Filtering data

def prepare_fgsea_data(correlation_data, cancer_type, class_type='drug'):
    """Prepare data for FGSEA analysis"""
    print(f"Preparing FGSEA data for {cancer_type}...")
    
    # Filter by cancer type
    data = correlation_data[correlation_data['cancer_type'] == cancer_type].copy()
    
    if data.empty:
        print(f"No data found for {cancer_type}")
        return None, None
    
    # Create unique identifier
    data['unique_id'] = data['Drug'] + '%' + data['Metabolite']
    
    # Create ranked list (sorted by spearman value)
    ranked_data = data.sort_values('spearman_value')
    ranked_list = ranked_data['unique_id'].tolist()
    
    # Create named vector for gseapy
    named_vector = pd.Series(range(len(ranked_list)), index=ranked_list)
    
    # Create gene sets based on class type
    if class_type == 'drug':
        class_col = 'Class_drug'
    else:
        class_col = 'Class_metabolite'
    
    gene_sets = {}
    for class_name in data[class_col].dropna().unique():
        class_data = data[data[class_col] == class_name]
        if len(class_data) >= 3:  # Minimum gene set size
            gene_sets[class_name] = class_data['unique_id'].tolist()
    
    print(f"Number of gene sets: {len(gene_sets)}")
    print(f"Gene set sizes: {[len(gs) for gs in gene_sets.values()]}")
    
    return named_vector, gene_sets

# =============================================================================
# SECTION 4: RUN FGSEA ANALYSIS
# =============================================================================
# Copy your FGSEA code from Colab here
# This might include:
# - Running GSEA
# - Parameter optimization
# - Multiple testing corrections

def run_fgsea(named_vector, gene_sets, cancer_type):
    """Run FGSEA analysis"""
    print(f"Running FGSEA for {cancer_type}...")
    
    try:
        # Run GSEA
        gsea_results = gp.gsea(
            data=named_vector,
            gene_sets=gene_sets,
            min_size=3,
            max_size=1000,
            permutation_num=1000,
            outdir=None,
            verbose=True
        )
        
        return gsea_results.res2d
        
    except Exception as e:
        print(f"Error running FGSEA for {cancer_type}: {str(e)}")
        return None

# =============================================================================
# SECTION 5: CREATE ENRICHMENT PLOTS
# =============================================================================
# Copy your enrichment plot code from Colab here
# This might include:
# - Enrichment plots
# - Heatmaps
# - Bar plots

def create_enrichment_plots(gsea_results, cancer_type, top_n=10):
    """Create enrichment plots"""
    print(f"Creating enrichment plots for {cancer_type}...")
    
    if gsea_results is None or gsea_results.empty:
        print("No results to plot")
        return
    
    # Top enriched pathways
    top_pathways = gsea_results.nsmallest(top_n, 'fdr')
    
    # Bar plot of top pathways
    plt.figure(figsize=(12, 8))
    bars = plt.barh(range(len(top_pathways)), -np.log10(top_pathways['fdr']))
    plt.yticks(range(len(top_pathways)), top_pathways['Term'])
    plt.xlabel('-log10(FDR)')
    plt.title(f'Top {top_n} Enriched Pathways - {cancer_type}')
    plt.gca().invert_yaxis()
    
    # Color bars by significance
    for i, bar in enumerate(bars):
        if top_pathways.iloc[i]['fdr'] < 0.05:
            bar.set_color('red')
        else:
            bar.set_color('blue')
    
    plt.tight_layout()
    plt.savefig(f'../ML/fgsea_top_pathways_{cancer_type}.png', dpi=300, bbox_inches='tight')
    plt.show()
    
    # NES distribution
    plt.figure(figsize=(10, 6))
    plt.hist(gsea_results['nes'], bins=30, alpha=0.7, edgecolor='black')
    plt.xlabel('Normalized Enrichment Score (NES)')
    plt.ylabel('Frequency')
    plt.title(f'Distribution of NES - {cancer_type}')
    plt.axvline(0, color='red', linestyle='--', label='NES = 0')
    plt.legend()
    plt.tight_layout()
    plt.savefig(f'../ML/fgsea_nes_distribution_{cancer_type}.png', dpi=300, bbox_inches='tight')
    plt.show()

# =============================================================================
# SECTION 6: PATHWAY HEATMAP
# =============================================================================
# Copy your pathway heatmap code from Colab here
# This might include:
# - Cross-cancer pathway analysis
# - Heatmap visualization
# - Clustering analysis

def create_pathway_heatmap(all_results):
    """Create pathway heatmap across cancer types"""
    print("Creating pathway heatmap...")
    
    if not all_results:
        print("No results to create heatmap")
        return
    
    # Combine results from all cancer types
    combined_results = []
    for cancer_type, results in all_results.items():
        if results is not None and not results.empty:
            results['cancer_type'] = cancer_type
            combined_results.append(results)
    
    if not combined_results:
        print("No valid results for heatmap")
        return
    
    combined_df = pd.concat(combined_results, ignore_index=True)
    
    # Create pivot table for heatmap
    heatmap_data = combined_df.pivot_table(
        values='nes', 
        index='Term', 
        columns='cancer_type', 
        fill_value=0
    )
    
    # Select top pathways
    pathway_counts = combined_df['Term'].value_counts()
    top_pathways = pathway_counts.head(20).index
    heatmap_data = heatmap_data.loc[top_pathways]
    
    # Create heatmap
    plt.figure(figsize=(12, 10))
    sns.heatmap(heatmap_data, 
                cmap='RdBu_r', 
                center=0,
                cbar_kws={'label': 'Normalized Enrichment Score (NES)'})
    plt.title('Pathway Enrichment Across Cancer Types')
    plt.xlabel('Cancer Type')
    plt.ylabel('Pathway')
    plt.tight_layout()
    plt.savefig('../ML/fgsea_pathway_heatmap.png', dpi=300, bbox_inches='tight')
    plt.show()

# =============================================================================
# SECTION 7: SAVE RESULTS
# =============================================================================
# Copy your results saving code from Colab here
# Example:
# gsea_results.to_csv('/content/drive/MyDrive/path/to/fgsea_results.csv', index=False)

def save_results(gsea_results, cancer_type):
    """Save FGSEA results"""
    print(f"Saving FGSEA results for {cancer_type}...")
    
    if gsea_results is None or gsea_results.empty:
        print("No results to save")
        return
    
    # Save results
    filename = f"../ML/fgsea_results_{cancer_type}.csv"
    gsea_results.to_csv(filename, index=False)
    
    print(f"Results saved to {filename}")
    print(f"Number of pathways: {len(gsea_results)}")
    print(f"Significant pathways (FDR < 0.05): {len(gsea_results[gsea_results['fdr'] < 0.05])}")

# =============================================================================
# MAIN EXECUTION
# =============================================================================
if __name__ == "__main__":
    # Load data
    correlation_data = load_data()
    
    # Get cancer types
    cancer_types = correlation_data['cancer_type'].unique()
    
    all_results = {}
    
    # Run FGSEA for each cancer type
    for cancer_type in cancer_types:
        print(f"\n=== Processing {cancer_type} ===")
        
        # Prepare data
        named_vector, gene_sets = prepare_fgsea_data(correlation_data, cancer_type)
        
        if named_vector is not None and gene_sets:
            # Run FGSEA
            gsea_results = run_fgsea(named_vector, gene_sets, cancer_type)
            
            if gsea_results is not None and not gsea_results.empty:
                # Save results
                save_results(gsea_results, cancer_type)
                
                # Create plots
                create_enrichment_plots(gsea_results, cancer_type)
                
                # Store results
                all_results[cancer_type] = gsea_results
    
    # Create pathway heatmap
    create_pathway_heatmap(all_results)
    
    print("FGSEA analysis completed!")


