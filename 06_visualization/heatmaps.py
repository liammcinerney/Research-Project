"""
Heatmap Visualizations
Cancer Drug Sensitivity Prediction from Metabolomic Profiles
Author: Liam McInerney
Date: 2024
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.spatial.distance import pdist
import warnings
warnings.filterwarnings('ignore')

# =============================================================================
# SECTION 1: SETUP AND CONFIGURATION
# =============================================================================
# Copy your setup code from Colab here
# Example:
# import pandas as pd
# import numpy as np
# import matplotlib.pyplot as plt
# import seaborn as sns

# =============================================================================
# SECTION 2: LOAD DATA
# =============================================================================
# Copy your data loading code from Colab here
# Example:
# correlation_data = pd.read_csv('/content/drive/MyDrive/path/to/correlation_data.csv')

def load_data():
    """Load data for visualization"""
    print("Loading data for visualization...")
    
    correlation_data = pd.read_csv("../ML/combined_spearman_values_classes.csv")
    
    print(f"Correlation data shape: {correlation_data.shape}")
    
    return correlation_data

# =============================================================================
# SECTION 3: PREPARE DATA FOR HEATMAPS
# =============================================================================
# Copy your data preparation code from Colab here
# This might include:
# - Pivoting correlation data
# - Filtering by significance
# - Selecting top correlations
# - Creating matrices

def prepare_heatmap_data(correlation_data, cancer_type=None, top_n=50):
    """Prepare data for heatmap visualization"""
    print(f"Preparing heatmap data for {cancer_type or 'all cancer types'}...")
    
    # Filter by cancer type if specified
    if cancer_type:
        data = correlation_data[correlation_data['cancer_type'] == cancer_type].copy()
    else:
        data = correlation_data.copy()
    
    # Filter significant correlations
    significant_data = data[data['p_value'] < 0.05].copy()
    
    if significant_data.empty:
        print("No significant correlations found")
        return None
    
    # Get top correlations by absolute spearman value
    top_correlations = significant_data.nlargest(top_n, 'spearman_value')
    
    # Create pivot table
    heatmap_data = top_correlations.pivot_table(
        values='spearman_value',
        index='Drug',
        columns='Metabolite',
        fill_value=0
    )
    
    print(f"Heatmap data shape: {heatmap_data.shape}")
    
    return heatmap_data

# =============================================================================
# SECTION 4: CREATE CORRELATION HEATMAPS
# =============================================================================
# Copy your correlation heatmap code from Colab here
# This might include:
# - Drug-metabolite heatmaps
# - Clustered heatmaps
# - Annotated heatmaps

def create_correlation_heatmap(heatmap_data, cancer_type=None):
    """Create correlation heatmap"""
    print(f"Creating correlation heatmap for {cancer_type or 'all cancer types'}...")
    
    if heatmap_data is None or heatmap_data.empty:
        print("No data for heatmap")
        return
    
    # Create figure
    plt.figure(figsize=(15, 12))
    
    # Create heatmap
    sns.heatmap(heatmap_data,
                cmap='RdBu_r',
                center=0,
                cbar_kws={'label': 'Spearman Correlation'},
                square=True)
    
    plt.title(f'Drug-Metabolite Correlations - {cancer_type or "All Cancer Types"}')
    plt.xlabel('Metabolite')
    plt.ylabel('Drug')
    plt.xticks(rotation=45, ha='right')
    plt.yticks(rotation=0)
    
    plt.tight_layout()
    plt.savefig(f'../ML/correlation_heatmap_{cancer_type or "all"}.png', 
                dpi=300, bbox_inches='tight')
    plt.show()

# =============================================================================
# SECTION 5: CREATE CLUSTERED HEATMAPS
# =============================================================================
# Copy your clustered heatmap code from Colab here
# This might include:
# - Hierarchical clustering
# - Dendrograms
# - Clustered heatmaps

def create_clustered_heatmap(heatmap_data, cancer_type=None):
    """Create clustered heatmap"""
    print(f"Creating clustered heatmap for {cancer_type or 'all cancer types'}...")
    
    if heatmap_data is None or heatmap_data.empty:
        print("No data for clustered heatmap")
        return
    
    # Calculate linkage
    linkage_matrix = linkage(pdist(heatmap_data), method='ward')
    
    # Create figure with subplots
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(20, 8), 
                                   gridspec_kw={'width_ratios': [1, 4]})
    
    # Dendrogram
    dendrogram(linkage_matrix, ax=ax1, orientation='left')
    ax1.set_title('Drug Clustering')
    
    # Clustered heatmap
    sns.heatmap(heatmap_data,
                cmap='RdBu_r',
                center=0,
                cbar_kws={'label': 'Spearman Correlation'},
                ax=ax2)
    
    ax2.set_title(f'Clustered Drug-Metabolite Correlations - {cancer_type or "All Cancer Types"}')
    ax2.set_xlabel('Metabolite')
    ax2.set_ylabel('Drug')
    
    plt.tight_layout()
    plt.savefig(f'../ML/clustered_heatmap_{cancer_type or "all"}.png', 
                dpi=300, bbox_inches='tight')
    plt.show()

# =============================================================================
# SECTION 6: CREATE CLASS-BASED HEATMAPS
# =============================================================================
# Copy your class-based heatmap code from Colab here
# This might include:
# - Drug class heatmaps
# - Metabolite class heatmaps
# - Pathway heatmaps

def create_class_heatmap(correlation_data, cancer_type=None, class_type='drug'):
    """Create class-based heatmap"""
    print(f"Creating {class_type} class heatmap for {cancer_type or 'all cancer types'}...")
    
    # Filter by cancer type if specified
    if cancer_type:
        data = correlation_data[correlation_data['cancer_type'] == cancer_type].copy()
    else:
        data = correlation_data.copy()
    
    # Filter significant correlations
    significant_data = data[data['p_value'] < 0.05].copy()
    
    if significant_data.empty:
        print("No significant correlations found")
        return
    
    # Create class-based heatmap
    if class_type == 'drug':
        class_col = 'Class_drug'
        other_col = 'Metabolite'
    else:
        class_col = 'Class_metabolite'
        other_col = 'Drug'
    
    # Group by class and calculate mean correlation
    class_heatmap = significant_data.groupby([class_col, other_col])['spearman_value'].mean().unstack()
    
    if class_heatmap.empty:
        print(f"No data for {class_type} class heatmap")
        return
    
    # Create heatmap
    plt.figure(figsize=(15, 10))
    sns.heatmap(class_heatmap,
                cmap='RdBu_r',
                center=0,
                cbar_kws={'label': 'Mean Spearman Correlation'})
    
    plt.title(f'{class_type.title()} Class Heatmap - {cancer_type or "All Cancer Types"}')
    plt.xlabel(other_col)
    plt.ylabel(f'{class_type.title()} Class')
    plt.xticks(rotation=45, ha='right')
    plt.yticks(rotation=0)
    
    plt.tight_layout()
    plt.savefig(f'../ML/{class_type}_class_heatmap_{cancer_type or "all"}.png', 
                dpi=300, bbox_inches='tight')
    plt.show()

# =============================================================================
# SECTION 7: CREATE CROSS-CANCER HEATMAP
# =============================================================================
# Copy your cross-cancer heatmap code from Colab here
# This might include:
# - Cancer type comparisons
# - Pathway comparisons
# - Drug sensitivity comparisons

def create_cross_cancer_heatmap(correlation_data):
    """Create cross-cancer type heatmap"""
    print("Creating cross-cancer type heatmap...")
    
    # Calculate mean correlation by cancer type and drug class
    cancer_class_corr = correlation_data.groupby(['cancer_type', 'Class_drug'])['spearman_value'].mean().unstack()
    
    if cancer_class_corr.empty:
        print("No data for cross-cancer heatmap")
        return
    
    # Create heatmap
    plt.figure(figsize=(15, 8))
    sns.heatmap(cancer_class_corr,
                cmap='RdBu_r',
                center=0,
                cbar_kws={'label': 'Mean Spearman Correlation'})
    
    plt.title('Cross-Cancer Type Drug Class Correlations')
    plt.xlabel('Drug Class')
    plt.ylabel('Cancer Type')
    plt.xticks(rotation=45, ha='right')
    plt.yticks(rotation=0)
    
    plt.tight_layout()
    plt.savefig('../ML/cross_cancer_heatmap.png', dpi=300, bbox_inches='tight')
    plt.show()

# =============================================================================
# SECTION 8: SAVE PLOTS
# =============================================================================
# Copy your plot saving code from Colab here
# Example:
# plt.savefig('/content/drive/MyDrive/path/to/heatmap.png', dpi=300, bbox_inches='tight')

def save_plots():
    """Save all generated plots"""
    print("Saving plots...")
    # This function can be used to save plots in batch
    pass

# =============================================================================
# MAIN EXECUTION
# =============================================================================
if __name__ == "__main__":
    # Load data
    correlation_data = load_data()
    
    # Get cancer types
    cancer_types = correlation_data['cancer_type'].unique()
    
    # Create heatmaps for each cancer type
    for cancer_type in cancer_types:
        print(f"\n=== Creating heatmaps for {cancer_type} ===")
        
        # Prepare heatmap data
        heatmap_data = prepare_heatmap_data(correlation_data, cancer_type)
        
        if heatmap_data is not None:
            # Create correlation heatmap
            create_correlation_heatmap(heatmap_data, cancer_type)
            
            # Create clustered heatmap
            create_clustered_heatmap(heatmap_data, cancer_type)
        
        # Create class-based heatmaps
        create_class_heatmap(correlation_data, cancer_type, 'drug')
        create_class_heatmap(correlation_data, cancer_type, 'metabolite')
    
    # Create cross-cancer heatmap
    create_cross_cancer_heatmap(correlation_data)
    
    print("Heatmap visualization completed!")


