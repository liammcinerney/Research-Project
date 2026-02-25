"""
Statistical Analysis - T-tests
Cancer Drug Sensitivity Prediction from Metabolomic Profiles
Author: Liam McInerney
Date: 2024
"""

import pandas as pd
import numpy as np
from scipy import stats
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import ttest_ind, ttest_rel, f_oneway
import warnings
warnings.filterwarnings('ignore')

# =============================================================================
# SECTION 1: SETUP AND CONFIGURATION
# =============================================================================
# Copy your setup code from Colab here
# Example:
# import pandas as pd
# import numpy as np
# from scipy import stats
# import matplotlib.pyplot as plt

# =============================================================================
# SECTION 2: LOAD DATA
# =============================================================================
# Copy your data loading code from Colab here
# Example:
# data = pd.read_csv('/content/drive/MyDrive/path/to/drugs_ic50_rank.csv')

def load_data():
    """Load data for statistical analysis"""
    print("Loading data for statistical analysis...")
    
    # Load correlation data
    correlation_data = pd.read_csv("../ML/combined_spearman_values_classes.csv")
    
    # Load drug class data if available
    try:
        drug_classes = pd.read_csv("../ML/drugs_classes.csv")
    except FileNotFoundError:
        drug_classes = None
        print("Drug class file not found")
    
    return correlation_data, drug_classes

# =============================================================================
# SECTION 3: T-TEST ANALYSIS
# =============================================================================
# Copy your t-test code from Colab here
# This might include:
# - Drug class comparisons
# - Metabolite group comparisons
# - Cancer type comparisons
# - Multiple testing corrections

def perform_t_tests(correlation_data, drug_classes=None):
    """Perform t-tests for drug class comparisons"""
    print("Performing t-tests...")
    
    # Define drug classes to compare (modify based on your data)
    drug_classes_to_compare = [
        "Apoptosis regulation",
        "Cell cycle", 
        "Chromatin histone acetylation",
        "Chromatin histone methylation",
        "Chromatin other",
        "Cytoskeleton",
        "DNA replication",
        "EGFR signaling",
        "ERK MAPK signaling",
        "Genome integrity",
        "IGF1R signaling",
        "Metabolism",
        "Mitosis",
        "Other",
        "Other, kinases",
        "PI3K/MTOR signaling",
        "Protein stability and degradation",
        "RTK signaling",
        "Unclassified",
        "WNT signaling"
    ]
    
    results_list = []
    
    # Perform t-tests for each drug class
    for chosen_class in drug_classes_to_compare:
        print(f"Processing {chosen_class}...")
        
        # Filter data for chosen class
        chosen_data = correlation_data[correlation_data['Class_drug'] == chosen_class]['spearman_value'].dropna()
        other_data = correlation_data[correlation_data['Class_drug'] != chosen_class]['spearman_value'].dropna()
        
        if len(chosen_data) >= 3 and len(other_data) >= 3:
            # Perform t-test
            t_stat, p_value = ttest_ind(chosen_data, other_data)
            
            results_list.append({
                'drug_class': chosen_class,
                't_stat': t_stat,
                'p_value': p_value,
                'n_chosen': len(chosen_data),
                'n_other': len(other_data),
                'mean_chosen': chosen_data.mean(),
                'mean_other': other_data.mean()
            })
    
    return pd.DataFrame(results_list)

# =============================================================================
# SECTION 4: ANOVA ANALYSIS
# =============================================================================
# Copy your ANOVA code from Colab here
# This might include:
# - One-way ANOVA
# - Two-way ANOVA
# - Post-hoc tests

def perform_anova(correlation_data):
    """Perform ANOVA analysis"""
    print("Performing ANOVA analysis...")
    
    # Group by drug class and perform ANOVA
    groups = []
    group_names = []
    
    for drug_class in correlation_data['Class_drug'].unique():
        if pd.notna(drug_class):
            group_data = correlation_data[correlation_data['Class_drug'] == drug_class]['spearman_value'].dropna()
            if len(group_data) >= 3:
                groups.append(group_data)
                group_names.append(drug_class)
    
    if len(groups) >= 2:
        f_stat, p_value = f_oneway(*groups)
        
        anova_results = {
            'f_statistic': f_stat,
            'p_value': p_value,
            'n_groups': len(groups),
            'group_names': group_names
        }
        
        return anova_results
    
    return None

# =============================================================================
# SECTION 5: VISUALIZATION
# =============================================================================
# Copy your visualization code from Colab here
# This might include:
# - Box plots
# - Violin plots
# - Bar plots
# - Statistical annotations

def create_visualizations(correlation_data, t_test_results):
    """Create visualizations for statistical analysis"""
    print("Creating visualizations...")
    
    # Box plot for drug classes
    plt.figure(figsize=(12, 8))
    sns.boxplot(data=correlation_data, x='Class_drug', y='spearman_value')
    plt.xticks(rotation=45, ha='right')
    plt.title('Spearman Correlations by Drug Class')
    plt.ylabel('Spearman Correlation Value')
    plt.tight_layout()
    plt.savefig('../ML/drug_class_boxplot.png', dpi=300, bbox_inches='tight')
    plt.show()
    
    # Violin plot for metabolite classes
    if 'Class_metabolite' in correlation_data.columns:
        plt.figure(figsize=(10, 6))
        sns.violinplot(data=correlation_data, x='Class_metabolite', y='spearman_value')
        plt.xticks(rotation=45, ha='right')
        plt.title('Spearman Correlations by Metabolite Class')
        plt.ylabel('Spearman Correlation Value')
        plt.tight_layout()
        plt.savefig('../ML/metabolite_class_violin.png', dpi=300, bbox_inches='tight')
        plt.show()
    
    # T-test results bar plot
    if not t_test_results.empty:
        plt.figure(figsize=(12, 6))
        significant_results = t_test_results[t_test_results['p_value'] < 0.05].sort_values('p_value')
        
        if not significant_results.empty:
            plt.bar(range(len(significant_results)), -np.log10(significant_results['p_value']))
            plt.xticks(range(len(significant_results)), significant_results['drug_class'], rotation=45, ha='right')
            plt.ylabel('-log10(p-value)')
            plt.title('Significant T-test Results (p < 0.05)')
            plt.axhline(y=-np.log10(0.05), color='red', linestyle='--', label='p = 0.05')
            plt.legend()
            plt.tight_layout()
            plt.savefig('../ML/t_test_significant_results.png', dpi=300, bbox_inches='tight')
            plt.show()

# =============================================================================
# SECTION 6: SAVE RESULTS
# =============================================================================
# Copy your results saving code from Colab here
# Example:
# results_df.to_csv('/content/drive/MyDrive/path/to/t_test_results.csv', index=False)

def save_results(t_test_results, anova_results):
    """Save statistical analysis results"""
    print("Saving results...")
    
    # Save t-test results
    t_test_results.to_csv("../ML/t_test_results.csv", index=False)
    
    # Save ANOVA results
    if anova_results:
        anova_df = pd.DataFrame([anova_results])
        anova_df.to_csv("../ML/anova_results.csv", index=False)
    
    print("Results saved successfully!")
    print(f"T-test results shape: {t_test_results.shape}")
    if anova_results:
        print(f"ANOVA p-value: {anova_results['p_value']:.4f}")

# =============================================================================
# MAIN EXECUTION
# =============================================================================
if __name__ == "__main__":
    # Load data
    correlation_data, drug_classes = load_data()
    
    # Perform t-tests
    t_test_results = perform_t_tests(correlation_data, drug_classes)
    
    # Perform ANOVA
    anova_results = perform_anova(correlation_data)
    
    # Create visualizations
    create_visualizations(correlation_data, t_test_results)
    
    # Save results
    save_results(t_test_results, anova_results)
    
    print("Statistical analysis completed!")


