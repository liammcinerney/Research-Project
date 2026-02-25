"""
Main Analysis Pipeline
Cancer Drug Sensitivity Prediction from Metabolomic Profiles
Author: Liam McInerney
Date: 2024
"""

import os
import sys
from pathlib import Path

# =============================================================================
# SETUP
# =============================================================================

# Add current directory to path
current_dir = Path(__file__).parent
sys.path.append(str(current_dir))

# =============================================================================
# STEP 1: DATA PREPARATION
# =============================================================================
print("=== STEP 1: DATA PREPARATION ===")
try:
    from data_preparation.load_and_clean_data import load_data, clean_data, validate_data, save_cleaned_data
    
    # Load data
    drug_data, ic50_data, metabolite_data, cell_annotations = load_data()
    
    # Clean data
    ic50_clean, metabolite_clean = clean_data(ic50_data, metabolite_data)
    
    # Validate data
    drug_names, metabolite_names = validate_data(ic50_clean, metabolite_clean)
    
    # Save cleaned data
    save_cleaned_data(ic50_clean, metabolite_clean)
    
    print("✓ Data preparation completed successfully!")
    
except Exception as e:
    print(f"✗ Error in data preparation: {str(e)}")
    sys.exit(1)

# =============================================================================
# STEP 2: CORRELATION ANALYSIS
# =============================================================================
print("\n=== STEP 2: CORRELATION ANALYSIS ===")
try:
    from correlation_analysis.spearman_correlations import load_cleaned_data, analyze_all_cancer_types, add_metadata, save_results
    
    # Load cleaned data
    ic50_data, metabolite_data = load_cleaned_data()
    
    # Calculate correlations for all cancer types
    correlation_df = analyze_all_cancer_types(ic50_data, metabolite_data)
    
    # Add metadata
    correlation_df = add_metadata(correlation_df)
    
    # Save results
    save_results(correlation_df)
    
    print("✓ Correlation analysis completed successfully!")
    
except Exception as e:
    print(f"✗ Error in correlation analysis: {str(e)}")
    # Continue with other analyses

# =============================================================================
# STEP 3: STATISTICAL ANALYSIS
# =============================================================================
print("\n=== STEP 3: STATISTICAL ANALYSIS ===")
print("To run statistical analysis, add your Colab code to:")
print("- 03_statistical_analysis/t_tests.py")
print("- 03_statistical_analysis/volcano_plots.py")
print("Then uncomment the lines below:")

# Uncomment after adding your Colab code:
# try:
#     from statistical_analysis.t_tests import main as run_t_tests
#     run_t_tests()
#     print("✓ T-tests completed successfully!")
# except Exception as e:
#     print(f"✗ Error in t-tests: {str(e)}")

# =============================================================================
# STEP 4: MACHINE LEARNING
# =============================================================================
print("\n=== STEP 4: MACHINE LEARNING ===")
print("To run machine learning analysis, add your Colab code to:")
print("- 04_machine_learning/lasso_regression.py")
print("Then uncomment the lines below:")

# Uncomment after adding your Colab code:
# try:
#     from machine_learning.lasso_regression import main as run_lasso
#     run_lasso()
#     print("✓ Lasso regression completed successfully!")
# except Exception as e:
#     print(f"✗ Error in lasso regression: {str(e)}")

# =============================================================================
# STEP 5: PATHWAY ANALYSIS
# =============================================================================
print("\n=== STEP 5: PATHWAY ANALYSIS ===")
print("To run pathway analysis, add your Colab code to:")
print("- 05_pathway_analysis/fgsea_analysis.py")
print("Then uncomment the lines below:")

# Uncomment after adding your Colab code:
# try:
#     from pathway_analysis.fgsea_analysis import main as run_fgsea
#     run_fgsea()
#     print("✓ FGSEA analysis completed successfully!")
# except Exception as e:
#     print(f"✗ Error in FGSEA analysis: {str(e)}")

# =============================================================================
# STEP 6: VISUALIZATION
# =============================================================================
print("\n=== STEP 6: VISUALIZATION ===")
print("To run visualization, add your Colab code to:")
print("- 06_visualization/heatmaps.py")
print("- 06_visualization/boxplots.py")
print("Then uncomment the lines below:")

# Uncomment after adding your Colab code:
# try:
#     from visualization.heatmaps import main as create_heatmaps
#     create_heatmaps()
#     print("✓ Heatmap visualization completed successfully!")
# except Exception as e:
#     print(f"✗ Error in heatmap visualization: {str(e)}")

# =============================================================================
# COMPLETION
# =============================================================================
print("\n=== ANALYSIS PIPELINE COMPLETED ===")
print("Check the ../ML/ directory for output files.")
print("To add your Colab code, edit the individual script files in each directory.")
print("See COLAB_TRANSFER_GUIDE.md for detailed instructions.")


