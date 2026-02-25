"""
Correlation Analysis (Pearson and Spearman)
Cancer Drug Sensitivity Prediction from Metabolomic Profiles
Author: Liam McInerney
Date: 2024
"""

import pandas as pd
import numpy as np
from scipy.stats import pearsonr, spearmanr
from multiprocessing import Pool
import os
from pathlib import Path

# =============================================================================
# SECTION 1: SETUP AND CONFIGURATION
# =============================================================================

def load_cleaned_data():
    """Load cleaned datasets from data preparation step"""
    print("Loading cleaned data...")
    
    # Load the data files we just created
    ic50_data = pd.read_csv("../ML/Final_Cleaned_IC50_Data_All_Cell_Lines.csv")
    metabolite_data = pd.read_csv("../ML/Final_Cleaned_Metabolite_Counts_All_Cell_Lines.csv")
    
    # Add cancer type information to metabolite data
    # Extract cancer type from cell line names (same logic as in data preparation)
    def extract_cancer_type(cell_line):
        if '_' in str(cell_line):
            parts = str(cell_line).split('_')
            return parts[-1] if len(parts) > 1 else 'UNKNOWN'
        return 'UNKNOWN'
    
    # Update cancer types for both datasets using the correct extraction
    ic50_data['Cancer_Type'] = ic50_data['Cell Line'].apply(extract_cancer_type)
    metabolite_data['Cancer_Type'] = metabolite_data['Cell Line'].apply(extract_cancer_type)
    
    print(f"IC50 data shape: {ic50_data.shape}")
    print(f"Metabolite data shape: {metabolite_data.shape}")
    print(f"Cancer types in IC50 data: {sorted(ic50_data['Cancer_Type'].dropna().unique())}")
    print(f"Cancer types in metabolite data: {sorted(metabolite_data['Cancer_Type'].dropna().unique())}")
    
    return ic50_data, metabolite_data

# =============================================================================
# SECTION 2: CANCER TYPE FILTERING
# =============================================================================

def filter_cancer_types(ic50_data, metabolite_data, min_cell_lines=20):
    """Filter cancer types to only include those with >20 cell lines, excluding 'NA'"""
    print(f"Filtering cancer types with >{min_cell_lines} cell lines (excluding 'NA')...")
    
    # Count cell lines per cancer type
    cancer_counts = ic50_data['Cancer_Type'].value_counts()
    valid_cancers = cancer_counts[cancer_counts > min_cell_lines].index.tolist()
    
    # Remove 'NA' from valid cancer types
    valid_cancers = [cancer for cancer in valid_cancers if cancer != 'NA']
    
    print(f"Cancer types with >{min_cell_lines} cell lines (excluding NA): {len(valid_cancers)}")
    print(f"Valid cancer types: {valid_cancers}")
    
    # Filter data for valid cancer types
    ic50_filtered = ic50_data[ic50_data['Cancer_Type'].isin(valid_cancers)].copy()
    metabolite_filtered = metabolite_data[metabolite_data['Cancer_Type'].isin(valid_cancers)].copy()
    
    print(f"Filtered IC50 data shape: {ic50_filtered.shape}")
    print(f"Filtered metabolite data shape: {metabolite_filtered.shape}")
    
    return ic50_filtered, metabolite_filtered, valid_cancers

# =============================================================================
# SECTION 3: CORRELATION CALCULATION WITH MULTIPROCESSING
# =============================================================================

def compute_correlations(drug_metabolite_pair):
    """Compute Pearson and Spearman correlations for a drug-metabolite pair"""
    drug, metabolite, ic50_data, metabolite_data, min_observations = drug_metabolite_pair
    
    # Extract relevant data and convert to numeric
    drug_values = pd.to_numeric(ic50_data[drug], errors='coerce')
    metabolite_values = pd.to_numeric(metabolite_data[metabolite], errors='coerce')
    
    # Create a combined dataframe to find common non-NA values
    combined_df = pd.DataFrame({
        'drug': drug_values,
        'metabolite': metabolite_values
    }).dropna()
    
    # Check if we have enough observations
    if len(combined_df) >= min_observations:
        try:
            # Calculate correlations
            pearson_corr, pearson_p = pearsonr(combined_df['drug'], combined_df['metabolite'])
            spearman_corr, spearman_p = spearmanr(combined_df['drug'], combined_df['metabolite'])
            
            return {
                'Drug': drug,
                'Metabolite': metabolite,
                'Pearson_Correlation': pearson_corr,
                'Pearson_P_Value': pearson_p,
                'Spearman_Correlation': spearman_corr,
                'Spearman_P_Value': spearman_p,
                'N_Observations': len(combined_df)
            }
        except:
            return None
    else:
        return None

def calculate_correlations_for_cancer_type(ic50_data, metabolite_data, cancer_type, min_observations=15):
    """Calculate correlations for a specific cancer type"""
    print(f"Calculating correlations for {cancer_type}...")
    
    # Filter data for this cancer type
    ic50_subset = ic50_data[ic50_data['Cancer_Type'] == cancer_type].copy()
    metabolite_subset = metabolite_data[metabolite_data['Cancer_Type'] == cancer_type].copy()
    
    # Set index for efficient merging
    ic50_subset.set_index('Cell Line', inplace=True)
    metabolite_subset.set_index('Cell Line', inplace=True)
    
    # Get drug and metabolite columns
    drug_columns = [col for col in ic50_subset.columns if col != 'Cancer_Type']
    metabolite_columns = [col for col in metabolite_subset.columns if col != 'Cancer_Type']
    
    print(f"  Drugs: {len(drug_columns)}, Metabolites: {len(metabolite_columns)}")
    
    # Prepare pairs for computation
    pairs = [(drug, metabolite, ic50_subset, metabolite_subset, min_observations) 
             for drug in drug_columns for metabolite in metabolite_columns]
    
    # Use multiprocessing to compute correlations in parallel
    with Pool() as pool:
        results = pool.map(compute_correlations, pairs)
    
    # Filter out None results
    results = [r for r in results if r is not None]
    
    print(f"  Computed {len(results)} valid correlations")
    
    return results

# =============================================================================
# SECTION 4: MAIN CORRELATION ANALYSIS
# =============================================================================

def run_correlation_analysis():
    """Main function to run correlation analysis for all cancer types"""
    print("Starting correlation analysis...")
    
    # Load data
    ic50_data, metabolite_data = load_cleaned_data()
    
    # Filter cancer types
    ic50_filtered, metabolite_filtered, valid_cancers = filter_cancer_types(ic50_data, metabolite_data)
    
    # Calculate correlations for each cancer type
    all_results = []
    
    for cancer_type in valid_cancers:
        print(f"\nProcessing {cancer_type}...")
        results = calculate_correlations_for_cancer_type(
            ic50_filtered, metabolite_filtered, cancer_type, min_observations=15
        )
        
        # Add cancer type to results
        for result in results:
            result['Cancer_Type'] = cancer_type
        
        all_results.extend(results)
    
    # Convert to DataFrame
    correlation_df = pd.DataFrame(all_results)
    
    print(f"\nTotal correlations calculated: {len(correlation_df)}")
    print(f"Cancer types analyzed: {len(valid_cancers)}")
    
    return correlation_df, valid_cancers

# =============================================================================
# SECTION 5: CREATE PIVOT TABLES AND SAVE RESULTS
# =============================================================================

def create_pivot_tables(correlation_df, valid_cancers):
    """Create pivot tables for each cancer type and correlation type"""
    print("Creating pivot tables...")
    
    # Create output directory
    output_dir = Path("../ML/Correlation_Results")
    output_dir.mkdir(exist_ok=True)
    
    for cancer_type in valid_cancers:
        print(f"Creating pivot tables for {cancer_type}...")
        
        # Filter data for this cancer type
        cancer_data = correlation_df[correlation_df['Cancer_Type'] == cancer_type].copy()
        
        if len(cancer_data) == 0:
            print(f"  No data for {cancer_type}, skipping...")
            continue
        
        # Create Pearson pivot table
        pearson_pivot = cancer_data.pivot(
            index='Metabolite', 
            columns='Drug', 
            values='Pearson_Correlation'
        )
        
        # Create Spearman pivot table
        spearman_pivot = cancer_data.pivot(
            index='Metabolite', 
            columns='Drug', 
            values='Spearman_Correlation'
        )
        
        # Clean cancer type name for filename (replace special characters)
        clean_cancer_type = cancer_type.replace('/', '_').replace(' ', '_')
        
        # Save pivot tables
        pearson_file = output_dir / f"pearson_correlations1_{clean_cancer_type}.csv"
        spearman_file = output_dir / f"spearman_correlations1_{clean_cancer_type}.csv"
        
        pearson_pivot.to_csv(pearson_file)
        spearman_pivot.to_csv(spearman_file)
        
        print(f"  Saved: {pearson_file.name}, {spearman_file.name}")
    
    # Save combined results (with "1" to avoid overwriting existing files)
    combined_file = output_dir / "combined_correlation_results_1.csv"
    correlation_df.to_csv(combined_file, index=False)
    print(f"Saved combined results: {combined_file.name}")

# =============================================================================
# SECTION 6: SUMMARY STATISTICS
# =============================================================================

def generate_summary_statistics(correlation_df, valid_cancers):
    """Generate summary statistics for the correlation analysis"""
    print("Generating summary statistics...")
    
    summary_stats = []
    
    for cancer_type in valid_cancers:
        cancer_data = correlation_df[correlation_df['Cancer_Type'] == cancer_type]
        
        if len(cancer_data) == 0:
            continue
        
        stats = {
            'Cancer_Type': cancer_type,
            'N_Correlations': len(cancer_data),
            'N_Drugs': cancer_data['Drug'].nunique(),
            'N_Metabolites': cancer_data['Metabolite'].nunique(),
            'Mean_Pearson': cancer_data['Pearson_Correlation'].mean(),
            'Mean_Spearman': cancer_data['Spearman_Correlation'].mean(),
            'Significant_Pearson_05': (cancer_data['Pearson_P_Value'] < 0.05).sum(),
            'Significant_Spearman_05': (cancer_data['Spearman_P_Value'] < 0.05).sum(),
            'Mean_Observations': cancer_data['N_Observations'].mean()
        }
        
        summary_stats.append(stats)
    
    summary_df = pd.DataFrame(summary_stats)
    
    # Save summary (with "1" to avoid overwriting existing files)
    output_dir = Path("../ML/Correlation_Results")
    summary_file = output_dir / "correlation_summary_statistics_1.csv"
    summary_df.to_csv(summary_file, index=False)
    
    print("Summary statistics:")
    print(summary_df.round(4))
    print(f"Saved summary: {summary_file.name}")
    
    return summary_df

# =============================================================================
# MAIN EXECUTION
# =============================================================================

if __name__ == "__main__":
    print("=" * 60)
    print("CORRELATION ANALYSIS: PEARSON AND SPEARMAN")
    print("=" * 60)
    
    # Run correlation analysis
    correlation_df, valid_cancers = run_correlation_analysis()
    
    # Create pivot tables
    create_pivot_tables(correlation_df, valid_cancers)
    
    # Generate summary statistics
    summary_df = generate_summary_statistics(correlation_df, valid_cancers)
    
    print("\n" + "=" * 60)
    print("CORRELATION ANALYSIS COMPLETED!")
    print("=" * 60)
    print(f"Analyzed {len(valid_cancers)} cancer types")
    print(f"Calculated {len(correlation_df)} total correlations")
    print("Results saved in: ../ML/Correlation_Results/")