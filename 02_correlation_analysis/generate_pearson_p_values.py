"""
Generate P-values for Pearson Correlations
Cancer Drug Sensitivity Prediction from Metabolomic Profiles
Author: Liam McInerney
Date: 2024
"""

import pandas as pd
import numpy as np
from scipy import stats
import os
from pathlib import Path

def calculate_p_values(correlation_matrix, sample_size):
    """
    Calculate p-values for correlation matrix using t-test
    
    Parameters:
    - correlation_matrix: 2D array of correlation coefficients
    - sample_size: number of observations used for correlations
    
    Returns:
    - p_values: 2D array of p-values
    """
    n = sample_size
    df = n - 2  # degrees of freedom
    p_values = np.zeros(correlation_matrix.shape)

    for i in range(correlation_matrix.shape[0]):
        for j in range(correlation_matrix.shape[1]):
            r = correlation_matrix[i, j]
            if r is None or np.isnan(r):
                p_values[i, j] = np.nan  # Handle NaN values gracefully
                continue
            
            # Calculate t value
            if r == 1 or r == -1:
                t = np.inf  # Handle r = ±1 case
            else:
                t = r * np.sqrt(df / (1 - r**2))
            
            # Calculate p-value (two-tailed test)
            p_values[i, j] = 2 * (1 - stats.t.cdf(np.abs(t), df))

    return p_values

def get_sample_sizes_from_results():
    """
    Get actual sample sizes from the combined correlation results
    This reads the N_Observations column to get the real sample size for each correlation
    """
    # Load the combined results file
    combined_results = pd.read_csv("../ML/Correlation_Results/spearman correlations/combined_correlation_results.csv")
    
    # Get the most common sample size for each cancer type
    sample_sizes = {}
    cancer_types = combined_results['Cancer_Type'].unique()
    
    for cancer_type in cancer_types:
        cancer_data = combined_results[combined_results['Cancer_Type'] == cancer_type]
        # Get the most common sample size for this cancer type
        most_common_size = cancer_data['N_Observations'].mode().iloc[0]
        sample_sizes[cancer_type] = int(most_common_size)
        
    # Handle the COAD/READ naming discrepancy
    if 'COAD/READ' in sample_sizes and 'COAD_READ' not in sample_sizes:
        sample_sizes['COAD_READ'] = sample_sizes['COAD/READ']
        
    return sample_sizes

def process_pearson_file(file_path, sample_size, output_dir):
    """
    Process a single Pearson correlation file and generate p-values
    
    Parameters:
    - file_path: path to the Pearson correlation CSV file
    - sample_size: number of observations used for correlations
    - output_dir: directory to save the p-values file
    """
    print(f"Processing: {file_path}")
    
    try:
        # Load the correlation matrix from CSV
        data = pd.read_csv(file_path, header=0)
        
        # Extract the correlation matrix (excluding the first column which contains metabolite names)
        correlation_matrix = data.iloc[:, 1:].apply(pd.to_numeric, errors='coerce').values
        
        # Get the row and column labels
        row_labels = data.iloc[:, 0].values  # Metabolite names
        col_labels = data.columns[1:].values  # Drug names
        
        print(f"  Matrix shape: {correlation_matrix.shape}")
        print(f"  Sample size: {sample_size}")
        
        # Calculate p-values
        p_values_matrix = calculate_p_values(correlation_matrix, sample_size)
        
        # Create a DataFrame for p-values with labels
        p_values_df = pd.DataFrame(p_values_matrix, index=row_labels, columns=col_labels)
        
        # Generate output filename
        filename = Path(file_path).name
        cancer_type = filename.replace('pearson_correlations1_', '').replace('.csv', '')
        output_filename = f"pearson_p_values_{cancer_type}.csv"
        output_path = output_dir / output_filename
        
        # Save the p-values DataFrame
        p_values_df.to_csv(output_path, index=True)
        print(f"  Saved: {output_filename}")
        
        # Print some statistics
        total_p_values = p_values_matrix.size
        significant_p_values = np.sum(p_values_matrix < 0.05)
        print(f"  Total p-values: {total_p_values}")
        print(f"  Significant (p < 0.05): {significant_p_values} ({significant_p_values/total_p_values*100:.1f}%)")
        print()
        
    except Exception as e:
        print(f"  Error processing {file_path}: {e}")
        print()

def main():
    """
    Main function to process all Pearson correlation files
    """
    print("=" * 60)
    print("GENERATING P-VALUES FOR PEARSON CORRELATIONS")
    print("=" * 60)
    
    # Define paths
    input_dir = Path("../ML/Correlation_Results")
    output_dir = Path("../ML/Correlation_Results/p-values")
    
    # Get sample sizes for each cancer type from actual results
    sample_sizes = get_sample_sizes_from_results()
    
    # Find all Pearson correlation files
    pearson_files = list(input_dir.glob("pearson correlations/pearson_correlations1_*.csv"))
    
    if not pearson_files:
        print("No Pearson correlation files found!")
        print(f"Looking in: {input_dir}/pearson correlations/")
        return
    
    print(f"Found {len(pearson_files)} Pearson correlation files:")
    for file in pearson_files:
        print(f"  - {file.name}")
    print()
    
    # Process each file
    processed_count = 0
    for file_path in pearson_files:
        # Extract cancer type from filename
        filename = file_path.name
        cancer_type = filename.replace('pearson_correlations1_', '').replace('.csv', '')
        
        # Get sample size for this cancer type
        sample_size = sample_sizes.get(cancer_type)
        
        if sample_size is None:
            print(f"Warning: No sample size found for {cancer_type}, skipping...")
            continue
        
        # Process the file
        process_pearson_file(file_path, sample_size, output_dir)
        processed_count += 1
    
    print("=" * 60)
    print(f"PEARSON P-VALUE GENERATION COMPLETED!")
    print(f"Processed {processed_count} files")
    print(f"Output directory: {output_dir}")
    print("=" * 60)

if __name__ == "__main__":
    main()

