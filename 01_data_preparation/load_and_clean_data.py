"""
Data Preparation and Cleaning
Cancer Drug Sensitivity Prediction from Metabolomic Profiles
Author: Liam McInerney
Date: 2024
"""

import pandas as pd
import numpy as np
import os
from pathlib import Path

# =============================================================================
# SECTION 1: DRUG DATA RESHAPING
# =============================================================================

def reshape_drug_data(excel_file_path):
    """
    Reshape drug data from long format to wide format.
    The Excel file contains drug sensitivity data in long format that needs to be pivoted.
    """
    print("Loading and reshaping drug data from Excel...")
    
    # Read the Excel file
    drug_df = pd.read_excel(excel_file_path)
    
    print(f"Original drug data shape: {drug_df.shape}")
    print(f"Columns: {list(drug_df.columns)}")
    
    # Check if data is already in wide format (like the reshaped example)
    if 'Cell Line Name' in drug_df.columns:
        print("Data appears to be in wide format already")
        # Rename cell line column to match expected format
        drug_df = drug_df.rename(columns={'Cell Line Name': 'Cell Line'})
    else:
        # Data is in long format, need to pivot
        print("Data is in long format, pivoting to wide format...")
        
        # Use CELL_LINE_NAME as the index and DRUG_NAME as columns
        # Use LN_IC50 as values (this is the IC50 values)
        if 'CELL_LINE_NAME' in drug_df.columns and 'DRUG_NAME' in drug_df.columns and 'LN_IC50' in drug_df.columns:
            # Pivot the data
            drug_df = drug_df.pivot_table(
                index='CELL_LINE_NAME', 
                columns='DRUG_NAME', 
                values='LN_IC50', 
                aggfunc='mean'  # In case there are duplicates
            ).reset_index()
            
            # Rename the index column
            drug_df = drug_df.rename(columns={'CELL_LINE_NAME': 'Cell Line'})
            
            print(f"After pivoting - shape: {drug_df.shape}")
        else:
            raise ValueError("Expected columns CELL_LINE_NAME, DRUG_NAME, and LN_IC50 not found")
    
    # Remove hyphens from cell line names for consistency
    drug_df['Cell Line'] = drug_df['Cell Line'].str.replace('-', '', regex=False)
    
    # Extract cancer type from cell line names
    def extract_cancer_type(cell_line):
        if '_' in str(cell_line):
            parts = str(cell_line).split('_')
            return parts[-1] if len(parts) > 1 else 'UNKNOWN'
        return 'UNKNOWN'
    
    drug_df['Cancer_Type'] = drug_df['Cell Line'].apply(extract_cancer_type)
    
    print(f"Final drug data shape: {drug_df.shape}")
    print(f"Cancer types found: {sorted(drug_df['Cancer_Type'].unique())}")
    print(f"Sample cell lines: {list(drug_df['Cell Line'].head())}")
    
    return drug_df

def match_cell_lines(drug_data, metabolite_data):
    """
    Match cell lines between drug and metabolite datasets using improved matching.
    Keep ALL metabolite cell lines and create corresponding drug rows.
    Fill with 'NA' values where no drug data exists.
    """
    print("Matching cell lines between datasets...")
    
    # Enhanced preprocessing: remove hyphens and convert to lowercase
    def clean_cell_line_name(cell_line):
        return str(cell_line).replace('-', '').lower()
    
    # Clean drug data cell line names
    drug_data['Cell Line Clean'] = drug_data['Cell Line'].apply(clean_cell_line_name)
    
    # Clean metabolite data cell line names and extract base names
    metabolite_data['Cell Line Clean'] = metabolite_data['Cell Line'].apply(clean_cell_line_name)
    
    def extract_base_cell_line(cell_line):
        if '_' in str(cell_line):
            return str(cell_line).split('_')[0]
        return str(cell_line)
    
    metabolite_data['Base_Cell_Line'] = metabolite_data['Cell Line Clean'].apply(extract_base_cell_line)
    
    # Create a mapping from cleaned base cell line names to drug data
    drug_data_unique = drug_data.drop_duplicates(subset=['Cell Line Clean'], keep='first')
    drug_data_dict = drug_data_unique.set_index('Cell Line Clean').to_dict('index')
    
    print(f"Drug dataset cell lines: {len(drug_data)}")
    print(f"Metabolite dataset cell lines: {len(metabolite_data)}")
    
    # Create new drug data with all metabolite cell lines using left join approach
    drug_rows = []
    
    for idx, row in metabolite_data.iterrows():
        base_cell_line = row['Base_Cell_Line']
        metabolite_cell_line = row['Cell Line']  # Keep original name
        
        # Create a new row for this cell line
        new_row = {'Cell Line': metabolite_cell_line}
        
        # If we have drug data for this base cell line, use it
        if base_cell_line in drug_data_dict:
            drug_row = drug_data_dict[base_cell_line]
            # Copy all drug columns
            for col in drug_data.columns:
                if col not in ['Cell Line', 'Cell Line Clean']:  # Skip the original cell line columns
                    new_row[col] = drug_row[col]
        else:
            # Fill with empty strings for all drug columns (matching drug_screening format)
            for col in drug_data.columns:
                if col not in ['Cell Line', 'Cell Line Clean']:
                    new_row[col] = ''
        
        drug_rows.append(new_row)
    
    # Create the new drug dataframe
    drug_filtered = pd.DataFrame(drug_rows)
    
    # Keep metabolite data as is (all rows)
    metabolite_filtered = metabolite_data.drop(['Base_Cell_Line', 'Cell Line Clean'], axis=1)
    
    # Count matches
    matches = sum(1 for base_name in metabolite_data['Base_Cell_Line'] 
                  if base_name in drug_data_dict)
    
    print(f"Matched cell lines: {matches}")
    print(f"Unmatched cell lines: {len(metabolite_data) - matches}")
    print(f"Final drug data shape: {drug_filtered.shape}")
    print(f"Final metabolite data shape: {metabolite_filtered.shape}")
    
    return drug_filtered, metabolite_filtered

# =============================================================================
# SECTION 2: SETUP AND CONFIGURATION
# =============================================================================
# Copy your setup code from Colab here
# Example:
# import pandas as pd
# import numpy as np
# from google.colab import drive
# drive.mount('/content/drive')

# =============================================================================
# SECTION 2: LOAD DATA
# =============================================================================
# Copy your data loading code from Colab here
# Example:
# drug_data = pd.read_csv('/content/drive/MyDrive/path/to/drug_data.csv')
# metabolite_data = pd.read_csv('/content/drive/MyDrive/path/to/metabolite_data.csv')

def load_data():
    """Load and prepare the main datasets"""
    print("Loading drug sensitivity data...")
    
    # Define file paths
    data_path = Path("../Data_Files/General/")
    ml_path = Path("../ML/")
    current_dir = Path(".")
    
    # Load drug data from Excel file (reshaped to wide format)
    drug_excel_path = current_dir / "GDSC2_fitted_dose_response_27Oct23.xlsx"
    ic50_data = reshape_drug_data(drug_excel_path)
    
    # Load metabolite data
    metabolite_data = pd.read_csv(current_dir / "metabolite_counts.csv")
    
    print(f"IC50 data shape: {ic50_data.shape}")
    print(f"Metabolite data shape: {metabolite_data.shape}")
    
    return ic50_data, metabolite_data

# =============================================================================
# SECTION 3: DATA CLEANING
# =============================================================================
# Copy your data cleaning code from Colab here
# This might include:
# - Handling missing values
# - Removing duplicates
# - Data type conversions
# - Filtering criteria

def clean_data(ic50_data, metabolite_data):
    """
    Clean and prepare data for analysis.
    Enhanced with logic from Colab notebooks:
    - Removes hyphens from cell line names for consistency
    - Handles missing values appropriately
    - Extracts cancer type from cell line names
    - Filters for common cell lines between datasets
    """
    print("Cleaning data...")
    
    # Remove any unnamed columns
    ic50_clean = ic50_data.loc[:, ~ic50_data.columns.str.contains('^Unnamed')]
    metabolite_clean = metabolite_data.loc[:, ~metabolite_data.columns.str.contains('^Unnamed')]
    
    # Match cell lines between datasets
    ic50_clean, metabolite_clean = match_cell_lines(ic50_clean, metabolite_clean)
    
    # Keep empty strings as they are (don't convert to NaN)
    # This matches the drug_screening format
    # Empty strings will be preserved for missing drug data
    
    return ic50_clean, metabolite_clean

# =============================================================================
# SECTION 4: DATA VALIDATION
# =============================================================================
# Copy your data validation code from Colab here
# This might include:
# - Checking data quality
# - Summary statistics
# - Data type verification

def validate_data(ic50_clean, metabolite_clean):
    """Validate cleaned data"""
    print("Validating data...")
    
    # Get basic statistics
    drug_names = [col for col in ic50_clean.columns if col not in ['Cell Line', 'Cancer_Type']]
    metabolite_names = [col for col in metabolite_clean.columns if col not in ['Cell Line', 'Cancer_Type']]
    
    print(f"Number of drugs: {len(drug_names)}")
    print(f"Number of metabolites: {len(metabolite_names)}")
    print(f"Number of cell lines: {len(ic50_clean)}")
    cancer_types = ic50_clean['Cancer_Type'].dropna().unique()
    print(f"Cancer types: {sorted(cancer_types)}")
    
    return drug_names, metabolite_names

# =============================================================================
# SECTION 5: SAVE CLEANED DATA
# =============================================================================
# Copy your data saving code from Colab here
# Example:
# ic50_clean.to_csv('/content/drive/MyDrive/path/to/cleaned_ic50.csv', index=False)

def save_cleaned_data(ic50_clean, metabolite_clean):
    """Save cleaned datasets"""
    print("Saving cleaned data...")
    
    ml_path = Path("../ML/")
    ml_path.mkdir(exist_ok=True)
    
    # Save with new names to avoid overwriting existing files
    ic50_clean.to_csv(ml_path / "Final_Cleaned_IC50_Data_All_Cell_Lines.csv", index=False)
    metabolite_clean.to_csv(ml_path / "Final_Cleaned_Metabolite_Counts_All_Cell_Lines.csv", index=False)
    
    print("Data saved successfully!")
    print("Files saved as:")
    print(f"  - Final_Cleaned_IC50_Data_All_Cell_Lines.csv")
    print(f"  - Final_Cleaned_Metabolite_Counts_All_Cell_Lines.csv")

# =============================================================================
# MAIN EXECUTION
# =============================================================================
if __name__ == "__main__":
    # Load data
    ic50_data, metabolite_data = load_data()
    
    # Clean data
    ic50_clean, metabolite_clean = clean_data(ic50_data, metabolite_data)
    
    # Validate data
    drug_names, metabolite_names = validate_data(ic50_clean, metabolite_clean)
    
    # Save cleaned data
    save_cleaned_data(ic50_clean, metabolite_clean)
    
    print("Data preparation completed!")

