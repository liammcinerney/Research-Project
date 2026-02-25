"""
Lasso Regression Analysis
Cancer Drug Sensitivity Prediction from Metabolomic Profiles
Author: Liam McInerney
Date: 2024

Integrated from ML_Code.ipynb with enhanced functionality:
- Cross-validation with LassoCV
- Feature scaling with StandardScaler
- Both Pearson and Spearman correlation evaluation
- Feature selection and coefficient extraction
- Comprehensive model evaluation
"""

import pandas as pd
import numpy as np
from sklearn.linear_model import LassoCV, Lasso
from sklearn.model_selection import train_test_split, KFold, cross_val_score
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import r2_score, mean_squared_error
from scipy.stats import pearsonr, spearmanr
import matplotlib.pyplot as plt
import seaborn as sns
from tqdm import tqdm

def load_cleaned_data():
    """Load cleaned datasets"""
    print("Loading cleaned data...")
    
    ic50_data = pd.read_csv("../ML/Final_Cleaned_IC50_Data.csv")
    metabolite_data = pd.read_csv("../ML/Final_Cleaned_Metabolite_Counts.csv")
    
    print(f"IC50 data shape: {ic50_data.shape}")
    print(f"Metabolite data shape: {metabolite_data.shape}")
    
    return ic50_data, metabolite_data

def train_lasso_model(ic50_subset, metabolite_subset, drug, n_cv_folds=5):
    """
    Train Lasso regression model with k-fold CV and selected feature output.
    Enhanced version from ML_Code.ipynb with comprehensive evaluation.
    """
    if drug not in ic50_subset.columns:
        return None

    y = ic50_subset[drug].dropna()
    X = metabolite_subset.loc[y.index]

    if len(y) < 15:
        return None

    # Train-test split
    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.2, random_state=42)

    # Scale features
    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)
    X_train_scaled = scaler.transform(X_train)
    X_test_scaled = scaler.transform(X_test)

    # Lasso with CV alpha selection
    lasso_cv = LassoCV(cv=min(5, len(y_train)), random_state=42, max_iter=5000)
    lasso_cv.fit(X_train_scaled, y_train)
    best_alpha = lasso_cv.alpha_

    # Test set predictions
    y_pred = lasso_cv.predict(X_test_scaled)
    r2 = r2_score(y_test, y_pred)
    rmse = np.sqrt(mean_squared_error(y_test, y_pred))
    
    # Calculate correlations
    pearson_corr = pearsonr(y_test, y_pred)[0] if np.std(y_pred) > 1e-6 and np.std(y_test) > 1e-6 else np.nan
    spearman_corr = spearmanr(y_test, y_pred)[0] if np.std(y_pred) > 1e-6 and np.std(y_test) > 1e-6 else np.nan

    # CV R² using fixed alpha
    pipeline = make_pipeline(StandardScaler(), Lasso(alpha=best_alpha, max_iter=5000))
    r2_cv_scores = cross_val_score(pipeline, X, y, cv=min(n_cv_folds, len(y)), scoring='r2', n_jobs=-1)
    mean_r2_cv = np.mean(r2_cv_scores)

    # CV Pearson using fixed alpha
    pearson_cv_scores = []
    y_array = y.values
    kf = KFold(n_splits=min(n_cv_folds, len(y)), shuffle=True, random_state=42)
    for train_idx, test_idx in kf.split(X_scaled):
        model = Lasso(alpha=best_alpha, max_iter=5000)
        model.fit(X_scaled[train_idx], y_array[train_idx])
        preds = model.predict(X_scaled[test_idx])
        if np.std(preds) > 1e-6 and np.std(y_array[test_idx]) > 1e-6:
            pc, _ = pearsonr(y_array[test_idx], preds)
            pearson_cv_scores.append(pc)
    mean_pearson_cv = np.mean(pearson_cv_scores) if pearson_cv_scores else np.nan

    # Selected features
    nonzero_idx = np.where(lasso_cv.coef_ != 0)[0]
    selected_metabolites = list(X.columns[nonzero_idx])
    selected_coefficients = list(lasso_cv.coef_[nonzero_idx])

    return {
        'drug': drug,
        'best_alpha': best_alpha,
        'r2_score': r2,
        'rmse': rmse,
        'pearson_corr': pearson_corr,
        'spearman_corr': spearman_corr,
        'r2_cv_mean': mean_r2_cv,
        'pearson_cv_mean': mean_pearson_cv,
        'n_features_selected': len(selected_metabolites),
        'selected_metabolites': ";".join(selected_metabolites),
        'selected_coefficients': ";".join([str(round(c, 5)) for c in selected_coefficients])
    }

def run_models_for_cancer_type(ic50_df, metabolite_df, drug_class_df, cancer_type):
    """
    Run Lasso models for all drugs in a cancer type and join drug class info.
    Enhanced version with comprehensive evaluation and visualization.
    """
    ic50_subset = ic50_df[ic50_df['Cancer_Type'] == cancer_type]
    metabolite_subset = metabolite_df[metabolite_df['Cancer_Type'] == cancer_type]

    common_lines = set(ic50_subset['Cell Line']).intersection(set(metabolite_subset['Cell Line']))
    ic50_subset = ic50_subset[ic50_subset['Cell Line'].isin(common_lines)].drop_duplicates()
    metabolite_subset = metabolite_subset[metabolite_subset['Cell Line'].isin(common_lines)].drop_duplicates()

    if len(ic50_subset) < 15 or len(metabolite_subset) < 15:
        print(f"Not enough data for cancer type: {cancer_type}")
        return pd.DataFrame()

    ic50_subset = ic50_subset.set_index('Cell Line').drop(columns=['Cancer_Type'])
    metabolite_subset = metabolite_subset.set_index('Cell Line').drop(columns=['Cancer_Type'])

    results = []
    for drug in tqdm(ic50_subset.columns, desc=f"Training models for {cancer_type}"):
        model_result = train_lasso_model(ic50_subset, metabolite_subset, drug)
        if model_result:
            results.append(model_result)

    results_df = pd.DataFrame(results)

    # Merge with drug class data
    if drug_class_df is not None:
        results_df = results_df.merge(drug_class_df, how='left', left_on='drug', right_on='drug')

    # Reorder columns to place class info earlier
    if 'Class_drug' in results_df.columns:
        cols = ['drug', 'Class_drug'] + [col for col in results_df.columns if col not in ['drug', 'Class_drug']]
        results_df = results_df[cols]

    # Plot summary
    if not results_df.empty:
        # Plot histogram of Pearson correlations
        plt.figure(figsize=(8, 6))
        sns.histplot(results_df['pearson_corr'].dropna(), bins=20, kde=True, alpha=0.5)
        plt.xlabel("Pearson Correlation Coefficient")
        plt.ylabel("Frequency")
        plt.title(f"Histogram & Density Plot of Pearson Correlation Coefficients for {cancer_type}")
        plt.savefig(f"../ML/Pearson_Correlation_Histogram_{cancer_type}.png")
        plt.show()

        # Plot Pearson vs R² colored by drug class
        plt.figure(figsize=(10, 7))
        if 'Class_drug' in results_df.columns:
            sns.scatterplot(data=results_df, x='r2_score', y='pearson_corr', hue='Class_drug', alpha=0.8, palette='tab20')
            plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', title='Drug Class')
        else:
            sns.scatterplot(data=results_df, x='r2_score', y='pearson_corr', alpha=0.8)
        plt.xlabel("R² Score")
        plt.ylabel("Pearson Correlation Coefficient")
        plt.title(f"Pearson Correlation vs R² Score for {cancer_type}")
        plt.tight_layout()
        plt.savefig(f"../ML/Pearson_vs_R2_{cancer_type}.png")
        plt.show()

    return results_df

def analyze_all_cancer_types(ic50_data, metabolite_data, drug_class_df=None):
    """Run Lasso analysis for all cancer types"""
    print("Analyzing all cancer types with Lasso regression...")
    
    cancer_types = ic50_data['Cancer_Type'].unique()
    all_results = []
    
    for cancer_type in cancer_types:
        print(f"\nProcessing {cancer_type}...")
        results = run_models_for_cancer_type(ic50_data, metabolite_data, drug_class_df, cancer_type)
        if not results.empty:
            results['cancer_type'] = cancer_type
            all_results.append(results)
    
    # Combine all results
    combined_results = pd.concat(all_results, ignore_index=True)
    
    return combined_results

def save_results(results_df):
    """Save Lasso regression results"""
    print("Saving results...")
    
    # Save main results
    results_df.to_csv("../ML/combined_lasso_results.csv", index=False)
    
    # Create summary statistics
    summary_stats = results_df.groupby('cancer_type').agg({
        'r2_score': ['count', 'mean', 'std'],
        'pearson_corr': ['mean', 'std'],
        'spearman_corr': ['mean', 'std'],
        'n_features_selected': ['mean', 'std'],
        'drug': 'nunique'
    }).round(4)
    
    summary_stats.columns = ['n_models', 'mean_r2', 'std_r2', 'mean_pearson', 'std_pearson', 
                           'mean_spearman', 'std_spearman', 'mean_features', 'std_features', 'n_drugs']
    summary_stats.to_csv("../ML/lasso_summary_statistics.csv")
    
    print("Results saved successfully!")
    print(f"Total models trained: {len(results_df)}")
    print("Summary statistics:")
    print(summary_stats)

# =============================================================================
# MAIN EXECUTION
# =============================================================================
if __name__ == "__main__":
    # Load data
    ic50_data, metabolite_data = load_cleaned_data()
    
    # Load drug class information if available
    try:
        drug_class_df = pd.read_csv("../ML/drugs_classes.csv")
        print("Drug class information loaded")
    except FileNotFoundError:
        print("Drug class file not found, proceeding without drug class information")
        drug_class_df = None
    
    # Run analysis for all cancer types
    results_df = analyze_all_cancer_types(ic50_data, metabolite_data, drug_class_df)
    
    # Save results
    save_results(results_df)
    
    print("Lasso regression analysis completed!")