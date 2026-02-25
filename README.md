# Cancer Drug Sensitivity Prediction from Metabolomic Profiles

## Project Overview
This project predicts cancer cell line drug sensitivity using metabolomic profiles. The analysis includes correlation analysis, machine learning approaches (Lasso regression), and pathway enrichment analysis.

## Data Structure
- **Drug Data**: IC50 values for 288 drugs across 928 cancer cell lines
- **Metabolomic Data**: 225 metabolites measured across cell lines
- **Cancer Types**: 30 different cancer types (BRCA, COAD, ESCA, GBM, LAML, LUAD, OV, PAAD, SCLC, SKCM, etc.)

## Directory Structure
```
analysis_pipeline/
├── 01_data_preparation/
│   └── load_and_clean_data.py          # Data loading and cleaning
├── 02_correlation_analysis/
│   └── spearman_correlations.py        # Correlation calculations
├── 03_statistical_analysis/
│   └── t_tests.py                      # Statistical tests
├── 04_machine_learning/
│   └── lasso_regression.py             # Lasso regression models
├── 05_pathway_analysis/
│   └── fgsea_analysis.py               # Pathway enrichment
├── 06_visualization/
│   └── heatmaps.py                     # Heatmap plots
├── utils/                              # Helper functions
├── requirements.txt                    # Python dependencies
├── run_analysis.py                     # Main pipeline script
├── COLAB_TRANSFER_GUIDE.md             # Transfer instructions
└── QUICK_START.md                      # Quick start guide
```

## Getting Started

### 1. Set Up Python Environment
```bash
# Create virtual environment
python3 -m venv cancer_analysis_env

# Activate virtual environment
source cancer_analysis_env/bin/activate  # macOS/Linux
# or
cancer_analysis_env\Scripts\activate     # Windows

# Install dependencies
pip install -r requirements.txt
```

### 2. Test Basic Setup
```bash
# Test data loading
python3 01_data_preparation/load_and_clean_data.py
```

### 3. Transfer Your Colab Code
Follow the `COLAB_TRANSFER_GUIDE.md` to copy your code from Google Colab into the organized scripts.

### 4. Run Analysis Pipeline
```bash
# Run complete pipeline
python3 run_analysis.py
```

## Dependencies
- pandas>=1.5.0
- numpy>=1.21.0
- scipy>=1.9.0
- scikit-learn>=1.1.0
- matplotlib>=3.5.0
- seaborn>=0.11.0
- gseapy>=1.0.0
- And more (see requirements.txt)

## Key Features
✅ **Python-based**: Matches your Colab environment  
✅ **Organized**: Each analysis type has its own directory  
✅ **Modular**: Run individual analyses or the complete pipeline  
✅ **Documented**: Clear sections for each type of code  
✅ **Tested**: Basic setup verified to work  
✅ **Flexible**: Easy to modify and extend  

## Data Summary
- **Cell Lines**: 928 common cell lines
- **Drugs**: 288 drugs
- **Metabolites**: 225 metabolites
- **Cancer Types**: 30 different types
- **Analysis Types**: Correlations, ML, pathway analysis, statistical tests

## Next Steps
1. Set up your Python environment
2. Install dependencies
3. Transfer your Colab code to the appropriate script files
4. Test each script individually
5. Run the complete pipeline
6. Clean up any redundant code
7. Add documentation and comments

## Need Help?
- Check `COLAB_TRANSFER_GUIDE.md` for detailed instructions
- Look at `QUICK_START.md` for quick setup
- Test with small datasets first
- Use print statements to debug