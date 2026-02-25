# Google Colab Code Transfer Guide (Python)

## Overview
This guide will help you transfer your Python Google Colab code to this organized local analysis pipeline.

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
└── run_analysis.py                     # Main pipeline script
```

## Step-by-Step Transfer Process

### 1. Install Dependencies
```bash
# Install required Python packages
pip install -r requirements.txt
```

### 2. Data Preparation
**File:** `01_data_preparation/load_and_clean_data.py`
- Copy your data loading code from Colab
- Replace the example code in the "Load Data" section
- Update file paths to match your local structure
- Add any data cleaning steps you have

### 3. Correlation Analysis
**File:** `02_correlation_analysis/spearman_correlations.py`
- Copy your Spearman correlation calculation code
- Replace the example code in the "Correlation Calculation" section
- Add any additional correlation methods (Pearson, etc.)
- Update any file paths or variable names

### 4. Statistical Analysis
**File:** `03_statistical_analysis/t_tests.py`
- Copy your t-test code from Colab
- Replace the example code in the "T-TEST ANALYSIS" section
- Add any additional statistical tests (ANOVA, etc.)
- Add your visualization code

### 5. Machine Learning
**File:** `04_machine_learning/lasso_regression.py`
- Copy your Lasso regression code from Colab
- Replace the example code in the "LASSO REGRESSION" section
- Add model evaluation and cross-validation code
- Add any other ML models you have

### 6. Pathway Analysis
**File:** `05_pathway_analysis/fgsea_analysis.py`
- Copy your FGSEA code from Colab
- Replace the example code in the "RUN FGSEA ANALYSIS" section
- Add enrichment plot code
- Add any other pathway analysis methods

### 7. Visualization
**File:** `06_visualization/heatmaps.py`
- Copy your heatmap code from Colab
- Replace the example code in the "CREATE HEATMAPS" section
- Add any other visualization code

## Common Adaptations Needed

### File Paths
- Change Colab paths (e.g., `/content/drive/MyDrive/`) to local paths
- Use relative paths from the analysis_pipeline directory
- Example: `"../ML/Final_Cleaned_IC50_Data.csv"`

### Data Loading
- Replace Colab data loading with local file paths
- Ensure data is saved in the correct format (CSV)
- Add error handling for missing files

### Google Colab Specific Code
- Remove `from google.colab import drive` and `drive.mount()`
- Replace Colab-specific functions with standard Python equivalents
- Update any Colab-specific plotting functions

### Library Imports
- Add all necessary `import` statements at the top of each script
- Install missing packages using `pip install package_name`
- Update any deprecated function calls

### Plot Saving
- Update `plt.savefig()` paths to save in appropriate directories
- Create output directories if needed
- Use `plt.show()` for interactive plots

## Testing Your Code

### 1. Test Individual Scripts
```python
# Test each script individually
python 01_data_preparation/load_and_clean_data.py
python 02_correlation_analysis/spearman_correlations.py
# etc.
```

### 2. Test with Jupyter Notebook
```python
# Create a Jupyter notebook for testing
jupyter notebook
# Then run cells one by one
```

### 3. Run Full Pipeline
```python
# Run the complete analysis
python run_analysis.py
```

### 4. Check for Errors
- Look for missing libraries
- Check file paths
- Verify data formats
- Test with small datasets first

## Tips for Success

1. **Start Small**: Transfer one analysis at a time
2. **Test Frequently**: Run code after each major change
3. **Keep Backups**: Save your Colab notebooks as backup
4. **Document Changes**: Note any modifications you make
5. **Use Virtual Environment**: Create a virtual environment for your project
6. **Version Control**: Consider using Git to track changes

## Virtual Environment Setup

```bash
# Create virtual environment
python -m venv cancer_analysis_env

# Activate virtual environment
# On macOS/Linux:
source cancer_analysis_env/bin/activate
# On Windows:
# cancer_analysis_env\Scripts\activate

# Install dependencies
pip install -r requirements.txt
```

## Troubleshooting

### Common Issues
- **File not found**: Check file paths and working directory
- **Package not found**: Install missing packages with `pip install`
- **Data format errors**: Check CSV file structure
- **Memory issues**: Process data in smaller chunks
- **Import errors**: Check Python path and virtual environment

### Getting Help
- Check Python error messages carefully
- Use `print()` statements to debug
- Test with `df.head()` to see data samples
- Use `help(function_name)` for help with functions
- Check package documentation online

## Example Transfer

### Before (Colab):
```python
from google.colab import drive
drive.mount('/content/drive')

data = pd.read_csv('/content/drive/MyDrive/MyProject/data.csv')
plt.savefig('/content/drive/MyDrive/MyProject/plot.png')
```

### After (Local):
```python
import pandas as pd
import matplotlib.pyplot as plt

data = pd.read_csv('../Data_Files/General/data.csv')
plt.savefig('../ML/plot.png')
```

## Next Steps
1. Set up virtual environment
2. Install dependencies
3. Transfer your Colab code to the appropriate script files
4. Test each script individually
5. Run the complete pipeline
6. Clean up any redundant code
7. Add documentation and comments

## Need More Help?
- Check the individual script files for detailed comments
- Look at the example code in each section
- Test with small datasets first
- Use print statements to debug
- Check the Python documentation for specific functions