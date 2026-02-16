# Polygenic Risk Score (PRS) Analysis
Polygenic risk score calculator for predicting genetic predisposition to complex diseases using GWAS summary statistics

##  Overview

Polygenic Risk Scores (PRS) aggregate the effects of thousands or millions of genetic variants across the genome to estimate an individual's genetic susceptibility to complex diseases. Unlike single-gene disorders, conditions like heart disease, diabetes, and cancer are influenced by many variants, each with small effect sizes. This project implements PRS calculation, validation, and interpretation.

### Key Concepts
- **Polygenic Inheritance**: Traits influenced by multiple genes
- **Effect Size**: Contribution of each variant to disease risk
- **Risk Stratification**: Classifying individuals into risk categories
- **Percentile Ranking**: Comparing an individual's risk to population distribution

### Applications
- **Disease Risk Prediction**: Cardiovascular disease, Type 2 diabetes, Alzheimer's
- **Preventive Medicine**: Early intervention for high-risk individuals
- **Clinical Trial Enrichment**: Selecting participants with highest genetic risk
- **Personalized Screening**: Adjusting screening frequency based on genetic risk

##  Methods & Workflow

### PRS Calculation Pipeline

1. **GWAS Summary Statistics Input**
   - Effect allele and risk allele identification
   - Beta coefficients or odds ratios for each SNP
   - P-values for association significance

2. **Variant Selection (Clumping & Thresholding)**
   - Linkage disequilibrium (LD) clumping (r² < 0.1)
   - P-value thresholding (e.g., p < 5×10⁻⁸, p < 0.01, p < 0.05)
   - Remove correlated variants to avoid double-counting

3. **PRS Computation**
   ```
   PRS = Σ (β₁ × dosage₁ + β₂ × dosage₂ + ... + βₙ × dosageₙ)
   ```
   - β = effect size (log OR or beta coefficient)
   - dosage = 0, 1, or 2 (number of risk alleles)

4. **Normalization & Standardization**
   - Z-score transformation
   - Percentile ranking within population
   - Risk category assignment (low/intermediate/high)

5. **Validation & Performance**
   - Area Under Curve (AUC) on test set
   - Calibration plots (observed vs. predicted risk)
   - Risk stratification metrics (OR for top vs bottom decile)

### Technologies Used
- **Programming**: Python, Pandas, NumPy
- **Statistical Analysis**: scipy, scikit-learn
- **Visualization**: Matplotlib, Seaborn
- **Genomic Tools**: PLINK (for LD clumping, external)

##  Key Results

### PRS Performance Metrics
- **Variance Explained (R²)**: Proportion of disease risk explained by genetics
- **AUC (Area Under ROC Curve)**: Predictive accuracy (0.5 = random, 1.0 = perfect)
- **Odds Ratio**: Risk in top decile vs. bottom decile
- **Risk Stratification**: Distribution of cases/controls across risk deciles

### Example Results
*Note: These are examples from typical PRS studies*
- **Coronary Artery Disease PRS**: AUC = 0.72, Top decile OR = 4.5
- **Type 2 Diabetes PRS**: AUC = 0.68, Top decile OR = 3.8
- **Breast Cancer PRS**: AUC = 0.65, Top decile OR = 3.2

### Visualizations Generated
- PRS distribution histograms (cases vs. controls)
- ROC curves and AUC values
- Percentile ranking plots
- Risk stratification across deciles
- Calibration plots (predicted vs. observed risk)

##  Usage

### Prerequisites
```bash
pip install -r requirements.txt
```

### Running the Analysis
```bash
# Interactive mode
jupyter notebook polygenic-risk-scores.ipynb

# Batch execution
jupyter nbconvert --execute --to html polygenic-risk-scores.ipynb
```

### Input Data Format

**1. GWAS Summary Statistics** (base data):
```csv
SNP,CHR,BP,A1,A2,BETA,SE,P
rs123456,1,12345,A,G,0.08,0.02,1.5e-8
rs789012,2,67890,T,C,0.12,0.03,2.3e-7
```

**2. Target Genotype Data** (individual being scored):
```
# VCF format or PLINK binary format
# Must contain genotypes for SNPs in summary statistics
```

### Example Usage
```python
import pandas as pd
import numpy as np

# Load GWAS summary stats
gwas = pd.read_csv('gwas_summary.csv')

# Load individual genotypes
genotypes = pd.read_csv('individual_genotypes.csv')

# Calculate PRS
prs = calculate_prs(gwas, genotypes, p_threshold=5e-8)

print(f"Individual PRS: {prs:.4f}")
print(f"Percentile: {calculate_percentile(prs)}th")
```

##  Project Structure

```
polygenic-risk-scores/
├── polygenic-risk-scores.ipynb       # Main analysis notebook
├── README.md                          # This file
└── requirements.txt                   # Python dependencies
```

**Public Resources:**
- **PGS Catalog**: Published polygenic scores - https://www.pgscatalog.org/
- **UK Biobank**: Large-scale genomic data (requires application)
- **GWAS Catalog**: Summary statistics - https://www.ebi.ac.uk/gwas/
- **1000 Genomes**: Reference LD panels - https://www.internationalgenome.org/

**To reproduce with your own data:**
1. Obtain GWAS summary statistics for your trait of interest
2. Prepare target genotype data (VCF or PLINK format)
3. Download LD reference panel (e.g., 1000 Genomes)
4. Follow the PRS calculation steps in the notebook

**Note:** All analysis outputs and visualizations are preserved in the notebook. The methodology is generalizable to any GWAS-PRS analysis.

##  Biological & Clinical Significance

### Precision Medicine Applications

**1. Early Detection & Prevention**
- Identify high-risk individuals before symptoms appear
- Implement lifestyle interventions (diet, exercise) earlier
- Increase surveillance frequency for high-risk groups

**2. Risk-Stratified Screening**
- **High PRS**: Earlier/more frequent screening (e.g., colonoscopy at age 40 vs. 50)
- **Low PRS**: Standard or reduced screening intensity
- **Cost-effectiveness**: Focus resources on highest-risk individuals

**3. Clinical Trial Design**
- Enrich trials with high-genetic-risk participants
- Increase statistical power to detect treatment effects
- Reduce sample size and trial costs

### Limitations & Considerations

**Current Limitations:**
- PRS performs best in populations similar to GWAS discovery cohort
- Limited transferability across ancestries (Eurocentric bias)
- Environmental factors still major contributors to disease risk
- Not diagnostic—indicates predisposition, not certainty

##  Dependencies

See `requirements.txt` for full list:
```
pandas>=1.5.0
numpy>=1.23.0
matplotlib>=3.6.0
seaborn>=0.12.0
scikit-learn>=1.1.0
scipy>=1.9.0
jupyter>=1.0.0
```

## 📖 References & Resources

### Key Publications
- Torkamani A, et al. "The personal and clinical utility of polygenic risk scores." *Nature Reviews Genetics* (2018)
- Khera AV, et al. "Genome-wide polygenic scores for common diseases identify individuals with risk equivalent to monogenic mutations." *Nature Genetics* (2018)
- Polygenic Risk Score Task Force. "Responsible use of polygenic risk scores in clinical setting." *Am J Hum Genet* (2021)

### Tools & Resources
- **PRSice-2**: Leading PRS software - http://www.prsice.info/
- **LDpred**: Bayesian PRS method - https://github.com/bvilhjal/ldpred
- **PGS Catalog**: Repository of published PRS - https://www.pgscatalog.org/
