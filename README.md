AMR-AMC Dynamic Panel Analysis Pipeline
Contact: Mehdi Berrada - mehdi.berrada.1@u-bordeaux.fr

1. Project Description
This repository contains the R research script dedicated to analyzing the relationship between antimicrobial consumption (AMC) and antimicrobial resistance (AMR). The objective is to estimate the impact of human antibiotic consumption on resistance rates using a dynamic panel data approach.

2. Statistical Methodology
The pipeline follows a five-step procedure:

Missing Data Audit: Assessment of missingness rates per variable and per country.

Data Imputation: Intra-country linear interpolation and extrapolation for covariates (missing values in the dependent AMR variable are excluded from analysis).

Variable Selection (LASSO): Application of LASSO regression following within-country demeaning to identify the most predictive covariates.

GMM Modeling (Arellano-Bond): Use of the one-step GMM estimator (first-difference transformation) to address temporal persistence and endogeneity.

Diagnostic Testing: Calculation of AR(1) and AR(2) tests for residual autocorrelation, Sargan test for instrument validity, and Variance Inflation Factor (VIF) for multicollinearity.

3. Model Specifications
For each pathogen-antibiotic pair, three models are estimated:

M1-BASE: Standard average effect of consumption (log-log specification).

M2-ASYM: Differentiated response to increases versus decreases in consumption.

M3-INIT: Interaction between consumption levels and the country's baseline resistance level.

4. Requirements and Dependencies
The script requires the R environment and the following packages:

dplyr, tidyr, purrr (Data manipulation)

zoo (Temporal interpolation)

glmnet (LASSO and cross-validation)

plm (Panel models and GMM)

car (Statistical diagnostics)

5. Instructions for Use
Prepare a dataframe named 'data' including the following columns: country, year, Pathogen, AMClass (antibiotic class), AMR, DDD (defined daily dose), and any candidate covariates.


6. Output Structure
The result tables include:

Coefficient estimates and standard errors.

95% Confidence Intervals.

Statistical significance (standard star system).

Model diagnostics: N, AR(1), AR(2), and Sargan p-values.
