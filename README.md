# iran-resistome
R and Python code for statistical analyses, co-occurrence networks, ordination, and Firth penalized logistic regression used in the genomic surveillance of the Iranian resistome (874 bacterial genomes).
# Statistical Analyses for the Genomic Surveillance of the Iranian Resistome
This repository contains the **complete statistical analysis code** used in the comprehensive resistome survey of all 874 publicly available bacterial genomes from Iran. 

The code provided here performs all downstream statistical tests and modeling described in the manuscript, including:

- ARG burden comparisons (Kruskal-Wallis, Dunn's post-hoc)
- Enrichment/depletion analysis (Fisher's exact tests with FDR correction)
- Indicator Species Analysis (IndVal with permutation testing)
- ARG co-occurrence networks (weighted networks, modularity, centrality)
- Resistome ordination (PCoA on Jaccard distances, PERMANOVA, PERMDISP)
- Firth penalized logistic regression (to disentangle species vs. source effects)

Key Python libraries:

* pandas, numpy, scipy (statistical tests)

* statsmodels (FDR correction)

* scikit-posthocs (Dunn's post-hoc)

* networkx (network construction & metrics)

Key R packages:

* logistf (bias-reduced logistic regression, profile-likelihood CIs)

* tidyverse (data manipulation)

If you use this code or the derived results in your research, please cite the associated manuscript:

