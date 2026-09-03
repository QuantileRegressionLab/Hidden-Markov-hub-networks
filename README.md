# README file

The `R` scripts in this repository can be used to reproduce the simulation results in *Hidden Markov models for state-specific hub networks* by L. Merlo, A. Khalili, L. Petrella, B. Foroni, and N. Salvati (202X). 

Due to data licensing restrictions, this repository does not allow full replication of all empirical results. This folder allows to replicate the results for a subset of the indices: cryptocurrencies, stock indices, commodities, and exchange rates. The `df_woMSCI_1725.RData` file contains the publicly available time series used in the analysis. Data from Datastream (MSCI indices) are proprietary and cannot be redistributed. 
Conversely, the results of the simulation studies contained in the Supplementary Materials of the work can be replicated following the instructions below.


## Prerequisites
### Software Requirements

-   [R](https://cran.r-project.org/) version 4.5.1 or higher
-   [RStudio](https://rstudio.com/) version 2024.12.1+563 or higher

Some portions of the code have been parallelized using the following packages:
-   `foreach`
-   `parallel`
-   `doParallel`


## Script description
The functions needed for the simulation study are collected in the following four separate scripts:
-    `Workhorse_3.R`
-    `EM_fun.R`
-    `EM_fun_penmu.R`   # the functions em.glasso.penmu, mstep_mu_ridge, mstep_mu_lasso are defined here
-    `Workhorse_penmu.R`

The main `Main3_HM_penmu.R` script allows to reproduce the results of the simulation study.

param_grid2.rds

param_grid3K.rds


### Empirical application
-    `emp_analysis_2025` allows to implement the procedure for selecting simultaneously the number of latent states and the optimal value of the Lasso regularization parameter using the ICL. This script yields the final model with 3 states, and can be used to reproduce Figure 1 in the manuscript.
-    `emp_analysis_2025_boot` implements the parametric bootstrap approach described in the Supplementary Materials of the work. This script requires the output provided by `emp_analysis_2025.R` and yields the estimated standard deviation of each parameter estimates.
-    Once we obtained the estimates and standard errors, the script `fig&tab_emp_W.R` allows to reproduce Figures 3 (ICL Heatmap), 4 (state-colored time series of returns), 5 (sojourn distributions) and 6 (state-specific graphs) in the manuscript.
-    `emp_analysis_2025_glasso` can be used to fit the HMM Gaussian graphical model of Städler and Mukherjee (2013) on the considered indices.

