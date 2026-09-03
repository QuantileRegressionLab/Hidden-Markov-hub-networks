# README file

The `R` scripts in this repository can be used to reproduce the results in *Hidden Markov models for state-specific hub networks* by L. Merlo, A. Khalili, L. Petrella, B. Foroni, and N. Salvati (202X). 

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
-    `utils.R` # plot the generated true graphs
A detailed description of their content is included at the beginning of each file. 

The main `Main3_HM_penmu.R` script allows to reproduce the results of the simulation study.
`param_grid2.rds` and `param_grid3K.rds` collect the combination of sample size (n) and graph dimension (p) considered in the manuscript two and need to be in the same working directory.


### Empirical application
The file `post_exchange_rates.rds` contains the post-processed dataset for the empirical analysis. 
It includes daily log-returns for 55 currencies from "2021-01-01" to "2025-12-31" (1303 observations).
