# Estimating a common mean with unequal group sizes

Keivan Bolouri · STAT 210 · Fall 2026

How much precision do we gain by weighting each group mean by its sample size? Across 10,000 simulated datasets, weighted least squares reduced mean squared error by **14.39%**. Each dataset contained 20 independent groups with sizes drawn uniformly from 5 through 20, a common mean of 50, and an individual standard deviation of 10.

| Estimator | Mean estimate | Empirical variance | Empirical MSE |
|---|---:|---:|---:|
| Ordinary least squares | 50.005582 | 0.469744 | 0.469728 |
| Weighted least squares | 50.005421 | 0.402125 | 0.402114 |

A group mean has conditional variance $100/m_i$, so a group of 20 receives four times the weight of a group of five. Both estimators are unbiased under this design. The derivation below shows how the Cauchy–Schwarz inequality orders their variances and explains why the same ordering holds for MSE.

## Reproduce the simulation

Run `Rscript STAT210_MiniProject1.R` from the repository directory. The CSV contains the paired estimates for all 10,000 replications. [R script](STAT210_MiniProject1.R) · [Simulation estimates](STAT210_MiniProject1_Estimates.csv)

## Complete report

Pages 2–4 present the simulation, pages 5–7 derive the estimators and compare the theoretical and empirical results, and pages 8–10 give the R code.

![Project 1, page 1](report/cover-centered.png)

![Project 1, page 2](report/page-02.png)

![Project 1, page 3](report/page-03.png)

![Project 1, page 4](report/page-04.png)

![Project 1, page 5](report/page-05.png)

![Project 1, page 6](report/page-06.png)

![Project 1, page 7](report/page-07.png)

![Project 1, page 8](report/page-08.png)

![Project 1, page 9](report/page-09.png)

![Project 1, page 10](report/page-10.png)

