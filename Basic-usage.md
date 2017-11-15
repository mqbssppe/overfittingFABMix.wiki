# Welcome to the fabMix wiki!

This page provides a basic usage overview of the `fabMix` package. Make sure that you have downloaded and installed the latest version of the software (fabMix 2.0). Currently, the code is not optimized for output summaries, so please keep in mind that future versions will improve the practical implementation of the method. Until then, the following example corresponds to a typical implementation of our code. We will use the following example:
1. Simulate a synthetic dataset from a Mixture of Factor Analyzers (MFA) with K = 5 components and q = 2 factors. 
2. Run our method to estimate overfitting Bayesian MFA models with K = 20 components, with number of factors ranging in the set q = 1, 2, 3, 4. Both variance parameterizations will be used, that is, same error variance per component and different error variance per component. 
3. Choose the optimal number of clusters and model parameterization according to the Bayesian Information Criterion (BIC). 
4. Perform inference on the selected model by:

    a. Estimating the number of ``alive'' clusters.

    b. Estimating the most probable cluster assignments after dealing with label switching, using the ECR algorithm.

## 1. Simulate data

In order to simulate data we will use the `simData` function of the package, which is designed to generate MFA datasets with a given set of parameters. We will simulate n = 150 observations from p = 20 variables. The true number of clusters is equal to K = 5 and the true latent dimensionality equals to q = 2. 

```R
library('fabMix')
# Simulation set-up:
n = 150              # sample size
p = 20               # number of variables
q = 2                # number of factors
K = 5                # number of clusters
#	simulate data as described in the Appendix A.2 for scenario 1 (default setting)
sINV_diag = 1/((1:p))	 				# diagonal of inverse variance of errors
set.seed(10)
syntheticDataset <- simData(K.true = K, n = n, q = q, p = p, sINV_values = sINV_diag)
```
The simulated data is returned by `syntheticDataset$data`. You can also use `summary(syntheticDataset)` to inspect other features of the simulated dataset, such as the true parameter values per cluster as well as the true cluster assignments.