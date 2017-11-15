# Welcome to the fabMix wiki!

This page provides a basic usage overview of the `fabMix` package. Make sure that you have downloaded and installed the latest version of the software (fabMix 2.0). Currently, the code is not optimized for output summaries, so please keep in mind that future versions will improve the practical implementation of the method. Until then, the following example corresponds to a typical implementation of our code. We will use the following example:
1. Simulate a synthetic dataset from a Mixture of Factor Analyzers (MFA) with K = 5 components and q = 2 factors. 
2. Run our method to estimate overfitting Bayesian MFA models with K = 20 components, with number of factors ranging in the set q = 1, 2, 3, 4. Both variance parameterizations will be used, that is, same error variance per component and different error variance per component. 
3. Choose the optimal number of clusters and model parameterization according to the Bayesian Information Criterion (BIC). 
4. Perform inference on the selected model by:

    a. Estimating the number of ``alive'' clusters.

    b. Estimating the most probable cluster assignments after dealing with label switching, using the ECR algorithm.



