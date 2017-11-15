# Welcome to the fabMix wiki!

This page provides a basic usage overview of the `fabMix` package. Make sure that you have downloaded and installed the latest version of the software (fabMix 2.0). Currently, the code is not optimized for output summaries, so please keep in mind that future versions will improve the practical implementation of the method. Until then, the following example corresponds to a typical implementation of our code. We will use the following example:
1. Simulate a synthetic dataset from a Mixture of Factor Analyzers (MFA) with K = 5 components and q = 2 factors. 
2. Run our method to estimate overfitting Bayesian MFA models with K = 20 components, with number of factors ranging in the set q = 1, 2, 3. Both variance parameterizations will be used, that is, same error variance per component and different error variance per component. 
3. Choose the optimal number of clusters and model parameterization according to the Bayesian Information Criterion (BIC). 
4. Perform inference on the selected model by:

    a. Estimating the number of ``alive'' clusters.

    b. Estimating the most probable cluster assignments after dealing with label switching, using the ECR algorithm.

## Simulate data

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
The simulated data is returned by `syntheticDataset$data`, in the form of an 150x20 dimensional array. You can also use `summary(syntheticDataset)` to inspect other features of the simulated dataset, such as the true parameter values per cluster as well as the true cluster assignments.

## Run `fabMix`

The following code performs steps 2, 3 and 4.

```R
qRange <- 1:3	# range of values for the number of factors
Kmax <- 20	# number of components for the overfitted mixture model
nChains <- 8	# number of parallel heated chains
dN <- 2         # parameter the controls difference between successive chains
dirPriorAlphas <- c(1, 1 + dN * (2:nChains - 1))/Kmax	# Dirichlet prior parameter per chain

mCycles = 1600	# number of total MCMC cycles (1 cycle = 10 iterations)
warm_up = 4000	# number of initial iterations before starting to propose switching between heated chains
burnCycles = 100# number of MCMC cycles that will be discarded as burn-in (NOTE: warm_up + burnCycles = 5000 iterations)
g = 0.5		# prior parameter g
h = 0.5		# prior parameter h
alpha_sigma = 0.5# prior parameter alpha_sigma
beta_sigma = 0.5 # prior parameter beta_sigma

set.seed(1)
for(q in qRange){
#		fit MFA model with q factors and the same variance of errors per component
		outputFolder <- paste0("fabMix_sameSigma_q_",q)
		fabMix(sameSigma = TRUE, dirPriorAlphas = dirPriorAlphas, rawData = syntheticDataset$data, outDir = outputFolder,
		        Kmax = Kmax, mCycles = mCycles, burnCycles = burnCycles, q = q,
		        g = g, h = h, alpha_sigma = alpha_sigma, beta_sigma = beta_sigma, 
		        warm_up = warm_up) 
#		compute various information criteria for this model
		getStuffForDIC(sameSigma = TRUE, x_data = syntheticDataset$data, outputFolder = outputFolder, q = q, Km = Kmax)
#		reorder the output corresponding on the most probable number of alive clusters in order to deal with label switching
		dealWithLabelSwitching(sameSigma = TRUE, x_data = syntheticDataset$data, 
		        outputFolder = outputFolder, q = q, compute_regularized_expression = FALSE, Km = Kmax)
#		fit MFA model with q factors and different variance of errors per component
		outputFolder <- paste0("fabMix_diffSigma_q_",q)
		fabMix(sameSigma = FALSE, dirPriorAlphas = dirPriorAlphas, rawData = syntheticDataset$data, outDir = outputFolder,
		        Kmax = Kmax, mCycles = mCycles, burnCycles = burnCycles, q = q,
		        g = g, h = h, alpha_sigma = alpha_sigma, beta_sigma = beta_sigma,  
		        warm_up = warm_up) 
#		compute various information criteria for this model
		getStuffForDIC(sameSigma = FALSE, x_data = syntheticDataset$data, outputFolder = outputFolder, q = q, Km = Kmax)
#		reorder the output corresponding on the most probable number of alive clusters in order to deal with label switching
		dealWithLabelSwitching(sameSigma = FALSE, x_data = syntheticDataset$data, 
		        outputFolder = outputFolder, q = q, compute_regularized_expression = FALSE, Km = Kmax)
}
```
Now, let's read the BIC values per model:
```R
# read bic values:
bic <- array(data = NA, dim = c(length(qRange),2))
colnames(bic) <- c("sameSigma", "diffSigma")
for(q in qRange){
        outputFolder1 <- paste0("fabMix_sameSigma_q_", q)
        outputFolder2 <- paste0("fabMix_diffSigma_q_", q)
        bic[q,] <-  c(read.table(paste0(outputFolder1,"/informationCriteria_map_model.txt"))[4,], read.table(paste0(outputFolder2,"/informationCriteria_map_model.txt"))[4,])
}
```
The selected parameterization and number of factors corresponds to q = 2 and same variance of errors per cluster, respectively:
```R
bestModel <- apply(bic,2,function(y){order(y,decreasing = F)[1]})[order(apply(bic,2,min), decreasing=F)[1]]
print(bestModel)
model_parameterization <- names(bestModel)
nFactors <- as.numeric(bestModel)
cat(paste0("Selected parameterization: ", model_parameterization, ", selected number of factors: ", nFactors), "\n")
```
Finally, let's read the estimated cluster assignments for this model, after reordering the MCMC output according to ECR algorithm:
```R
zFABMIX <- as.numeric(read.table(paste0("fabMix_",model_parameterization,"_q_",nFactors,"/singleBestClusterings.txt"), header=TRUE)[1,])
table(syntheticDataset$class, zFABMIX)
   z
     3  7  9 11 18
  1  0  0 31  0  0
  2  0  0  0 26  0
  3  0  0  0  0 18
  4 37  0  0  0  0
  5  0 38  0  0  0

```
We conclude that our overfitting MFA model infers that the most probable number of **alive clusters** is equal to 5, which are labelled as 3, 7, 9, 11, 18. As shown in the previous R output, the resulting cluster assignments are identical to the true ones. 

**NOTE:** Our MCMC sampler uses _standardized data_, therefore the final parameter estimates are not directly comparable with the real parameter values used to generate the data. 

