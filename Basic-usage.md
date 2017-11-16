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

Next let's see the ergodic means of the estimated means, conditional on the model with 5 alive clusters. 
```R
> mu <- read.table("fabMix_sameSigma_q_2/mu_estimate_ecr.txt", header=TRUE) 
> t(mu[as.numeric(names(table(zFABMIX))),])
             3           7           9          11          18
V1  -0.9233981  0.43914359  0.75716179  0.13340082 -0.69642867
V2  -0.5591727  0.54303804  0.44112470 -0.14724664 -0.73278102
V3   0.6048117  0.02611806 -0.39641658 -0.66879268  0.09820174
V4   0.2738190 -0.23577984 -0.41778363 -0.42914396  1.05469997
V5  -0.8981202 -0.16531580  0.21388290  0.35752949  1.13480966
V6  -0.9919631 -0.20194989  0.56365745  0.77498374  0.19906742
V7   0.3001538 -0.54671936  0.30301610  0.62616080 -1.06596245
V8   1.0973291 -0.50686858 -0.20461135  0.07994657 -1.07842982
V9   0.3758981  0.04042629 -0.43375238 -0.26685998  0.09347391
V10 -1.0020374  0.58827916 -0.21501373 -0.16998109  1.26914114
V11 -1.0402047  0.54710586 -0.06658435 -0.10423547  1.17755886
V12  0.4288792  0.15714428 -0.33984146 -0.54906112  0.12779678
V13  1.1480411 -0.27566424 -0.22048739 -0.42627184 -0.81961526
V14  0.5589555 -0.21703576  0.14258545 -0.15795365 -0.75970931
V15 -0.7373179  0.17871945  0.28082621  0.02417624  0.56320175
V16 -0.5678002  0.22645483 -0.22764269 -0.30848470  1.44587167
V17  0.5374422  0.12733296 -0.76947123 -0.77881331  1.06559944
V18  0.8161937  0.27928536 -0.92884441 -0.76760921  0.37884527
V19 -0.2422589  0.78552095 -0.49938176  0.05142737 -0.39997985
V20 -0.8322092  0.65429492 -0.01286604  0.66403081 -0.64460916

```




**NOTE:** Our MCMC sampler uses _standardized data_, therefore the final parameter estimates are not directly comparable with the real parameter values used to generate the data. 

