# Welcome to the fabMix wiki!

## NOTE: the following instructions apply to version 2.0 of the package.

This page provides a basic usage overview of the `fabMix` package. Make sure that you have downloaded and installed  version 2 of the software (fabMix 2.0). Currently, the code is not optimized for output summaries, so please keep in mind that future versions will improve the practical implementation of the method. Until then, the following example corresponds to a typical implementation of our code. We will use the following example:
1. Simulate a synthetic dataset from a Mixture of Factor Analyzers (MFA) with K = 5 components and q = 2 factors. 
2. Run our method to estimate overfitting Bayesian MFA models with K = 20 components, with number of factors ranging in the set q = 1, 2, 3. Both variance parameterizations will be used, that is, same error variance per component and different error variance per component. 
3. Choose the optimal number of factors and model parameterization according to the Bayesian Information Criterion (BIC). 
4. Perform inference on the selected model by:

    a. Estimating the number of ``alive'' clusters.

    b. Estimating the most probable cluster assignments after dealing with label switching, using the ECR algorithm.

    c. Look at the estimated marginal mean and covariance matrix per cluster and compare against the true values.
    
    d. Calculate the estimated regularized score of each variable to the factors.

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
		        outputFolder = outputFolder, q = q, compute_regularized_expression = TRUE, Km = Kmax)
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
Next, let's read the estimated cluster assignments for this model, after reordering the MCMC output according to ECR algorithm:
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
We conclude that our overfitting MFA model infers that the most probable number of **alive clusters** is equal to 5, which are labelled as 3, 7, 9, 11, 18. As shown in the previous R output, the resulting cluster assignments are identical to the true ones (up to a permutation of labels). 

Next let's see the ergodic means of the estimated means, conditionally on the model with 5 alive clusters. 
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

**NOTE:** Our MCMC sampler uses _standardized data_, therefore the final parameter estimates are not directly comparable with the real parameter values used to generate the data. However, we can apply the reverse transformation to the means, that is:
```R
> cMeans <- colMeans(syntheticDataset$data)
> sdevs <- sqrt(apply(syntheticDataset$data, 2, var))
> apply(t(mu[as.numeric(names(table(zFABMIX))),]), 2, function(y){cMeans + sdevs*y})
             3           7          9           11         18
V1  -39.618657   2.7483279  12.636812  -6.75846326 -32.561250
V2   -9.531933  16.2281827  13.846334   0.09532196 -13.589387
V3   35.393651  21.6794844  11.666050   5.21114713  23.387759
V4   27.303053  14.2627813   9.605434   9.31473140  47.285239
V5  -21.721526  -1.0715715   9.614003  13.66187132  35.565125
V6  -37.685351 -14.8049117   7.368683  13.48913500  -3.190609
V7    3.817032 -18.0639533   3.890987  12.24019997 -31.479836
V8   39.737455  -7.4652264   1.428536   9.80150448 -24.283119
V9   16.869839   9.0051739  -2.111280   1.80127839  10.248801
V10 -31.334071  21.0924939  -5.388955  -3.90440384  43.537871
V11 -29.587339  20.6996357   1.257552   0.06474157  40.672774
V12  17.050328  10.5021328  -1.474094  -6.51581246   9.794925
V13  40.327417  -6.3175508  -4.509788 -11.25191938 -24.139060
V14   4.161414 -15.2220479  -6.239080 -13.74623761 -28.777475
V15 -36.563178 -12.9301227 -10.295847 -16.91721806  -3.010776
V16 -22.696641  -0.3977266 -13.146631 -15.41629159  33.837715
V17  28.966576  15.8791021 -12.739863 -13.03798949  45.821219
V18  36.551768  21.0779424 -13.740642  -9.09380564  23.947282
V19  -9.084488  17.6841543 -15.781281  -1.43539539 -13.192347
V20 -39.130766   3.5697968 -15.594730   3.84946507 -33.741862
```
Recall that labels have changed, so we have to apply the suitable permutation to make comparison against the true values. The true cluster labels should be permuted according to (4,5,1,2,3). Thus, the following code plots the observed data per cluster, with the true and estimated cluster means plus/minus 2 estimated standard deviations from the mean (that is, the 95% Highest Density Interval) of each variable, as well as the correlation matrix per variable (using the `corrplot` package):
```R
library('corrplot')
myPerm <- c(4,5,1,2,3)
png(file = "example.png", width = 800, height = 1600, pointsize = 15, bg = "transparent")
par(mfrow = c(5,2), mar = c(3,3,4,1))
mat <- matrix(c(1:10), byrow = TRUE, ncol = 2)
layout(mat, widths = rep(c(2, 1), 5), heights = rep(1, 10))
for(k in 1:5){
	# read the estimated covariance matrix:
	s <- read.table(paste0("fabMix_sameSigma_q_2/estimated_cov_cluster_",k,".txt"))
	# apply the suitable transformation:
	sNew <- array(data = NA, dim = c(p,p))
	for(i in 1:p){
		for(j in 1:p){
			sNew[i,j] <- sdevs[i]*sdevs[j]*s[i,j]
		}
	}
	# find which observations are truly assigned to cluster k:
	ind <- which(syntheticDataset$class == myPerm[k])
	# plot them:
	matplot(t(syntheticDataset$data[ind,]), col = "gray", type = "l", lty = 1, main = paste0("cluster ", k), xlab = "", ylab = "")
	# draw the estimated means, after applying the reverse transformation:
	points(apply(t(mu[as.numeric(names(table(zFABMIX))),]), 2, function(y){cMeans + sdevs*y})[,k], type = "l", col = "blue")
	# plot the real mean values:
	points(syntheticDataset$means[myPerm[k],], type = "l", col = 2)
	# plot 95% lines based on the estimated covariance matrix:
	points(apply(t(mu[as.numeric(names(table(zFABMIX))),]), 2, function(y){cMeans + sdevs*y})[,k] + 2*sqrt(diag(sNew)), type = "l", col = "blue", lty = 2)
	points(apply(t(mu[as.numeric(names(table(zFABMIX))),]), 2, function(y){cMeans + sdevs*y})[,k] - 2*sqrt(diag(sNew)), type = "l", col = "blue", lty = 2)
	legend("bottomleft", col = c("blue","blue", 2, "gray"), c("estimated mean", "95% HDI", "true mean", "observed data"), lty = c(1,2,1,1))
	# plot the correlation matrix, after converting covariance --> correlation
	corrplot(cov2cor(sNew),method = "ellipse")
}
dev.off()
```
which produces the following figure:

![means +/- 2 s.d. per cluster](https://github.com/mqbssppe/overfittingFABMix/blob/master/oldSources/example.png)

Finally, let's look at the estimated (regularized) score of variables to factors. This is why we have enabled the option `compute_regularized_expression = TRUE` to the `dealWithLabelSwitching` command above (for the case of the `right` parameterization only).

```R
# first read the estimated regularized expression according to the selected model
q <- 2
outputFolder <- paste0("fabMix_sameSigma_q_",q)
rr1 <- read.table("fabMix_sameSigma_q_2/estimated_regularized_expression_per_cluster_1.txt")
rr2 <- read.table("fabMix_sameSigma_q_2/estimated_regularized_expression_per_cluster_2.txt")
png(file = "example_scores.png", width = 800, height = 400, pointsize = 15, bg = "transparent")
plot(range(rr1), range(rr2), type = "n", xlab = "factor 1", ylab = "factor 2", main = "regularized score of each variable to the factor space")
for(k in 1:5){
	abline(h = 0, lty = 2, col = "gray")
	abline(v = 0, lty = 2, col = "gray")
	text(as.numeric(rr1[k,]),as.numeric(rr2[k,]), labels = 1:p, col = k)
	legend("bottomright", paste0("cluster label ", names(table(zFABMIX))), col = 1:5, pch = 16)
}
dev.off()
```
resulting to the following figure:
![means +/- 2 s.d. per cluster](https://github.com/mqbssppe/overfittingFABMix/blob/master/oldSources/example_scores.png)

### Warning

A larger number of warm-up iterations `warm_up` and total number of MCMC cycles `mCycles` may be required in general. 
