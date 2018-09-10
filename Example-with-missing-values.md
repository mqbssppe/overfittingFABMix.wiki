## ## NOTE: the following instructions apply to version 2.0 of the package.


The fabMix package also addresses the case where some observations may be missing. This is actually work in progress, but the following code illustrates the workflow in such a case. The main difference with the basic usage is that now the user should call the `fabMix_missing_values` function (instead of the `fabMix` function). Let's see an example using synthetic data with p = 15 variables, q = 2 factors with K = 5 clusters. 

The number of the overfitted mixture components will be equal to `K_max = 20`. We will apply the algorithm for a range of factors `qRange = 1:3` considering both parameterizations for the variance of errors: `sameSigma = FALSE` and `sameSigma = TRUE`. Then, the best model will be selected according to BIC. 

```R
dir.create("missingValues_scenario")
setwd("missingValues_scenario")

library('fabMix')
library('pgmm')   #not really needed here
library('mclust') #not really needed here

# Simulation set-up:

n = 150               # sample size
p = 15                # number of variables
q = 2                 # number of factors
K = 5                # number of clusters


#	simulate data as described in the Appendix A.2 for scenario 1 (default setting)
sINV_diag = 1/((1:p))	 				# diagonal of inverse variance of errors
set.seed(10)
syntheticDataset <- simData(K.true = K, n = n, q = q, p = p, sINV_values = sINV_diag)
qRange <- 1:3	# range of values for the number of factors

# introduce missing values
# each value is missing with probability missing_prob
missing_prob = 0.05
for(i in 1:n){
	for(j in 1:p){
		if(runif(1) < missing_prob){
			syntheticDataset$data[i,j] <- NA
		}
	}
}

# Now let's run fabMix

Kmax <- 20		# number of components for the overfitted mixture model
nChains <- 8		# number of parallel heated chains
dN <- 2         	# parameter the controls difference between successive chains
dirPriorAlphas <- c(1, 1 + dN * (2:nChains - 1))/Kmax	# Dirichlet prior parameter per chain


for(q in qRange){
	set.seed(1)
		outputFolder <- paste0("sameSigma_q_",q)
		fabMix_missing_values(sameSigma = TRUE, dirPriorAlphas = dirPriorAlphas, rawData = syntheticDataset$data, outDir = outputFolder,
		        Kmax = Kmax, mCycles = 1600, burnCycles = 100, q = q,
		        g = 0.5, h = 0.5, alpha_sigma = 0.5, beta_sigma = 0.5, 
		        warm_up = 4000, progressGraphs = TRUE) 
		xEst <- read.table(paste0(outputFolder,"/xMeanEstimate.txt"), header=TRUE)
		getStuffForDIC(sameSigma = TRUE, x_data = xEst, outputFolder = outputFolder, q = q, Km = Kmax)
		dealWithLabelSwitching(sameSigma = TRUE, x_data = xEst, 
		        outputFolder = outputFolder, q = q, compute_regularized_expression = FALSE, Km = Kmax)
	set.seed(1)
		outputFolder <- paste0("diffSigma_q_",q)
		fabMix_missing_values(sameSigma = FALSE, dirPriorAlphas = dirPriorAlphas, rawData = syntheticDataset$data, outDir = outputFolder,
		        Kmax = Kmax, mCycles = 1600, burnCycles = 100, q = q,
		        g = 0.5, h = 0.5, alpha_sigma = 0.5, beta_sigma = 0.5, 
		        warm_up = 1000, progressGraphs = TRUE) 
		xEst <- read.table(paste0(outputFolder,"/xMeanEstimate.txt"), header=TRUE)
		getStuffForDIC(sameSigma = FALSE, x_data = xEst, outputFolder = outputFolder, q = q, Km = Kmax)
		dealWithLabelSwitching(sameSigma = FALSE, x_data = xEst, 
		        outputFolder = outputFolder, q = q, compute_regularized_expression = FALSE, Km = Kmax)
}



```



```R
# read bic values:
bic <- array(data = NA, dim = c(length(qRange),2))
colnames(bic) <- c("sameSigma", "diffSigma")
for(q in qRange){
        outputFolder1 <- paste0("sameSigma_q_", q)
        outputFolder2 <- paste0("diffSigma_q_", q)
        bic[q,] <-  c(read.table(paste0(outputFolder1,"/informationCriteria_map_model.txt"))[4,], read.table(paste0(outputFolder2,"/informationCriteria_map_model.txt"))[4,])
}

bestModel <- apply(bic,2,function(y){order(y,decreasing = F)[1]})[order(apply(bic,2,min), decreasing=F)[1]]
# selected parameterization and number of factors (it corresponds to q=2 factors with same variance of errors per cluster):
print(bestModel)
# plot bic values:
matplot(bic, type = "b", xlab = "Number of factors", col = c(2,4), lty = 1)
legend("bottomleft", c("1: Sigma_k = Sigma model", "2: Sigma_k model"), lty = 1, col = c(2,4))

# read single best clustering for this model:
model_parameterization <- names(bestModel)
nFactors <- as.numeric(bestModel)
cat(paste0("Selected parameterization: ", model_parameterization, ", selected number of factors: ", nFactors), "\n")
zFABMIX <- as.numeric(read.table(paste0(model_parameterization,"_q_",nFactors,"/singleBestClusterings.txt"), header=TRUE)[1,])
# compare with ground truth
table(syntheticDataset$class, zFABMIX)
```


### Warning

A larger number of warm-up iterations `warm_up` and total number of MCMC cycles `mCycles` may be required in general. 
