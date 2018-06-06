The fabMix package also addresses the case where some observations may be missing. This is actually work in progress, but the following code illustrates the workflow in such a case. The main difference with the basic usage is that now the user should call the `fabMix_missing_values` function (instead of the `fabMix` function). Let's see an example using synthetic data with p = 15 variables, q = 2 factors with K = 5 clusters. 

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