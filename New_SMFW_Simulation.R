## Monte Carlo Simulation Study 

#_____________ Quantile function _____________#
Quant <- function(p, alpha, beta, lambda) {
  
  lambda * (
    -log(
      1 - (2/pi) * asin(
        (-log(1 + p * (exp(-1) - 1)))^(1/alpha)
      )
    )
  )^(1/beta)
  
}

Quant(0,2.1,0.1,0.2)

q <-runif(5,min=0,max=1) # Generate n random numbers from U(0,1)

Quant(q,alpha=1.3,beta=1.2,lambda=1.2) 


###########  Score Functions ###########################
#___________ Negative log-Likelihood Function ___________#

SMFW_LL <- function(para){  
  alpha <- para[1]
  beta <- para[2]
  lambda <- para[3]
  
  # Sine Weibull
  Gx <- sin((pi/2)*(1-exp(-(x/lambda)^beta)))
  gx <- (pi/2)*(beta/lambda)*(x/lambda)^(beta-1)*
    exp(-(x/lambda)^beta)*
    cos((pi/2)*(1-exp(-(x/lambda)^beta)))
  
  
  # SMFW PDF
  PDF <- (alpha*gx*(Gx)^(alpha-1)*
            exp(-(Gx)^alpha))/
    (1-exp(-1))
  LL <- -sum(log(PDF))
  return(LL)
}


##___ Algorithm for Monte Carlo Simulation Study ____##

library(numDeriv)
library(Matrix)
library(bbmle)

## The simulation is done for two sets of parameter values

# Parameter set 1
#alpha = 0.3
#beta = 1.8
#lambda = 2.7

# Parameter set 2
#alpha = 3.3
#beta = 1.6
#lambda = 6.9

# Parameter set 3
#alpha = 2.2
#beta = 1.2
#lambda = 4.5

# Parameter set 4
alpha = 4.8
beta = 3.4
lambda = 1.2

set.seed(200)
###-----------------------------------##
para = c(alpha,beta,lambda)
nest = 1 # Number of estimation methods
nmea = 3 # Number of measures to estimate

samp=c(25,75,150,350,700)

np = length(para) # Number of parameters
results <- matrix(0, nrow=nmea*np*length(samp),ncol = nest) # A matrix to hold the final results ie. AV, AbsB RMSE and MRE

for(j in 1:length(samp)){
  print(j)
  flush.console()
  
  n=samp[j]
  N = 5000 # Each sample size will be repeated N times
  
  # These are to hold the parameter estimates for the N simulations of a sample size  
  mle_alpha <- c(rep(0,N))
  mle_beta <- c(rep(0,N))
  mle_lambda <- c(rep(0,N))
  
  tem1=1
  
  for(i in 1:N){
    repeat{
      # Generate random sample from the MBIFW distribution
      p <-runif(n,min=0,max=1) # Generate n random numbers from U(0,1)
      x <- Quant(p,alpha,beta,lambda) # Using the qunatile function defined earlier, sample is generated
      
      # Parameter estimates
      mle.result <-nlminb(para,SMFW_LL) #MLE
      
      tem1 <- mle.result$convergence
      
      if(tem1==0){
        break}
    } # end repeat
    
    tem1=1
    
    # The parameter estimates are extracted
    mle_alpha[i] <- mle.result$par[1]
    mle_beta[i] <- mle.result$par[2]
    mle_lambda[i] <- mle.result$par[3]
    
  }
  
  # After simulating a particular sample size N times and the parameter estimates for each sample estimated,
  #  the following are computed.
  
  ###########  Average estimate
  #Alpha
  results[j,1]<-sum(mle_alpha)/N
  
  #beta
  results[j+length(samp),1] <-sum(mle_beta)/N
  
  #lambda
  results[j+(2*length(samp)),1]<-sum(mle_lambda)/N
  
  ###########  Absolute Bias
  #Alpha
  results[j+(3*length(samp)),1]<-sum(abs(mle_alpha-alpha))/N
  
  #beta
  results[j+(4*length(samp)),1] <-sum(abs(mle_beta-beta))/N
  
  #lambda
  results[j+(5*length(samp)),1]<-sum(abs(mle_lambda-lambda))/N
  
  ###########  RMSE
  #Alpha
  results[j+(6*length(samp)),1]<-sqrt(sum((alpha-mle_alpha)^2)/N)
  
  #beta
  results[j+(7*length(samp)),1] <-sqrt(sum((beta-mle_beta)^2)/N)
  
  #lambda
  results[j+(8*length(samp)),1]<-sqrt(sum((lambda-mle_lambda)^2)/N)
}
results


# r1

# Adding the various sample sizes
results1 = cbind(rep(rep(samp,length(para)),nmea),results)

# Adding the various measures as row headings
m1 <- rep("AE",(np*length(samp)))
m2 <- rep("AbsB",(np*length(samp)))
m3 <- rep("RMSE",(np*length(samp)))
row.names(results1) <- c(m1,m2,m3)

# Adding the estimation methods as column headings
colnames(results1) <- c("n","MLE")

# Creating a vector for the various parameter values
rn=c(rep("alpha",length(samp)),rep("beta",length(samp)),rep("lambda",length(samp)))
Param = rep(rn,nmea) # Parameter names

results2 <- data.frame(Param,results1)
results2


#library(writexl)
#write_xlsx(results2, "SMFW_Sim2.xlsx")

