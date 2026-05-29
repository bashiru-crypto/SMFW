
## Log-likelihood function

SMFW_LL <- function(x,alpha,beta,lambda){  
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

# SMFW CDF
SMFW_CDF <- function(x, para) {
  alpha <- para[1]
  beta <- para[2]
  lambda <- para[3]
  
  cdf = (exp(-(sin((pi/2) * (1 - exp(-(x/lambda)^beta))))^alpha) - 1) / (exp(-1) - 1)
  return(cdf)
}


#Log-Likelihood function for Sine Weibull
SW_LL <- function(x,k,lambda) {
  
  # PDF components
  term1 <- (pi/2) * (x/lambda)^(k-1)
  term2 <- exp(-(x/lambda)^k)
  term3 <- cos((pi/2) * (1 - exp(-(x/lambda)^k)))
  
  # Sine Weibull PDF
  SWPDF <- term1 * term2 * term3
  LL <- -sum(log(SWPDF))
  return(LL)
}

# SW CDF  
SW_CDF <- function(x, para) {
  k <- para[1]
  lambda <- para[2]
  
  SWCDF = sin((pi/2) * (1 - exp(-(x/lambda)^k)))
  return(SWCDF)
}

##################################  APPLICATION ######################################
library(goftest)
library(psych)
library(bbmle)
library(stats)
#library(numDeriv)
#library(pracma)
#library(qpcR) # for HQIC
#library(zipfR)
#library(dplyr)

# survival times of 30 patients from chronic granulocytic (CG) leukemia from the National cancer institute cited in (Bryson & Siddiqui, 1969)
y1 = c(0.019, 0.129, 0.159, 0.203, 0.485, 0.635, 0.747, 1.054, 0.868, 1.175,
      1.205, 1.218, 1.246, 1.117, 1.355, 1.361, 1.457, 1.563, 1.585, 1.591,
      1.780, 1.922, 1.958, 2.133, 2.412, 2.464, 2.546, 2.650, 2.949, 3.036)
#length(y12)

x = y1[y1!=0]

# Data
library(moments)
summary(x)
kurtosis(x)
skewness(x)

#library(qpcR)
windows(height=10,width=10)
par(mfrow=c(1,3))
# Histogram
hist(x,prob = T,main="Empirical PDF")
lines(density(x),lwd=2,lty=1)


####################################################
# Optimization for SMFW
SMFWmle <- mle2(SMFW_LL,start=list(alpha=0.5,beta=1.7,lambda=0.4),method="BFGS",data=list(x = x), 
                control = list(maxit = 1000))
summary(SMFWmle)

b=coef(SMFWmle)
b[1]

AIC(SMFWmle)
BIC(SMFWmle)

L1  <- -SMFWmle@min        
k1    <- length(coef(SMFWmle))
n    <- length(x)           

HQIC1 <- -2 * L1 + 2 * k1 * log(log(n))
HQIC1

## Optimization for SW
SWmle <- mle2(SW_LL,start=list(k=1.2,lambda=1.2),method="BFGS",data=list(x = x), 
              control = list(maxit = 10000))
summary(SWmle)

c=coef(SWmle)
c[1]


AIC(SWmle)
BIC(SWmle)
L2  <- -SWmle@min        
k2    <- length(coef(SWmle))
n    <- length(x)           
HQIC2 <- -2 * L2 + 2 * k2 * log(log(n))
HQIC2

########## SMFW
# Kolmogrov-Smirnov test
ks.test(unique(x),SMFW_CDF,coef(SMFWmle))

# Anderson-Darling test
ad.test(x,SMFW_CDF,coef(SMFWmle))

# Cramer-Von Mises
cvm.test(x,SMFW_CDF,coef(SMFWmle))

####### SW
# Kolmogrov-Smirnov test
ks.test(unique(x),SW_CDF,coef(SWmle))

# Anderson-Darling test
ad.test(x,SW_CDF,coef(SWmle))

# Cramer-Von Mises
cvm.test(x,SW_CDF,coef(SWmle))



###  Histogram for SMFW #############
SMFW_PDF <- function(x,para){  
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
  return(PDF)
}

## Histogram for Sine Weibull
SW_PDF <- function(x,para) {
  k      <- para[1]
  lambda <- para[2]
  
  # PDF 
  term1 <- (pi/2) * (x/lambda)^(k-1)
  term2 <- exp(-(x/lambda)^k)
  term3 <- cos((pi/2) * (1 - exp(-(x/lambda)^k)))
  
  # Sine Weibull PDF
  SWPDF <- term1 * term2 * term3
  return(SWPDF)
}

hist(x,probability =T ,main="Theoretical PDFs",lwd=2)
curve(SMFW_PDF(x,coef(SMFWmle)),lwd=2,lty=1,col="blue",add=TRUE)
curve(SW_PDF(x,coef(SWmle)),lwd=2,lty=2,col="red",add=TRUE)
legend("topright",
       legend = c("SMFW", "SW"),
       col    = c("blue", "red"),
       lty    = c(1, 2),
       lwd    = 2)


## PP plots for SMFW ##
x1=sort(x)
plot((1:length(x1)-0.5)/length(x1),SMFW_CDF(x1,coef(SMFWmle)),lwd=2, xlab="Observed probability",ylab="Expected probability",main="SMFW Distribution",ylim=c(0,1),xlim=c(0,1))
abline(0,1)

## PP plots for SW ##
x1=sort(x)
plot((1:length(x1)-0.5)/length(x1),SW_CDF(x1,coef(SWmle)),lwd=2, xlab="Observed probability",ylab="Expected probability",main="SW Distribution",ylim=c(0,1),xlim=c(0,1))
abline(0,1)


# CDF plots
plot(x1,(1:length(x1))/length(x1),type='s',xlab="x",ylab="CDF",  main = "Fitted CDFs",
     lwd = 2, col = "black")
lines(x1,SMFW_CDF(x1,coef(SMFWmle)),lty=1,col="blue",add=T,lwd=2)
lines(x1,SW_CDF(x1,coef(SWmle)),lty=1,col="red",add=T,lwd=2)
legend("bottomright",
       legend = c("Empirical", "SMFW", "SW"),
       col    = c("black", "blue", "red"),
       lty    = c(1, 1, 2),
       lwd    = 2)


#citation("bbmle")
#citation("moments")
#citation("stats")
#citation("psych")
#citation("goftest")





