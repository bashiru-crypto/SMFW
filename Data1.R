
##  Application using Dataset 1
## Log-likelihood function for SMFW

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

#### FWD Log-Likelihood Function 

FWD_LL <- function(x, alpha, beta, lambda, k) {
  
  # FWD PDF
  FWDPDF <- alpha * k * beta^alpha *
    lambda^(alpha * k) *
    x^(-1 - alpha * k) *
    exp(-(beta^alpha) * (lambda/x)^(alpha * k))
  
  # Negative log-likelihood
  LL <- -sum(log(FWDPDF))
  
  return(LL)
}

##### FWD CDF 

FWD_CDF <- function(x, para) {
  
  alpha  <- para[1]
  beta   <- para[2]
  lambda <- para[3]
  k      <- para[4]
  
 
  FWDCDF <- exp(-(beta^alpha) * (lambda/x)^(alpha * k))
  
  return(FWDCDF)
}

### Sine-Inverse Weibull Log-Likelihood Function 
SIW_LL <- function(x, alpha, theta) {
  
  # PDF components
  term1 <- (pi/2) * alpha * theta
  term2 <- x^(-theta - 1)
  term3 <- exp(-alpha * x^(-theta))
  term4 <- cos((pi/2) * exp(-alpha * x^(-theta)))
  
  # Sine-Inverse Weibull PDF
  SIWPDF <- term1 * term2 * term3 * term4
  
  # Negative log-likelihood
  LL <- -sum(log(SIWPDF))
  
  return(LL)
}


### Sine-Inverse Weibull CDF 

SIW_CDF <- function(x, para) {
  
  alpha <- para[1]
  theta <- para[2]
  
  # SIW CDF
  SIWCDF <- sin((pi/2) * exp(-alpha * x^(-theta)))
  
  return(SIWCDF)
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

length(y1)

x = y1[y1!=0]

# Data
library(moments)
summary(x)
kurtosis(x)
skewness(x)
#sd(x)
#library(qpcR)

#par(mar = c(bottom, left, top, right))
#windows(height=10,width=10)
par(mfrow = c(1,2))          

# Histogram
hist(x,prob = T,main="Empirical PDF")
lines(density(x),lwd=2,lty=1)


####################################################
# Optimization for SMFW
SMFWmle <- mle2(SMFW_LL,start=list(alpha=1.6,beta=1.7,lambda=0.4),method="BFGS",data=list(x = x), 
                control = list(maxit = 1000))
summary(SMFWmle)

a=coef(SMFWmle)
a[1]

AIC(SMFWmle)
BIC(SMFWmle)

########## SMFW
# Kolmogrov-Smirnov test
ks.test(unique(x),SMFW_CDF,coef(SMFWmle))

# Anderson-Darling test
ad.test(x,SMFW_CDF,coef(SMFWmle))

# Cramer-Von Mises
cvm.test(x,SMFW_CDF,coef(SMFWmle))


# Optimization for FWD
FWDmle <- mle2(FWD_LL,start=list(alpha=0.6,beta=1.7,lambda=0.4,k=1.5),method="BFGS",data=list(x = x), 
                control = list(maxit = 1000))
summary(FWDmle)

b=coef(FWDmle)
b[1]

AIC(FWDmle)
BIC(FWDmle)

########## FWD
# Kolmogrov-Smirnov test
ks.test(unique(x),FWD_CDF,coef(FWDmle))

# Anderson-Darling test
ad.test(x,FWD_CDF,coef(FWDmle))

# Cramer-Von Mises
cvm.test(x,FWD_CDF,coef(FWDmle))

# Optimization for SIW
SIWDmle <- mle2(SIW_LL,start=list(theta=0.4,alpha=1.2),method="BFGS",data=list(x = x), 
               control = list(maxit = 1000))
summary(SIWDmle)

c=coef(SIWDmle)
c[1]

AIC(SIWDmle)
BIC(SIWDmle)

########## SIW
# Kolmogrov-Smirnov test
ks.test(unique(x),SIW_CDF,coef(SIWDmle))

# Anderson-Darling test
ad.test(x,SIW_CDF,coef(SIWDmle))

# Cramer-Von Mises
cvm.test(x,SIW_CDF,coef(SIWDmle))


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


### Histogram for FWD
FWD_PDF <- function(x, para) {
  alpha  <- para[1]
  beta   <- para[2]
  lambda <- para[3]
  k      <- para[4]
  
  # FWD PDF
  FWDPDF <- alpha * k * beta^alpha *
    lambda^(alpha * k) *
    x^(-1 - alpha * k) *
    exp(-(beta^alpha) * (lambda/x)^(alpha * k))
  
  return(FWDPDF)
}

### Histogram for SIW
SIW_PDF <- function(x, para) {
  
  alpha <- para[1]
  theta <- para[2]
  
  # PDF components
  term1 <- (pi/2) * alpha * theta
  term2 <- x^(-theta - 1)
  term3 <- exp(-alpha * x^(-theta))
  term4 <- cos((pi/2) * exp(-alpha * x^(-theta)))
  
  # SIW PDF
  SIWPDF <- term1 * term2 * term3 * term4
  
  return(SIWPDF)
}

hist(x,probability =T ,main="Theoretical PDFs",lwd=2)
curve(SMFW_PDF(x,coef(SMFWmle)),lwd=2,lty=1,col="blue",add=TRUE)
curve(FWD_PDF(x,coef(FWDmle)),lwd=2,lty=5,col="red",add=TRUE)
curve(SIW_PDF(x,coef(SIWDmle)),lwd=2,lty=2,col="green",add=TRUE)
legend("topright",
       legend = c("SMFW", "FW", "SIW"),
       col    = c("blue", "red", "green"),
       lty    = c(1, 5, 2),
       lwd    = 2)


## PP plots for SMFW ##
x1=sort(x)
plot((1:length(x1)-0.5)/length(x1),SMFW_CDF(x1,coef(SMFWmle)),lwd=2, xlab="Observed probability",ylab="Expected probability",main="SMFW Distribution",ylim=c(0,1),xlim=c(0,1))
abline(0,1)

## PP plots for FWD ##
x1=sort(x)
plot((1:length(x1)-0.5)/length(x1),FWD_CDF(x1,coef(FWDmle)),lwd=2, xlab="Observed probability",ylab="Expected probability",main="FW Distribution",ylim=c(0,1),xlim=c(0,1))
abline(0,1)

## PP plots for SIW ##
x1=sort(x)
plot((1:length(x1)-0.5)/length(x1),SIW_CDF(x1,coef(SIWDmle)),lwd=2, xlab="Observed probability",ylab="Expected probability",main="SIW Distribution",ylim=c(0,1),xlim=c(0,1))
abline(0,1)

# CDF plots
plot(x1,(1:length(x1))/length(x1),type='s',xlab="x",ylab="CDF",  main = "Fitted CDFs",
     lwd = 2, col = "black")
lines(x1,SMFW_CDF(x1,coef(SMFWmle)),lty=1,col="blue",add=T,lwd=2)
lines(x1,FWD_CDF(x1,coef(FWDmle)),lty=5,col="red",add=T,lwd=2)
lines(x1,SIW_CDF(x1,coef(SIWDmle)),lty=2,col="green",add=T,lwd=2)
legend("bottomright",
       legend = c("Empirical", "SMFW", "FW", "SIW"),
       col    = c("black", "blue", "red", "green"),
       lty    = c(1, 1, 5, 2),
       lwd    = 2) 
 
