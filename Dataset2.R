

## Application using Dataset 2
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

#Remission times of 128 bladder cancer patients, see Lee and Wang (2003)
y2<-c(0.08, 2.09, 3.48, 4.87, 6.94, 8.66, 13.11, 23.63, 0.20, 2.23, 3.52, 4.98, 6.97, 9.02, 13.29, 0.40,
     2.26, 3.57, 5.06, 7.09, 9.22, 13.80, 25.74, 0.50, 2.46, 3.64, 5.09, 7.26, 9.47, 14.24, 25.82, 0.51,
     2.54, 3.70, 5.17, 7.28, 9.74, 14.76, 26.31, 0.81, 2.62, 3.82, 5.32, 7.32, 10.06, 14.77, 32.15, 2.64,
     3.88, 5.32, 7.39, 10.34, 14.83, 34.26, 0.90, 2.69, 4.18, 5.34, 7.59, 10.66, 15.96, 36.66, 1.05, 2.69,
     4.23, 5.41, 7.62, 10.75, 16.62, 43.01, 1.19, 2.75, 4.26, 5.41, 7.63, 17.12, 46.12, 1.26, 2.83, 4.33,
     5.49, 7.66, 11.25, 17.14, 79.05, 1.35, 2.87, 5.62, 7.87, 11.64, 17.36, 1.40, 3.02, 4.34, 5.71, 7.93,
     1.46, 18.10, 11.79, 4.40, 5.85, 8.26, 11.98, 19.13, 1.76, 3.25, 4.50, 6.25, 8.37, 12.02, 2.02, 13.31,
     4.51, 6.54, 8.53, 12.03, 20.28, 2.02, 3.36, 12.07, 6.76, 21.73, 2.07, 3.36, 6.93, 8.65, 12.63, 22.69)

length(y2)
x = y2[y2!=0]

# Data
library(moments)
summary(x)
kurtosis(x)
skewness(x)
#sd(x)
#library(qpcR)
#windows(height=10,width=10)
par(mfrow = c(1,2))
# Histogram
hist(x,prob = T,main="Empirical PDF")
lines(density(x),lwd=2,lty=1)


####################################################
# Optimization for SMFW
SMFWmle <- mle2(SMFW_LL,start=list(alpha=1.6,beta=1.7,lambda=6.4),method="BFGS",data=list(x = x), 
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
            exp(-(Gx)^alpha))/(1-exp(-1))
    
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

