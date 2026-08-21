# Modified Frechet sine Webiull (MFSW) Distribution
  MFSW_pdf <- function(x, alpha, beta, lambda) {
  const <- (alpha * pi) / (2 * (1 - exp(-1)))
  term1 <- (1 - exp(-(beta/x)^2))^(lambda - 1)
  weibull_cdf <- 1 - exp(-(x/lambda)^beta)
  term2 <- cos((pi/2) * weibull_cdf)
  term3 <- (sin((pi/2) * weibull_cdf))^(alpha - 1)
  term4 <- exp(-(sin((pi/2) * weibull_cdf))^alpha)
  term5 <- (x/lambda)^(beta - 1)
  term6 <- exp(-(x/lambda)^beta)
  
  pdf <- const * term1 * term2 * term3 * term4 * term5 * term6
  return(pdf)
}

MFSW_haz <- function(x, alpha, beta, lambda) {
  term1 <- (1 - exp(-(beta/x)^2))^(lambda - 1)
  weibull_cdf <- 1 - exp(-(x/lambda)^beta)
  term2 <- cos((pi/2) * weibull_cdf)
  term3 <- (sin((pi/2) * weibull_cdf))^(alpha - 1)
  term4 <- exp(-(sin((pi/2) * weibull_cdf))^alpha)
  term5 <- (x/lambda)^(beta - 1)
  term6 <- exp(-(x/lambda)^beta)
  
  haz <- (alpha*pi)*term1*term2*term3*term4*term5*term6/(2*(term4 -exp(-1)))
  return(haz)
}


#windows(width = 50,height = 20)
par(mfrow=c(1,2))

# PDF
curve(MFSW_pdf(x,1.66,3.76,3.41),0,5, 
      lwd = 2, col = "black",
      xlab = "x", ylab = "f(x)", 
      main = "Probability Density Function",
      ylim = c(0, 0.6))
curve(MFSW_pdf(x,1.27,1.88,3.98),0,5, ylab = "f(x)",lwd=2,add=T,col="green")
curve(MFSW_pdf(x,0.44,1.49,1.18),0,5, ylab = "f(x)",lwd=2,add=T,col="red")
curve(MFSW_pdf(x,2.45,4.85,3.89),0,5, ylab = "f(x)",lwd=2,add=T,col="cyan")

legend("topright",
       inset = c(0.02, 0.02),
       bty = "n",
       xpd = TRUE,
       c(expression(paste(~alpha, " = 1.66," ~beta, "= 3.76," ~lambda, "= 3.41")),
         expression(paste(~alpha, " = 1.27," ~beta, "= 1.88," ~lambda, "= 3.98")),
         expression(paste(~alpha, " = 0.44," ~beta, "= 1.49," ~lambda, "= 1.18")),
         expression(paste(~alpha, " = 2.45," ~beta, "= 4.85," ~lambda, "= 3.89"))),
       col = c("black","green","red","cyan"),
       lwd = 1.5,
       cex = 0.8)


# Hazard
curve(MFSW_haz(x,0.2,0.1,1.3),0,10, 
      lwd = 2, col = "black",
      xlab = "x", ylab = "h(x)", 
      main = "Hazard Rate Function",
      ylim = c(0, 4.0))
curve(MFSW_haz(x,1.1,1.2,1.6),0,10, ylab = "h(x)",lwd=2,add=T,col="green")
curve(MFSW_haz(x,1.1,2.1,1.9),0,10, ylab = "h(x)",lwd=2,add=T,col="red")
curve(MFSW_haz(x,5.9,4.9,3.5),0,10, ylab = "h(x)",lwd=2,add=T,col="cyan")
legend("topright",
       inset = c(0.02, 0.02),
       bty = "n",
       xpd = TRUE,
       c(expression(paste(~alpha, " = 0.2," ~beta, "= 0.1," ~lambda, "= 1.3")),
         expression(paste(~alpha, " = 1.1," ~beta, "= 1.2," ~lambda, "= 1.6")),
         expression(paste(~alpha, " = 1.1," ~beta, "= 2.1," ~lambda, "= 1.9")),
         expression(paste(~alpha, " = 5.9," ~beta, "= 4.9," ~lambda, "= 3.5"))),
       col = c("black","green","red","cyan"),
       lwd = 1.5,
       cex = 0.8)

