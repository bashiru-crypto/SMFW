

W <- function(x, lambda, beta) {
  exp(-(x / lambda)^beta)
}
Sf <- function(x, lambda, beta) {
  sin((pi / 2) * (1 - W(x, lambda, beta)))
}
SMFW_CDF <- function(x, lambda,alpha, beta) {
  S <- Sf(x, lambda, beta)
  numerator <- exp(-(S^alpha)) - 1
  denominator <- exp(-1) - 1
  cdf=numerator / denominator
  return(cdf)
}


# Cumulative Density Function

#windows(width=20, height=10)

curve(SMFW_CDF(x, 2.5, 0.7, 2.0), from = 0, to  = 10, 
      lwd = 2, col = "black",
      xlab = "x", ylab = "F(x)", 
      main = "Cumulative Density Function",
      ylim = c(0, 1)) 

curve(SMFW_CDF(x, 1.2, 0.5, 1.2), 0, 10, add = TRUE, col = "green", lwd = 2)
curve(SMFW_CDF(x, 6.0, 1.3, 3.5), 0, 10, add = TRUE, col = "red", lwd = 2)
curve(SMFW_CDF(x, 4.5, 1.0, 2.8), 0, 10, add = TRUE, col = "cyan", lwd = 2)

legend("bottomright",
       inset = c(0.02, 0.02),
       bty = "n",
       xpd = TRUE,
       legend = c(expression(lambda==2.5~","~alpha==0.7~","~beta==2.0),
                  expression(lambda==1.2~","~alpha==0.5~","~beta==1.2),
                  expression(lambda==6.0~","~alpha==1.3~","~beta==3.5),
                  expression(lambda==4.5~","~alpha==1.0~","~beta==2.8)),
       col = c("black","green","red","cyan"),
       lwd = 1.5,
       cex = 0.8)




W <- function(x, lambda, beta) {
  exp(-(x / lambda)^beta)
}

Sf <- function(x, lambda, beta) {
  sin((pi / 2) * (1 - W(x, lambda, beta)))
}

SMFW_CDF <- function(x, lambda, alpha, beta) {
  S <- Sf(x, lambda, beta)
  numerator <- exp(-(S^alpha)) - 1
  denominator <- exp(-1) - 1
  return(numerator / denominator)
}

SMFW_Survival <- function(x, lambda, alpha, beta) {
  return(1 - SMFW_CDF(x, lambda, alpha, beta))
}

#windows(width=20, height=10)

#Survival curves plot
curve(SMFW_Survival(x, 2.5, 0.7, 2.0), 0, 10, 
      lwd = 2, col = "black",
      xlab = "x", ylab = "S(x)", 
      main = "Survivival Function",
      ylim = c(0, 1)) 


curve(SMFW_Survival(x, 1.2, 0.5, 1.2), 0, 10, add = TRUE, col = "green", lwd = 2)
curve(SMFW_Survival(x, 6.0, 1.3, 3.5), 0, 10, add = TRUE, col = "red", lwd = 2)
curve(SMFW_Survival(x, 4.5, 1.0, 2.8), 0, 10, add = TRUE, col = "cyan", lwd = 2)

legend("topright",
       inset = c(0.02, 0.02),
       bty = "n",
       xpd = TRUE,
       legend = c(expression(lambda==2.5~","~alpha==0.7~","~beta==2.0),
                  expression(lambda==1.2~","~alpha==0.5~","~beta==1.2),
                  expression(lambda==6.0~","~alpha==1.3~","~beta==3.5),
                  expression(lambda==4.5~","~alpha==1.0~","~beta==2.8)),
       col = c("black","green","red","cyan"),
       lwd = 1.5,
       cex = 0.8)








