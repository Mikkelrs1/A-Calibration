# Implementation of A-Calibration based on the paper
#       titled: A-calibration: assessment of prediction models for survival data under censoring
#          DOI: https://doi.org/10.1186/s12874-025-02671-6
#  Authored by: Mikkel Runason Simonsen and Rasmus Plenge Waagepetersen

#' @param data dataframe with two coloumns/variables, PIT_residual and status
#'             where PIT_residual is the estimated OS from a predictive model in
#'             the OS time of the case, and status is the 0/1 event indicator of the case
#' @param nintervals Number of intervals to use for Akritas' pearsons-type goodness-of-fit test.
#' @param pval Logical to indicate whether the p-value or the test statistic should be returned.
#' @return Either a p-value or test-statistic measuring the goodness of fit of the predictive model
#'         used to generate the PIT residuals for the data.
#' @examples
library(survival)
library(tidyverse)
train_sample <- sample(1:nrow(rotterdam),replace = F, size = nrow(rotterdam)/2)
train <- rotterdam[train_sample,]
test <- rotterdam[-train_sample,]
fit <- survreg(Surv(dtime,death) ~ age, data = train)
pred <- predict(fit, newdata = test, type = "link" )
PIT_residuals <- surv_hat <- 1 - pweibull(test$dtime, 
                                          shape=1/fit$scale,
                                          scale=exp(pred))
get_Acalibration(data= data.frame(PIT_residuals = PIT_residuals, status = test$death))
#Not a good fit

fit <- survreg(Surv(dtime,death) ~ age + size  + nodes + hormon , data = train)
pred <- predict(fit, newdata = test, type = "link" )
PIT_residuals <- surv_hat <- 1 - pweibull(test$dtime, 
                                          shape=1/fit$scale,
                                          scale=exp(pred))
get_Acalibration(data= data.frame(PIT_residuals = PIT_residuals, status = test$death))
#A better fit



get_Acalibration <- function(data, nintervals = 10, pval = T) {
  data$PIT_residual <- 1 - data$PIT_residual
  H <- ecdf(data$PIT_residual)
  
  #Determine when H Plataues
  a <-  quantile(H, probs = 1) %>% as.numeric
  a <- pmin(0.999, a)
  intervalsize <- a/nintervals
  
  N <- sapply(
    1:nintervals,
    FUN = function(i) {
      data %>% filter(status == 1,
                      PIT_residual >= (i - 1) * intervalsize,
                      PIT_residual < i * intervalsize) %>%
        nrow
    }  )
  
  #Calculate expected number of observations in each interval
  
  p <- rep(NA, nintervals)
  
  for (i in (1:nintervals)) { 
      p[i] <-  integrate(
        f = function(x) {
          (1 - H(x)) / (1 - x)
        } ,
        lower = (i-1)*intervalsize,
        upper = i*intervalsize,
        subdivisions = 1000,
        rel.tol = 2*.Machine$double.eps^0.25
      )$value
    }
    
  E <- nrow(data) * p
  # Calculate test statistic and p value
  test_statistic <- sum((((N - E) ^ 2) / E))
  
  if(pval){
    pval <- 1 - pchisq(q = test_statistic, df = nintervals)
    return(pval)
  } else{
    return(test_statistic)
  }

}
