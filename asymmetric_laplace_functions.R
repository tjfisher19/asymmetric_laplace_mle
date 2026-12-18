########################################################
##
##   File: asymmetric_laplace_functions.R
## Author: Thomas Fisher
##   Date: 2026-11-14 
##
## Various functions for the Asymmetric Laplace,
##   including standard distribution functions and 
##   functions to calculate the MLE
## All of these functions
##   use the location, scale and percentile parameterization



##############################################################
## A collection of functions for the asymmetric laplace
##   include a function to calculate the density (pdf)
##   the distribution function (CDF) and 
##   to generate random variates.  
## Some minor error checking is performed (if invalid
##   values of the parameters are provided, NA are produced)

dalaplace <- function(x, loc=0, scale=1, perc=0.5, log=FALSE) {
  if( (perc<=0 | perc>=1 | scale<=0) ) return(NA);
  
  if(log==TRUE) {
    log(perc) + log(1-perc) - log(scale) +
      (x<=loc)*(-(perc-1)/scale*(x-loc) ) +
      (x>loc)*(-perc/scale*(x-loc) ) 
  } else {
  ( (perc*(1-perc))/scale * ( 
    (x<=loc)*exp(-(perc-1)/scale*(x-loc) ) + 
      (x>loc)*exp(-perc/scale*(x-loc) ) ) )
  }
}

palaplace <- function(x, loc=0, scale=1, perc=0.5) {
  ((perc>0 & perc<1) & scale>0) * 
    ( perc*exp( (1-perc)/scale*(x - loc) )*(x<=loc) + (1 - (1-perc)*exp( (-perc/scale)*(x - loc) ) )*(x>loc) ) +
    (perc<=0 | perc>=1 | scale<=0)*NA
}

ralaplace <- function(n, loc=0, scale=1, perc=0.5) {
  ((perc>0 & perc<1) & scale>0) * 
    (rexp(n, rate=( perc / scale ) )  -  rexp(n, rate=( (1-perc) / scale) ) + loc) +
    (perc<=0 | perc>=1 | scale<=0)*0
}

profile_lik_loc <- function(x, loc=0) {
  a <- mean( (loc-x)*(loc>x) )
  b <- mean( (x-loc)*(x>loc) )
  c <- sqrt(a) + sqrt(b)
  -length(x)*(1 + 2*log(c) )
}


#####################################################
## Version of the AL MLE code for a single sample
##   of data x. 
## This code is slightly modified from the 
##   algorithm provided by Wright (2024) to
##   compute MLE estimates for the scale and 
##   percentile estimate (typically called tau)

al_mle <- function(x) {
  x.sorted <- sort( as.vector(x) , na.last=NA )
  n <- length(x.sorted)
  u <- sqrt( (1:n)*x.sorted - cumsum(x.sorted) )
  v <- sqrt( -(n:1)*x.sorted + cumsum(x.sorted[n:1])[n:1] )
  w <- u+v
  k.origin <- which.min(w)
  
  ## If MLE DNE, use the next best option...
  ##    Recall, by proof k!=2 or k!=(n-1)
  w[1] <- w[2] <- w[n-1] <- w[n] <- Inf
  k <- ifelse(k.origin==n | k.origin==1, which.min(w), k.origin )
  
  ## Parameter calculation
  loc <- x.sorted[k]
  tau <- u[k]/(u[k] + v[k])
  scale <- u[k]*v[k]/n
  
  return( c(
    mle_exist = (k.origin<n) & (k.origin>1),
    location=loc, scale=scale, tau=tau,
    k.origin = k.origin,
    k = k)
  )
}

##########################################
## Version of the AL MLE that works 
##   for matrices
## Accepts an n-by-N matrix with 
##   N samples/replicates of size n 
##   and returns an N-by-5 matrix
##   parameter estimates for the 
##   asymmetric Laplace distribution.

matrix_al_estimators <- function(X) {
  # (Needs the matrixStats package.)
  
  n <- nrow(X)
  N <- ncol(X)
  x.sorted <- matrix(X[order(rep(1:N,each=n),X)], nrow=n, ncol=N)
  u <- sqrt( (1:n)*x.sorted - matrixStats::colCumsums(x.sorted))
  v <- sqrt(-(n:1)*x.sorted + matrixStats::colCumsums(x.sorted[n:1,])[n:1,])
  w <- u+v
  
  w.alt <- w
  w.alt[1:2,] <- Inf
  w.alt[(n-1):n,] <- Inf
  k <- max.col(-t(w), ties.method='first')
  k.alt <- max.col(-t(w.alt), ties.method='first')
  mle_exist <- (k<n) & (k>1)
  k.origin <- k
  k <- ifelse(k==n | k==1, k.alt, k )
  k.ind <- k + n*(0:(N-1))
  
  loc <- x.sorted[k.ind]
  scale <- u[k.ind]*v[k.ind]/n
  tau <- u[k.ind]/ (u[k.ind] + v[k.ind])

  
  cbind(mle_exist,
        location=loc, scale=scale, tau=tau,
        k.origin = k.origin,
        k = k)
}

