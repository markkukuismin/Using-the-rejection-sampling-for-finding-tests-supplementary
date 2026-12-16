# Test that do samples come from multivariate
# normal dist.

library(mvnormalTest)
library(mvtnorm)
library(mnormt)
library(Rlab)
library(gTests)
library(expm)
library(MASS)
#library(normwhn.test)
library(MVN)

# Parallel computing
library(future)
library(future.apply)

source("functions/chen_xia_2021/funcs.r")
source("functions/chen_xia_2021/funcs2.r")

ar_dist = function(x, h = "silverman"){
  
  f0 = mvtnorm::dmvnorm(x)
  
  n = nrow(x)
  
  fhat = Rfast2::kernel(x, h = h)
  
  rhos = f0/fhat
  
  rhos[is.na(rhos)] = 0
  
  rhos[rhos > 1] = 1
  
  rho = mean(rhos)
  
  return(list(rho = rho, rhos = rhos))
  
}

ar_dist_lw = function(x, h = "silverman"){
  
  mu = colMeans(x)
  
  s = nlshrink::linshrink_cov(x)
  
  f0 = mvtnorm::dmvnorm(x, mean = mu, sigma = s)
  
  n = nrow(x)
  
  fhat = Rfast2::kernel(x, h = h)
  
  rhos = f0/fhat
  
  rhos[is.na(rhos)] = 0
  
  rhos[rhos > 1] = 1
  
  rho = mean(rhos)
  
  return(list(rho = rho, rhos = rhos))
  
}

ar_stat_univariate = function(x){
  
  n = length(x)
  
  z = as.numeric(scale(x))
  
  h = 1.06*n^(-1/5)
  
  f0 = dnorm(z)
  
  D = outer(z, z, "-")
  
  fhat = rowMeans(dnorm(D/h))/h
  
  rhos = pmin(1, f0/fhat)
  
  mean(rhos)
  
}

ar_stat_pc = function(x){
  
  x = scale(x, center = TRUE, scale = FALSE)
  
  pc1 = svd(x, nu = 1, nv = 0)$u[,1]
  
  rho = ar_stat_univariate(pc1)
  
  rho
  
}

set.seed(1)

N = c(30, 40, 50)
# Power when alternative is multivariate t, logis and normal 

alt_dist = "normmix_05" # mvt, norm, normmix_05, normmix_01, mvlogis, mvst, mvburr, mvunif

p = 100 # 50, 100

prob05 = 0.5
prob01 = 0.1

# Positive shape parameters
alpha = rep(5, p) 

df = 2

# Method of Chen & Xia, 2021

BB = 50  #repeat times for Step 2 in Algo 1
L = 1  #estimate p-values L times

M = 1000

#ar_stat = hw_stat = rep(0, M)

#NEW_pvalue = matrix(0, M, 2)

I = diag(1, p)
mu = rep(0, p)

# Initialize parallel workers
plan(multisession, workers = 3)

for(n in N){
  
  rhos = rhos_null = matrix(0, n, M)
  
  # Under alternative (parallel)
  
  res = future_lapply(1:M, function(j){
    
    if(alt_dist == "normmix_05"){
      
      x1 = mvtnorm::rmvnorm(n, 
                            mean = rep(0, p),
                            sigma = I)
      
      x2 = mvtnorm::rmvnorm(n,
                            mean = rep(3, p),
                            sigma = I)
      
      ind = rbinom(n, 1, prob = prob05)
      x = ind*x1 + (1 - ind)*x2
      
    }
    
    if(alt_dist == "normmix_01"){
      
      x1 = mvtnorm::rmvnorm(n, 
                            mean = rep(0, p),
                            sigma = I)
      
      x2 = mvtnorm::rmvnorm(n,
                            mean = rep(3, p),
                            sigma = I)
      
      ind = rbinom(n, 1, prob = prob01)
      x = ind*x1 + (1 - ind)*x2
      
    }
    
    if(alt_dist == "mvlogis"){
      
      x = NonNorMvtDist::rmvlogis(n,
                                  parm1 = rep(0, p),
                                  parm2 = rep(1, p))
      
    }
    
    if(alt_dist == "norm"){ # H_0 true case
      
      x = MASS::mvrnorm(n, mu = mu, Sigma = I)
      
    }
    
    if(alt_dist == "mvt"){
      
      x = mvtnorm::rmvt(n = n, 
                        delta = mu, 
                        sigma = I, 
                        df = df)
      
    }
    
    if(alt_dist == "mvburr"){
      
      x = NonNorMvtDist::rmvburr(n = n, 
                                 parm1 = 1,
                                 parm2 = rep(1, p),
                                 parm3 = rep(1, p))
      
    }
    
    if(alt_dist == "mvunif"){
      
      x = NonNorMvtDist::rmvunif(n, parm = 1, dim = p)
      
    }
    
    if(alt_dist == "mvst"){
      
      x = sn::rmst(n = n, 
                   xi = rep(0, p), 
                   Omega = diag(1, p), 
                   alpha = alpha, 
                   nu = 5)
      
    }
    
    rho_res = ar_dist(x)
    
    rho_res_lw = ar_dist_lw(x)
    
    rho_pc_res = ar_stat_pc(x)
    
    hw = MVN::hw(x, use_population = FALSE)$Statistic
    
    temp = getp(x, L=L, BB=BB)
    
    cat("\r", j)
    
    return(list(
      ar_stat = rho_res$rho,
      ar_stat_lw = rho_res_lw$rho,
      ar_pc_stat = rho_pc_res,
      hw_stat = hw,
      NEW_pvalue = temp$Yp
    ))
    
  }, future.seed = TRUE)
  
  # Collect results under alternative
  
  ar_stat = vapply(res, 
                   function(x) x$ar_stat, 
                   numeric(1))
  
  ar_stat_lw = vapply(res, 
                      function(x) x$ar_stat_lw, 
                      numeric(1))
  
  ar_pc_stat = vapply(res, 
                      function(x) x$ar_pc_stat, 
                      numeric(1))
  
  rhos = do.call(cbind, 
                 lapply(res, function(x) x$rhos))
  
  hw_stat = vapply(res, 
                   function(x) x$hw_stat, 
                   numeric(1))
  
  NEW_pvalue = do.call(rbind, 
                       lapply(res, function(x) {
                         as.numeric(x$NEW_pvalue)
                       }))
  
  # Under null
  
  ar_stat_null = ar_stat_lw_null = 
    ar_pc_stat_null = hw_stat_null = rep(0, M)
  
  res_null = future_lapply(1:M, function(j){
    
    x = MASS::mvrnorm(n, 
                      mu = mu,
                      Sigma = I)
    
    hw = MVN::hw(x, use_population = FALSE)$Statistic
    
    rho_res = ar_dist(x)
    
    rho_lw_res = ar_dist_lw(x)
    
    rho_pc_res = ar_stat_pc(x)
    
    cat("\r", j)
    
    return(list(
      hw_stat_null = hw,
      ar_stat_null = rho_res$rho,
      ar_stat_lw_null = rho_lw_res$rho,
      ar_stat_pc_null = rho_pc_res,
      rhos_null = rho_res$rhos
    ))
    
  }, future.seed = TRUE)
  
  # Collect results under null
  
  hw_stat_null = vapply(res_null, 
                        function(x) x$hw_stat_null, 
                        numeric(1))
  
  ar_stat_null = vapply(res_null, 
                        function(x) x$ar_stat_null, 
                        numeric(1))
  
  ar_stat_lw_null = vapply(res_null, 
                           function(x) x$ar_stat_lw_null, 
                           numeric(1))
  
  ar_stat_pc_null = vapply(res_null, 
                           function(x) x$ar_stat_pc_null, 
                           numeric(1))
  
  rhos_null = do.call(cbind, 
                      lapply(res_null, function(x) x$rhos_null))
  
  # Compute empirical power
  
  qer = quantile(hw_stat_null, 0.95, na.rm = TRUE)
  beta_hw = mean(hw_stat > qer, na.rm = TRUE)
  
  qar = quantile(ar_stat_null, 0.05)
  beta_ar = mean(ar_stat < qar)
  
  qar_lw = quantile(ar_stat_lw_null, 0.05)
  beta_ar_lw = mean(ar_stat_lw < qar_lw)
  
  qar_pc = quantile(ar_stat_pc_null, 0.05)
  beta_ar_pc = mean(ar_pc_stat < qar_pc)
  
  beta_NEW = mean(NEW_pvalue[, 1] < 0.05)
  
  b = c(round(beta_ar, 2),
        round(beta_ar_lw, 2),
        round(beta_ar_pc, 2),
        round(beta_NEW, 2),
        round(beta_hw, 2)
  )
  
  names(b) = c("AR", "AR_lw", "AR_PC", "NEW", "HW")
  # b
  # paste0(b, collapse = " & ")
  # 
  # hist(ar_stat_null, 
  #      probability = T,
  #      xlim = c(min(c(ar_stat, ar_stat_null)),
  #               max(c(ar_stat, ar_stat_null))),
  #      xlab = expression(rho),
  #      main = "Simulated test statistic values under alternative and null")
  
  # hist(ar_stat, 
  #      probability = T,
  #      col = "lightblue",
  #      add = T)
  # 
  # legend("topleft",
  #        col = c("gray", "lightblue"),
  #        lwd = 15,
  #        legend = c("Null", "Alt"))
  
  D1 = data.frame(method = names(b),
                  pwr = b,
                  dist = alt_dist,
                  n = n,
                  p = p)
  
  # D2 = data.frame(rhos = c(rhos),
  #                 rhos_null = c(rhos_null),
  #                 n = n,
  #                 p = p,
  #                 sim = rep(1:M, each = n))
  
  
  fpath = "simulations/test_any_distribution/results/mvdemo_hd.txt"
  
  write.table(D1, 
              file = fpath,
              append = TRUE,
              row.names = FALSE)
  
  cat("\r", n)
}

# Close parallel workers
plan(sequential)