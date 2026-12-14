library(mvhtests)
library(DescTools)
library(future.apply)

source("functions/ar_two_groups.R")
source("functions/MLE0.R")

set.seed(1)

r = seq(-0.99, 0.99, length.out = 50)

r = c(r, 0)
r = sort(r)
r = unique(r)

n = 52

# mu under null

a = rnorm(1, sd = 4)

mu0 = c(a, a)

# mu under alternative

# Effect = 0.4, 0.6, 0.8 e.g., c(0, 0.4), c(0, 0.6), c(0, 0.8)

d = c(0, 0.4)

mu = mu0 + d

# The distribution: norm, t, pexp, unif, laplace

pdist = "norm"

if(pdist == "t") df = 3 # for the t-distribution

# power

m = length(r)

M = 10^4

el_stat = lr_stat = hotelling_stat =  
  ar_stat = ar_stat_hat = matrix(0, M, m)

previous_plan = future::plan(future::multisession, workers = 3)

sim_results = future.apply::future_lapply(1:m, function(i){
  
  Sigma = matrix(r[i], 2, 2)
  
  diag(Sigma) = 1
  
  if(pdist == "t"){
    Sigma = Sigma*((df-2)/df)
  }
  
  stats_i = future.apply::future_vapply(1:M, function(j){
    
    if(pdist == "t"){
      X = mvtnorm::rmvt(n, delta = mu, sigma = Sigma, df = df)
    }
    if(pdist == "norm"){
      X = MASS::mvrnorm(n, mu = mu, Sigma = Sigma)
    }
    if(pdist == "laplace"){
      X = LaplacesDemon::rmvl(n, mu = mu, Sigma = Sigma)
    }
    if(pdist == "pexp"){
      X = LaplacesDemon::rmvpe(n, mu = mu, Sigma = Sigma, kappa = 2)
    }
    if(pdist == "unif"){
      X = LaplacesDemon::rmvpe(n, mu = mu, Sigma = Sigma, kappa = 10^3)
    }
    
    Sigma_hat = cor(X)
    
    x = X[, 1]
    y = X[, 2]
    
    ar_stat = ar_two_groups(x, y, r = Sigma, mu0 = mu0)$rho
    ar_stat_hat = ar_two_groups(x, y, r = Sigma_hat, mu0 = mu0)$rho
    
    el_stat = mvhtests::el.test1(X, mu = mu0)$res$Pval
    
    hotelling_stat = DescTools::HotellingsT2Test(X,
                                                 mu = mu0,
                                                 test = "f")$p.value
    
    S0 = MLE0(X, mu0 = mu0)
    S1 = cov(X)*(n-1)/n
    
    lr_stat = n*log(det(S0)/det(S1))
    
    c(ar_stat, ar_stat_hat, el_stat, hotelling_stat, lr_stat)
    
  }, FUN.VALUE = numeric(5), future.seed = TRUE, USE.NAMES = FALSE)
  
  cat("\r", i)
  
  stats_i
  
}, future.seed = TRUE, future.packages = c("mvhtests", "DescTools"))

ar_stat[] = vapply(sim_results, function(z) z[1, ], numeric(M))
ar_stat_hat[] = vapply(sim_results, function(z) z[2, ], numeric(M))
el_stat[] = vapply(sim_results, function(z) z[3, ], numeric(M))
hotelling_stat[] = vapply(sim_results, function(z) z[4, ], numeric(M))
lr_stat[] = vapply(sim_results, function(z) z[5, ], numeric(M))
rm(sim_results)

# null distribution for the ar-statistic

ar_null = rep(0, M)
ar_null_hat = rep(0, M)
lr_null = rep(0, M)

I = diag(1, 2)

null_results = future.apply::future_vapply(1:M, function(j){
  
  X = MASS::mvrnorm(n = n, mu = mu0, Sigma = I)
  
  x = X[, 1]
  y = X[, 2]
  
  Sigma_hat = cor(X)
  
  ar_null = ar_two_groups(x, y,
                          mu0 = mu0,
                          r = I)$rho
  ar_null_hat = ar_two_groups(x, y,
                              mu0 = mu0,
                              r = Sigma_hat)$rho
  
  S0 = MLE0(X, mu0 = mu0)
  S1 = cov(X)*(n-1)/n
  
  lr_null = n*log(det(S0)/det(S1))
  
  c(ar_null, ar_null_hat, lr_null)
  
}, FUN.VALUE = numeric(3), future.seed = TRUE, USE.NAMES = FALSE,
future.packages = c("mvhtests", "DescTools"))

ar_null[] = null_results[1, ]
ar_null_hat[] = null_results[2, ]
lr_null[] = null_results[3, ]
rm(null_results)

# Just checking the null of LR

plot(density(lr_null), lwd = 1)
xx = seq(0, 10, length.out = 1000)
lines(xx, dchisq(xx, df = 2), 
      lwd = 2, lty = 2, col = "red")

# AR test

qar = quantile(ar_null, 0.05)
beta_ar = colMeans(ar_stat < qar)

qar_hat = quantile(ar_null_hat, 0.05)
beta_ar_hat = colMeans(ar_stat_hat < qar_hat) # sample correlation

# Empirical likelihood

beta_el = colMeans(el_stat < 0.05)

# Likelihood ratio

qlr = qchisq(0.95, df = 2)
beta_lr = colMeans(lr_stat > qlr)

# Hotellings test

beta_host = colMeans(hotelling_stat < 0.05)

# very close to the empirical power,

beta_lr
colMeans(lr_stat > quantile(lr_null, 0.95))

# Type 1 error 

mu = mu0

el_stat_er = lr_stat_er = hostelling_stat_er = 
  ar_stat_er = ar_stat_hat_er = matrix(0, M, m)

sim_results = future.apply::future_lapply(1:m, function(i){
  
  Sigma = matrix(r[i], 2, 2)
  
  diag(Sigma) = 1
  
  if(pdist == "t"){
    Sigma = Sigma*((df-2)/df)
  }
  
  stats_i = future.apply::future_vapply(1:M, function(j){
    
    if(pdist == "t"){
      X = mvtnorm::rmvt(n, delta = mu, sigma = Sigma, df = df)
    }
    if(pdist == "norm"){
      X = MASS::mvrnorm(n, mu = mu, Sigma = Sigma)
    }
    if(pdist == "laplace"){
      X = LaplacesDemon::rmvl(n, mu = mu, Sigma = Sigma)
    }
    if(pdist == "pexp"){
      X = LaplacesDemon::rmvpe(n, mu = mu, Sigma = Sigma, kappa = 2)
    }
    if(pdist == "unif"){
      X = LaplacesDemon::rmvpe(n, mu = mu, Sigma = Sigma, kappa = 10^3)
    }
    
    Sigma_hat = cor(X)
    
    x = X[, 1]
    y = X[, 2]
    
    ar_stat_er = ar_two_groups(x, y, r = Sigma, mu0 = mu0)$rho
    ar_stat_hat_er = ar_two_groups(x, y, r = Sigma_hat, mu0 = mu0)$rho
    
    el_stat_er = mvhtests::el.test1(X, mu = mu0)$res$Pval
    
    hostelling_stat_er = DescTools::HotellingsT2Test(X,
                                                     mu = mu0,
                                                     test = "f")$p.value
    
    S0 = MLE0(X, mu0 = mu0)
    S1 = cov(X)*(n-1)/n
    
    lr_stat_er = n*log(det(S0)/det(S1))
    
    c(ar_stat_er, ar_stat_hat_er, el_stat_er, hostelling_stat_er, lr_stat_er)
    
  }, FUN.VALUE = numeric(5), future.seed = TRUE, USE.NAMES = FALSE)
  
  cat("\r", i)
  
  stats_i
  
}, future.seed = TRUE, future.packages = c("mvhtests", "DescTools")
)

ar_stat_er[] = vapply(sim_results, function(z) z[1, ], numeric(M))
ar_stat_hat_er[] = vapply(sim_results, function(z) z[2, ], numeric(M))
el_stat_er[] = vapply(sim_results, function(z) z[3, ], numeric(M))
hostelling_stat_er[] = vapply(sim_results, function(z) z[4, ], numeric(M))
lr_stat_er[] = vapply(sim_results, function(z) z[5, ], numeric(M))
rm(sim_results)
future::plan(previous_plan)
rm(previous_plan)

error_ar = colMeans(ar_stat_er < qar)
error_ar_hat = colMeans(ar_stat_hat_er < qar_hat)

# Empirical likelihood test

error_el = colMeans(el_stat_er < 0.05)

# LR test

error_lr = colMeans(lr_stat_er > qlr)

# Hostelling

error_hotelling = colMeans(hostelling_stat_er < 0.05)

##

Method = rep(c("ar_sample_cor", "ar_pop_cor",
               "empirical_likelihood",
               "LR",
               "Hotelling"), 
             each = length(r))

beta_v = c(beta_ar_hat, beta_ar, beta_el, beta_lr, beta_host)

error_v = c(error_ar_hat, error_ar, 
            error_el, error_lr,
            error_hotelling)

Data = data.frame(Method = Method,
                  power = beta_v,
                  error = error_v,
                  r = rep(r, 5))

d = gsub("\\.", "", as.character(d))

d = paste0(d, collapse = "")

f_path = paste0("simulations/ar_vs_lr_vs_el/results/", 
                pdist, "_", n, "n_", d, "d.txt")

write.table(Data, f_path, row.names = FALSE)
