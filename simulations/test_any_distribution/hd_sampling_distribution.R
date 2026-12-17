# Sampling distribution under null and alternative, hd setting

library(mvnormalTest)
library(mvtnorm)
library(mnormt)
library(Rlab)
library(gTests)
library(expm)
library(MASS)
library(MVN)
library(ggplot2)
library(dplyr)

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

n = 50

Di = c("anorm","bmvst","cnormmix_01", "dmvlogis")

p = 100 # 50, 100

prob05 = 0.5
prob01 = 0.1

# Positive shape parameters
alpha = rep(5, p) 

df = 2

M = 10^4

I = diag(1, p)
mu = rep(0, p)

k = 1

D = vector(mode = "list", length = length(Di))

# Initialize parallel workers
plan(multisession, workers = 3)

for(alt_dist in Di){
  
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
    
    if(alt_dist == "cnormmix_01"){
      
      x1 = mvtnorm::rmvnorm(n, 
                            mean = rep(0, p),
                            sigma = I)
      
      x2 = mvtnorm::rmvnorm(n,
                            mean = rep(3, p),
                            sigma = I)
      
      ind = rbinom(n, 1, prob = prob01)
      x = ind*x1 + (1 - ind)*x2
      
    }
    
    if(alt_dist == "dmvlogis"){
      
      x = NonNorMvtDist::rmvlogis(n,
                                  parm1 = rep(0, p),
                                  parm2 = rep(1, p))
      
    }
    
    if(alt_dist == "anorm"){ # H_0 true case
      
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
    
    if(alt_dist == "bmvst"){
      
      x = sn::rmst(n = n, 
                   xi = rep(0, p), 
                   Omega = diag(1, p), 
                   alpha = alpha, 
                   nu = 5)
      
    }
    
    rho_res = ar_stat_pc(x)
    
    # Null
    
    x = MASS::mvrnorm(n, 
                      mu = mu,
                      Sigma = I)
    
    #rho_res_null = ar_dist(x)
    rho_res_null = ar_stat_pc(x)
    
    return(list(
      #ar_stat = rho_res$rho,
      #ar_stat_null = rho_res_null$rho
      ar_stat = rho_res,
      ar_stat_null = rho_res_null
    ))
    
  }, future.seed = TRUE)
  
  # Collect results under alternative
  
  ar_stat = vapply(res, 
                   function(x) x$ar_stat, 
                   numeric(1))
  
  # Collect results under null
  
  ar_stat_null = vapply(res, 
                        function(x) x$ar_stat_null, 
                        numeric(1))
  
  df = data.frame(rho = c(ar_stat, ar_stat_null),
                  g = rep(c("alt", "null"), each = M),
                  dist = rep(alt_dist, 2*M)
  )
  
  df$g = as.factor(df$g)
  
  D[[k]] = df
  
  cat("\r", k)
  
  k = k + 1
  
}

df = bind_rows(D, .id = "source")

panel_labels = data.frame(
  dist = c("anorm", "bmvst", "cnormmix_01", "dmvlogis"),
  label = c("(A)", "(B)", "(C)", "(D)")
)

pl = ggplot(df, aes(x = rho, fill = g)) + 
  geom_histogram(
    aes(y = after_stat(density)),
    position = "identity"
  ) +
  ylab("Density") +
  xlab(expression(rho)) + 
  scale_fill_manual(
    name = "Sampling Distribution",
    values = c("null" = "steelblue", "alt" = "coral"),
    labels = c(
      "null" = expression("Null distribution (" * H[0] * ")"),
      "alt"  = expression("Alternative distribution (" * H[0] * " not true)")
    )
  ) + 
  facet_wrap(~ dist, ncol = 2) + 
  geom_text(
    data = panel_labels,
    aes(x = -Inf, y = Inf, label = label),
    hjust = -0.3, 
    vjust = 1.5, 
    fontface = "bold",
    inherit.aes = FALSE
  ) +
  theme_minimal() +
  theme(
    strip.text = element_blank(),
    legend.position = "bottom"
  ) +
  xlim(0, 1)

fn = paste0("simulations/figures/gof_hd_sampling_distribution_", p, ".png")

ggsave(fn,
       plot = pl,
       device = png, 
       width = 350, 
       height = 200, 
       units = "mm",
       dpi = 700)
