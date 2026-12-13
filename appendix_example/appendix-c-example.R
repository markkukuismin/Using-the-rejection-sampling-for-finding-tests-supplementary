rho = function(x){
  
  n = length(x)
  
  fx = dnorm(x)
  
  y = Rfast2::kernel(x)
  
  r = pmin(1, fx/y)
  
  r[is.na(r)] = 1
  
  rho = mean(r, na.rm = TRUE)
  
  q = poibin::qpoibin(c(0.025, 0.975), pp = r)/n
  
  return(cat("rho:", rho, ", 95% CI: [", q[1], ";", q[2], "] \n"))
  
}

set.seed(1)

n = 1000

x1 = rnorm(n, mean = 0.5, sd = 1)

x2 = rcauchy(n, location = 0, scale = 0.22)

ks.test(x1, "pnorm")

ks.test(x2, "pnorm")


rho(x1)
rho(x2)