# Reproduce the fixed coefficients without
# changing the production DGP. Use the Alt3 control risks and kernel width.
source("/scratch/jiayin99/mBART_two_stage/SSNull3/code/SSNull3_DGP.R")
d <- simulate_current(1e6, 2002)
s <- d$S == 1L
design <- attr(d, "design")
# Recover the control logits using the same latent intercepts for both arms.
q <- design$c0 + exp(-0.5 * ((d$X4[s] - design$mu_q) / design$lambda_q)^2)
base_D <- qlogis(d$pD[s]) + d$Trt[s] * design$theta_D * q
base_Y <- qlogis(d$pY[s]) - d$Trt[s] * design$theta_Y * q
theta_D <- uniroot(function(t) mean(plogis(base_D) - plogis(base_D - t*q)) - 0.15,
                   c(0, 5), tol = 1e-12)$root
theta_Y <- uniroot(function(t) mean(plogis(base_Y + t*q) - plogis(base_Y)) - 0.20,
                   c(0, 5), tol = 1e-12)$root
print(c(theta_D = theta_D, theta_Y = theta_Y), digits = 12)
