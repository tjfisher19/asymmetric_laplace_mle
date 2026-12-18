########################################################
##
##   File: prob_mle_exist_al_exp.R
## Author: Thomas Fisher
##   Date: 2026-11-18
##
## Code that calculate the probability of AL MLE
##   non-existence via simulation when the data
##   comes from an AL distribution or Exponential
##
## Figures 3 and 4 in the manuscript

library(tidyverse)
library(matrixStats)
library(xdvir)

options(xdvir.engine = "luatex")

###################################################################
## For a given sample size and tau, this function will 
##    calculate the probability of AL MLE existence/non-existence
##    using the idea of a conditional Renyi result with a Binomial
prob_mle_dne_al <- function(n, sims=10000, tau=0.5) {
  alpha <- 1/(1-tau)
  beta <- 1/tau
  
  # memoize
  fore <- 1:(n-1)
  invfore <- alpha/fore
  back <- (n-1):1
  invback <- beta/back
  s1 <- matrix(invback,nrow=n-1,ncol=n-1)
  lo <- lower.tri(s1,diag=T)
  s1[lo] <- s1[lo]
  s1[!lo] <- matrix(invfore,nrow=n-1,ncol=n-1)[!lo]
  s1 <- cbind(s1,invfore,invfore)
  s2 <- cbind(0,diag(invback),0)
  
  # simulate
  M <- rbinom(n=sims, size=n, prob=tau)+1
  D <- matrix(rexp((n-1)*sims), ncol=sims)*s1[,M] + matrix(rexp((n-1)*sims), ncol=sims)*s2[,M]
  
  # estimate
  U <- sqrt(matrixStats::colCumsums(rbind(0,D*fore)))
  V <- sqrt(matrixStats::colCumsums(rbind(0,(D*back)[(n-1):1,])))[n:1,]
  W <- U+V
  minW <- matrixStats::colMins(W)
  
  # summarize
  #c(n=n, tau=tau, prop=mean(minW==W[1,] | minW==W[n,]))
  mean(minW==W[1,] | minW==W[n,])
}

##############################################################
## This function calculates the probability of AL MLE 
##    non-existence when the data is Exponential
prob_mle_dne_exp <- function(n, sims=10000) {
  
  E <- matrix(rexp(n=(n-1)*sims), ncol=sims)
  D <- E / ( (n-1):1)
  
  U <- sqrt(colCumsums( rbind(0, D * (1:(n-1)) ) ) )
  V <- sqrt(colCumsums( rbind(0, (D * ((n-1):1))[(n-1):1,] ) ) )[n:1,]
  
  W <- U + V
  bestW <- colMins(W)
  
  mean(bestW== W[1,] | bestW == W[n,])
}


#############################################
## You can fetch the simulation results here
load("sim_results/simulations_al_ProbDNE.RData")
## and now jump to the end (Plot code)

#######
##  OR run the code below to perform all the simulations
#######

sims <- 50000   # Number of simulations for each scenario

set.seed(1749)  # Laplace Birth Year

#########################
### Generate a data-frame for our
###   so called "Garlic" plot
n_values <- c(4,5,6,7,8,9, seq(10, 100, 5) )
num_taus <- 6
al_sim_df_small_n <- expand_grid(
  n = n_values,
  tau = 1/2^(1:num_taus)
) |>
  mutate(prob=map2_dbl(n, tau, prob_mle_dne_al, sims=sims)) |>
  bind_rows(data.frame(
    n = n_values,
    tau = 0
  ) |>
    mutate(prob=map_dbl(n, prob_mle_dne_exp, sims=sims) )
  ) |>
  mutate(tau = factor(tau))

#############################
##  Labels for the different
##    tau-values in the plot
al_sim_annotate_df_small_n <- data.frame(
  x = c(90,   89,   75,   68,   41,   38,  11 ),
  y = c( 1, 0.91, 0.78, 0.51, 0.40, 0.14, 0.10),
  label = c("italic(\u03C4)%->%0^'+'",
    paste0("italic(\u03C4)==2^-", rev(1:num_taus) ) )
)

al_sim_annotate_df_small_n <- data.frame(
  x = c(90,   89,   75,   68,   41,   38,  9 ),
  y = c( 1, 0.91, 0.78, 0.51, 0.40, 0.14, 0.10),
  label = c(r"($\tau\to 0^+$)",
            r"($\tau=2^{-6}$)",
            r"($\tau=2^{-5}$)",
            r"($\tau=2^{-4}$)",
            r"($\tau=2^{-3}$)",
            r"($\tau=2^{-2}$)",
            r"($\tau=2^{-1}$)")
)

###########################################
## Garlic Plot #2 -- Bigger Samples
##    Here, we look at large n and smaller
##    tau values
## Also a key element is that the
##     Exponential distribution effectively
##     converges to an asymptote
##    

###################################################
## Run Simulations here if you did not load()
##   the results

set.seed(1749)    # Reset seed for replication
sims <- 50000
n_values <- c(5, 100, seq(500, 5000, 100) )
num_taus <- 6

al_sim_df_big_n <- expand_grid(
  n = n_values,
  tau = 1/2^(6:11)
) |>
  mutate(prob=map2_dbl(n, tau, prob_mle_dne_al, sims=sims)) |>
  bind_rows(data.frame(
    n = n_values,
    tau = 0
  ) |>
    mutate(prob=map_dbl(n, prob_mle_dne_exp, sims=sims) )
  ) |>
  mutate(tau = factor(tau))


################################
## Data frame to annotate
al_sim_annotate_df_big_n <- data.frame(
  x = c(4000,   3500,   2500,   2100,   1600,   1300,  250 ),
  y = c(    1,   0.89,  0.78,   0.54,   0.33,   0.14, 0.03 ),
  label = c("Exp(1)",
            r"($\tau=2^{-11}$)",
            r"($\tau=2^{-10}$)",
            r"($\tau=2^{-9}$)",
            r"($\tau=2^{-8}$)",
            r"($\tau=2^{-7}$)",
            r"($\tau=2^{-6}$)" )
)
  # label = c("Exp(1)",
  #           paste0("italic(tau)==2^-", rev(6:11) ) )
# )


save(al_sim_df_big_n, al_sim_df_small_n,
     al_sim_annotate_df_big_n, al_sim_annotate_df_small_n,
     file="sim_results/simulations_al_ProbDNE.RData")

####################################################################
####################################################################
##  Plotting Code
####################################################################


###################################
## Garlic Plot #1
## Now a plot for the P(MLE DNE)
##   under various tau values
## We call this the "Garlic" plot
##   since it resembles a clove
##   of garlic...
ggplot(al_sim_df_small_n) +
  geom_line(aes(x=n, y=prob, linetype=tau)) +
  geom_latex(data=al_sim_annotate_df_small_n,
             aes(x=x, y=y, label=label), 
             hjust=0, size=4.0, family="serif") +
  labs(x=expression("Sample Size "*italic(n) ),
       y="Probability the MLE Does Not Exist") +
  theme_minimal() +
  theme(legend.position="none",
        text = element_text(family="serif"))

ggsave("plots/prob_al_dne_small_sample.eps",
       width=6, height=3.5, dpi=600,
       device=cairo_ps)
ggsave("plots/prob_al_dne_small_sample.png",
       width=6, height=3.5, dpi=600,
       bg="white", device = ragg::agg_png)




#########################################
##  Garlic Plot #2
##
ggplot(al_sim_df_big_n) +
  geom_line(aes(x=n, y=prob, linetype=tau, linewidth=tau) ) +
  scale_linewidth_manual(values=c(0.5, rep(0.5, 6) ) ) + 
  geom_latex(data=al_sim_annotate_df_big_n,
             aes(x=x, y=y, label=label), 
             hjust=0, size=4.0, family="serif") +
  labs(x=expression("Sample Size "*italic(n) ),
       y="Probability the MLE Does Not Exist") +
  theme_minimal() +
  theme(legend.position="none",
        text = element_text(family="serif"))

ggsave("plots/prob_al_dne_big_sample.eps",
       width=6, height=3.5, dpi=600,
       device=cairo_ps)
ggsave("plots/prob_al_dne_big_sample.png",
       width=6, height=3.5, dpi=600,
       bg="white", device = ragg::agg_png)







