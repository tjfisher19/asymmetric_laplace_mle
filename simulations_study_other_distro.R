########################################################
##
##   File: simulations_study_other_distro.R
## Author: Thomas Fisher
##   Date: 2026-12-18 
##
## Code that calculate the probability of AL MLE
##   existence via simulation when the data
##   comes from non-AL distributions
##
## Data is generated from:
##    Exp(1)
##    Beta(1,5)
##    Triangle Distribution (0,1,0)
## (note, the mode of all three is at the edge
##      of the support set)
##    Gamma(1.1, 1) - barely not-exponential
##    Uniform(0,1)
##    Normal(0,1)
##
## Figure 6 in the manuscript


library(tidyverse)
library(triangle)
library(patchwork)

source("asymmetric_laplace_functions.R")

################################################
## Load simulation results
load("sim_results/simulations_other_ProbDNE.RData")

##    OR    Run the following code

set.seed(2026)
sims <- 10000
sample_sizes <- c(5, 10, 25, 50, 75, seq(100, 3000, 100) )

mle_exp <- sapply(sample_sizes, function(i, sims=10000) {
  1-mean(matrix_al_estimators(matrix(rexp(n=i*sims, rate=1), nrow=i))[,1]) },
  sims = sims)

mle_tri <- sapply(sample_sizes, function(i, sims=10000) {
  1-mean(matrix_al_estimators(matrix(rtriangle(n=i*sims, a=0, b=1, c=0), nrow=i))[,1]) },
  sims = sims)

mle_beta <- sapply(sample_sizes, function(i, sims=10000) {
  1-mean(matrix_al_estimators(matrix(rbeta(n=i*sims, shape1=1, shape2=5), nrow=i))[,1]) },
  sims = sims)

mle_unif <- sapply(sample_sizes, function(i, sims=10000) {
  1-mean(matrix_al_estimators(matrix(runif(n=i*sims, min=0, max=1), nrow=i))[,1]) },
  sims = sims)

mle_gamma <- sapply(sample_sizes, function(i, sims=10000) {
  1-mean(matrix_al_estimators(matrix(rgamma(n=i*sims, shape=1.1, scale=1), nrow=i))[,1]) },
  sims = sims)

mle_normal <- sapply(sample_sizes, function(i, sims=10000) {
  1-mean(matrix_al_estimators(matrix(rnorm(n=i*sims, mean=0, sd=1), nrow=i))[,1]) },
  sims = sims)


mle_non_al_df <- data.frame(
  n = rep(sample_sizes, 6),
  prob_exist = c(mle_exp, mle_tri, mle_beta, mle_unif, mle_gamma, mle_normal),
  distro = rep(c("Exp", "Triangle", "Beta", "Unif", "Gamma", "Normal"), each=length(sample_sizes) ) 
) |>
  mutate(distro=factor(distro,
                       levels=c("Exp", "Gamma", "Normal", "Beta", "Unif", "Triangle")))

mle_non_al_annotate_df <- data.frame(
  x = c(  1000,  1500,   500,  2600,  2500, 450),
  y = c(0.9975,  0.89,  0.77,  0.73,  0.19, 0.03),
  label=c("Exp(1)", "Beta(1, 5)", "Triangle", "Gamma(1.1, 1)", "Uniform(0, 1)", "Normal(0, 1)")
)

save(mle_non_al_annotate_df, mle_non_al_df,
     file="sim_results/simulations_other_ProbDNE.RData")

#####################################################################
#####################################################################
## Plotting Code
#####################################################################

## Main plot with MLE Existence
p_dne <- ggplot(mle_non_al_df) + 
  geom_line(aes(x=n, y=prob_exist, linetype=distro)) +
  scale_linetype_manual(values=c(1,4,6,2,5, 3) )+
  geom_text(data=mle_non_al_annotate_df, aes(x=x, y=y, label=label),
            family="serif") +
  labs(x=expression("Sample Size "*italic(n) ),
       y="Probability the MLE Does Not Exist") +
  theme_minimal() +
  theme(legend.position="none",
        text = element_text(family="serif") )

#######################################################
## Distribution sub-plots

df_beta <- data.frame(
  x=seq(0,1,0.001)
) |>
  mutate(y=dbeta(x, shape1=1, shape2=5) )

p_beta <- ggplot(df_beta, aes(x=x, y=y) ) +
  geom_area(fill="gray90") + 
  geom_line(linewidth=0.55, color="gray30") +
  labs(subtitle="Beta(1, 5)") +
  theme_void() +
  theme(plot.subtitle = element_text(size=8, 
                                     family="serif"))

df_tri <- data.frame(
  x=seq(0,1,0.01)
) |>
  mutate(y=dtriangle(x, a=0, b=1, c=0) )

p_tri <- ggplot(df_tri, aes(x=x, y=y) ) +
  geom_area(fill="gray90") + 
  geom_line(linewidth=0.55, color="gray30") + 
  labs(subtitle="Triangle") + 
  theme_void() +
  theme(plot.subtitle = element_text(size=8, 
                                     family="serif"))

df_exp <- data.frame(
  x=seq(0,6, 0.01) 
) |>
  mutate(y=dexp(x, rate=1) ) 

p_exp <- ggplot(df_exp, aes(x=x, y=y) ) +
  geom_area(fill="gray90") + 
  geom_line(linewidth=0.55, color="gray30") + 
  labs(subtitle="Exp(1)") + 
  theme_void() +
  theme(plot.subtitle = element_text(size=8, 
                                     family="serif"))

df_norm <- data.frame(
  x=seq(-3,3,0.01)
) |>
  mutate(y=dnorm(x) )

p_norm <- ggplot(df_norm, aes(x=x, y=y) ) +
  geom_area(fill="gray90") + 
  geom_line(linewidth=0.55, color="gray30") + 
  labs(subtitle="Normal(0, 1)") + 
  theme_void() +
  theme(plot.subtitle = element_text(size=8, 
                                     family="serif"))

df_unif <- data.frame(
  x=seq(0,1, 0.1)
) |>
  mutate(y=dunif(x) )

p_unif <- ggplot(df_unif, aes(x=x, y=y) ) +
  geom_area(fill="gray90") + 
  geom_line(linewidth=0.55, color="gray30") + 
  scale_y_continuous(limits=c(0,1.5)) +
  labs(subtitle="Uniform(0, 1)") + 
  theme_void() +
  theme(plot.subtitle = element_text(size=8, 
                                     family="serif"))

df_gamma <- data.frame(
  x=seq(0, 6, 0.01)
) |>
  mutate(y=dgamma(x, shape=1.1, scale=1) )

p_gamma <- ggplot(df_gamma, aes(x=x, y=y) ) +
  geom_area(fill="gray90") + 
  geom_line(linewidth=0.55, color="gray30") + 
  labs(subtitle="Gamma(1.1, 1)") + 
  theme_void() +
  theme(plot.subtitle = element_text(size=8, 
                                     family="serif"),
        text=element_text(family="Times") )

p_dne + (p_exp / p_tri / p_unif) + (p_beta / p_gamma / p_norm) +
  plot_layout(widths=c(6,1,1) )


ggsave("plots/simulation_support_set.eps",
       width=6, height=3.5, dpi=600,
       device=cairo_ps)
ggsave("plots/simulation_support_set.png",
       width=6, height=3.5, dpi=600,
       bg="white", device = ragg::agg_png)





