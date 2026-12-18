########################################################
##
##   File: exp_which_k_sims.R
## Author: Thomas Fisher
##   Date: 2026-11-15 
##
## Code that calculate the reports the selected 
##   index k for the AL MLE when the data
##   comes from an AL distribution or Exponential
##
## The key finding is that the selected k does not 
##   appear to be influenced by the sample size
##   This helps explain why the AL MLE non-existence
##   for exponential data appears to hit an 
##   asymptote around 0.96
##
## Figure 5 in the manuscript


library(tidyverse)
library(matrixStats)

## A function that generates spacings following Renyi
##   and determine which k corresponds to the MLE
## We are intersted in the values of k when the MLE exist
which_k_exp <- function(n, sims=10000) {
  
  E <- matrix(rexp(n=(n-1)*sims), ncol=sims)
  D <- E / ( (n-1):1)
  
  U <- sqrt(colCumsums( rbind(0, D * (1:(n-1)) ) ) )
  V <- sqrt(colCumsums( rbind(0, (D * ((n-1):1))[(n-1):1,] ) ) )[n:1,]
  
  W <- U + V
  max.col(-t(W), ties.method = "first")
}

sims <- 50000   # Number of simulations for each scenario

set.seed(1774)  # Laplace Birth Year

n_values <- c(50, 100, 200,500)

chosen_k_df <- data.frame(
  n = rep(n_values, each=sims),
  k = as.vector(sapply(n_values, which_k_exp, sims=sims) )
)

chosen_k_df_exist <- chosen_k_df |>
  dplyr::filter(k>1) |>
  group_by(n,k) |>
  summarize(k_total = n()) |>
  ungroup() |>
  group_by(n) |>
  mutate(Total = sum(k_total),
         k_prop = k_total/Total) |>
  mutate(log_k_prop = log(k_prop, base=10)) |>
  mutate(n = factor(n) )

ggplot(chosen_k_df_exist) + 
  geom_col(aes(x=k, y=k_prop, fill=n ), position="dodge" ) +
  scale_y_continuous(limits=c(0,0.5)) +
  scale_x_continuous(breaks=seq(3,15, 1)) +
  scale_fill_grey(start=0.8, end=0.2) + 
  theme_minimal() + 
  coord_cartesian(expand=FALSE, xlim=c(2.45, 15.55) ) +
  labs(x=expression("Index"~italic(k) ),
       y="Proportion of Times Selected",
       fill=expression("Sample Size "*italic(n) ) ) +
  theme(legend.position=c(0.7, 0.6),
        legend.background = element_rect(color="gray20"),
        legend.title = element_text(size=9),
        legend.text = element_text(size=8),
        text = element_text(family="serif"),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank())

ggsave("plots/exp_k_selection.eps",
       width=6, height=3.0, dpi=600,
       device=cairo_ps)
ggsave("plots/exp_k_selection.png",
       width=6, height=3.0, dpi=600,
       bg="white", device = ragg::agg_png)
