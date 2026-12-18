########################################################
##
##   File: data_analysis_example.R
## Author: Thomas Fisher
##   Date: 2026-12-17 
##
## Analysis of the Flood and Ball Bearing datasets
##   presented in the manuscript
##
## Stepping through this code (using the included packages)
##   and including the functions in asymmetric_laplace_functions.R
##   everything should work.
##
## Results in Figures 7 and 8 in the manuscript


library(tidyverse)
library(patchwork)
library(moments)
library(matrixStats)
library(ggicons)
library(ggridges)

source("asymmetric_laplace_functions.R")


##
## Data sources 
##    Technometrics, Vol 15, No 4, Nov 1973
##    Discriminiation Between the Log-Normal and
##    the Weibull Distributions
## By Robert Dumonceaux and Charles E Antle
##
## Looking at both Datasets from this paper
##
## Flood Data:
##   The variable x is from the Gilchrist textbook
##     and the variable y from the original paper
##   Looks like a transcription error in the text
##     0.3235 went to 0.3225 and
##     0.379 to 0.380
##
##   Maximum Flood level (in millions of cubic feet per second)
##     for the Susquehanna River at Harrisburg, PA.  Each value
##     is the maximum flood level for a four year period, the first
##     0.654 is for the period 1890-1893, and the last, 0.265, is for
##     the period 1966-1969.
##   We convert the version from Gilchrist into metric
##     units, cubic meters per second
##
## Ball Bearings:
##   Lifetime of 23 ball bearings in millions of revolutions, in the
##   paper they look at modeling it with a Log-normal or Weibull
##
##   This data was originally from
##
##   Here, we note that it has a similar distribution to the Flood data
##      and explore how the two datasets perform when modeled with
##      the AL distribution.

flood <- data.frame(
  x = c(0.265, 0.269, 0.297, 0.315, 0.3225,
        0.338, 0.379, 0.380, 0.392, 0.402,
        0.412, 0.416, 0.418, 0.423, 0.449,
        0.484, 0.494, 0.613, 0.654, 0.74),
  y = c(0.654, 0.613, 0.315, 0.449, 0.297,
        0.402, 0.379, 0.423, 0.379, 0.3235,
        0.269, 0.740, 0.418, 0.412, 0.494,
        0.416, 0.338, 0.392, 0.484, 0.265)
) |>
  mutate(cubic_mps = x*28316.846592)


bearings <- data.frame(
  lifetime = c(17.88, 28.92, 33.00, 41.52, 42.12, 45.60,
               48.48, 51.84, 51.96, 54.12, 55.56, 67.80,
               68.64, 68.64, 68.88, 84.12, 93.12, 98.64,
               105.12, 105.84, 127.92, 128.04, 173.40)
)

ggplot(bearings, aes(x=lifetime) ) +
  geom_dotplot()

ggplot(bearings, aes(x=lifetime) ) + 
  geom_density(aes(y = after_stat(scaled) * 0.4), adjust=1.5)

plot(density(bearings$lifetime, adjust=1.5) ) 

ggplot(bearings, aes(x=lifetime) ) + 
  geom_density(aes(y = after_stat(scaled) * 0.4)) +
  geom_dotplot()



####################################
## Combined plot

p_bearing <- ggplot(bearings, aes(x=lifetime) ) +
  geom_density(
    aes(y = after_stat(scaled) * 0.65), # Adjust 0.6 to fit your dot stack height
    adjust=1.5, fill = "gray80", color = "gray40", alpha = 0.25, linewidth = 1 ) +
  geom_dotplot(dotsize=0.6, stackgroups=FALSE, method="histodot", stackratio=1.1,
               color="black", fill="gray60", stroke=2) +
  scale_y_continuous(NULL, breaks = NULL) +
  labs(subtitle = "Distribution of Lifetime of Ball Bearings",
       x = "Millions of Revolutions") +
  theme_minimal() +
  theme(text = element_text(family="serif") )

p_flood <- ggplot(flood, aes(x=cubic_mps) ) +
  geom_density(
    aes(y = after_stat(scaled) * 0.6), # Adjust 0.6 to fit your dot stack height
    adjust=1.5, fill = "gray80", color = "gray40", alpha = 0.25, linewidth = 1 ) +
  geom_dotplot(dotsize=0.65, stackgroups=FALSE, method="histodot", stackratio=1.1,
               color="black", fill="gray60", stroke=2) +
  scale_y_continuous(NULL, breaks=NULL) +
  labs(x=expression("Maximum Flood Level ("*m^3/s*")"),
       subtitle="Flood for the Susquehanna River at Harrisburg, Pennsylvania, USA over four year periods")+
  theme_minimal() +
  theme(text = element_text(family="serif") )

p_flood / p_bearing

ggsave("plots/data_examples.eps", 
       width=6, height=4.00, dpi=600,
       device=cairo_ps)
ggsave(filename="plots/data_examples.png",
       width=6, height=4.0, dpi=600,
       device = ragg::agg_png,
       bg="white")

#######################################

## Similar distributional appearance
##    Both are right skewed
##    Both have similar locations for their peaks

mean(flood$cubic_mps)
sd(flood$cubic_mps)

mean(bearings$lifetime)
sd(bearings$lifetime)

d_flood <- density(flood$cubic_mps, adjust=1.5)
d_bearing <- density(bearings$lifetime, adjust=1.5)
peak_density_flood <- d_flood$x[which.max(d_flood$y)]
peak_density_bearing <- d_bearing$x[which.max(d_bearing$y)]
(peak_density_flood-min(flood$cubic_mps) ) / (max(flood$cubic_mps) - min(flood$cubic_mps) )
(peak_density_bearing-min(bearings$lifetime) ) / (max(bearings$lifetime) - min(bearings$lifetime) )

## Both modes occur around the 25th percentile

length(flood$cubic_mps)
length(bearings$lifetime)

## Similar sample Sizes

## Some summary statistics are similar too
sd(flood$cubic_mps)/mean(flood$cubic_mps)
sd(bearings$lifetime)/mean(bearings$lifetime)

## Both CV indicate moderately high variability

## Similar Skewnewss and Kurtosis

skewness(flood$cubic_mps)
skewness(bearings$lifetime)

kurtosis(flood$cubic_mps)
kurtosis(bearings$lifetime)


std_flood <- scale(flood$cubic_mps)
std_bearing <- scale(bearings$lifetime)

df <- data.frame(
  dataset = c(rep("flood", 20), rep("bearing", 23) ),
  x = c(std_flood, std_bearing)
)

ggplot(df, aes(x=x, color=dataset) ) + 
  stat_ecdf(linewidth=1) +
  theme_minimal()

## Pretty close after standardizing

ks.test(std_flood, std_bearing)

###############################################
###############################################
## Yet, the MLE...

al_mle(flood$cubic_mps)    ## MLE DNE
al_mle(bearings$lifetime)  ## MLE Exist

## What is the key difference here...

## Under the assumption of Asymmetric Laplace
##   The algorithm effectively 'thinks' the flood data comes
##   from a shifted exponentially distributed


flood_rate <- 1/(mean(flood$cubic_mps)-min(flood$cubic_mps) )
bearing_rate <- 1/(mean(bearings$lifetime)-min(bearings$lifetime))

## These values should be Exp((n-j)*flood_rate) by Renyi
D_values <- diff(sort(flood$cubic_mps))
## So we standardize or scale them to Exp(1)
(20 - 1:19)*D_values*flood_rate
## That first scaled D-term is small
##   Most of the D-terms are small here

####################
## Spacings for Ball Bearings under shifted Exponential assumption
diff(sort(bearings$lifetime))*(23-1:22)*bearing_rate

## First distance is big, first 3 are all above average
##   for scaled Exponentials

############################
## Simulation of how things
##   should work if data is
##   truly exponential
exp_data_spacing <- function(n, sims=10000) {
  
  ## Renyi results, iid E_k~Exp(1), convert to D_k terms
  E <- matrix(rexp(n=(n-1)*sims), ncol=sims)
  D <- E / ( (n-1):1)
  
  U <- sqrt(colCumsums( rbind(0, D * (1:(n-1)) ) ) )
  V <- sqrt(colCumsums( rbind(0, (D * ((n-1):1))[(n-1):1,] ) ) )[n:1,]
  
  W <- U + V
  bestW <- colMins(W)
  
  ## Find columns where the MLE does exist
  mle_exist_set <- bestW != W[1,] & bestW != W[n,]
  
  list(`Exist Spacings` = E[, mle_exist_set],
       `DNE Spacings` = E[, !mle_exist_set] )
}

set.seed(1774)
e_terms <- exp_data_spacing(n=20, sims=100000)

big_exp_df <- data.frame(
  MLE = c(rep("MLE Exist", ncol(e_terms[[1]])),
          rep("MLE DNE", ncol(e_terms[[2]]) ) ),
  E = rbind(t(e_terms[[1]]), t(e_terms[[2]] ) )
) |>
  pivot_longer(-MLE) |>
  mutate(k = as.numeric((str_sub(name, 3, -1)) ) )

## Boxplot comparisons
ggplot(big_exp_df |> dplyr::filter(k<6) |> mutate(k=as.character(k))) +
  geom_boxplot(aes(x=k, y=value, fill=MLE), 
               position="dodge", outliers = FALSE) +
  scale_fill_manual(values=c("gray70", "gray95")) +
  theme_minimal()

ggplot(big_exp_df |> dplyr::filter(k<6) |> mutate(k=as.character(k))) +
  geom_boxplot(aes(x=k, y=value), fill="gray80",
               position="dodge", outliers = FALSE) +
  scale_fill_manual(values=c("gray70", "gray95")) +
  facet_wrap(~MLE) +
  theme_minimal()

## Trying a plot with effectively error bars
big_exp_summary <- big_exp_df |>
  group_by(MLE, k) |>
  summarize(Lo = quantile(value, prob=0.05),
            Hi = quantile(value, prob=0.95),
            Mid = mean(value))

data_spacings <- data.frame(
  k = c(1:19, 1:22),
  dataset = c(rep("flood", 19), rep("bearings", 22) ),
  spacings = c(diff(sort(flood$cubic_mps))*(20 - 1:19)*flood_rate,
               diff(sort(bearings$lifetime))*(23 - 1:22)*bearing_rate)
)

data_spacings |>
  group_by(dataset) |>
  slice(1:5) |>
  knitr::kable(digits=4)

ggplot(big_exp_summary |> dplyr::filter(k<8) ) +
  geom_segment(aes(x=k, y=Lo, yend=Hi), linewidth=2, color="gray70") +
  geom_point(aes(x=k, y=Mid), color="gray20", shape="-", size=3) + 
  geom_point(data=dplyr::filter(data_spacings, k < 8),
             aes(x=k, y=spacings, shape=dataset)) +
  facet_wrap(~MLE) +
  labs(y="Exponential Distribution",
       x="Spacings Index k") +
  theme_minimal()
## That plot is very noisy but we do see several observed spacings
##   are above the 95th percentile. 


shapes <- icons::icon_set(system.file("icons", package="ggicons"))

ggplot(big_exp_df |> dplyr::filter(k<6)) +
  geom_density_ridges(aes(x=value, y=as.factor(k), fill=MLE, height=after_stat(density) ),
                      alpha=0.6, scale=0.8, rel_min_height = 0.01, color="gray20",
                      stat = "density",
                      bounds = c(0, Inf)) +
  scale_fill_manual(values=c("gray40", "gray80") ) +
  geom_segment(data=data_spacings |> dplyr::filter(k<6),
             aes(x=spacings, xend=spacings, y=k, yend=k+0.075) ) +
  geom_icon(data=data_spacings |> dplyr::filter(k<6),
             aes(x=spacings, y=k-0.1, icon=dataset, color=dataset),
            size=4) +
  scale_icon_manual(values = c(shapes$circle,
                               icons::fontawesome("water") ) ) +
  scale_color_manual(values = c("gray30", "gray5" ) ) +
  annotate(geom="text", x=2, y=1.6, label="AL MLE DNE", 
           hjust=0, color="gray25", family="serif") +
  annotate(geom="segment", x=1.98, y=1.6, xend=1.20, yend=1.4, 
           arrow=arrow(type="closed", length=unit(0.1, "inches") ),
           color="gray40") +
  annotate(geom="text", x=6, y=1.6, label="AL MLE Exist", 
           hjust=0, color="gray25", family="serif") +
  annotate(geom="segment", x=5.98, y=1.6, xend=5.25, yend=1.15, 
           arrow=arrow(type="closed", length=unit(0.1, "inches") ),
           color="gray40") +
  annotate(geom="text", x=data_spacings$spacings[1], y=0.65,
           label="Flood Data", color="gray20", family="serif") +
  annotate(geom="text", x=data_spacings$spacings[20], y=0.65,
           label="Ball Bearings", color="gray20", family="serif") +
  scale_y_discrete(breaks = 1:5,
                   labels = function(x) parse(text = paste0("italic(D)[", x, "]") )
                   ) +
  labs(x="Values of Spacings",
       y="Spacing") + 
  coord_cartesian(xlim=c(0,8) ) +
  theme_minimal() + 
  theme(legend.position = "none",
        text = element_text(family="serif"),
        axis.title.y = element_blank() ) 



ggsave("plots/data_spacings.eps", 
       width=6, height=4.00, dpi=600,
      device=cairo_ps)
ggsave(filename="plots/data_spacings.png",
       width=6, height=4.0, dpi=600,
       device = ragg::agg_png,
       bg="white")


