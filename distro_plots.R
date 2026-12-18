###############################################
## 
##   File: distro_plots.R
## Author: Thomas Fisher
##   Date: 2026-11-13 (Friday the 13th)
## 
## This code makes the figures
##   included in the manuscript
##   that focus on distributional
##   assumptions.  That is, there are
##   no simulation results herein, but 
##   rather the figure of the two Laplace
##   distributions and the idea of using
##   the Renyi result conditionally.
##
## Figures 1 and 2 in the manuscript


library(tidyverse)
library(xdvir)

source("asymmetric_laplace_functions.R")

##########################################################
##  Density Plots  - Figure 1 in the manuscript
##########################################################


x <- seq(-10, 10, 0.01)
sl <- dalaplace(x, loc=0, scale=1, perc=0.5)
al <- dalaplace(x, loc=-2.5, scale=1, perc=0.25)

density_df <- data.frame(
  x=x,
  laplace = sl,
  al = al
)
## Sanity check (should be about unity)
sum(density_df$laplace*0.01)
sum(density_df$al*0.01)

density_mode <- data.frame(
  system = c("symmetric", "asymmetric"),
  mode = c(0, -2.5),
  height = c(dalaplace(0, loc=0, scale=1, perc=0.5), dalaplace(-2.5, loc=-2.5, scale=1, perc=0.25) )
)

ggplot(density_df) +
  ## Draw the modes
  geom_segment(data=density_mode, aes(x=mode, y=0.01, yend=height, color=system, linetype=system) ) + 
  scale_color_manual(values=c("gray40", "gray60") ) +
  scale_linetype_manual(values=c(2,3) ) +
  ## Draw the Density function
  geom_line(aes(x=x, y=laplace), color="gray60", linewidth = 0.9) + 
  geom_line(aes(x=x, y=al), color="gray30", linewidth=0.9) + 
  ## Annotate the Density
  annotate(geom="text", x=-4.0, y=0.15, label="Asymmetric\nLaplace", family="serif", color="gray30") +
  annotate(geom="text", x=1.5, y=0.2, label="Symmetric\nLaplace", color="gray30", family="serif") +
  ## Annotate the modes
  annotate(geom="text", x=-1.25, y=0.03, label="Respective\nModes",
           size=3, color="gray40", family="serif") +
  annotate(geom="segment", x=-1.7, xend=-2.45, y=0.025, yend=0.02,
           arrow=arrow(length=unit(4, "pt")), color="gray60" ) +
  annotate(geom="segment", x=-0.75, xend=-0.05, y=0.025, yend=0.02,
           arrow=arrow(length=unit(4, "pt")), color="gray60" ) +
  coord_cartesian(xlim=c(-5,5) ) +
  theme_void() +
  theme(legend.position = "none")

ggsave(filename="plots/laplace_distro.eps",
       width=6, height=2.25, dpi=600,
       device=cairo_ps)
ggsave(filename="plots/laplace_distro.png",
       width=6, height=2.25, dpi=600,
       bg="white", device = ragg::agg_png)



##########################################################
##  Conditional Renyi - Figure 2 in the manuscript
##########################################################

df_order <- data.frame(
  x=c(-4, -2.5, -1.2, 1.75, 3.5, 5.5, 7.25, 9),
  y=0.00 ) |>
  mutate(Text = paste0("italic('X')[(", row_number(), ")]") )

df_d_terms <- data.frame(
  xmin = df_order$x[-8],
  xmax = df_order$x[-1],
  y = 0.02
) |>
  mutate(x = (xmin+xmax)/2,
         Text = paste0("italic('D')[", row_number(), "]"))

df_renyi <- data.frame(
  x=c(-3.0, -1.80, -0.61, 0.80, 2.55, 4.35, 6.35, 8.05),
  y=0.0035,
  xlo = c(df_order$x[2:3], 0, 0, df_order$x[4:7]),
  xhi = c(df_order$x[1:3]+0.05, df_order$x[4:8]-0.05)
) |>
  #mutate(Distro = paste0("Exp(", c("italic(\u03C4)","2*italic(\u03C4)","3*italic(\u03C4)","5*(1-italic(\u03C4))","4*(1-italic(\u03C4))","3*(1-italic(\u03C4))","2*(1-italic(\u03C4))","(1-italic(\u03C4))"), ")"))
  #mutate(Distro = paste0("Exp(", c("*&tau;*","2<i>&tau;</i>","3<i>&tau;</i>","5(1-*&tau;*)","4(1-*&tau;*)","3(1-*&tau;*)","2(1-*&tau;*)","(1-*&tau;*)"), ")"))
  mutate(Distro = c(r"($\text{Exp}(\tau$))",
                    r"($\text{Exp}(2\tau$))",
                    r"($\text{Exp}(3\tau$))",
                    r"($\text{Exp}(5(1-\tau)$))",
                    r"($\text{Exp}(4(1-\tau)$))",
                    r"($\text{Exp}(3(1-\tau)$))",
                    r"($\text{Exp}(2(1-\tau)$))",
                    r"($\text{Exp}((1-\tau)$))") )

options(xdvir.engine = "luatex")

ggplot() +
  ## Draw conditional Renyi results, arrows & exponential labels
  geom_segment(data=df_renyi, aes(x=xlo, xend=xhi, y=y-0.0035, yend=y-0.0035), 
               arrow=arrow(length=unit(4, "pt")), color="gray40" ) +
  geom_latex(data=df_renyi, aes(x=x, y=y+0.0025, label=Distro), 
                size=2.4,  color="gray30", family = "serif" ) + 
                #fill=NA, label.color=NA, label.padding = grid::unit(rep(0,4), "pt")) +
  ## Draw Mode
  annotate(geom="segment", x=-0.05, xend=-0.05, y=-0.004, yend=0.008, color="gray40"  ) +
  annotate(geom="text", x=-0.05, y=-0.0110, label="italic(\u03B8)", size=3, parse=TRUE, family="serif") +
  ## Draw Order Statistics
  geom_point(data=df_order, aes(x=x, y=y) ) +
  geom_text(data=df_order, aes(x=x, y=y-0.015, label=Text), 
            parse=TRUE, hjust=0.3, family="serif", size=3) +
  ## Draw Segments with D-terms
  geom_errorbar(data=df_d_terms, aes(xmin=xmin, xmax=xmax, y=y-0.005), width=0.01) +
  geom_text(data=df_d_terms, aes(x=x, y=y+0.01, label=Text), 
            parse=TRUE,  family="serif", size=3) +
  theme_void() +
  coord_cartesian(ylim=c(-0.030, 0.04))

ggsave(filename="plots/conditionalRenyiDetail.eps",
       width=6, height=1.05, dpi=600,
       device=cairo_pdf)
ggsave(filename="plots/conditionalRenyiDetail.png",
       width=6, height=1.05, dpi=600,
       device = ragg::agg_png,
       bg="white")





