rm(list = ls())

#---------Set your working directory-----
setwd("")

 
n_run <- 100 # you can set n_run to 1 to save time (both npi_sim.R and plot_allResult_adopted.R use the n_run set here)

# Run npi_sim.R to simulate and write outputs
source("npi_sim.R")

# Run plot_allResult_adopted.R to generate figures
source("plot_allResult_adopted.R")
