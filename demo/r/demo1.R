library(R.matlab)

source("../../scripts/r/buoyancy_potential_work.R")

#### 1. Upload data ####
# These Argo profiles were interpolated to a value of -10 m.

iargo <- 3

profiles <- c(
  "D5903264_520.mat", # every 2 m
  "D1900039_112.mat", # every 10 m
  "D1900044_079.mat"  # varies across the profile
)

#### 2. Define variables ####
mat <- readMat(paste0("../data/", profiles[iargo]))
z <- rev(as.vector(mat$z))
rho <- rev(as.vector(mat$rho))

#### 3. Compute the Work done by buoyancy ####
data <- buoyancy_potential_work(rho, z)

#### 4. Figures ####
plot(rho, z, type = "l", col = "blue", lwd = 2,
     xlab = expression(Density ~ (kg ~ m^{-3})), ylab = "Depth (m)")
axis(1, col.axis = "blue", col = "blue")  # eje x en azul
title(xlab = expression(Density ~ (kg ~ m^{-3})), col.lab = "blue")

plot(data$WB, data$z, type = "l", col = "red", lwd = 2,
     xlab = expression(Work ~ (J ~ m^{-3})), ylab = "Depth (m)")
axis(1, col.axis = "red", col = "red")  # eje x rojo
title(xlab = expression(Work ~ (J ~ m^{-3})), col.lab = "red")

