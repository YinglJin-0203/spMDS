## =============================================================
## Example usage with simulated data
## =============================================================
library(splines)
library(Matrix)
library(igraph)
library(tidyverse)
library(magick)
# splMDS functions
source("R/Helpers.R")
source("R/spMDS.R")
# DMDS
source("Manuscripts/Simulation/Code/dyn_mds.R")
source("Manuscripts/Simulation/Code/lambda_sweep.R")

set.seed(123)

# data
df <- read_rds("Manuscripts/Simulation/Data/Data_P9_T100_N100.rds")
head(df)


# Fit model ---------------------

# dissimilarity
delta_list <- df %>% select(-subject) %>% group_by(time) %>%
  group_map(~cor(.x), method = "spearman")
delta_list <- lapply(delta_list, function(x){1-abs(x)})

## SplMDS ---------------------
# splines basis
nT <- length(delta_list)
K <- 30
P <- dim(delta_list[[1]])[1]
knots <- seq(0, nT, length.out = K - 2)[-c(1, K - 2)]
basis_obj <- bs(1:nT, degree = 3, knots = knots, intercept = TRUE)
phi_list <- lapply(1:nT, function(t) as.numeric(basis_obj[t, ]))


# hyper parameters
# lambda search
lambda_seq <- 10^seq(-2, 2, length.out = 100)  # log-spaced grid
# lambda_vec <- c(0.01, 0.1, 1)
# rho_vec <- c(0.01, 0.1, 1)
#
# df_combo <- expand.grid(lambda_vec = lambda_vec, rho_vec = rho_vec)
# df_combo[ , c('stress', "movement", "time")] <- NA
# df_combo <- tibble(df_combo)
# coords_list <- list()


# loop over rows
# for (i in 1:nrow(df_combo)) {
  # lambda <- df_combo$lambda_vec[i]
  # rho <- df_combo$rho_vec[i]
# lambda <- 1
rho <- 0.01
  # time_i <- system.time({
  #   spMDS_fit <- spMDS(
  #     delta_list = delta_list,
  #     phi_list = phi_list,
  #     penalty_type = "temporal",
  #     P = P, K = K, D = 2,
  #     lambda = lambda, rho = rho,
  #     admm_iter = 15, max_iter = 1000,
  #     tol = 1e-5, verbose = TRUE
  #   )
  # })

  # df_combo[i ,"time"] <- time_i[3]
  # df_combo[i , "stress"] <- tail(spMDS_fit$stress, 1)
  # df_combo[i , "movement"] <- tail(spMDS_fit$movement, 1)
#   coords_list[[i]] <- spMDS_fit$C_list
# }

lcurve_df <- compute_lcurve(
  delta_list = delta_list, phi_list = phi_list,
  P = P, K = K, D = 2,
  lambda_seq = lambda_seq, rho = 1,
  admm_iter = 15, max_iter = 1000, tol = 1e-5,
  warm_start = TRUE, verbose_fit = FALSE,
  penalty_type = "temporal"
)

### L curve --------------------
lcurve_df
plot(log(lcurve_df$lambda), lcurve_df$time, type = "b")
plot(log(lcurve_df$lambda), lcurve_df$stress)
plot(log(lcurve_df$lambda), lcurve_df$movement)
plot(log(lcurve_df$lambda), lcurve_df$stress+lcurve_df$lambda*lcurve_df$movement)

movement_scaled <- log(lcurve_df$movement)
stress_scaled <- log(lcurve_df$stress)
plot(stress_scaled, lcurve_df$movement)

### individual coordinate trajectories --------------
coord_X1 <- t(sapply(spMDS_fit$C_list, function(x)x[1, ]))
coord_X4 <- t(sapply(spMDS_fit$C_list, function(x)x[4, ]))
coord_X7 <- t(sapply(spMDS_fit$C_list, function(x)x[7, ]))

time_id <- 1:25
png("Manuscripts/Simulation/Figures/splMDS_X1.png")
plot(coord_X1[time_id, 1], coord_X1[time_id, 2], type = "l",
     xlab = "c1", ylab = "c2", main = "splMDS, X1, P = 9, K = 30, lambda = 1")
text(coord_X1[time_id, 1], coord_X1[time_id, 2], label = time_id, cex = 0.5)
dev.off()

png("Manuscripts/Simulation/Figures/splMDS_X4.png")
plot(coord_X4[time_id, 1], coord_X4[time_id, 2], type = "l",
     xlab = "c1", ylab = "c2", main = "splMDS, X4, P = 9, K = 30, lambda = 1")
text(coord_X4[time_id, 1], coord_X4[time_id, 2], label = time_id, cex = 0.5)
dev.off()

png("Manuscripts/Simulation/Figures/splMDS_X7.png")
plot(coord_X7[time_id, 1], coord_X7[time_id, 2], type = "l",
     xlab = "c1", ylab = "c2", main = "splMDS, X7, P = 9, K = 30, lambda = 1")
text(coord_X7[time_id, 1], coord_X7[time_id, 2], label = time_id, cex = 0.5)
dev.off()


### save results ---------------------------
# results_l1 <- df_combo
# coords_l1 <- coords_list
# results_temp <- df_combo
# coords_temp <- coords_list
#
# saveRDS(results_l1, file="Manuscripts/Simulation/Data/sim_result_l1.rds")
# saveRDS(coords_l1, file="Manuscripts/Simulation/Data/sim_coord_l1.rds")
#
# saveRDS(results_temp, file="Manuscripts/Simulation/Data/sim_result_temp.rds")
# saveRDS(coords_temp, file="Manuscripts/Simulation/Data/sim_coord_temp.rds")

# results_l1$penalty = "l1"
# results_temp$penalty = "temporal"
#
# library(kableExtra)
#
# left_join(results_l1, results_temp, by = c("lambda_vec", "rho_vec"), suffix = c("_l1", "_temp") ) %>%
#   select(time_l1, time_temp) %>%
#   kable() %>%
#   kable_styling()
#
#
# results_l1$stress

## DMDS -------------


sim_list <- df %>% select(-subject) %>% group_by(time) %>%
  group_map(~cor(.x), method = "spearman")

# time_dmds <- system.time({
#   dmds_fit <- dyn_mds(sim_list, lambda = 0.01, d = 2)
# })


lcurve_df_dmds <- lambda_sweep(sim_list, lambdas = lambda_seq, d=2)

### lcurve ---------------
plot(log(lcurve_df_dmds$lambda), lcurve_df_dmds$time)




coord_X1 <- t(sapply(dmds_fit$embeddings, function(x)x[1, ]))
coord_X4 <- t(sapply(dmds_fit$embeddings, function(x)x[4, ]))
coord_X7 <- t(sapply(dmds_fit$embeddings, function(x)x[7, ]))


png("Manuscripts/Simulation/Figures/splMDS_X1.png")
plot(coord_X1[time_id, 1], coord_X1[time_id, 2], type = "l",
     xlab = "c1", ylab = "c2", main = "DMDS, X1, P = 9, K = 30, lambda = 0.01")
text(coord_X1[time_id, 1], coord_X1[time_id, 2], label = time_id, cex = 0.5)
dev.off()

png("Manuscripts/Simulation/Figures/splMDS_X4.png")
plot(coord_X4[time_id, 1], coord_X4[time_id, 2], type = "l",
     xlab = "c1", ylab = "c2", main = "splMDS, X4, P = 9, K = 30, lambda = 1")
text(coord_X4[time_id, 1], coord_X4[time_id, 2], label = time_id, cex = 0.5)
dev.off()

png("Manuscripts/Simulation/Figures/splMDS_X7.png")
plot(coord_X7[time_id, 1], coord_X7[time_id, 2], type = "l",
     xlab = "c1", ylab = "c2", main = "splMDS, X7, P = 9, K = 30, lambda = 1")
text(coord_X7[time_id, 1], coord_X7[time_id, 2], label = time_id, cex = 0.5)
dev.off()


## compare -------------

# time
png("Manuscripts/Simulation/Figures/compare_time.png")
plot(log(lcurve_df$lambda), lcurve_df$time, type = "b", pch = 20, col = "blue", cex = 0.5,
     xlab = "log(lambda)", ylab = " ", main = "Computation time (seconds)")
points(log(lcurve_df_dmds$lambda), lcurve_df_dmds$time, pch = 20, col = "darkgreen", cex = 0.5)
dev.off()

# stress
png("Manuscripts/Simulation/Figures/compare_stress.png")
plot(log(lcurve_df$lambda), lcurve_df$stress, type = "b", pch = 20, col = "blue", cex = 0.5,
     xlab = "log(lambda)", ylab = " ", main = "Stress")
points(log(lcurve_df_dmds$lambda), lcurve_df_dmds$stress, pch = 20, col = "darkgreen", cex = 0.5)
dev.off()

# movement
png("Manuscripts/Simulation/Figures/compare_movement.png")
plot(log(lcurve_df_dmds$lambda), lcurve_df_dmds$movement,  type = "b", pch = 20, col = "darkgreen", cex = 0.5,
     xlab = "log(lambda)", ylab = " ", main = "Movement")
points(log(lcurve_df$lambda), lcurve_df$movement, pch = 20, col = "blue", cex = 0.5)
dev.off()

plot(lcurve_df_dmds$stress, lcurve_df_dmds$movement)

## Example network -------------------

# DMDS network with large lambda
dmds_fit <- dyn_mds(sim_list, lambda = lambda_seq[72], d = 2)
dmds_fit$embeddings

inet <- make_empty_graph(n=P, directed = F)
net_list <- list()

for (t in seq_len(nT)) {
  # layout_mat <- coords_l1[[5]][[t]]
  layout_mat <- dmds_fit$embeddings[[t]]
  png(filename = "Manuscripts/Simulation/Figures/snapshot.png")
  plot(inet, layout = layout_mat,
       vertex.size = 30,
       vertex.label.cex = 2,
       vertex.label.color = "black",
       main = paste0("DMDS, t = ", t, " lambda = ", round(lambda_seq[72],2))
  )
  dev.off()

  net_list[[t]] <- image_read("Manuscripts/Simulation/Figures/snapshot.png")
}


## animate at 2 frames per second
net_gif <- image_animate(image_join(net_list), fps = 2)

## view animated image
net_gif

## save to disk
image_write(image = net_gif,
            path = "Manuscripts/Simulation/Figures/GIF_N100_P9_T100_lambda0.1_rho0.1_temporal.gif")


# stress and regularization
## stress
stress_total <- 0
for (t in 1:nT) {
  Ct <- spMDS_fit$C_list[[t]]
  d_t <- as.matrix(dist(Ct))
  delta_t <- delta_list[[t]]
  idx_upper <- upper.tri(delta_t, diag = TRUE)
  stress_total <- stress_total + sum((delta_t[idx_upper] - d_t[idx_upper])^2)
}
stress_total

# penalization
sum(abs(spMDS_fit$B))

# movement
movement <- sum(sapply(2:nT, function(t) sum((spMDS_fit$C_list[[t]] - spMDS_fit$C_list[[t-1]])^2)))
movement

#### Detail Inspection ####
# compare actual corrlation, observed correlation, distance

vars <- setdiff(colnames(df), c("time", "subject"))

# get all unique pairs
pairs <- combn(vars, 2, simplify = FALSE)

# compute correlation for each pair at each time point
cor_df <- map_dfr(pairs, function(pair) {
  df %>%
    group_by(time) %>%
    summarise(
      var1        = pair[1],
      var2        = pair[2],
      correlation = cor(.data[[pair[1]]], .data[[pair[2]]],
                        use = "pairwise.complete.obs"),
      .groups = "drop"
    )
}) %>%
  select(time, var1, var2, correlation) %>%  # reorder columns
  arrange(time, var1, var2)                  # sort by time then variable pair

head(cor_df)

# compute euclidean distance for each pair at each time point
dist_df <- map_dfr(seq_along(spMDS_fit$C_list), function(t_idx) {
  coords <- spMDS_fit$C_list[[t_idx]]
  rownames(coords) <- paste0("V", 1:P)

  map_dfr(pairs, function(pair) {
    coord1 <- coords[pair[1], ]
    coord2 <- coords[pair[2], ]
    dist   <- sqrt(sum((coord1 - coord2)^2))

    data.frame(
      time     = t_idx-1,   # your vector of unique time points
      var1     = pair[1],
      var2     = pair[2],
      distance = dist
    )
  })
})

# join with the correlation data frame
cor_df <- cor_df %>%
  left_join(dist_df, by = c("time", "var1", "var2"))

head(cor_df)


cor_df %>%
  ggplot()+
  # geom_line(aes(x=time, y=correlation))+
  geom_line(aes(x=time, y=distance))+
  facet_grid(rows = vars(var1), cols = vars(var2))

