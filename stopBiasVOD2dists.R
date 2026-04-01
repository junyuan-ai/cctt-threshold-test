# This experiment created the data to draw the Figure 1 in the paper.
# This experiment reveals the limitation that the estimated risk distributions 
# between daylight and darkness(during the inter-twilight) are very different.

library(groundhog)
groundhog.library("
    rstan
    dplyr
    ggplot2
    reshape2
    matrixStats
    scales
    knitr
    tikzDevice
    ","2025-08-08")


opts_chunk$set(dev = 'pdf')
rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores(), tikzDefaultEngine = 'xetex')
theme_set(theme_light(base_size = 8))



base_path <- "./"
input_data_path <- paste0(base_path, "/data/input/")
model_path <- paste0(base_path, "/model/") 
output_data_path <- paste0(base_path, "/data/output/") 



model <- stan_model(file = paste0(model_path, 'original/', 'multinomial_stop_and_frisk.stan'))


#################### below is repeating the original with daylight data only


load(paste0(input_data_path, 'nyc_stop_vodDaylight.RData'))


stan_data = with(stops, list(
  N = nrow(stops),
  D = length(unique(location_variable)),
  R = length(unique(race)),
  d = as.integer(location_variable),
  r = as.integer(race),
  base_population_proportions = base_population,
  s = num_stops,
  h = num_hits
))


fit <- sampling(
  model, data = stan_data, iter=5000,
  init = 'random', chains=5,
  cores=5, refresh=50, warmup = 2500,
  control = list(adapt_delta = 0.95,
                 max_treedepth = 12,
                 adapt_engaged = TRUE))



save(fit, file = paste0(output_data_path, "stopBiasVODdaylight_fitted.Rdata"))

post1 = rstan::extract(fit)
thresholds_day <- colMeans(signal_to_p(post1$t_i, post1$phi, post1$delta))



#################### below is repeating the original test with darkness data only

load(paste0(input_data_path, 'nyc_stop_vodDarkness.RData'))


stan_data = with(stops, list(
  N = nrow(stops),
  D = length(unique(location_variable)),
  R = length(unique(race)),
  d = as.integer(location_variable),
  r = as.integer(race),
  base_population_proportions = base_population,
  s = num_stops,
  h = num_hits
))


fit <- sampling(
  model, data = stan_data, iter=5000,
  init = 'random', chains=5,
  cores=5, refresh=50, warmup = 2500,
  control = list(adapt_delta = 0.95,
                 max_treedepth = 12,
                 adapt_engaged = TRUE))



save(fit, file = paste0(output_data_path, "stopBiasVODdarkness_fitted.Rdata"))

post0 = rstan::extract(fit)
thresholds_night <- colMeans(signal_to_p(post0$t_i, post0$phi, post0$delta))


###################
obs <- stops


# Assign thresholds
obs$thresholds_day <- thresholds_day
obs$thresholds_night <- thresholds_night


write.csv(obs, paste0(output_data_path,"output_thres_filtered.csv"))
