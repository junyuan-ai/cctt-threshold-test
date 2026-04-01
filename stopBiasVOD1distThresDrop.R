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



model <- stan_model(file = paste0(model_path, 'vod/', 'multinomial_stop_and_frisk_vod_1dist_thresDrop.stan'))

load(paste0(input_data_path, 'nyc_stop_vodDaylightDarkness.RData'))



stan_data = with(stops, list(
      N = nrow(stops),
      D = length(unique(location_variable)),
      R = length(unique(race)),
      d = as.integer(location_variable),
      r = as.integer(race),
      base_population_proportions = base_population,
      s = num_stops_daylight,
      h = num_hits_daylight,
      s2 = num_stops_darkness,
      h2 = num_hits_darkness
))

fit <- sampling(
  model, data = stan_data, iter=5000,
  init = 'random', chains=5,
  cores=5, refresh=50, warmup = 2500,
  control = list(adapt_delta = 0.95,
                 max_treedepth = 12,
                 adapt_engaged = TRUE))



post = rstan::extract(fit)

save(fit, file = paste0(output_data_path, "stopBiasVOD1distThresDrop_fitted.Rdata"))


obs <- stops


# Compute threshold probabilities
thresholds_day <- colMeans(signal_to_p(post$t_i, post$phi, post$delta))
thresholds_night <- colMeans(signal_to_p(post$t_i - post$t_delta_i, post$phi, post$delta))


# Assign thresholds
obs$thresholds_day <- thresholds_day
obs$thresholds_night <- thresholds_night


write.csv(obs, paste0(output_data_path, "thres_day_night_constraint.csv"))