# This experiment created the data to draw the Figure 2.1a in the paper.
# This experiment is a reproduction for the Figure 4 of the paper:
# Pierson, Emma, Sam Corbett-Davies, and Sharad Goel. 
# "Fast threshold tests for detecting discrimination." 
# International conference on artificial intelligence and statistics. PMLR, 2018.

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

load(paste0(input_data_path, 'nyc_stop.RData'))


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




save(fit, file = paste0(output_data_path, "stopBiasOriginal_fitted.Rdata"))

post = rstan::extract(fit)
thresholds <- colMeans(signal_to_p(post$t_i, post$phi, post$delta))

obs <- stops

# Assign thresholds
obs$thresholds <- thresholds


write.csv(obs, paste0(output_data_path,"thres_all.csv"))
