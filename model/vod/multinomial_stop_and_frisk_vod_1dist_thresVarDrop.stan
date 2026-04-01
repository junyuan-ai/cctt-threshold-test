data {
  int<lower=1> N; // number of observations
  int<lower=1> R; // number of suspect races
  int<lower=1> D; // number of counties
  
  int<lower=1,upper=R> r[N]; // race of suspect
  int<lower=1,upper=D> d[N]; // county where stop occurred
  
  real<lower=0,upper=1> base_population_proportions[N];
    int<lower=0> s[N]; // # of searches. ### NOTE: this is actually stop number not search number by the model definition. the multinominal sampling down below create stop numbers.
    int<lower=0> h[N]; // # of successful searches (hits)
    
    int<lower=0> s2[N]; // # of searches at night  ### NOTE: this is actually stop number not search number
    int<lower=0> h2[N]; // # of successful searches (hits) at night
}

parameters {	
  // hyperparameters
  real<lower=0> sigma_t; #standard deviation for the normal the thresholds are drawn from. 
  real<lower=0> sigma_t2; #standard deviation for the normal the night thresholds are drawn from. 
  
  // search thresholds at daylight
  vector[N] t_i;


  // search thresholds at darkness
  vector<lower=0>[N] t2_i;
  
  // parameters for signal distribution
  vector[R] phi_r;
  vector[D-1] phi_d_raw;
  real mu_phi;
  
  vector[R] delta_r; 
  vector[D-1] delta_d_raw;
  real mu_delta;
}

transformed parameters {
  vector[D] phi_d;
  vector[D] delta_d;
  vector[N] phi;
  vector[N] delta;
  vector<lower=0, upper=1>[N] search_rate;
  vector<lower=0, upper=1>[N] search_rate2;
  vector<lower=0, upper=1>[N] hit_rate;
  vector<lower=0, upper=1>[N] hit_rate2;
  real innocent_p_above_threshold;
  real innocent_p_above_threshold2;
  real guilty_p_above_threshold;
  real guilty_p_above_threshold2;
  vector<lower=0, upper=1>[N] theta;
  vector<lower=0, upper=1>[N] theta2;
  vector<lower=0, upper=1>[N] theta_norm;
  vector<lower=0, upper=1>[N] theta_norm2;
  
  
  phi_d[1]      <- 0;
  phi_d[2:D]    <- phi_d_raw;
  delta_d[1]   <- 0;
  delta_d[2:D] <- delta_d_raw;
 
  // for constraint
  vector[D] sd_daylight;
  vector[D] sd_darkness;
  
  
 
  for (i in 1:N) {	
    // phi is the fraction of people of race r, d who are guilty (ie, carrying contraband)
    phi[i]    <- inv_logit(phi_r[r[i]] + phi_d[d[i]]);
    
    // mu is the center of the guilty distribution. 
    delta[i] <- exp(delta_r[r[i]] + delta_d[d[i]]);
    
    guilty_p_above_threshold <- phi[i] * (1 - normal_cdf(t_i[i], delta[i], 1));
    guilty_p_above_threshold2 <- phi[i] * (1 - normal_cdf(t2_i[i] , delta[i], 1));
    innocent_p_above_threshold <- (1 - phi[i]) * (1 - normal_cdf(t_i[i], 0, 1));
    innocent_p_above_threshold2 <- (1 - phi[i]) * (1 - normal_cdf(t2_i[i], 0, 1));
    search_rate[i] = (guilty_p_above_threshold + innocent_p_above_threshold);
    search_rate2[i] = (guilty_p_above_threshold2 + innocent_p_above_threshold2);
    hit_rate[i] = guilty_p_above_threshold / (guilty_p_above_threshold + innocent_p_above_threshold);
    hit_rate2[i] = guilty_p_above_threshold2 / (guilty_p_above_threshold2 + innocent_p_above_threshold2);
    theta[i] = base_population_proportions[i] * search_rate[i];
    theta2[i] = base_population_proportions[i] * search_rate2[i];
   }





    // normalize theta within each county
  for (i in 1:D) {
    vector[R] slice_theta = theta[(R * (i - 1) + 1):(R * i)];
    vector[R] slice_theta2 = theta2[(R * (i - 1) + 1):(R * i)];
    theta_norm[(R * (i - 1) + 1):(R * i)] = slice_theta / sum(slice_theta);
    theta_norm2[(R * (i - 1) + 1):(R * i)] = slice_theta2 / sum(slice_theta2);
  }
  
#  for(i in 1:D){
#    theta_norm[i] <- theta[(R * (i - 1) + 1):(R * i)] / sum(theta[(R * (i - 1) + 1):(R * i)]));
#    theta_norm2[i] <- (theta2[(R * (i - 1) + 1):(R * i)] / sum(theta2[(R * (i - 1) + 1):(R * i)]));
#  }
  
  

  
  // compute sd of thresholds per county across races
  for (j in 1:D) {
    vector[R] t_daylight_race;
    vector[R] t_darkness_race;
  
    for (k in 1:R) {
      int idx = (j - 1) * R + k;
      t_daylight_race[k] = t_i[idx];
      t_darkness_race[k] = t2_i[idx];
    }
  
    sd_daylight[j] = sd(t_daylight_race);
    sd_darkness[j] = sd(t_darkness_race);
  }


}

model {  
  // Draw threshold hyperparameters
  sigma_t ~ normal(0, 1);
  
  // Draw threshold at darkness hyperparameters
  sigma_t2 ~ normal(0, 1);
  #sigma_t_delta ~ normal(0, 1);
  
  // Draw race parameters. Each is centered at a mu, and we allow for inter-race heterogeneity. 
  mu_phi ~ normal(0, 1);#normal(-3, 1);
  mu_delta ~ normal(0, 1);
  
  phi_r    ~ normal(mu_phi, 1);
  delta_r ~ normal(mu_delta, 1);
  
  // Draw department parameters (for un-pinned departments)
  phi_d_raw    ~ normal(0, 0.1);    
  delta_d_raw ~ normal(0, 0.1); 
  
  //thresholds daylight
  t_i ~ normal(0, sigma_t);
  
  //thresholds darkenss
  t2_i ~ normal(0, sigma_t2);
  
  //multinomial probability
  for(i in 1:D){
    s[(R * (i - 1) + 1):(R * i)] ~ multinomial(theta_norm[(R * (i - 1) + 1):(R * i)]);
    s2[(R * (i - 1) + 1):(R * i)] ~ multinomial(theta_norm2[(R * (i - 1) + 1):(R * i)]);

  }
  
  //hit rate
  h ~ binomial(s, hit_rate);
  h2 ~ binomial(s2, hit_rate2);


  // Soft constraint: daylight thresholds should have more variance than darkness thresholds per county
  for (j in 1:D) {
    // Soft constraint: penalize if daylight variability is not greater than darkness
    target += normal_lpdf(sd_daylight[j] - sd_darkness[j] | 0.1, 0.1); 
  }

}



generated quantities {
}

