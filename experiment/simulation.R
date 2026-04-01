# packages
library(cmdstanr)
library(posterior)
library(dplyr)
library(tidyr)
library(ggplot2)

set.seed(42)

# ----- CONFIG -----
P <- 30                        # precincts
groups <- c("White","Black")  # groups
G <- length(groups)
lambda_exp <- 1500             # exposures per (g,p,period)
sigma <- 1.0                   # fixed latent sd

# ----- helpers -----
logit <- function(x) log(x/(1-x))
inv_logit <- function(x) 1/(1+exp(-x))

# Expectation of inv_logit(L) over truncated Normal(L|mu, sigma, lower=c)
# We'll compute exact during simulation via 1D quadrature in R for ground truth.
trunc_logistic_normal_mean <- function(mu, sigma, c, n=200) {
  # denominator = P(L > c)
  denom <- max(1e-9, 1 - pnorm((c - mu)/sigma))
  a <- c
  b <- mu + 6*sigma   # match Stan (mu+6σ instead of +8σ)
  
  if (a >= b) {
    return(1 / (1 + exp(-b)))  # inv_logit(b)
  } else {
    xs <- seq(a, b, length.out = n)
    dens <- dnorm(xs, mean=mu, sd=sigma)
    num <- sum(1/(1+exp(-xs)) * dens) * (b-a)/(n-1)
    return(num / denom)
  }
}


# ----- Ground truth generation -----
precinct_id <- 1:P
expand <- expand.grid(p = precinct_id, g = groups, period = c("day","night"), KEEP.OUT.ATTRS = FALSE)

# True latent mu per (g,p), shared across day/night
mu_true <- matrix(rnorm(P*G, mean=0.5, sd=0.6), nrow=P, ncol=G,
                  dimnames = list(precinct_id, groups))

# Day thresholds & racial gaps per precinct
k_day_true <- matrix(NA_real_, nrow=P, ncol=G, dimnames = list(precinct_id, groups))  # logit-threshold location
t_day_true <- matrix(NA_real_, nrow=P, ncol=G, dimnames = list(precinct_id, groups))
delta_gap <- runif(P, 0.05, 0.15) # race gap on prob scale approx

for (p in precinct_id) {
  base_t <- runif(1, 0.35, 0.55)
  # randomly assign which race is disadvantaged (lower threshold)
  disadv_black <- sample(c(TRUE,FALSE), 1)
  if (disadv_black) {
    t_day_true[p,"Black"] <- pmax(0.02, base_t - delta_gap[p])
    t_day_true[p,"White"] <- base_t
  } else {
    t_day_true[p,"White"] <- pmax(0.02, base_t - delta_gap[p])
    t_day_true[p,"Black"] <- base_t
  }
  k_day_true[p,] <- logit(t_day_true[p,])
}

# Night monotone decay per (g,p)
decay_true <- matrix(runif(P*G, 0.03, 0.10), nrow=P, ncol=G,
                     dimnames = list(precinct_id, groups))
k_night_true <- k_day_true - decay_true
t_night_true <- inv_logit(k_night_true)

# Simulate counts
sim_rows <- list()
for (p in precinct_id) {
  for (g in groups) {
    for (period in c("day","night")) {
      N <- rpois(1, lambda_exp)
      mu <- mu_true[p,g]
      k  <- if (period=="day") k_day_true[p,g] else k_night_true[p,g]
      t  <- inv_logit(k)
      # stop rate = P(L > k)
      stop_rate <- 1 - pnorm((k - mu)/sigma)
      S <- rbinom(1, size=N, prob=stop_rate)
      # hit rate = E[sigmoid(L) | L>k]
      qhat <- trunc_logistic_normal_mean(mu, sigma, k)
      H <- if (S>0) rbinom(1, size=S, prob=qhat) else 0
      sim_rows[[length(sim_rows)+1]] <- data.frame(
        p=p, g=g, period=period, N=N, S=S, H=H,
        mu_true=mu, t_true=t, k_true=k
      )
    }
  }
}
dat <- bind_rows(sim_rows)

# Quick glance
head(dat)






stan_m1 <- "
functions {
  // Integrand for E[inv_logit(L)] over truncated Normal
  real integrand_inv_logit_normal(real l,
                                  real xc,
                                  array[] real theta,
                                  data array[] real x_r,
                                  data array[] int  x_i) {
    real mu = theta[1];
    real sigma = theta[2];
    return inv_logit(l) * exp(normal_lpdf(l | mu, sigma));
  }

  real tail_stop_rate(real mu, real sigma, real k) {
    return 1 - normal_cdf(k | mu, sigma);
  }

  // Safe version with guard for a >= b
  real hit_rate_given_tail(real mu, real sigma, real k,
                           data array[] real x_r,
                           data array[] int  x_i) {
    real denom = fmax(1e-9, 1 - normal_cdf(k | mu, sigma));
    real a = k;
    real b = mu + 6 * sigma;   // tighter upper bound to avoid tail instability
    
    if (a >= b) {
      // If threshold is beyond integration bound, approximate by sigmoid at b
      return inv_logit(b);
    } else {
      array[2] real theta;
      theta[1] = mu;
      theta[2] = sigma;
      real num = integrate_1d(integrand_inv_logit_normal, a, b, theta, x_r, x_i);
      return num / denom;
    }
  }
}


data {
  int<lower=1> P;
  int<lower=1> G;
  int<lower=1> R;
  array[R] int<lower=1,upper=P> p_idx;
  array[R] int<lower=1,upper=G> g_idx;
  array[R] int<lower=0,upper=1> is_day;
  array[R] int<lower=0> N;
  array[R] int<lower=0> S;
  array[R] int<lower=0> H;
  real<lower=0> sigma;
  
  // empty data-only arrays for integrate_1d
  array[0] real x_r;
  array[0] int  x_i;
}
parameters {
  vector[P*G] mu_day;
  vector[P*G] mu_night;
  vector[P*G] k_day;
  vector[P*G] k_night;
}
model {
  mu_day ~ normal(0, 1.5);
  mu_night ~ normal(0, 1.5);
  k_day ~ normal(0, 2);
  k_night ~ normal(0, 2);
  
  for (r in 1:R) {
    int pg = (p_idx[r]-1)*G + g_idx[r];
    real mu = is_day[r] ? mu_day[pg] : mu_night[pg];
    real k  = is_day[r] ? k_day[pg]  : k_night[pg];
    
    real stop_rate = 1 - normal_cdf(k | mu, sigma);
    stop_rate = fmax(1e-9, fmin(1-1e-9, stop_rate));
    S[r] ~ binomial(N[r], stop_rate);
    
    if (S[r] > 0) {
      real q = hit_rate_given_tail(mu, sigma, k, x_r, x_i);
      q = fmax(1e-9, fmin(1-1e-9, q));
      H[r] ~ binomial(S[r], q);
    }
  }
}
generated quantities {
  matrix[P,G] mu_day_mat;
  matrix[P,G] mu_night_mat;
  matrix[P,G] diff_mu;      // signed difference (night - day)
  real mean_diff;           // average difference across all P*G
  real decay_fraction;      // fraction with negative difference
  
  for (pg in 1:(P*G)) {
    int p = (pg - 1) / G + 1;
    int g = (pg - 1) % G + 1;
    mu_day_mat[p,g]   = mu_day[pg];
    mu_night_mat[p,g] = mu_night[pg];
    diff_mu[p,g]      = mu_night[pg] - mu_day[pg];
  }
  
}
"



stan_m2 <- "
functions {
  // Integrand for E[inv_logit(L)] over truncated Normal
  real integrand_inv_logit_normal(real l,
                                  real xc,
                                  array[] real theta,
                                  data array[] real x_r,
                                  data array[] int  x_i) {
    real mu = theta[1];
    real sigma = theta[2];
    return inv_logit(l) * exp(normal_lpdf(l | mu, sigma));
  }

  real tail_stop_rate(real mu, real sigma, real k) {
    return 1 - normal_cdf(k | mu, sigma);
  }

  // Safe version with guard for a >= b
  real hit_rate_given_tail(real mu, real sigma, real k,
                           data array[] real x_r,
                           data array[] int  x_i) {
    real denom = fmax(1e-9, 1 - normal_cdf(k | mu, sigma));
    real a = k;
    real b = mu + 6 * sigma;   // tighter upper bound to avoid tail instability
    
    if (a >= b) {
      // If threshold is beyond integration bound, approximate by sigmoid at b
      return inv_logit(b);
    } else {
      array[2] real theta;
      theta[1] = mu;
      theta[2] = sigma;
      real num = integrate_1d(integrand_inv_logit_normal, a, b, theta, x_r, x_i);
      return num / denom;
    }
  }
}


data {
  int<lower=1> P;
  int<lower=1> G;
  int<lower=1> R;
  array[R] int<lower=1,upper=P> p_idx;
  array[R] int<lower=1,upper=G> g_idx;
  array[R] int<lower=0,upper=1> is_day;
  array[R] int<lower=0> N;
  array[R] int<lower=0> S;
  array[R] int<lower=0> H;
  real<lower=0> sigma;

  // empty data-only arrays for integrate_1d
  array[0] real x_r;
  array[0] int  x_i;
}
parameters {
  vector[P*G] mu;                 // shared across day/night
  vector[P*G] k_day;              // day logit-thresholds
  vector<lower=0>[P*G] decay;     // monotone decay on logit scale (>= 0)
}
transformed parameters {
  vector[P*G] k_night;
  k_night = k_day - decay;
}
model {
  mu ~ normal(0, 1.5);
  k_day ~ normal(0, 2);
  decay ~ normal(0.2, 0.4);  // truncated at 0 by declaration

  for (r in 1:R) {
    int pg = (p_idx[r]-1)*G + g_idx[r];
    real k = is_day[r] ? k_day[pg] : k_night[pg];

    real stop_rate = 1 - normal_cdf(k | mu[pg], sigma);
    stop_rate = fmax(1e-9, fmin(1-1e-9, stop_rate));
    S[r] ~ binomial(N[r], stop_rate);

    if (S[r] > 0) {
      real q = hit_rate_given_tail(mu[pg], sigma, k, x_r, x_i);
      q = fmax(1e-9, fmin(1-1e-9, q));
      H[r] ~ binomial(S[r], q);
    }
  }
}

generated quantities {
  matrix[P,G] t_day;
  matrix[P,G] t_night;
  for (pg in 1:(P*G)) {
    int p = (pg - 1) / G + 1;
    int g = (pg - 1) % G + 1;
    t_day[p,g]   = inv_logit(k_day[pg]);
    t_night[p,g] = inv_logit(k_night[pg]);
  }

}


"



# index maps
p_map <- setNames(seq_len(P), precinct_id)
g_map <- setNames(seq_len(G), groups)

stan_data <- list(
  P = P,
  G = G,
  R = nrow(dat),
  p_idx = p_map[as.character(dat$p)],
  g_idx = g_map[dat$g],
  is_day = as.integer(dat$period=="day"),
  N = dat$N,
  S = dat$S,
  H = dat$H,
  sigma = sigma,
  x_r = numeric(0),   # empty real array
  x_i = integer(0)    # empty int array
)


# write & compile
m1_file <- write_stan_file(stan_m1)
m2_file <- write_stan_file(stan_m2)


mod1 <- cmdstan_model(m1_file)
mod2 <- cmdstan_model(m2_file)

# fit
fit1 <- mod1$sample(data = stan_data, chains=4, parallel_chains=4, iter_warmup=800, iter_sampling=800, refresh=200)
fit2 <- mod2$sample(data = stan_data, chains=4, parallel_chains=4, iter_warmup=800, iter_sampling=800, refresh=200)

draws1 <- fit1$draws()
draws2 <- fit2$draws()

# ----- Extract posterior means -----
# M1: thresholds per (p,g,period) on logit scale (k_day, k_night) not exported, so compute from params
summ1 <- fit1$summary()
# helper to rebuild per-cell vectors
PG <- P*G
idx_df <- expand.grid(p=precinct_id, g=groups, KEEP.OUT.ATTRS = FALSE)
idx_df$pg <- seq_len(PG)

# Posterior means:
mu_day_hat    <- matrix(NA_real_, nrow=P, ncol=G); mu_night_hat <- mu_day_hat
k_day_hat     <- matrix(NA_real_, nrow=P, ncol=G); k_night_hat  <- k_day_hat

mu_day_hat[]    <- matrix(subset(summ1, grepl('^mu_day\\[', variable))$mean, nrow=P, byrow=TRUE)
mu_night_hat[]  <- matrix(subset(summ1, grepl('^mu_night\\[', variable))$mean, nrow=P, byrow=TRUE)
k_day_hat[]     <- matrix(subset(summ1, grepl('^k_day\\[', variable))$mean, nrow=P, byrow=TRUE)
k_night_hat[]   <- matrix(subset(summ1, grepl('^k_night\\[', variable))$mean, nrow=P, byrow=TRUE)

t_day_hat_m1   <- inv_logit(k_day_hat)
t_night_hat_m1 <- inv_logit(k_night_hat)

# M2: we already have t_day, t_night in generated quantities
summ2 <- fit2$summary()
mu_hat_m2 <- matrix(subset(summ2, grepl('^mu\\[', variable))$mean, nrow=P, byrow=TRUE)
t_day_hat_m2   <- matrix(subset(summ2, grepl('^t_day\\[', variable))$mean, nrow=P, byrow=TRUE)
t_night_hat_m2 <- matrix(subset(summ2, grepl('^t_night\\[', variable))$mean, nrow=P, byrow=TRUE)
decay_hat_m2   <- matrix(subset(summ2, grepl('^decay\\[', variable))$mean, nrow=P, byrow=TRUE)

# ----- Metrics -----
# MAE of thresholds
mae <- function(a,b) mean(abs(a-b))
MAE_day_m1   <- mae(as.numeric(t_day_hat_m1),   as.numeric(t_day_true))
MAE_night_m1 <- mae(as.numeric(t_night_hat_m1), as.numeric(t_night_true))
MAE_day_m2   <- mae(as.numeric(t_day_hat_m2),   as.numeric(t_day_true))
MAE_night_m2 <- mae(as.numeric(t_night_hat_m2), as.numeric(t_night_true))

cat(sprintf("MAE thresholds  (day):   M1=%.3f, M2=%.3f\n", MAE_day_m1, MAE_day_m2))
cat(sprintf("MAE thresholds (night):  M1=%.3f, M2=%.3f\n", MAE_night_m1, MAE_night_m2))
cat(sprintf("Decay correlation (logit scale): r=%.3f\n", cor(true_decay, hat_decay)))




# ----- Posterior draws (full samples) for CI-based bias detection -----
# Convention:
#   *_hat_*   = posterior means (scalars/matrices)
#   *_draws_* = full posterior samples as arrays [draws × P × G]

# M1: thresholds are k_day, k_night on logit scale -> transform to prob
k_day_draws_m1   <- posterior::as_draws_matrix(fit1$draws("k_day"))     # [draws × (P*G)]
k_night_draws_m1 <- posterior::as_draws_matrix(fit1$draws("k_night"))   # [draws × (P*G)]

t_day_draws_m1_mat   <- apply(k_day_draws_m1,   2, inv_logit)  # still [draws × (P*G)]
t_night_draws_m1_mat <- apply(k_night_draws_m1, 2, inv_logit)

# Reshape to [draws × P × G] in (p-major, g-minor) order matching Stan's k_day[1..P*G]
n_draws_m1 <- nrow(t_day_draws_m1_mat)
t_day_draws_m1 <- array(t_day_draws_m1_mat,   dim = c(n_draws_m1, P, G),
                        dimnames = list(NULL, paste0("prec", 1:P), groups))
t_night_draws_m1 <- array(t_night_draws_m1_mat, dim = c(n_draws_m1, P, G),
                          dimnames = list(NULL, paste0("prec", 1:P), groups))

# M2: t_day and t_night are already probabilities in generated quantities
t_day_draws_m2_mat   <- posterior::as_draws_matrix(fit2$draws("t_day"))     # [draws × (P*G)]
t_night_draws_m2_mat <- posterior::as_draws_matrix(fit2$draws("t_night"))   # [draws × (P*G)]

n_draws_m2 <- nrow(t_day_draws_m2_mat)
t_day_draws_m2 <- array(t_day_draws_m2_mat,   dim = c(n_draws_m2, P, G),
                        dimnames = list(NULL, paste0("prec", 1:P), groups))
t_night_draws_m2 <- array(t_night_draws_m2_mat, dim = c(n_draws_m2, P, G),
                          dimnames = list(NULL, paste0("prec", 1:P), groups))







# ----- Distribution invariance check for M1 
# If M1 were distribution-invariant, mu_night - mu_day ~ 0 for all (p,g).
diff_mu_hat_m1 <- as.numeric(mu_night_hat - mu_day_hat)

cat(sprintf("M1 mean drift in mu (night - day): %.4f (sd=%.4f)\n",
            mean(diff_mu_hat_m1), sd(diff_mu_hat_m1)))

df_diff <- data.frame(diff_mu = diff_mu_hat_m1)
ggplot(df_diff, aes(x = diff_mu)) +
  geom_histogram(bins = 30, alpha = 0.7) +
  geom_vline(xintercept = 0, linetype = 2) +
  labs(title = "M1: Drift in latent mu (night - day)",
       x = "Difference (mu_night - mu_day)", y = "Count")





# Bias-gap error (White minus Black)
white_idx <- match("White", groups)
black_idx <- match("Black", groups)

gap_true_day   <- t_day_true[, white_idx] - t_day_true[, black_idx]
gap_true_night <- t_night_true[, white_idx] - t_night_true[, black_idx]
gap_hat_m1_day   <- t_day_hat_m1[, white_idx] - t_day_hat_m1[, black_idx]
gap_hat_m1_night <- t_night_hat_m1[, white_idx] - t_night_hat_m1[, black_idx]
gap_hat_m2_day   <- t_day_hat_m2[, white_idx] - t_day_hat_m2[, black_idx]
gap_hat_m2_night <- t_night_hat_m2[, white_idx] - t_night_hat_m2[, black_idx]


gap_mae_m1 <- mean(abs(gap_hat_m1_day - gap_true_day) + abs(gap_hat_m1_night - gap_true_night))/2
gap_mae_m2 <- mean(abs(gap_hat_m2_day - gap_true_day) + abs(gap_hat_m2_night - gap_true_night))/2
cat(sprintf("Bias-gap MAE:   M1=%.3f, M2=%.3f\n", gap_mae_m1, gap_mae_m2))

# Decay recovery (M2)
true_decay <- as.numeric(k_day_true - k_night_true)  # on logit scale, positive
hat_decay  <- as.numeric(decay_hat_m2)
cat(sprintf("Decay correlation (logit scale): r=%.3f\n", cor(true_decay, hat_decay)))





# ----- Plots -----

# MAE comparison
df_mae <- tibble(
  metric = c("MAE day","MAE night"),
  M1 = c(MAE_day_m1, MAE_night_m1),
  M2 = c(MAE_day_m2, MAE_night_m2)
) %>%
  pivot_longer(-metric, names_to="model", values_to="value")

ggplot(df_mae, aes(metric, value, fill=model)) +
  geom_col(position="dodge") +
  ylab("MAE (threshold)") + ggtitle("Threshold recovery")

# Decay recovery (M2 only)
df_decay <- data.frame(true=true_decay, est=hat_decay)
ggplot(df_decay, aes(true, est)) +
  geom_point(alpha=0.6) +
  geom_abline(linetype=2) +
  ggtitle("Decay recovery (logit scale)") +
  xlab("True decay") + ylab("Estimated decay (M2)")


# ----- Posterior draws extraction for M1 thresholds -----
# k_day/k_night are on logit scale -> convert to prob scale
k_day_draws_m1   <- posterior::as_draws_matrix(fit1$draws("k_day"))
k_night_draws_m1 <- posterior::as_draws_matrix(fit1$draws("k_night"))

t_day_draws_m1_mat   <- apply(k_day_draws_m1,   2, inv_logit)
t_night_draws_m1_mat <- apply(k_night_draws_m1, 2, inv_logit)

n_draws <- nrow(t_day_draws_m1_mat)
n_pg    <- P       # number of precincts
n_g     <- G       # number of groups (White, Black)

# reshape into [draws × precinct × group]
t_day_draws_m1 <- array(t_day_draws_m1_mat,   dim = c(n_draws, n_pg, n_g),
                        dimnames = list(NULL, paste0("prec", 1:n_pg), groups))
t_night_draws_m1 <- array(t_night_draws_m1_mat, dim = c(n_draws, n_pg, n_g),
                          dimnames = list(NULL, paste0("prec", 1:n_pg), groups))

# now compute day gaps (White - Black) from posterior draws
gap_draws_m1_day <- t_day_draws_m1[, , "White"] - t_day_draws_m1[, , "Black"]
dim(gap_draws_m1_day)  # [draws × precincts]



# --- Bias detection from posterior draws (CI-based rule)
tau <- 0.05

# Ground truth gaps (prob scale)
white_idx <- match("White", groups)
black_idx <- match("Black", groups)
gap_true_day   <- t_day_true[, white_idx]   - t_day_true[, black_idx]
gap_true_night <- t_night_true[, white_idx] - t_night_true[, black_idx]
biased_true_day   <- abs(gap_true_day)   > tau
biased_true_night <- abs(gap_true_night) > tau

# Helper: CI per column of [draws × precincts]
ci_bounds <- function(draws_mat, level = 0.95) {
  stopifnot(length(dim(draws_mat)) == 2)
  apply(draws_mat, 2, quantile, probs = c((1 - level)/2, 1 - (1 - level)/2))
}

# Gaps (White - Black) from draws, shape: [draws × precincts]
gap_draws_m1_day   <- t_day_draws_m1[, , "White"]   - t_day_draws_m1[, , "Black"]
gap_draws_m1_night <- t_night_draws_m1[, , "White"] - t_night_draws_m1[, , "Black"]
gap_draws_m2_day   <- t_day_draws_m2[, , "White"]   - t_day_draws_m2[, , "Black"]
gap_draws_m2_night <- t_night_draws_m2[, , "White"] - t_night_draws_m2[, , "Black"]

# 95% CIs per precinct
ci_m1_day   <- ci_bounds(gap_draws_m1_day)
ci_m1_night <- ci_bounds(gap_draws_m1_night)
ci_m2_day   <- ci_bounds(gap_draws_m2_day)
ci_m2_night <- ci_bounds(gap_draws_m2_night)

# Conservative rule: biased iff CI entirely outside [-tau, tau]
declare_biased <- function(ci2xP, tau) {
  (ci2xP[1, ] >  tau) | (ci2xP[2, ] < -tau)
}

pred_m1_day   <- declare_biased(ci_m1_day,   tau)
pred_m1_night <- declare_biased(ci_m1_night, tau)
pred_m2_day   <- declare_biased(ci_m2_day,   tau)
pred_m2_night <- declare_biased(ci_m2_night, tau)

# Metrics
metrics <- function(pred, truth) {
  TP <- sum(pred & truth); FP <- sum(pred & !truth); FN <- sum(!pred & truth)
  precision <- TP / (TP + FP + 1e-9)
  recall    <- TP / (TP + FN + 1e-9)
  F1        <- 2 * precision * recall / (precision + recall + 1e-9)
  c(precision = precision, recall = recall, F1 = F1)
}

library(tibble); library(tidyr)

bias_metrics <- bind_rows(
  as_tibble_row(metrics(pred_m1_day,   biased_true_day))   %>% mutate(model="M1", context="day"),
  as_tibble_row(metrics(pred_m1_night, biased_true_night)) %>% mutate(model="M1", context="night"),
  as_tibble_row(metrics(pred_m2_day,   biased_true_day))   %>% mutate(model="M2", context="day"),
  as_tibble_row(metrics(pred_m2_night, biased_true_night)) %>% mutate(model="M2", context="night")
)

# Plot: precision / recall / F1 by model × context
df_long <- bias_metrics %>%
  pivot_longer(cols = c(precision, recall, F1), names_to = "metric", values_to = "value")

ggplot(df_long, aes(x = metric, y = value, fill = model)) +
  geom_col(position = "dodge") +
  facet_wrap(~context) +
  ylim(0, 1) +
  labs(title = "Bias detection: precision / recall / F1 (CI-based)",
       y = "Score", x = NULL)
