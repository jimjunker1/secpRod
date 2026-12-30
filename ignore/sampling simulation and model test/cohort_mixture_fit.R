# fit_cohort_mixture.R
library(rstan)
library(dplyr)
library(tidyr)
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores())
load('data/overlapCohortSim.rda')



summary_stats <- overlapCohortSim %>%
  unnest(massDistribution) %>%
  group_by(day) %>%
  summarise(
    mean_mass = mean(massDistribution, na.rm = TRUE),
    sd_mass = sd(massDistribution, na.rm = TRUE),
    mean_larvalDensity = mean(larvalDensity),
    .groups = "drop"
  )

# Plot mean larval density and mass
# ggplot(summary_stats, aes(x = day)) +
#   stat_halfeye(data = daily_sampling, aes(x = day, y = larvalDensity),
#                color = 'green')+
#   stat_halfeye(data = daily_sampling %>% unnest(massDistribution), aes(x = day, y = massDistribution*100),
#                color = 'red')+
#   geom_line(aes(y = mean_larvalDensity), color = 'green') +
#   geom_line(aes(y = mean_mass * 100), color = 'red') +
#   scale_y_continuous(
#     name = "Larval Density",
#     sec.axis = sec_axis(~./100, name = "Mean Mass (mg)")
#   ) +
#   theme_minimal() +
#   labs(title = "Larval Density and Mean Mass over Time", x = "Day")

# Ridge plot of larval mass distributions over time
overlapCohortSim %>%
  unnest(massDistribution) %>%
  ggplot(aes(x = massDistribution, y = factor(day))) +
  stat_halfeye(.width = 0.5, fill = 'gray70') +
  theme_minimal() +
  labs(x = "Larval Mass (mg)", y = "Day", title = "Larval Mass Distributions Over Time")+
  coord_flip()
#--- Step 1: Expand observations ---#
# Assumes you have a data frame 'df' with columns: day, larvalDensity, massDistribution
expanded_df <- overlapCohortSim %>%
  unnest(massDistribution) %>%
  group_by(x,y,day) %>%
  slice_sample(n = 30, replace = FALSE)

#--- Step 2: Prepare Stan data ---#
prepare_stan_data <- function(expanded_df, K = 3, fallback_mu = 0.001) {
  list(
    N = nrow(expanded_df),
    K = K,
    y = expanded_df$massDistribution,
    t = expanded_df$day,
    M_max = max(expanded_df$massDistribution),
    t_max = max(expanded_df$day),
    fallback_mu = fallback_mu
  )
}
stan_data <- prepare_stan_data(expanded_df)

#--- Step 3: Compile and fit model ---#
stan_model <- stan_model("ignore/sampling simulation and model test/cohort_mixture_model.stan")
fit <- sampling(
  stan_model,
  data = stan_data,
  chains = 4,
  cores = 4,
  iter = 2000,
  warmup = 1000,
  seed = 42,
  control = list(adapt_delta = 0.95)
)

#--- Step 4: Extract posterior ---#
post <- rstan::extract(fit)

# Posterior cohort probabilities per observation (mean across posterior)
z_prob_mean <- apply(post$z_prob, c(2, 3), mean)  # dim: [N, K]
z_map_mode <- apply(post$z_map, 2, function(x) as.integer(names(sort(table(x), decreasing=TRUE)[1])))

expanded_df$cohort_soft <- as.data.frame(z_prob_mean)
expanded_df$cohort_hard <- z_map_mode

#--- Optional: Visualize cohort structure ---#
library(ggplot2)
ggplot(expanded_df, aes(x = day, y = mass, color = factor(cohort_hard))) +
  geom_point(alpha = 0.5) +
  labs(color = "Cohort") +
  theme_minimal()
