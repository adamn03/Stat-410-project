set.seed(4107)

clusters_per_stratum <- 40
units_per_cluster <- 10
number_of_strata <- 4
number_of_clusters <- clusters_per_stratum * number_of_strata
population_size <- number_of_clusters * units_per_cluster
sample_sizes <- c(160, 400)
repetitions <- 5000

cluster <- rep(seq_len(number_of_clusters), each = units_per_cluster)
stratum <- rep(
  rep(seq_len(number_of_strata), each = clusters_per_stratum),
  each = units_per_cluster
)
stratum_means <- c(35, 50, 65, 90)
cluster_sd <- c(3, 5, 7, 10)
unit_sd <- c(2, 4, 7, 10)
cluster_effect <- rnorm(
  number_of_clusters, 0,
  rep(cluster_sd, each = clusters_per_stratum)
)
value <- stratum_means[stratum] + cluster_effect[cluster] +
  rnorm(population_size, 0, unit_sd[stratum])
population <- data.frame(cluster, stratum, value)
true_mean <- mean(value)

stratum_indices <- split(seq_len(population_size), stratum)
stratum_sizes <- lengths(stratum_indices)
stratum_weights <- stratum_sizes / population_size
stratum_sd <- vapply(
  stratum_indices, function(index) sd(value[index]), numeric(1)
)
stratum_population_means <- vapply(
  stratum_indices, function(index) mean(value[index]), numeric(1)
)
cluster_means <- vapply(split(value, cluster), mean, numeric(1))

# Split the variation into three levels.
unit_stratum_mean <- stratum_population_means[stratum]
unit_cluster_mean <- cluster_means[cluster]
variation <- c(
  Strata = sum((unit_stratum_mean - true_mean)^2),
  Clusters_within_strata = sum((unit_cluster_mean - unit_stratum_mean)^2),
  Units_within_clusters = sum((value - unit_cluster_mean)^2)
)
variation_shares <- variation / sum(variation)

# Correlate two distinct units drawn from the same cluster.
pair_icc <- function(total_ss, within_cluster_ss) {
  1 - units_per_cluster * within_cluster_ss /
    ((units_per_cluster - 1) * total_ss)
}
icc <- pair_icc(sum(variation), variation[[3]])
icc_within_strata <- pair_icc(sum(variation[-1]), variation[[3]])
icc_design_effect <- 1 + (units_per_cluster - 1) * icc

stratified_theory <- function(sizes) {
  sum(stratum_weights^2 * (1 - sizes / stratum_sizes) *
        stratum_sd^2 / sizes)
}

draw_stratified <- function(sizes) {
  selected <- lapply(seq_len(number_of_strata), function(h) {
    sample(stratum_indices[[h]], sizes[h])
  })
  means <- vapply(
    selected, function(index) mean(value[index]), numeric(1)
  )
  variances <- vapply(
    selected, function(index) var(value[index]), numeric(1)
  )
  c(
    mean = sum(stratum_weights * means),
    variance = sum(stratum_weights^2 *
                     (1 - sizes / stratum_sizes) *
                     variances / sizes)
  )
}

method_names <- c(
  "SRSWOR", "SRSWR", "Stratified proportional",
  "Stratified Neyman", "Cluster"
)

simulate_designs <- function(sample_size) {
  sampled_clusters <- sample_size / units_per_cluster
  proportional_sizes <- rep(
    sample_size / number_of_strata, number_of_strata
  )
  neyman_sizes <- round(
    sample_size * stratum_sizes * stratum_sd /
      sum(stratum_sizes * stratum_sd)
  )
  neyman_sizes[number_of_strata] <- sample_size -
    sum(neyman_sizes[-number_of_strata])

  theoretical_variance <- c(
    (1 - sample_size / population_size) * var(value) / sample_size,
    ((population_size - 1) / population_size) *
      var(value) / sample_size,
    stratified_theory(proportional_sizes),
    stratified_theory(neyman_sizes),
    (1 - sampled_clusters / number_of_clusters) *
      var(cluster_means) / sampled_clusters
  )

  names(theoretical_variance) <- method_names

  estimates <- matrix(
    NA_real_, repetitions, length(method_names),
    dimnames = list(NULL, method_names)
  )

  estimated_variances <- estimates

  for (b in seq_len(repetitions)) {
    # SRSWOR
    selected <- sample.int(population_size, sample_size)
    estimates[b, 1] <- mean(value[selected])
    estimated_variances[b, 1] <-
      (1 - sample_size / population_size) *
      var(value[selected]) / sample_size

    # SRSWR
    selected <- sample.int(population_size, sample_size, replace = TRUE)
    estimates[b, 2] <- mean(value[selected])
    estimated_variances[b, 2] <- var(value[selected]) / sample_size

    # Stratified sampling: proportional allocation
    proportional <- draw_stratified(proportional_sizes)
    estimates[b, 3] <- proportional["mean"]
    estimated_variances[b, 3] <- proportional["variance"]

    # Stratified sampling: Neyman allocation
    neyman <- draw_stratified(neyman_sizes)
    estimates[b, 4] <- neyman["mean"]
    estimated_variances[b, 4] <- neyman["variance"]

    # One-stage cluster sampling
    selected <- sample.int(number_of_clusters, sampled_clusters)
    estimates[b, 5] <- mean(cluster_means[selected])
    estimated_variances[b, 5] <-
      (1 - sampled_clusters / number_of_clusters) *
      var(cluster_means[selected]) / sampled_clusters
  }

  critical_values <- c(
    rep(qnorm(0.975), 4), qt(0.975, sampled_clusters - 1)
  )

  interval_half_widths <- sweep(
    sqrt(estimated_variances), 2, critical_values, "*"
  )

  absolute_errors <- abs(estimates - true_mean)
  coverage <- colMeans(absolute_errors <= interval_half_widths)
  cluster_normal_coverage <- mean(
    absolute_errors[, 5] <= qnorm(0.975) * sqrt(estimated_variances[, 5])
  )
  empirical_variance <- apply(estimates, 2, var)

  results <- data.frame(
    Sample_size = sample_size,
    Method = method_names,
    Empirical_bias = colMeans(estimates) - true_mean,
    Bias_MC_SE = sqrt(empirical_variance / repetitions),
    Empirical_variance = empirical_variance,
    Theoretical_variance = theoretical_variance,
    Mean_estimated_variance = colMeans(estimated_variances),
    Variance_ratio = empirical_variance / theoretical_variance,
    Coverage = coverage,
    Coverage_MC_SE = sqrt(coverage * (1 - coverage) / repetitions),
    row.names = NULL
  )

  list(
    results = results,
    allocation = data.frame(
      Sample_size = sample_size, Stratum = seq_len(number_of_strata),
      Proportional = proportional_sizes, Neyman = neyman_sizes,
      row.names = NULL
    ),
    cluster_intervals = data.frame(
      Sample_size = sample_size, Clusters = sampled_clusters,
      Interval = c("Normal", "t"),
      Coverage = c(cluster_normal_coverage, coverage[5]),
      row.names = NULL
    ),
    cluster_design_effect = data.frame(
      Sample_size = sample_size,
      ICC_prediction = icc_design_effect,
      Exact = theoretical_variance[5] / theoretical_variance[1],
      Empirical = empirical_variance[5] / empirical_variance[1],
      row.names = NULL
    )
  )
}

simulation <- lapply(sample_sizes, simulate_designs)
results <- do.call(rbind, lapply(simulation, "[[", "results"))
allocations <- do.call(rbind, lapply(simulation, "[[", "allocation"))
cluster_intervals <- do.call(rbind, lapply(simulation, "[[", "cluster_intervals"))
cluster_intervals$Coverage_MC_SE <- with(
  cluster_intervals, sqrt(Coverage * (1 - Coverage) / repetitions)
)
cluster_design_effects <- do.call(
  rbind, lapply(simulation, "[[", "cluster_design_effect")
)
