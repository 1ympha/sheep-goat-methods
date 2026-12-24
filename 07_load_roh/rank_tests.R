rank_test <- function(first, second) {
  n_first <- length(first)
  n_second <- length(second)
  combined <- c(first, second)
  ranks <- rank(combined)
  u <- sum(ranks[seq_len(n_first)]) - n_first*(n_first+1)/2
  effect <- 2*u/(n_first*n_second)-1
  cutoff <- abs(sum(ranks[seq_len(n_first)]) - n_first*mean(ranks))
  if (lchoose(length(ranks), min(n_first, n_second)) <= log(50000)) {
    n_small <- min(n_first, n_second)
    centered <- combn(ranks, n_small, FUN = sum) - n_small*mean(ranks)
    p <- mean(abs(centered) >= cutoff - 1e-10)
    method <- "exact rank-sum permutation"
  } else {
    p <- wilcox.test(first, second, exact = FALSE, correct = TRUE)$p.value
    method <- "Wilcoxon rank sum (normal approximation with tie correction)"
  }
  c(effect = effect, median_difference = median(first)-median(second), p = p, method = method)
}

contrast <- function(data1, data2, endpoint, family, scope, group1, group2) {
  rows <- lapply(c("breed_median", "individual"), function(unit) {
    group_values <- function(data) {
      if (unit == "individual") data[[endpoint]] else {
        vapply(split(data[[endpoint]], interaction(data$species, data$breed_unit, drop = TRUE)), median, numeric(1))
      }
    }
    x <- group_values(data1)
    y <- group_values(data2)
    test <- rank_test(x, y)
    data.frame(family, scope, endpoint, unit, group1, group2,
               n_individual_1 = nrow(data1), n_individual_2 = nrow(data2),
               n_unit_1 = length(x), n_unit_2 = length(y),
               median_1 = median(x), median_2 = median(y),
               rank_biserial = as.numeric(test["effect"]),
               median_difference = as.numeric(test["median_difference"]),
               p = as.numeric(test["p"]), method = as.character(test["method"]))
  })
  do.call(rbind, rows)
}
spearman <- function(data, xvar, yvar, species, threshold, scope) {
  x <- data[[xvar]]
  y <- data[[yvar]]
  test <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  group <- split(seq_len(nrow(data)), data$breed_unit)
  x_rank <- as.numeric(scale(rank(x)))
  y_rank <- as.numeric(scale(rank(y)))
  within_x <- x_rank
  within_y <- y_rank
  for (ix in group) {
    within_x[ix] <- within_x[ix] - mean(within_x[ix])
    within_y[ix] <- within_y[ix] - mean(within_y[ix])
  }
  denominator <- sqrt(sum(within_x^2)*sum(within_y^2))
  within_r <- sum(within_x*within_y)/denominator
  exchangeable <- group[lengths(group)>1]
  within_p <- NA_real_
  if (length(exchangeable) && is.finite(within_r)) {
    null <- replicate(9999, {
      shuffled <- within_y
      for (ix in exchangeable) shuffled[ix] <- within_y[ix[sample.int(length(ix))]]
      sum(within_x*shuffled)/denominator
    })
    within_p <- (1+sum(abs(null) >= abs(within_r)-1e-12))/(length(null)+1)
  }
  boot <- replicate(1999, {
    ix <- unlist(group[sample.int(length(group), replace = TRUE)], use.names = FALSE)
    suppressWarnings(cor(x[ix], y[ix], method = "spearman"))
  })
  ci <- quantile(boot, c(.025, .975), na.rm = TRUE, names = FALSE)
  data.frame(species, minimum_kb = threshold, scope, predictor = xvar, endpoint = yvar,
             n = length(x), n_breeds = length(group), rho = unname(test$estimate),
             lower_breed_bootstrap_ci = ci[1], upper_breed_bootstrap_ci = ci[2],
             p_individual_asymptotic = test$p.value, within_breed_rank_r = within_r,
             p_within_breed_permutation = within_p)
}

adjust_family <- function(p) p.adjust(p, method="holm")
