chickenpox_test_data <- function() {
    # Synthetic counts with the dimensions used by the chickenpox examples.
    withr::local_seed(751)
    locations <- 20L
    times <- 522L
    population <- matrix(runif(locations * times, 0.8, 1.2), locations, times)
    baseline <- seq(3, 9, length.out = locations)
    season <- 1 + 0.25 * sin(2 * pi * seq_len(times) / 52)
    means <- outer(baseline, season) * population
    list(
        chickenpox = matrix(1 + rpois(length(means), means), locations, times),
        population_hungary = population,
        W_hungary = generateW("rectangle", locations, maxOrder = 1L, width = 5L)
    )
}
