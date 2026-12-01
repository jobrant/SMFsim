# Random-efficiency scenarios: every sample's efficiency is drawn from one
# distribution for both groups, so nothing systematic separates the groups
# and any gap between their means is chance. The draw must depend only on the
# scenario and the seed (the null and spike-in layers of a run have to see
# the same experiment) and must not disturb the random number stream that the
# other scenarios' simulated data depend on.

test_that("random scenarios are drawn per seed, reproducibly, within bounds", {
    sc <- get_efficiency_scenarios()
    expect_true(all(c("random_sd05", "random_sd10", "random_sd15") %in% names(sc)))

    a <- .realize_scenario(sc$random_sd10, "random_sd10", 4, seed = 42)
    b <- .realize_scenario(sc$random_sd10, "random_sd10", 4, seed = 42)
    expect_identical(a$efficiency_A, b$efficiency_A)
    expect_identical(a$efficiency_B, b$efficiency_B)
    expect_length(a$efficiency_A, 4)
    expect_length(a$efficiency_B, 4)
    eff <- c(a$efficiency_A, a$efficiency_B)
    expect_true(all(eff >= 0.40 & eff <= 0.98))
    expect_gt(length(unique(eff)), 7)

    other <- .realize_scenario(sc$random_sd10, "random_sd10", 4, seed = 43)
    expect_false(identical(a$efficiency_A, other$efficiency_A))
    narrow <- .realize_scenario(sc$random_sd05, "random_sd05", 4, seed = 42)
    expect_false(identical(a$efficiency_A, narrow$efficiency_A))
})


test_that("the draws follow the stated distribution with no group difference", {
    sc <- get_efficiency_scenarios()$random_sd10
    d <- lapply(1:400, function(s) .realize_scenario(sc, "random_sd10", 4, s))
    eff <- unlist(lapply(d, function(x) c(x$efficiency_A, x$efficiency_B)))
    gap <- vapply(d, function(x) mean(x$efficiency_A) - mean(x$efficiency_B), 0)
    expect_equal(mean(eff), 0.80, tolerance = 0.02)
    expect_equal(stats::sd(eff), 0.10, tolerance = 0.1)
    # No systematic gap, but chance gaps of the expected size (sd ~ 0.10 / sqrt(2)).
    expect_lt(abs(mean(gap)), 0.012)
    expect_equal(stats::sd(gap), 0.10 / sqrt(2), tolerance = 0.15)
})


test_that("drawing leaves the random number stream and other scenarios alone", {
    sc <- get_efficiency_scenarios()
    set.seed(1); x1 <- runif(3)
    set.seed(1)
    invisible(.realize_scenario(sc$random_sd05, "random_sd05", 4, seed = 9))
    x2 <- runif(3)
    expect_identical(x1, x2)

    expect_identical(.realize_scenario(sc$severe, "severe", 4, seed = 9), sc$severe)
})
