make_dist <- function(shift, n = 40, seed = 1) {
    set.seed(seed)
    grp <- rep(c("A", "B"), length.out = n)
    X <- matrix(rnorm(n * 5), n) + (grp == "B") * shift
    D <- as.matrix(dist(X))
    ids <- paste0("P", seq_len(n))
    dimnames(D) <- list(ids, ids)
    list(D = D, meta = data.frame(sample_id = ids, phenotype = grp))
}

test_that("silhouette permutation test permutes the labels", {
    nperm <- 99
    # clear separation: no permutation should reach the observed value
    sep <- make_dist(shift = 3)
    set.seed(2)
    out <- getMetrics(sep$D, sep$meta, metrics = "silhouette",
        sample_id = "sample_id", group_vars = "phenotype",
        permuteTest = TRUE, permutations = nperm)
    expect_equal(out$pval, 1 / (nperm + 1))
    # statistic is unchanged by the permutation test
    sil <- cluster::silhouette(as.integer(factor(sep$meta$phenotype)),
        as.dist(sep$D))
    expect_equal(out$statistic, mean(sil[, "sil_width"]))

    # no group difference: p-value should not be small
    null <- make_dist(shift = 0)
    set.seed(2)
    out0 <- getMetrics(null$D, null$meta, metrics = "silhouette",
        sample_id = "sample_id", group_vars = "phenotype",
        permuteTest = TRUE, permutations = nperm)
    expect_gt(out0$pval, 0.1)
})

test_that("bootCI uses the requested number of bootstrap replicates", {
    sep <- make_dist(shift = 1)
    real_boot <- bootGloscope
    used_R <- NULL
    local_mocked_bindings(bootGloscope = function(..., R) {
        used_R <<- R
        real_boot(..., R = R)
    })
    set.seed(3)
    # so few replicates makes boot.ci warn about extreme order statistics
    suppressWarnings(bootCI(sep$D, sep$meta, metrics = "anosim",
        sample_id = "sample_id", group_vars = "phenotype", R = 20))
    expect_equal(used_R, 20)
})
