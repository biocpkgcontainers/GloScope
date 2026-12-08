# Checks that the faster implementations give the same results as the
# reference functions from mclust and FNN that they replace.

pca_full <- SingleCellExperiment::reducedDim(example_SCE, "PCA")[, 1:10]

.fields_except_call <- function(fit){ fit[setdiff(names(fit), "call")] }

test_that(".fit_density_mclust is identical to mclust::densityMclust", {
    params <- list(modelNames = "VVE", verbose = FALSE, plot = FALSE)
    # n > mclust.options("subset") (2000): initialization on a random subset
    big <- pca_full[seq_len(3000), ]
    set.seed(11)
    ref <- do.call(mclust::densityMclust, c(list(data = big, G = c(3, 6)), params))
    set.seed(11)
    new <- .fit_density_mclust(big, G = c(3, 6), GMM_params = params)
    expect_identical(class(new), class(ref))
    expect_identical(names(new), names(ref))
    expect_identical(.fields_except_call(new), .fields_except_call(ref))
    # random state afterwards is also the same
    set.seed(11); invisible(do.call(mclust::densityMclust, c(list(data = big, G = c(3, 6)), params))); r1 <- runif(1)
    set.seed(11); invisible(.fit_density_mclust(big, G = c(3, 6), GMM_params = params)); r2 <- runif(1)
    expect_identical(r1, r2)

    # n <= 2000: initialization on all cells; several models; EM control
    small <- subsample_data_subset[seq_len(500), ]
    params2 <- list(modelNames = c("VVE", "EEE", "VVV"), verbose = FALSE,
                    plot = FALSE, control = mclust::emControl(tol = c(1e-4, 1e-8)))
    set.seed(12)
    ref <- do.call(mclust::densityMclust, c(list(data = small, G = c(2, 4, 5)), params2))
    set.seed(12)
    new <- .fit_density_mclust(small, G = c(2, 4, 5), GMM_params = params2)
    expect_identical(.fields_except_call(new), .fields_except_call(ref))

    # objects returned are accepted as prefit densities
    expect_s3_class(new, "densityMclust")
})

test_that(".fit_density_mclust falls back to densityMclust when needed", {
    small <- subsample_data_subset[seq_len(500), ]
    # G = 1 and a prior are not handled by the fast path
    params <- list(modelNames = "VVV", verbose = FALSE, plot = FALSE)
    set.seed(13)
    ref <- do.call(mclust::densityMclust, c(list(data = small, G = c(1, 3)), params))
    set.seed(13)
    new <- .fit_density_mclust(small, G = c(1, 3), GMM_params = params)
    expect_identical(.fields_except_call(new), .fields_except_call(ref))
    params_prior <- list(modelNames = "VVV", verbose = FALSE, plot = FALSE,
                         prior = mclust::priorControl())
    set.seed(14)
    ref <- do.call(mclust::densityMclust, c(list(data = small, G = 3), params_prior))
    set.seed(14)
    new <- .fit_density_mclust(small, G = 3, GMM_params = params_prior)
    expect_identical(.fields_except_call(new), .fields_except_call(ref))
})

test_that(".gmm_logdens and .gmm_light match predict.densityMclust", {
    small <- subsample_data_subset[seq_len(500), ]
    fit <- mclust::densityMclust(small, G = 4, modelNames = "VVE",
                                 verbose = FALSE, plot = FALSE)
    newdata <- subsample_data_subset[501:800, ]
    ref <- stats::predict(fit, newdata, what = "dens", logarithm = TRUE)
    expect_identical(.gmm_logdens(fit, newdata), ref)
    expect_identical(.gmm_logdens(.gmm_light(fit), newdata), ref)
    expect_error(.gmm_logdens(.gmm_light(fit), newdata[, 1:3]), "must match ncol")
})

test_that(".sample_mclust draws components with the fitted proportions", {
    # two far-apart components; the hard assignments put every cell in the
    # first component, which the fitted proportions do not
    mod <- list(G = 2, n = 100, classification = rep(1, 100),
        parameters = list(pro = c(0.2, 0.8),
            mean = matrix(c(0, 0, 100, 100), nrow = 2),
            variance = list(sigma = array(diag(2), c(2, 2, 2)))))
    set.seed(15)
    draws <- .sample_mclust(mod, r = 10000)
    expect_equal(nrow(draws), 10000)
    expect_equal(mean(draws[, 1] > 50), 0.8, tolerance = 0.02)
})

test_that("KNN KL divergence equals FNN::KL.dist, with or without precomputation", {
    sample_ids <- subsample_metadata$sample_id
    el <- lapply(unique(sample_ids), function(x){
        as.matrix(subsample_data_subset[sample_ids == x, ])
    })
    names(el) <- unique(sample_ids)
    k <- 25
    within <- lapply(el, .knn_within, dist_metric = "KL", KNN_params = list(k = k))
    for(pair in list(c(1, 2), c(3, 4), c(4, 1))){
        s1 <- names(el)[pair[1]]; s2 <- names(el)[pair[2]]
        ref <- FNN::KL.dist(el[[s1]], el[[s2]], k = k)[k]
        expect_equal(.calc_dist(el, s1, s2, NULL, "KL", "KNN", k = k,
                                KNN_params = NULL), ref, tolerance = 1e-14)
        expect_equal(.calc_dist(el, s1, s2, NULL, "KL", "KNN", k = k,
                                KNN_params = NULL, knn_within = within),
                     ref, tolerance = 1e-14)
    }
    # whole matrix through gloscope
    res <- gloscope(subsample_data_subset, sample_ids, dens = "KNN", k = k)
    ref_mat <- outer(rownames(res), colnames(res), Vectorize(function(a, b){
        if(a == b) 0 else FNN::KL.dist(el[[a]], el[[b]], k = k)[k]
    }))
    dimnames(ref_mat) <- dimnames(res)
    expect_equal(res, ref_mat, tolerance = 1e-14)
})

test_that("KNN JS divergence is unchanged by precomputing within-sample terms", {
    sample_ids <- subsample_metadata$sample_id
    el <- lapply(unique(sample_ids), function(x){
        as.matrix(subsample_data_subset[sample_ids == x, ])
    })
    names(el) <- unique(sample_ids)
    params <- list(k = 25)
    within <- lapply(el, .knn_within, dist_metric = "JS", KNN_params = params)
    ref <- .calc_JS(el, el, names(el)[1], names(el)[2], dens = "KNN",
                    KNN_params = params)
    expect_identical(.calc_JS(el, NULL, names(el)[1], names(el)[2], dens = "KNN",
                              KNN_params = params, knn_within = within), ref)
})

test_that("KNN JS uses k and excludes each cell from its own neighbours", {
    sample_ids <- subsample_metadata$sample_id
    el <- lapply(unique(sample_ids), function(x){
        as.matrix(subsample_data_subset[sample_ids == x, ])
    })
    names(el) <- unique(sample_ids)
    # within-sample distance is to the k-th *other* cell, as in FNN::knn.dist
    for(k in c(1, 10)){
        expect_equal(.knn_within(el[[1]], dist_metric = "JS",
                                 KNN_params = list(k = k)),
                     FNN::knn.dist(el[[1]], k = k)[, k], tolerance = 1e-6)
    }
    # gloscope passes `k` (it used to be ignored, giving all zeros) and warns
    # that the estimate is unreliable
    run <- function(k){
        gloscope(subsample_data_subset, sample_ids, dens = "KNN",
                 dist_metric = "JS", k = k)
    }
    expect_warning(d25 <- run(25), "unreliable")
    d50 <- suppressWarnings(run(50))
    expect_true(all(d25[upper.tri(d25)] != 0))
    expect_false(isTRUE(all.equal(d25, d50)))
    ref <- .calc_dist(el, names(el)[1], names(el)[2], el, dist_metric = "JS",
                      dens = "KNN", k = 25, KNN_params = NULL)
    expect_equal(d25[names(el)[1], names(el)[2]], ref)
    expect_error(suppressWarnings(gloscope(subsample_data_subset, sample_ids,
        dens = "KNN", dist_metric = "JS", KNN_params = list(k = 5))),
        "k cannot be specified")
    expect_error(.calc_dist(el, names(el)[1], names(el)[2], el,
        dist_metric = "JS", dens = "KNN", k = 25, KNN_params = list(k = 5)),
        "k cannot be specified")
})

test_that(".gmm_div_row gives the per-pair Monte Carlo estimators for shared draws", {
    sample_ids <- subsample_metadata$sample_id
    el <- lapply(unique(sample_ids), function(x){
        subsample_data_subset[sample_ids == x, ]
    })
    names(el) <- unique(sample_ids)
    fits <- lapply(el, function(z){
        mclust::densityMclust(z, G = 3, modelNames = "VVE", verbose = FALSE,
                              plot = FALSE)
    })
    light <- lapply(fits, .gmm_light)
    r <- 2000
    nm <- names(fits)
    for(metric in c("KL", "JS")){
        set.seed(21)
        row1 <- .gmm_div_row(nm[1], light, dist_metric = metric, r = r)
        # same draws, computed directly with mclust's predict
        set.seed(21)
        s <- .sample_mclust(fits[[1]], r = r)
        own <- stats::predict(fits[[1]], s, what = "dens", logarithm = TRUE)
        expected <- vapply(nm, function(j){
            if(j == nm[1]) return(0)
            other <- stats::predict(fits[[j]], s, what = "dens", logarithm = TRUE)
            if(metric == "KL") mean(own - other)
            else mean(own - log(exp(own)/2 + exp(other)/2))
        }, numeric(1))
        expect_equal(row1, expected, tolerance = 1e-10)
    }
})

test_that("gloscope GMM divergences are symmetric and reproducible with a seed", {
    sample_ids <- subsample_metadata$sample_id
    for(metric in c("KL", "JS")){
        run <- function(){
            gloscope(subsample_data_subset, sample_ids, dens = "GMM",
                     dist_metric = metric, num_components = c(2, 3), r = 2000,
                     BPPARAM = BiocParallel::SerialParam(RNGseed = 3))
        }
        d1 <- run()
        expect_true(isSymmetric(d1))
        expect_equal(unname(diag(d1)), rep(0, 4))
        expect_identical(run(), d1)
    }
})

test_that("gloscope GMM with shared_draws = FALSE makes new draws for each pair", {
    sample_ids <- subsample_metadata$sample_id
    for(metric in c("KL", "JS")){
        run <- function(shared){
            gloscope(subsample_data_subset, sample_ids, dens = "GMM",
                     dist_metric = metric, num_components = c(2, 3), r = 5000,
                     BPPARAM = BiocParallel::SerialParam(RNGseed = 3),
                     shared_draws = shared)
        }
        d_pair <- run(FALSE)
        d_shared <- run(TRUE)
        expect_true(isSymmetric(d_pair))
        expect_equal(unname(diag(d_pair)), rep(0, 4))
        expect_identical(run(FALSE), d_pair)
        # same fits (the GMM fits use the same random streams), different
        # Monte Carlo draws: close, but not identical
        expect_false(identical(d_pair, d_shared))
        expect_equal(d_pair, d_shared, tolerance = 0.1)
    }
    expect_error(gloscope(subsample_data_subset, sample_ids, shared_draws = NA),
                 "must be TRUE or FALSE")
})
