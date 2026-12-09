#' @title Compute statistical divergences between GloScope representations of
#'   samples
#'
#' @description The `.calc_dist` function calculates a statistical divergences
#'   between two specified samples of an input list of sample GloScope
#'   representations. Different subroutines are called depending on the
#'   divergence specified (symmetric KL or Jensen-Shannon) and density
#'   estimation used for the GloScope representations (GMM or KNN).
#'
#' @param mod_list A named list with each sample's estimated density
#' @param s1 The name or index of the first sample in a pair (must be a key in
#'   mod_list)
#' @param s2 The name or index of the second sample in a pair
#' @param df_list A named list with each sample's reduced dimension embedding
#' @param dist_metric The distance metric to use (KL or JS)
#' @param dens The density estimation method (GMM or KNN)
#' @param r Number of Monte Carlo simulations to generate
#' @param k Number of k nearest neighbours for KNN density estimation, default k
#'   = 50.
#' @param KNN_params a list of arguments for either `FNN::KL.dist` (KL) or `RANN::nn2` (JS)
#' @param varapp Boolean for using variation approximation of KL divergence;
#'   NOTE: Currently disabled
#' @param epapp Boolean for applying an epsilon perturbation to MC calculated
#'   KL, default = FALSE
#' @param ep Epsilon perturbation size to add to MC KL divergence calculation,
#'   default = NA
#' @param knn_within Optional (KNN only): a named list, by sample, of the
#'   within-sample nearest neighbour quantities computed by `.knn_within`.
#'   These depend on only one sample, so `gloscope` computes them once per
#'   sample instead of once per pair. If NULL, they are computed here.
#' @return The estimated statistical divergence between two GloScope
#'   represenations
#' @noRd
.calc_dist <- function(mod_list, s1, s2, df_list,
                dist_metric = c("KL","JS"), dens = c("GMM","KNN"), r, k,
                KNN_params, varapp = FALSE, epapp = FALSE, ep = NA,
                knn_within = NULL){
    dens<-match.arg(dens)
    dist_metric<-match.arg(dist_metric)
    if(dens == "KNN"){
        # `k` is used for both KL and JS
        if (typeof(KNN_params) == "list" & "k" %in% names(KNN_params)){
            stop("k cannot be specified in `KNN_params`. ",
                "This is specified by `k` instead.")
        }
        KNN_params <- c(list(k = k), KNN_params)
    }
    if(dist_metric == "KL"){
        if(dens == "KNN"){
            mydist <- .calc_kl(mod_list = mod_list, df_list = df_list,
                sample1 = s1, sample2 = s2, dens = dens,
                KNN_params = KNN_params, knn_within = knn_within)
        } else{
            # symmeterize by hand
            mydist <- .calc_kl(mod_list = mod_list, df_list = df_list,
                sample1 = s1, sample2 = s2, dens = dens, r = r,
                varapp = varapp, epapp = epapp, ep = ep) +
                .calc_kl(mod_list = mod_list, df_list = df_list,
                    sample1 = s2, sample2 = s1, dens = dens, r = r,
                    varapp = varapp, epapp = epapp, ep = ep)
        }
    }  else if(dist_metric == "JS"){
        mydist <- .calc_JS(mod_list = mod_list, df_list = df_list,
            sample1 = s1, sample2 = s2, dens = dens, r = r,
            KNN_params = KNN_params, knn_within = knn_within)
    }

    return(mydist)
}

#' @title Calculate the KL divergence between a single pair of samples
#'
#' @description The `.calc_kl` function calculates the symmetric KL divergence
#'   between two GloScope representations. This is implemented with Monte Carlo
#'   approximation (with an optional epsilon perturbation term) if GMM is used
#'   for the density estimate of each cell or a plug-in formula if KNN is used
#'   for the density.
#'
#' @param df_list A named list with each sample's reduced dimension embedding
#' @param mod_list A named list with each sample's estimated density
#' @param sample1 The name or index of the first sample in a pair (must be a key
#'   in mod_list)
#' @param sample2 The name or index of the second sample in a pair
#' @param dens The density estimation method (GMM or KNN)
#' @param r Number of Monte Carlo simulations to generate
#' @param KNN_params a list of arguments to the FNN:KL.dist function
#' @param varapp Boolean for using variation approximation of KL divergence;
#'   NOTE: Currently disabled'
#' @param epapp Boolean for applying an epsilon perturbation to MC calculated
#'   KL, default = FALSE
#' @param ep Epsilon perturbation size to add to MC KL divergence calculation,
#'   default = NA
#' @param knn_within Optional (KNN only): named list of each sample's
#'   within-sample term from `.knn_within`; computed here if NULL.
#' @return a numeric value of distance between sample1 and sample2's
#'   distribution.
#' @noRd
.calc_kl <- function(mod_list, df_list, sample1, sample2, dens, r = 10000 ,
            KNN_params = NULL, varapp=FALSE, epapp = FALSE, ep = NA,
            knn_within = NULL){
    if(dens == "GMM"){
        mclust_mod1 <- mod_list[[sample1]]
        mclust_mod2 <- mod_list[[sample2]]
        s <- .sample_mclust(mclust_mod1, r=r)
        pi_1 <- mclust_mod1$parameters$pro
        pi_2 <- mclust_mod2$parameters$pro
        cov_1 <- mclust_mod1$parameters$variance$sigma
        cov_2 <- mclust_mod2$parameters$variance$sigma

        mu_1 <- mclust_mod1$parameters$mean
        mu_2 <- mclust_mod2$parameters$mean

        # Deprecated option for approximating KL
        if(varapp) {
            stop("A variational approximation to the KL divergence is not available at this time")
        } else {
            dens1 <- .gmm_logdens(mclust_mod1, s)
            dens2 <- .gmm_logdens(mclust_mod2, s)
            if(epapp) {
                kl <- sum(dens1 - (dens2+ep))/r
            } else {
                kl <- sum(dens1 - dens2) / r
            }
        }
    } else if(dens == "KNN"){
        # Same value as `FNN::KL.dist(X, Y, k)[k]`, i.e.
        # `FNN::KL.divergence(X, Y, k)[k] + FNN::KL.divergence(Y, X, k)[k]`,
        # but the within-sample terms can be precomputed once per sample.
        X <- as.matrix(mod_list[[sample1]])
        Y <- as.matrix(mod_list[[sample2]])
        if(is.null(knn_within)){
            within_X <- .knn_within(X, dist_metric = "KL",
                KNN_params = KNN_params)
            within_Y <- .knn_within(Y, dist_metric = "KL",
                KNN_params = KNN_params)
        } else {
            within_X <- knn_within[[sample1]]
            within_Y <- knn_within[[sample2]]
        }
        cross_XY <- .knn_kl_cross(X, Y, KNN_params)
        cross_YX <- .knn_kl_cross(Y, X, KNN_params)
        kl <- (log(nrow(Y)/nrow(X)) + ncol(X) * (cross_XY - within_X)) +
            (log(nrow(X)/nrow(Y)) + ncol(Y) * (cross_YX - within_Y))
        kl <- unname(kl)
    }
    return(kl)
}

#' @title Calculate the Jensen-Shannon distance between a single pair of samples
#'
#' @description The `.calc_JS` function calculates the Jensen-Shannon distance
#'   between two GloScope representations. This is implemented with Monte Carlo
#'   approximation (with an optional epsilon perturbation term) if GMM is used
#'   for the density estimate of each cell or a plug-in formula if KNN is used
#'   for the density.
#'
#' @param df_list A named list with each sample's reduced dimension embedding
#' @param mod_list A named list with each sample's estimated density
#' @param sample1 The name or index of the first sample in a pair (must be a key
#'   in mod_list)
#' @param sample2 The name or index of the second sample in a pair
#' @param dens The density estimation method (GMM or KNN)
#' @param r Number of Monte Carlo simulations to generate
#' @param KNN_params a list of arguments for the `RANN::nn2` function
#' @param knn_within Optional (KNN only): named list of each sample's
#'   within-sample nearest neighbour distances from `.knn_within`; computed
#'   here if NULL.
#' @return a numeric value of distance between sample1 and sample2's
#'   distribution.
#' @noRd
.calc_JS <- function(mod_list, df_list, sample1, sample2, dens,
            r , KNN_params, knn_within = NULL){
    if(dens == "GMM"){
        mclust_mod1 <- mod_list[[sample1]]
        mclust_mod2 <- mod_list[[sample2]]
        s1 <- .sample_mclust(mclust_mod1, r=r)
        s2 <- .sample_mclust(mclust_mod2, r=r)
        dens1_1 <- .gmm_logdens(mclust_mod1, s1)
        dens2_1 <- .gmm_logdens(mclust_mod2, s1)
        mixture_1 <- .log_mix_half(dens1_1, dens2_1)
        dens1_2 <- .gmm_logdens(mclust_mod1, s2)
        dens2_2 <- .gmm_logdens(mclust_mod2, s2)
        mixture_2 <- .log_mix_half(dens1_2, dens2_2)
        js <- sum(dens1_1 - mixture_1)/(2*r) + sum(dens2_2 - mixture_2)/(2*r)
    }else if(dens == "KNN"){
        if(is.null(KNN_params$k)) stop("`KNN_params` must include `k`.")
        # for KNN, `mod_list` holds the same embeddings as `df_list`
        if(is.null(df_list)) df_list <- mod_list
        if(is.null(knn_within)){
            knn1_1 <- .knn_within(df_list[[sample1]], dist_metric = "JS",
                KNN_params = KNN_params)
            knn2_2 <- .knn_within(df_list[[sample2]], dist_metric = "JS",
                KNN_params = KNN_params)
        } else {
            knn1_1 <- knn_within[[sample1]]
            knn2_2 <- knn_within[[sample2]]
        }
        knn2_1 <- .knn_query(df_list, input = sample2, query = sample1, KNN_params = KNN_params)
        knn1_2 <- .knn_query(df_list, input = sample1, query = sample2, KNN_params = KNN_params)
        knn1 <- mod_list[[sample1]]
        knn2 <- mod_list[[sample2]]
        if(dim(knn1)[2] != dim(knn2)[2]){stop("This method assumes both densities are of equal dimension.")}
        ndim <- dim(knn1)[2]
        js <- 1/(2*dim(knn1)[1])*sum(log(2*dim(knn2)[1] * knn2_1^ndim/(dim(knn2)[1] * knn2_1^ndim +
                (dim(knn1)[1]-1) * knn1_1^ndim))) +
            1/(2*dim(knn2)[1])*sum(log(2*dim(knn1)[1] * knn1_2^ndim/(dim(knn1)[1] * knn1_2^ndim +
                (dim(knn2)[1]-1) * knn2_2^ndim)))
    }
    return(js)
}

#' @title Reduce a fitted GMM to what the divergence calculations need
#'
#' @description `densityMclust` objects hold the sample's data and several
#'   per-cell vectors and matrices (several MB per sample). Only the model
#'   parameters are needed to compute divergences, so this smaller object is
#'   what is sent to parallel workers.
#'
#' @param mclust_mod A `densityMclust` object
#' @return A list with `modelName`, `d`, `G` and `parameters`
#' @noRd
.gmm_light <- function(mclust_mod){
    d <- mclust_mod$d
    if(is.null(d)) d <- ncol(mclust_mod$data)
    list(modelName = mclust_mod$modelName, d = d, G = mclust_mod$G,
        parameters = mclust_mod$parameters)
}

#' @title Log-density of a fitted GMM at new points
#'
#' @description Same value as `predict(mclust_mod, newdata, what = "dens",
#'   logarithm = TRUE)` for a `densityMclust` object (which calls
#'   `mclust::dens`), but also works with the reduced object from
#'   `.gmm_light`, which does not keep the data.
#'
#' @param mclust_mod A `densityMclust` object or the output of `.gmm_light`
#' @param newdata A matrix of points (in rows)
#' @return A vector of log-densities
#' @importFrom mclust dens
#' @noRd
.gmm_logdens <- function(mclust_mod, newdata){
    newdata <- as.matrix(newdata)
    d <- mclust_mod$d
    if(is.null(d)) d <- ncol(mclust_mod$data)
    if(d != ncol(newdata)) stop("newdata must match ncol of object data")
    mclust::dens(data = newdata, modelName = mclust_mod$modelName,
        parameters = mclust_mod$parameters, logarithm = TRUE)
}

#' @title Within-sample nearest neighbour terms for KNN divergences
#'
#' @description For KNN, part of each pairwise divergence depends on only one
#'   sample: the distance from each of its cells to its own k-th nearest
#'   neighbour. `gloscope` computes these once per sample with this function,
#'   rather than once per pair.
#'
#' @param X A matrix of one sample's embedding (cells in rows)
#' @param dist_metric "KL" or "JS"
#' @param KNN_params For "KL", a list with `k` and optionally other
#'   arguments to `FNN::knn.dist` (as for `FNN::KL.dist`). For "JS", a list
#'   with `k` and optionally other arguments to `RANN::nn2`.
#' @return For "KL", the mean log distance to the k-th nearest neighbour
#'   (excluding the cell itself), as computed in `FNN::KL.divergence`. For
#'   "JS", the vector of distances from each cell to its k-th nearest
#'   neighbour among the other cells of `X` (found with `RANN::nn2`, as in
#'   `.knn_query`, excluding the cell itself).
#' @importFrom FNN knn.dist
#' @noRd
.knn_within <- function(X, dist_metric, KNN_params){
    if(dist_metric == "KL"){
        k <- KNN_params$k
        D <- do.call(FNN::knn.dist, c(list(data = X), KNN_params))
        return(colMeans(log(D[, k, drop = FALSE])))
    } else {
        # A cell is its own nearest neighbour (at distance 0) in a search of
        # its own sample, so ask for k + 1 neighbours and keep the last: the
        # distance to the k-th *other* cell. This matches the (n - 1) in the
        # JS formula and how `FNN::knn.dist` treats the KL case.
        KNN_params$k <- KNN_params$k + 1
        return(.knn_query(list(X), query = 1, input = 1,
            KNN_params = KNN_params))
    }
}

#' @title Cross-sample nearest neighbour term of the KNN KL divergence
#'
#' @description Mean log distance from each cell of `X` to its k-th nearest
#'   neighbour among the cells of `Y`, as computed in `FNN::KL.divergence(X,
#'   Y, k)`.
#'
#' @param X,Y Matrices of two samples' embeddings
#' @param KNN_params A list with `k` and optionally other arguments to
#'   `FNN::knnx.dist`
#' @return A single number
#' @importFrom FNN knnx.dist
#' @noRd
.knn_kl_cross <- function(X, Y, KNN_params){
    k <- KNN_params$k
    D <- do.call(FNN::knnx.dist, c(list(data = Y, query = X), KNN_params))
    colMeans(log(D[, k, drop = FALSE]))
}

#' @title Divergence for one pair of samples
#'
#' @description Worker function for the parallel loop over sample pairs in
#'   `gloscope`. It is defined at the top level (rather than as a closure
#'   inside `gloscope`) so that parallel workers are sent only its arguments,
#'   not every object in `gloscope`'s environment.
#'
#' @param w A vector of the two sample names
#' @param ... Further arguments to `.calc_dist`
#' @return The divergence between the two samples
#' @noRd
.calc_dist_pair <- function(w, ...){
    .calc_dist(s1 = w[1], s2 = w[2], ...)
}

#' @title Log-density of the equal mixture of two densities
#'
#' @description Computes `log(exp(a)/2 + exp(b)/2)` for log-densities `a` and
#'   `b` without underflow (`exp` of a very negative log-density is 0, which
#'   would give `-Inf`).
#'
#' @param a,b Vectors of log-densities at the same points
#' @return A vector of log-densities of the mixture
#' @noRd
.log_mix_half <- function(a, b){
    m <- pmax(a, b)
    m + log(exp(a - m)/2 + exp(b - m)/2)
}

#' @title One sample's row of GMM divergences
#'
#' @description Draws `r` Monte Carlo points from sample `i`'s fitted GMM and
#'   evaluates them under every sample's GMM. Each sample's draws are made once
#'   and reused for all pairs that include it, rather than drawing new points
#'   for every pair. Every pairwise estimate has the same distribution as with
#'   new draws per pair; the Monte Carlo errors of pairs that share a sample
#'   are correlated.
#'
#'   For KL, the entry for sample `j` is the Monte Carlo estimate of
#'   KL(f_i || f_j) = E_i[log f_i - log f_j]. For JS, it is the estimate of
#'   E_i[log f_i - log((f_i + f_j)/2)]. `gloscope` combines the entries for
#'   (i, j) and (j, i) into the symmetric KL (their sum) or JS (their mean),
#'   which are the same estimators `.calc_kl` and `.calc_JS` compute for a
#'   single pair.
#'
#' @param i The name of the sample whose GMM is sampled
#' @param mod_list A named list of fitted GMMs (from `.gmm_light` or
#'   `densityMclust` objects) for all samples
#' @param dist_metric "KL" or "JS"
#' @param r Number of Monte Carlo draws
#' @return A named vector, by sample, with 0 for sample `i` itself
#' @noRd
.gmm_div_row <- function(i, mod_list, dist_metric, r){
    mod_i <- mod_list[[i]]
    s <- .sample_mclust(mod_i, r = r)
    own <- .gmm_logdens(mod_i, s)
    vapply(names(mod_list), function(j){
        if(j == i) return(0)
        other <- .gmm_logdens(mod_list[[j]], s)
        if(dist_metric == "KL"){
            sum(own - other)/r
        } else {
            sum(own - .log_mix_half(own, other))/r
        }
    }, numeric(1))
}
