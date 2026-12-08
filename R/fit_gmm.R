#' @title Fit a GMM density to one sample, without refitting the chosen model
#'
#' @description `.fit_density_mclust` returns the same `densityMclust` object
#'   as `mclust::densityMclust(data, G = G, ...)` (apart from the stored
#'   `call`), but faster. `mclust::Mclust` fits every model in `G` x
#'   `modelNames` while computing the BIC table (`mclustBIC`), then discards
#'   the fits and runs the EM again for the model with the best BIC
#'   (`summary.mclustBIC`). Since this refit is deterministic given the same
#'   initialization, here we keep the best fit from the first pass instead,
#'   which avoids running the most expensive EM fit twice.
#'
#'   All numerical work is done by `mclust`'s own exported functions (`hc`,
#'   `hclass`, `mstep`, `estep`, `me`, `bic`, `pickBIC`, `map`, `icl`,
#'   `nMclustParams`, `dens`), called in the same order and with the same
#'   arguments that `densityMclust` uses, so that the random subset used for
#'   initialization (drawn with `sample()`) and all results are identical.
#'
#'   Only the arguments `modelNames`, `control`, `warn`, `verbose` and `plot`
#'   of `GMM_params` are handled here (`verbose` and `plot` are ignored: no
#'   progress bar or plot is produced). For any other argument (e.g.
#'   `prior`, `initialization`), or for inputs `densityMclust` treats
#'   specially (missing values, constant columns, one dimension, fewer cells
#'   than dimensions, a component count of 1), this function simply calls
#'   `mclust::densityMclust`. It also calls `densityMclust` for model names
#'   other than mclust's 14 standard multivariate models.
#'
#'   Note: `mclust::hc`, `me`, `mstep` and `estep` call the model-specific
#'   function (e.g. `meVVE`) by evaluating it in the caller's environment, so
#'   those functions are imported into this package's namespace below.
#'
#' @param data A matrix or data.frame with cells in rows and named columns.
#' @param G A vector of number of components to fit.
#' @param GMM_params A list of further arguments to `mclust::densityMclust`.
#' @return A `densityMclust` object, or `NULL` if no model could be fit.
#'
#' @importFrom mclust densityMclust emControl mclust.options hc hclass unmap
#' @importFrom mclust mstep estep me bic pickBIC map icl nMclustParams dens
#' @importFrom mclust meEII meVII meEEI meVEI meEVI meVVI meEEE meVEE meEVE
#' @importFrom mclust meVVE meEEV meVEV meEVV meVVV
#' @importFrom mclust mstepEII mstepVII mstepEEI mstepVEI mstepEVI mstepVVI
#' @importFrom mclust mstepEEE mstepVEE mstepEVE mstepVVE mstepEEV mstepVEV
#' @importFrom mclust mstepEVV mstepVVV
#' @importFrom mclust estepEII estepVII estepEEI estepVEI estepEVI estepVVI
#' @importFrom mclust estepEEE estepVEE estepEVE estepVVE estepEEV estepVEV
#' @importFrom mclust estepEVV estepVVV
#' @importFrom mclust hcEII hcVII hcEEE hcVVV
#' @noRd
.fit_density_mclust <- function(data, G, GMM_params){
    supported <- c("modelNames", "control", "warn", "verbose", "plot")
    # the models whose `me*`, `mstep*`, `estep*` and `hc*` functions are
    # imported above
    known_models <- c("EII", "VII", "EEI", "VEI", "EVI", "VVI", "EEE", "VEE",
                      "EVE", "VVE", "EEV", "VEV", "EVV", "VVV")
    known_hc <- c("EII", "VII", "EEE", "VVV")
    data <- data.matrix(data)
    n <- nrow(data)
    d <- ncol(data)
    G <- sort(as.integer(unique(G)))
    G <- G[G <= n]
    modelNames <- GMM_params$modelNames
    if(is.null(modelNames)) modelNames <- mclust::mclust.options("emModelNames")
    const_col <- d > 0 && n > 0 &&
        any(apply(data, 2, function(x){ min(x) == max(x) }))
    use_mclust <- any(!names(GMM_params) %in% supported) ||
        isTRUE(GMM_params$plot) || is.null(colnames(data)) ||
        anyNA(data) || const_col || d < 2 || n <= d ||
        length(G) == 0 || any(G < 2) ||
        !all(modelNames %in% known_models) ||
        !mclust::mclust.options("hcModelName") %in% known_hc
    if(use_mclust){
        GMM_params$data <- data
        GMM_params$G <- G
        return(do.call(mclust::densityMclust, GMM_params))
    }
    control <- if(is.null(GMM_params$control)) mclust::emControl() else GMM_params$control
    warn <- if(is.null(GMM_params$warn)) mclust::mclust.options("warn") else GMM_params$warn

    ## Initialization: model-based hierarchical clustering, on a random subset
    ## of cells when there are many cells (as in `mclust::mclustBIC`).
    ## (`hc` and `mclust.options` are called unqualified, as in `mclust`,
    ## because `hc` stores its call in the result.)
    subset <- NULL
    if(n > mclust::mclust.options("subset")){
        subset <- sample(seq.int(n), size = mclust::mclust.options("subset"),
                         replace = FALSE)
        hcPairs <- hc(data = data[subset, ], modelName = mclust.options("hcModelName"), use = mclust.options("hcUse"))
    } else {
        hcPairs <- hc(data = data, modelName = mclust.options("hcModelName"), use = mclust.options("hcUse"))
    }
    clss <- mclust::hclass(hcPairs, G)

    ## EM for each number of components and model, keeping BIC values and the
    ## fits that currently have the largest BIC (ties are resolved by `pickBIC`
    ## below, as in `mclust`).
    Glabels <- as.character(G)
    EMPTY <- -.Machine$double.xmax
    BIC <- RET <- matrix(EMPTY, nrow = length(G), ncol = length(modelNames),
                         dimnames = list(Glabels, as.character(modelNames)))
    best_fits <- list()
    best_value <- -Inf
    for(g in Glabels){
        cl <- clss[, g]
        z <- mclust::unmap(cl, groups = seq_len(max(cl)))
        z_modified <- FALSE
        if(any(apply(z, 2, max) == 0) & warn){
            warning("there are missing groups")
            small <- sqrt(.Machine$double.neg.eps)
            z[z < small] <- small
            z <- t(apply(z, 1, function(x){ x/sum(x) }))
            z_modified <- TRUE
        }
        for(modelName in modelNames){
            if(is.null(subset)){
                out <- mclust::me(data = data, modelName = modelName, z = z,
                                  prior = NULL, control = control, warn = warn)
            } else {
                ms <- mclust::mstep(data = data[subset, ], modelName = modelName,
                                    z = z, prior = NULL, control = control,
                                    warn = warn)
                es <- do.call(mclust::estep, c(list(data = data, warn = warn), ms))
                out <- mclust::me(data = data, modelName = modelName, z = es$z,
                                  prior = NULL, control = control, warn = warn)
            }
            BIC[g, modelName] <- mclust::bic(modelName = modelName,
                                             loglik = out$loglik, n = n, d = d,
                                             G = as.numeric(g),
                                             equalPro = control$equalPro)
            RET[g, modelName] <- attr(out, "returnCode")
            value <- BIC[g, modelName]
            if(!is.na(value) && value >= best_value){
                if(value > best_value) best_fits <- list()
                best_value <- value
                # if `z` was modified, `mclust` refits from the unmodified `z`
                best_fits[[paste(modelName, g, sep = ",")]] <-
                    if(z_modified) NA else out
            }
        }
    }
    BIC <- structure(BIC, G = as.numeric(G), modelNames = modelNames,
                     control = control,
                     initialization = list(hcPairs = hcPairs, subset = subset,
                                           noise = NULL),
                     warn = warn, n = n, d = d, oneD = FALSE,
                     criterion = "BIC", returnCodes = RET, class = "mclustBIC")

    ## Choose the best model, as in `summary.mclustBIC`
    bic_table <- matrix(as.vector(BIC), nrow = nrow(BIC), dimnames = dimnames(BIC))
    bestBICs <- mclust::pickBIC(bic_table, k = 3)
    if(all(is.na(bestBICs))){
        if(warn) warning("no model(s) could be fitted. Try adjusting G and modelNames arguments")
        return(NULL)
    }
    best_name <- names(bestBICs)[1]
    temp <- unlist(strsplit(best_name, ","))
    bestModel <- temp[1]
    bestG <- as.numeric(temp[2])
    out <- best_fits[[best_name]]
    if(is.null(subset)){
        if(!is.list(out)){
            out <- mclust::me(data = data, modelName = bestModel,
                              z = mclust::unmap(mclust::hclass(hcPairs, bestG)),
                              prior = NULL, control = control, warn = warn)
        }
        if(sum((out$parameters$pro - colMeans(out$z))^2) > sqrt(.Machine$double.eps)){
            ms <- mclust::mstep(data = data, modelName = bestModel, z = out$z,
                                prior = NULL, warn = warn)
            if(attr(ms, "returnCode") == 0) out$parameters <- ms$parameters
        }
    } else {
        if(!is.list(out)){
            ms <- mclust::mstep(data = data[subset, ], modelName = bestModel,
                                prior = NULL,
                                z = mclust::unmap(mclust::hclass(hcPairs, bestG)),
                                control = control, warn = warn)
            es <- do.call(mclust::estep, c(list(data = data), ms))
            out <- mclust::me(data = data, modelName = bestModel, z = es$z,
                              prior = NULL, control = control, warn = warn)
        }
        ms <- mclust::mstep(data = data, modelName = bestModel, z = out$z,
                            prior = NULL, warn = warn)
        if(attr(ms, "returnCode") == 0) out$parameters <- ms$parameters
    }
    classification <- mclust::map(out$z, warn = warn)
    uncertainty <- 1 - apply(out$z, 1, max)
    names(classification) <- names(uncertainty) <- rownames(data)

    ## Assemble the object as `mclust::Mclust` and `mclust::densityMclust` do
    if(length(G) > 1 && warn && bestG %in% range(G)){
        warning("best model occurs at the min or max of number of components considered!")
    }
    if(length(G) > 1 && warn){
        nG <- length(tabulate(classification))
        if(nG == max(G)) warning("optimal number of clusters occurs at max choice")
        else if(nG == min(G)) warning("optimal number of clusters occurs at min choice")
    }
    bic_value <- mclust::bic(bestModel, out$loglik, out$n, out$d, out$G,
                             noise = FALSE, equalPro = control$equalPro)
    icl_value <- mclust::icl(structure(list(n = out$n, z = out$z, bic = bic_value),
                                       class = "Mclust"))
    obj <- list(call = call("densityMclust", data = quote(data),
                            G = G, modelNames = modelNames),
                data = data, modelName = out$modelName, n = out$n, d = out$d,
                G = out$G, BIC = BIC, loglik = out$loglik,
                df = mclust::nMclustParams(bestModel, d, out$G, noise = FALSE,
                                           equalPro = control$equalPro),
                bic = bic_value, icl = icl_value, hypvol = as.double(NA),
                parameters = out$parameters, z = out$z,
                classification = classification, uncertainty = uncertainty)
    obj$density <- mclust::dens(data = obj$data, modelName = obj$modelName,
                                parameters = obj$parameters, logarithm = FALSE)
    class(obj) <- c("densityMclust", "Mclust")
    return(obj)
}
