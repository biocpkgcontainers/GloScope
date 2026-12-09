#' @title Calculate density for each sample based on reduced dimension embedding
#'
#' @description The `calc_dens` function fits separate multivariate densities to
#'   each sample. As input, the function expects a named list with names
#'   corresponding to sample IDs, and elements holding a matrix or data.frame of
#'   dimensionality reduced cells from the samples. Each matrix-type will have
#'   rows corresponding to each cell and columns corresponding to the cells
#'   projection into a latent dimension. The k-nearest neighbour algorithm does
#'   density and distance estimation in a single step, and for that `dens`
#'   specification this function simply returns the input embedding matrices
#'   (see R/calc_dist.R).
#'
#' @param df_list A list containing each samples' dimension reduction embedding,
#'   i.e. a list of matrices/data.frames. It is REQUIRED that each of these
#'   matrices have column names.
#' @param dens method used to estimate density, options are GMM (Gaussian
#'   mixture model) and KNN (k-nearest Neighbor)
#' @param k number of k nearest neighbour for KNN density estimation
#' @param num_components a vector of integers for the number of components to
#'   fit GMMS to
#' @param GMM_params optional GMM parameters
#' @param BPPARAM BiocParallel parameters
#' @return mod_list: a list of length number of samples, contains the estimated
#'   density for each sample
#'
#' @importFrom BiocParallel bplapply
#' @importFrom BiocParallel bpparam
#' @noRd
.calc_dens <- function(df_list, dens = c("GMM","KNN"), k, num_components,
                       GMM_params, BPPARAM){
  dens<-match.arg(dens)
  if(dens == "GMM"){
    # run (in parallel) GMM density fitting with `mclust::densityMclust`
    if ("G" %in% names(GMM_params)){
      stop("G cannot be specified in `GMM_params`. This is specified by `num_components` instead.")
    }
    # `mclust::densityMclust()` expects column names when invoked through
    # `do.call()` (required for R >= 4.5, otherwise it errors while assigning
    # dimnames).  
    hasNoNames <- vapply(df_list, function(x){is.null(colnames(x))},
        logical(1))
    if(any(hasNoNames)){
        stop("df_list must be a list of matrices with column names for ",
            "fitting the GMM density. `gloscope` checks for this, so this ",
            "means `.calc_dens` was called directly; it is not intended ",
            "as a user-facing function.")
    }
    # Normalise the matrices once up front to avoid repeatedly
    # copying large objects inside the parallel loop.
    # df_list <- lapply(df_list, function(mat){
    #   if (is.null(colnames(mat))) {
    #     colnames(mat) <- paste0("V", seq_len(ncol(mat)))
    #   }
    #   mat
    # })
    
    # `.fit_one_sample` is defined at the top level (not as a closure here)
    # so that parallel workers are not sent this function's environment,
    # which holds every sample's data.
    mod_list <- BiocParallel::bplapply(df_list, .fit_one_sample,
      num_components = num_components, GMM_params = GMM_params,
      BPPARAM=BPPARAM)
  }else if(dens == "KNN"){
    # The KNN algorithm takes the embedding coordinates as input and does not require density estimation
    mod_list <- df_list
  }
  
  return(mod_list)
}

#' @title Fit the GMM density of one sample
#' @description Worker function for `.calc_dens`: fits a GMM with
#'   `.fit_density_mclust` (equivalent to `mclust::densityMclust`).
#' @param z matrix of one sample's embedding (cells in rows)
#' @param num_components the user's requested vector of components
#' @param GMM_params further arguments for `mclust::densityMclust`
#' @return a `densityMclust` object
#' @noRd
.fit_one_sample <- function(z, num_components, GMM_params){
    G <- get_gmm_num_components_vec(nrow(z), num_components)
    .fit_density_mclust(z, G = G, GMM_params = GMM_params)
}
