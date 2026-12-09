#' @title Calculate statistical divergence between all sample pairs
#'
#' @description This function calculates a matrix of pairwise divergences
#'   between input samples of single cell data.
#'
#' @param embedding_matrix a matrix or data.frame of latent embeddings with rows
#'   corresponding to cells and columns to dimensions
#' @param cell_sample_ids a vector of the samples IDs each cell comes from. Length
#'   must match the number of rows in `embedding_matrix`
#' @param dens the density estimation. One of c("GMM","KNN")
#' @param dist_metric distance metric to calculate the distance. One of
#'   c("KL","JS")
#' @param r number of Monte Carlo draws from each sample's fitted GMM (see
#'   `shared_draws`).
#' @param num_components a vector of integers for the number of components to
#'   fit GMMs to, default is c(5,10,15,20)
#' @param k number of nearest neighbours for KNN density estimation, default k =
#'   50. Samples with k or fewer cells are left out (their divergences are NA).
#' @param GMM_params optional mclust parameters, default is to restrict the fit
#'   model to only VVE
#' @param KNN_params optional arguments for either `FNN:KL.dist` (KL) or
#'   `RANN::nn2` (JS), default is NULL. `k` is set by the `k` argument, not
#'   here.
#' @param BPPARAM BiocParallel parameters, default is running in serial. Set
#'   random seed with `RNGseed` argument
#' @param prefit_density a named list of pre-fit `densityMclust` objects for
#'   each sample, default is NULL
#' @param return_density return the GMM parameter list or not (if applicable),
#'   default is FALSE
#' @param shared_draws (GMM only) If TRUE (default), each sample's `r` Monte
#'   Carlo draws are made once and used for every pair that includes that
#'   sample, which is about twice as fast. Each pair's estimate has the same
#'   distribution either way, but with shared draws the Monte Carlo errors of
#'   pairs that share a sample are correlated. If FALSE, new draws are made for
#'   each pair, so the Monte Carlo errors of different pairs are independent.
#'   Ignored for KNN, which has no Monte Carlo step.
#' @return A matrix containing the pairwise divergence or distance between all
#'   pairs of samples
#'
#' @examples
#' # Bring in small example data of single cell embeddings
#' data(example_SCE_small)
#' sample_ids <- SingleCellExperiment::colData(example_SCE_small)$sample_id 
#' pca_embeddings <- SingleCellExperiment::reducedDim(example_SCE_small,"PCA")
#' # Run gloscope on first 10 PCA embeddings
#' # We use 'KNN' option for speed ('GMM' is slightly slower)
#' pca_embeddings_subset <- pca_embeddings[,seq_len(10)] # select the first 10 PCs
#' dist_result <- gloscope(pca_embeddings_subset, sample_ids,
#'          dens="KNN", BPPARAM = BiocParallel::SerialParam(RNGseed=2))
#' dist_result
#'
#' @importFrom BiocParallel bplapply
#' @importFrom BiocParallel SerialParam
#' @importFrom utils combn
#' @rdname gloscope
#' @export

gloscope <- function(embedding_matrix, cell_sample_ids,
                dens = c("GMM","KNN"), dist_metric = c("KL","JS"),
                r = 10000, num_components = c(5,10,15,20), k = 50,
                GMM_params = list(modelNames = c("VVE"),verbose=FALSE,plot=FALSE),
                KNN_params = NULL,
                BPPARAM = BiocParallel::SerialParam(),
                prefit_density = NULL, return_density = FALSE,
                shared_draws = TRUE){
    dens<-match.arg(dens)
    if(!(isTRUE(shared_draws) || isFALSE(shared_draws))){
        stop("`shared_draws` must be TRUE or FALSE.")
    }
    dist_metric<-match.arg(dist_metric)
    if(dens == "KNN" && dist_metric == "JS"){
        warning("The k-nearest neighbour estimate of the Jensen-Shannon ",
                "divergence (dens = \"KNN\", dist_metric = \"JS\") is ",
                "unreliable and is largely included for completeness and ",
                "internal evaluation. For the typical number of cells seen ",
                "per patient (2,000-5,000) it can be strongly biased ",
                "downward, even negative for clearly different samples. We ",
                "suggest dens = \"GMM\" with dist_metric = \"JS\" instead.",
                call. = FALSE)
    }
    # Input safety check
    if(length(cell_sample_ids)!=nrow(embedding_matrix)){
        stop("The number of cells in the embedding matrix does not match the number of sample labels.")
    }

    # Extract the unique sample IDs as characters
    cell_sample_ids <- as.character(cell_sample_ids)
    unique_sample_ids <- unique(cell_sample_ids)
    names(unique_sample_ids) <- unique_sample_ids

    if(is.null(colnames(embedding_matrix))){
      # GMM fitting now requires column names for matrix
      colnames(embedding_matrix)<-paste("Dim",seq_len(ncol(embedding_matrix)),sep="")
    }
    # Results may be unreliable for samples with less than 500 cells
    # We raise a warning denoting samples for which this is the case
    MIN_CELLS <- 500
    cells_per_sample <- lengths(split(seq_along(cell_sample_ids),
        factor(cell_sample_ids, levels = unique_sample_ids)))
    if(sum(cells_per_sample < MIN_CELLS) > 0){
        small_samples <- names(cells_per_sample)[cells_per_sample < MIN_CELLS]
        samples_to_warn <- paste(shQuote(small_samples, type="cmd"), collapse=", ")
        warning("The following samples have fewer than ", MIN_CELLS,
                " cells. This may lead to unreliable results.\n",
                samples_to_warn)
    }

    # If a sample has fewer cells than the `k` argument and `dens=="KNN"`,
    # its cells are ignored and its pairwise divergences are NA-valued.
    knn_na_values <- FALSE # Flag to add NA divergences to output matrix
    # Each cell needs k neighbours among the other cells of its sample, so a
    # sample needs at least k + 1 cells.
    if(dens == "KNN" && (sum(cells_per_sample <= k) > 0)){
        knn_na_values <- TRUE
        knn_withheld_samples <- names(cells_per_sample)[cells_per_sample <= k]
        samples_to_warn <- paste(shQuote(knn_withheld_samples, type="cmd"), collapse=", ")
        warning("The following samples have fewer than the minimum of ", k + 1,
                " cells required to run k-Nearest Neighbors. ",
                "Divergence pairs including these samples have value NA in the divergence matrix.\n",
                samples_to_warn)
        # Remove cells from the affected units
        embedding_matrix <- embedding_matrix[!(cell_sample_ids %in% knn_withheld_samples),,drop=FALSE]
        cell_sample_ids <- cell_sample_ids[!(cell_sample_ids %in% knn_withheld_samples)]
        # Remove the associated sample IDs to avoid an error when running kNN
        unique_sample_ids <- unique(cell_sample_ids)
        names(unique_sample_ids) <- unique_sample_ids
    }

    # We create a list indexed by sample ID containing each sample's embedding
    # matrix
    # (`split` finds every sample's rows in one pass over the cells)
    sample_rows <- split(seq_along(cell_sample_ids),
        factor(cell_sample_ids, levels = unique_sample_ids))
    sample_matrix_list <- lapply(sample_rows,
        function(rows){embedding_matrix[rows,,drop=FALSE]})
    # Saved `mclust` densities can be used instead of running the package by
    # setting the `prefit_density` optional argument to a list indexed by sample ID
    # containing a fit `densityMclust` object for each
    if(is.null(prefit_density)){
        mod_list <- .calc_dens(sample_matrix_list, dens = dens, 
        k = k, num_components = num_components,
        GMM_params = GMM_params, BPPARAM = BPPARAM)
    } else {
        # Validate that prefit_density contains densityMclust objects
        for(i in seq_along(prefit_density)){
            obj <- prefit_density[[i]]
            obj_name <- names(prefit_density)[i]
            if(is.null(obj_name)) obj_name <- paste0("[[", i, "]]")
           
            # Check if it's a densityMclust object
            if(!inherits(obj, "densityMclust")){
                # Provide specific guidance if it's a Mclust object
                if(inherits(obj, "Mclust")){
                    stop(
                        sprintf(
                            "prefit_density%s is a 'Mclust' object, but 'densityMclust' is required.\n",
                            obj_name
                        ),
                        "  Use mclust::densityMclust() instead of mclust::Mclust().\n",
                        "  See ?gloscope for more details."
                    )
                } else {
                    stop(
                        sprintf(
                            "prefit_density%s must be a 'densityMclust' object.\n",
                            obj_name
                        ),
                        "  Found object of class: ", class(obj)[1], "\n",
                        "  Use mclust::densityMclust() to create the correct object type.\n"
                    )
                }
            }
        }
        mod_list <- prefit_density
    }


    # Only what the divergence calculation needs is sent to the parallel
    # workers: the GMM parameters (not the data and per-cell results kept in
    # `densityMclust` objects), or for KNN the embedding matrices.
    knn_within <- NULL
    if(dens == "GMM"){
        missing_fit <- setdiff(unique_sample_ids, names(mod_list))
        if(length(missing_fit) > 0){
            stop("No fitted density for samples: ",
                paste(missing_fit, collapse = ", "))
        }
        dist_mod_list <- lapply(mod_list[unique_sample_ids], .gmm_light)
    } else {
        dist_mod_list <- lapply(sample_matrix_list, as.matrix)
        # The within-sample nearest neighbour terms depend on only one sample,
        # so compute them once per sample rather than once per pair.
        if (typeof(KNN_params) == "list" & "k" %in% names(KNN_params)){
            stop("k cannot be specified in `KNN_params`. ",
                "This is specified by `k` instead.")
        }
        within_params <- c(list(k = k), KNN_params)
        knn_within <- BiocParallel::bplapply(dist_mod_list, .knn_within,
            dist_metric = dist_metric, KNN_params = within_params,
            BPPARAM = BPPARAM)
    }

    if(dens == "GMM" && shared_draws){
        # Monte Carlo estimates: one task per sample draws that sample's points
        # once and evaluates them under every sample's GMM (one row of the
        # matrix of one-directional divergences).
        # NOTE: `.calc_dist` (per pair, with new draws for each pair) also has
        # options not available from `gloscope` (`varapp`, `epapp`, `ep`); see
        # `R/calc_dist.R`.
        div_rows <- BiocParallel::bplapply(unique_sample_ids, .gmm_div_row,
            mod_list = dist_mod_list, dist_metric = dist_metric, r = r,
            BPPARAM = BPPARAM)
        one_way <- do.call(rbind, div_rows)
        one_way <- one_way[unique_sample_ids, unique_sample_ids, drop = FALSE]
        divergence_matrix <- one_way + t(one_way)
        if(dist_metric == "JS") divergence_matrix <- divergence_matrix/2
        dimnames(divergence_matrix) <- list(unique_sample_ids,
            unique_sample_ids)
    } else {
        # KNN, or GMM with `shared_draws = FALSE` (new Monte Carlo draws for
        # each pair): one task per pair of samples
        sample_pairs <- utils::combn(unique_sample_ids, 2)
        # Convert patient pairs to a list for BiocParallel::bplapply
        patient_pair_list <- lapply(seq_len(ncol(sample_pairs)), function(i) sample_pairs[,i])
        divergence_list <- BiocParallel::bplapply(patient_pair_list,
            .calc_dist_pair, mod_list = dist_mod_list, df_list = NULL, dist_metric = dist_metric,
            dens = dens, r = r, k = k, KNN_params = KNN_params,
            varapp = FALSE, epapp = FALSE, ep = NA, knn_within = knn_within,
            BPPARAM = BPPARAM)
    
        # Convert pair-wise distances to a symmetric distance matrix
        divergence_vec <- unlist(divergence_list)
        divergence_matrix <- matrix(0, ncol = length(unique_sample_ids),
                                    nrow = length(unique_sample_ids))
        rownames(divergence_matrix) <- unique_sample_ids
        colnames(divergence_matrix) <- unique_sample_ids
        divergence_matrix[lower.tri(divergence_matrix, diag=FALSE)] <- divergence_vec
        divergence_matrix[upper.tri(divergence_matrix)] <- t(divergence_matrix)[upper.tri(divergence_matrix)]
    }

    if(knn_na_values){
        # pad matrix with NA divergences if kNN density estimate cannot be run for
        # some units
        full_samples <- c(unique_sample_ids, knn_withheld_samples)
        num_total <- length(full_samples)
        num_included <- length(unique_sample_ids)
        num_withheld <- length(knn_withheld_samples)
        na_pad_col <- matrix(NA, nrow = num_included, ncol = num_withheld)
        na_pad_row <- matrix(NA, nrow = num_withheld, ncol = num_total)
        divergence_matrix <- cbind(divergence_matrix,na_pad_col)
        divergence_matrix <- rbind(divergence_matrix,na_pad_row)
        rownames(divergence_matrix) <- full_samples
        colnames(divergence_matrix) <- full_samples
    }

    if(dens == "GMM"){
        mod_list <- lapply(mod_list,
            function(x){x[-which(names(x) %in% c("data", "classification","uncertainty", "density"))]})
    }
    if(return_density && dens == "GMM"){
        return(list(dist = divergence_matrix, modlist = mod_list))
    } else{
        return(divergence_matrix)
    }
}


