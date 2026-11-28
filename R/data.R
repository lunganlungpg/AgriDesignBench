#' Calibrated Wheat 12x12 Row-Column Spatial Trial Dataset
#'
#' A synthetic agricultural field trial dataset generated deterministically from
#' a 12 x 12 balanced row-column F-square design with six nitrogen treatments,
#' a north-south linear soil fertility gradient, and separable
#' AR(1) x AR(1) + nugget spatial errors.
#'
#' @format A data frame with 144 rows (plots) and 14 columns including
#'   \code{plot_id}, \code{row}, \code{col}, \code{x}, \code{y},
#'   \code{row_factor}, \code{col_factor}, \code{treatment}, \code{y}, and
#'   \code{yield_tha}. Ground-truth parameters are attached in
#'   \code{attr(wheat_rowcol_trial, "dgp_truth")}.
#' @source Generated reproducibly via \code{data-raw/prepare_datasets.R}.
"wheat_rowcol_trial"

#' Calibrated Maize 12-Hybrid Alpha-Lattice Trial Dataset
#'
#' A synthetic 12-treatment, 3-replicate alpha(0,1)-lattice trial on a 3 x 12
#' field grid with a localized fertility hotspot and isotropic exponential
#' spatial error covariance.
#'
#' @format A data frame with 36 rows (plots) and 15 columns including
#'   \code{rep}, \code{block_in_rep}, \code{block}, \code{treatment}, \code{y},
#'   and \code{yield_tha}.
#' @source Generated reproducibly via \code{data-raw/prepare_datasets.R}.
"maize_alpha_trial"

#' Calibrated Sorghum 6x8 Row-Column Trial with Spatial Missingness
#'
#' A synthetic 6-genotype trial on a 6 x 8 row-column grid experiencing
#' spatially clustered crop failure (12.5\% MAR_spatial missingness) under a
#' quadratic fertility trend and separable AR(1) x AR(1) errors.
#'
#' @format A data frame with 48 rows (plots) and 15 columns including
#'   \code{is_missing}, \code{y}, \code{y_latent}, and \code{yield_tha}.
#' @source Generated reproducibly via \code{data-raw/prepare_datasets.R}.
"sorghum_missing_trial"
