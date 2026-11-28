test_that("Bundled datasets load cleanly and satisfy structural metadata", {
  data_dir <- if (dir.exists("data")) "data" else file.path("..", "..", "data")
  for (ds_name in c("wheat_rowcol_trial", "maize_alpha_trial", "sorghum_missing_trial")) {
    env <- new.env()
    if (requireNamespace("AgriDesignBench", quietly = TRUE) &&
        file.exists(system.file("data", paste0(ds_name, ".rda"), package = "AgriDesignBench"))) {
      utils::data(list = ds_name, package = "AgriDesignBench", envir = env)
    } else if (file.exists(file.path(data_dir, paste0(ds_name, ".rda")))) {
      load(file.path(data_dir, paste0(ds_name, ".rda")), envir = env)
    } else {
      skip("Dataset .rda not available in current check directory.")
    }
    df <- get(ds_name, envir = env)
    expect_s3_class(df, "data.frame")
    expect_true(!is.null(attr(df, "dgp_truth")))
    expect_true("yield_tha" %in% names(df))
  }
})
