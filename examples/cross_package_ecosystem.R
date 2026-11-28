# ==============================================================================
# Cross-Package R Ecosystem Recipes for AgriDesignBench
# Demonstrates connecting AgriDesignBench layouts/trials with:
#   ggplot2, nlme, lme4, glmmTMB, emmeans, SpATS, agricolae, desplot, knitr
# ==============================================================================

if (requireNamespace("AgriDesignBench", quietly = TRUE)) {
  library(AgriDesignBench)
} else {
  for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) {
    if (!grepl("data\\.R$", f)) source(f, encoding = "UTF-8")
  }
}

# Build a clean trial dataset from AgriDesignBench
fld <- create_field_grid(6, 6, row_spacing = 2, col_spacing = 1)
trt <- define_treatments(6, effects = c(-0.6, -0.3, 0, 0, 0.3, 0.6))
des <- design_rcbd(fld, trt, orientation = "compact", seed = 42)
td  <- simulate_trial_data(des, trend_type = "linear",
                           trend_params = list(beta_row = 1.8, beta_col = 0.5),
                           error_type = "ar1xar1", sigma2 = 0.8, nugget = 0.2,
                           error_params = list(rho_row = 0.7, rho_col = 0.5),
                           seed = 99)
dat <- td$data

# 1) ggplot2 adapter built into AgriDesignBench
if (requireNamespace("ggplot2", quietly = TRUE)) {
  print(to_ggplot(des))
  print(to_ggplot(td, layer = "y"))
}

# 2) nlme::lme (Always available in R recommended packages)
fit_nlme <- nlme::lme(y ~ 0 + treatment, random = ~ 1 | block, data = dat, method = "REML")
cat("nlme::lme fixed effects:\n")
print(round(nlme::fixef(fit_nlme), 4))

# 3) lme4 + lmerTest + emmeans
if (requireNamespace("lme4", quietly = TRUE)) {
  fit_lme4 <- lme4::lmer(y ~ treatment + (1 | block), data = dat, REML = TRUE)
  if (requireNamespace("emmeans", quietly = TRUE)) {
    print(emmeans::emmeans(fit_lme4, "pairwise" ~ treatment))
  }
}

# 4) glmmTMB spatial Matérn/AR(1) or mixed model
if (requireNamespace("glmmTMB", quietly = TRUE)) {
  dat$pos <- glmmTMB::numFactor(dat$x, dat$y)
  dat$grp <- factor(1)
  fit_tmb <- glmmTMB::glmmTMB(y ~ treatment + exp(pos + 0 | grp), data = dat)
  print(summary(fit_tmb))
}

# 5) SpATS 2D P-spline spatial field trial model
if (requireNamespace("SpATS", quietly = TRUE)) {
  dat$R <- factor(dat$row)
  dat$C <- factor(dat$col)
  fit_spats <- SpATS::SpATS(
    response = "y", genotype = "treatment", genotype.as.random = FALSE,
    spatial = ~ SpATS::PSANOVA(col, row, nseg = c(4, 4)),
    random = ~ R + C, data = dat
  )
  plot(fit_spats)
}

# 6) desplot agricultural layout heatmap
if (requireNamespace("desplot", quietly = TRUE)) {
  desplot::desplot(y ~ col + row, data = dat, text = treatment, out1 = block,
                   main = "AgriDesignBench + desplot")
}

# 7) knitr::kable markdown table formatting
if (requireNamespace("knitr", quietly = TRUE)) {
  fit_adb <- fit_design_model(td, "gls_ar1xar1")
  cat(knitr::kable(head(estimate_contrasts(fit_adb)$table, 5), digits = 3), sep = "\n")
}
