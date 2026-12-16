library(GCCfactor)

fit <- multilevel(UKhouse, r_max = 5, depvar_header = "dlPrice",
                  i_header = "Region", j_header = "LPA_Type", t_header = "Date")
i <- match("North West", fit$block_names)
j <- match("Knowsley-Terraced", colnames(fit$Y_list[[i]]))

# Appendix C with four Bartlett lags. Separate HAC fits gave a negative variance.
stopifnot(
  isTRUE(all.equal(as.numeric(vcov_global_factor(fit, 34)), 3.79974394, tolerance = 1e-6)),
  isTRUE(all.equal(vcov_local_comp(fit, i, j, 34), 5.59212342, tolerance = 1e-6))
)
