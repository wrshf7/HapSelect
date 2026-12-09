##################################
###### Haploblock GWAS Test ######
##################################

# Unexported and excluded from coverage while it awaits clean-up: it needs checks on geno, a
# reference to its method in its documentation, and fuller tests before it is exported again.
#
# The statistic follows equation 5 of the HapSelect paper (Shaffer et al., bioRxiv 2026,
# doi:10.64898/2026.07.08.737160): df_j * var_block_j / var_null, tested against a chi-squared
# distribution with 1 degree of freedom. df_j is deliberately part of the statistic rather than
# the degrees of freedom.

# nocov start

# Entry point, internal until the clean-up above is done
haploblock_var_test = function(haploblock_obj, geno, gen_var, threshold = 0.9){
  report_step("block_var_test")

  if (
    missing(gen_var) ||
    !is.numeric(gen_var) ||
    length(gen_var) != 1 ||
    is.na(gen_var) ||
    gen_var <= 0
  ) {
    stop("Please provide a valid value for the additive genetic variance (single positive numeric). This should be the estimate from GBLUP or computed as a function of the additive marker variance from a marker model.")
  }

  # No missing() check here, unlike gen_var: threshold has a default, and missing() is TRUE
  # whenever the argument is left out, default or not
  if (
    !is.numeric(threshold) ||
    length(threshold) != 1 ||
    is.na(threshold) ||
    threshold < 0 || threshold > 1
  ) {
    stop("Please provide a valid threshold (single numeric between 0 and 1).")
  }

  null_block_var = gen_var / nrow(haploblock_obj$Haploblocks)

  hs_with_progress({
    p = progressr::progressor(steps = nrow(haploblock_obj$Haploblocks))

    #extract block IDs
    haploblocks = haploblock_obj$Haploblocks$Block_ID

    #compute effective marker number for each block
    eff_markers = purrr::map_vec(haploblocks, function(haploblock){

      #extract markers
      markers = unlist(strsplit(haploblock_obj$Haploblocks[haploblock_obj$Haploblocks$Block_ID == haploblock, 1], ";"))

      block_geno = t(geno[geno[,1] %in% markers,4:ncol(geno)])

      if(length(markers) > 1){

        cor_mat = cor(block_geno) #scale and center - helps with eigen decomposition
        eig = eigen(cor_mat, symmetric = TRUE)$values #extract eigenvalues
        cumvar = cumsum(eig) / sum(eig) #cumulative variance explained by each eigenvalue
        df_val = min(which(cumvar > threshold))

      } else{
        df_val = 1
      }

      p()

      return(df_val)
    })
  })

  haploblock_obj$Haploblocks$Eff_Markers = eff_markers
  haploblock_obj$Haploblocks$Test_Stat = haploblock_obj$Haploblocks$Block_Var / null_block_var * haploblock_obj$Haploblocks$Eff_Markers
  haploblock_obj$Haploblocks$P_Value = stats::pchisq(haploblock_obj$Haploblocks$Test_Stat, df = 1, lower.tail = FALSE)
  haploblock_obj$Haploblocks$Bonferroni_P = stats::p.adjust(haploblock_obj$Haploblocks$P_Value, method = "bonferroni", n = length(haploblocks))
  haploblock_obj$Haploblocks$FDR = stats::p.adjust(haploblock_obj$Haploblocks$P_Value, method = "BH", n = length(haploblocks))

  return(haploblock_obj)
}
# nocov end
