##################################
###### Haploblock GWAS Test ######
##################################

# TODO: check geno layout, and handle missing genotypes and monomorphic markers (both crash eigen())

#head function to export
haploblock_var_test = function(haploblock_obj, geno, gen_var, threshold = 0.9){
  report_step("block_var_test")

  check_haploblock_effects(haploblock_obj)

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

  # Each block's markers, read from the Block column by name so column order does not matter
  block_markers = setNames(
    strsplit(haploblock_obj$Haploblocks$Block, ";"),
    haploblock_obj$Haploblocks$Block_ID
  )

  # A block marker missing from geno would otherwise be dropped silently, and a block with none
  # of its markers found would be scored as a single marker
  missing_markers = setdiff(unlist(block_markers), geno[, 1])
  if(length(missing_markers) > 0){
    stop("Some haploblock markers are missing from 'geno': ",
         paste(utils::head(missing_markers, 5), collapse = ", "),
         if(length(missing_markers) > 5) ", ...",
         call. = FALSE)
  }

  hs_with_progress({
    p = progressr::progressor(steps = nrow(haploblock_obj$Haploblocks))

    #extract block IDs
    haploblocks = haploblock_obj$Haploblocks$Block_ID

    #compute effective marker number for each block
    eff_markers = purrr::map_vec(haploblocks, function(haploblock){

      #extract markers
      markers = block_markers[[haploblock]]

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
