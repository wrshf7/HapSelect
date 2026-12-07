# Builds a valid haploblock_effects object around an effect matrix, for tests that only care
# about some of its parts.
#
# effect_matrix - rows = blocks (named by Block_ID), cols = individuals or chromosome copies
# type          - "local_gebv" or "haplotype"
# haploblocks   - optional Haploblocks data frame; built from the matrix row names if left out
# ga            - if TRUE, also add the parts select_top_blocks() adds, keeping every block in
#                 its current order (so GA results match a matrix passed in directly)
make_test_haploblock_effects <- function(effect_matrix, type = "local_gebv", haploblocks = NULL, ga = FALSE) {
  block_ids <- rownames(effect_matrix)

  if (is.null(haploblocks)) {
    haploblocks <- data.frame(
      Block_ID     = block_ids,
      Block        = paste0(block_ids, "_m1;", block_ids, "_m2"),
      Chrom        = 1L,
      Num_Uniq_Hap = 2L,
      Block_Var    = apply(effect_matrix, 1, function(x) mean((x - mean(x))^2)),
      stringsAsFactors = FALSE
    )
  }

  id_matrix <- matrix(1L, nrow = nrow(effect_matrix), ncol = ncol(effect_matrix),
                      dimnames = dimnames(effect_matrix))

  haplotypes <- data.frame(
    Block_ID         = block_ids,
    Haplotype_ID     = 1L,
    Haplotype_Effect = 0,
    stringsAsFactors = FALSE
  )

  obj <- create_haploblock_effects(haploblocks, id_matrix, effect_matrix, haplotypes, type = type)

  if (ga) {
    obj$Haploblocks_GA             <- haploblocks
    obj$Haplotype_Effect_Matrix_GA <- as.data.frame(t(effect_matrix))
  }

  obj
}
