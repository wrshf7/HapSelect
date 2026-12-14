#########################################
###### Haploblock Effects Class #########
#########################################

# compute_local_GEBV() and compute_haplotype_effects() return the same four parts, but the
# columns of their matrices mean different things: individuals for local GEBV, single
# chromosome copies for haplotype effects. Each gets its own subclass so functions that need
# one kind can refuse the other, and both share the "haploblock_effects" class for everything
# else (printing, the variance test, block selection, plots).

# The four parts every haploblock_effects object holds, in order
.haploblock_effects_parts = c("Haploblocks", "Haplotype_ID_Matrix", "Haplotype_Effect_Matrix", "Haplotypes")

# Subclass, and the function that makes it, for each kind of result
.haploblock_effects_types = list(
  local_gebv = list(class = "local_gebv_effects", made_by = "compute_local_GEBV()",        label = "local GEBV"),
  haplotype  = list(class = "haplotype_effects",  made_by = "compute_haplotype_effects()", label = "haplotype effects")
)

# Builds a haploblock_effects object.
# haploblocks   - data frame, one row per block (must hold Block_ID and Block)
# id_matrix     - matrix of haplotype IDs, rows = blocks (named by Block_ID), cols = individuals or chromosomes
# effect_matrix - matrix of effects, same layout as id_matrix
# haplotypes    - data frame of the unique haplotypes in each block
# type          - "local_gebv" or "haplotype"
create_haploblock_effects = function(haploblocks, id_matrix, effect_matrix, haplotypes, type){
  if(missing(type) || !is.character(type) || length(type) != 1 || !type %in% names(.haploblock_effects_types)){
    stop("'type' must be one of: ", paste(names(.haploblock_effects_types), collapse = ", "), ".")
  }

  structure(
    list(
      Haploblocks             = haploblocks,
      Haplotype_ID_Matrix     = id_matrix,
      Haplotype_Effect_Matrix = effect_matrix,
      Haplotypes              = haplotypes
    ),
    class = c(.haploblock_effects_types[[type]]$class, "haploblock_effects", "list")
  )
}

# Which kind of result x is: "local_gebv", "haplotype", or NA if neither subclass is set
.haploblock_effects_type = function(x){
  for(type in names(.haploblock_effects_types)){
    if(inherits(x, .haploblock_effects_types[[type]]$class)) return(type)
  }
  NA_character_
}

# Stops with a clear message unless x is a usable haploblock_effects object.
# x         - the object to check
# type      - optional; "local_gebv" or "haplotype" when only one kind of result will do
# needs     - optional; names of extra parts x must hold (e.g. those select_top_blocks() adds)
# needs_from - the function that adds the parts in needs, named in the error
# arg       - the argument name to use in messages; defaults to the expression passed as x
check_haploblock_effects = function(x, type = NULL, needs = NULL, needs_from = NULL, arg = deparse(substitute(x))){
  force(arg)

  if(!inherits(x, "haploblock_effects")){
    stop(sprintf("'%s' must be the output of compute_local_GEBV() or compute_haplotype_effects().", arg),
         call. = FALSE)
  }

  if(!is.null(type)){
    wanted = .haploblock_effects_types[[type]]
    if(!inherits(x, wanted$class)){
      held = .haploblock_effects_type(x)
      held = if(is.na(held)) "an unknown kind of result" else .haploblock_effects_types[[held]]$label
      stop(sprintf("'%s' must be the output of %s, but it holds %s.", arg, wanted$made_by, held),
           call. = FALSE)
    }
  }

  missing_parts = .haploblock_effects_parts[vapply(.haploblock_effects_parts, function(part) is.null(x[[part]]), logical(1))]
  if(length(missing_parts) > 0){
    stop(sprintf("'%s' is missing: %s.", arg, paste(missing_parts, collapse = ", ")), call. = FALSE)
  }

  haploblocks = x$Haploblocks
  if(!is.data.frame(haploblocks) || !all(c("Block_ID", "Block") %in% names(haploblocks))){
    stop(sprintf("'%s$Haploblocks' must be a data frame with Block_ID and Block columns.", arg), call. = FALSE)
  }

  if(!is.data.frame(x$Haplotypes)){
    stop(sprintf("'%s$Haplotypes' must be a data frame.", arg), call. = FALSE)
  }

  # Each matrix needs one row per block. Order is not checked, so re-sorting Haploblocks is fine.
  for(part in c("Haplotype_ID_Matrix", "Haplotype_Effect_Matrix")){
    rows = rownames(x[[part]])
    if(is.null(rows) || length(rows) != nrow(haploblocks) || !setequal(rows, haploblocks$Block_ID)){
      stop(sprintf("The rows of '%s$%s' must match '%s$Haploblocks$Block_ID'.", arg, part, arg), call. = FALSE)
    }
  }

  if(length(needs) > 0){
    missing_needs = needs[vapply(needs, function(part) is.null(x[[part]]), logical(1))]
    if(length(missing_needs) > 0){
      hint = if(is.null(needs_from)) "" else sprintf(" Run %s on it first.", needs_from)
      stop(sprintf("'%s' is missing: %s.%s", arg, paste(missing_needs, collapse = ", "), hint), call. = FALSE)
    }
  }

  invisible(x)
}

# Short summary in place of printing every matrix in full
print.haploblock_effects = function(x, ...){
  type        = .haploblock_effects_type(x)
  label       = if(is.na(type)) "unknown" else .haploblock_effects_types[[type]]$label
  haploblocks = x$Haploblocks
  n_blocks    = if(is.data.frame(haploblocks)) nrow(haploblocks) else NA_integer_

  blocks_line = format(n_blocks)
  if(is.data.frame(haploblocks) && "Chrom" %in% names(haploblocks)){
    n_chrom     = length(unique(haploblocks$Chrom))
    blocks_line = paste(blocks_line, "across", n_chrom, ngettext(n_chrom, "chromosome", "chromosomes"))
  }

  columns_label = if(identical(type, "haplotype")) "Chromosome copies:" else "Individuals:"
  n_columns     = if(is.null(x$Haplotype_Effect_Matrix)) NA_integer_ else ncol(x$Haplotype_Effect_Matrix)

  lines = c(
    sprintf("<haploblock_effects: %s>", label),
    sprintf("  %-20s%s", "Blocks:", blocks_line),
    sprintf("  %-20s%s", columns_label, format(n_columns))
  )

  if(is.data.frame(haploblocks) && "Num_Uniq_Hap" %in% names(haploblocks)){
    lines = c(lines, sprintf("  %-20s%s", "Haplotypes/block:",
                             paste("median", format(stats::median(haploblocks$Num_Uniq_Hap, na.rm = TRUE)))))
  }

  var_test_run = is.data.frame(haploblocks) && "P_Value" %in% names(haploblocks)
  n_selected = if(is.null(x$Haploblocks_GA)) NA_integer_ else nrow(x$Haploblocks_GA)
  ga_line = if(is.na(n_selected)) "not run" else paste(n_selected, ngettext(n_selected, "block", "blocks"), "selected")

  lines = c(
    lines,
    sprintf("  %-20s%s", "Variance test:", if(var_test_run) "run" else "not run"),
    sprintf("  %-20s%s", "Block selection:", ga_line),
    sprintf("  %-20s%s", "Parts:", paste0("$", names(x), collapse = "  "))
  )

  cat(lines, sep = "\n")
  invisible(x)
}
