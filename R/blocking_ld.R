##################################
###### LD Based Haploblocks ######
##################################

# Top-level function. Splits the LD data by chromosome, optionally parallelises
# across chromosomes, and returns a named list of blocks per chromosome.
#
# ld        : pairwise LD table across all chromosomes
#             (columns: Chrom, Locus1, Locus2, Name1, Name2, LD)
# map       : marker map table with columns SNP, Chromosome, Position
# method    : "flanking" — extend using LD between candidate and edge marker only;
#             "average"  — extend using mean LD between candidate and all markers in the block
# tolerance : number of consecutive below-threshold markers tolerated during extension
# tol_reset : if TRUE, reset tolerance counter each time a marker is accepted
# threshold : minimum LD (r²) required to seed or extend a block
# start     : "LD"        — seed blocks from highest-LD adjacent pairs first;
#             "beginning" — sweep chromosome left to right from the first marker
# parallel  : if TRUE, process chromosomes in parallel, across the cores cpu_cores() allows
perform_ld_blocking = function(ld, map, method = c("flanking", "average"), tolerance = 1,
                      tol_reset = TRUE, threshold = 0.7,
                      start = c("LD", "beginning"), parallel = FALSE) {
  report_step("ld_blocking")

  required_ld_cols = c("Chrom", "Locus1", "Locus2", "Name1", "Name2", "LD")
  if(!is.data.frame(ld) || !all(required_ld_cols %in% colnames(ld))){
    stop("ld must be a data frame with columns: Chrom, Locus1, Locus2, Name1, Name2, LD. ",
         "Use plink_pairwise_ld(), plink_pairwise_ld_geno(), or pairwise_ld() to generate this object.")
  }
  if(!is.numeric(ld$LD) || any(ld$LD < 0 | ld$LD > 1, na.rm = TRUE)){
    stop("The LD column must contain numeric r² values between 0 and 1.")
  }

  start  = match.arg(start)
  method = match.arg(method)

  # Every chromosome the map holds markers on is blocked, not only those the LD table has
  # pairs for. A chromosome with a single marker has no pairs, nor does one whose pairs all fell
  # below an r^2 floor; its markers are each put in a block of their own, as a marker missing
  # from the LD table within a chromosome is, rather than being left out of the blocks altogether.
  # The map's chromosome is read by column, as chromo_blocking() reads it.
  ld_chromosomes  = unique(ld$Chrom)
  map_chromosomes = unique(map[[2]][!is.na(map[[2]])])
  unpaired        = map_chromosomes[!(as.character(map_chromosomes) %in% as.character(ld_chromosomes))]
  if (length(unpaired) > 0) {
    n_unpaired = sum(as.character(map[[2]]) %in% as.character(unpaired))
    warning(sprintf(
      paste0("The LD table has no LD pairs on %s %s, so each of %s %d marker%s is put in a block ",
             "of its own. A chromosome with a single marker has no pairs, nor does one whose pairs ",
             "all fell below an r^2 floor."),
      if (length(unpaired) == 1) "chromosome" else "chromosomes",
      paste(sort(unpaired), collapse = ", "),
      if (length(unpaired) == 1) "its" else "their",
      n_unpaired, if (n_unpaired == 1) "" else "s"
    ), call. = FALSE)
  }

  chromosomes = sort(unique(c(ld_chromosomes, unpaired)))
  ld          = lapply(chromosomes, function(chr) ld[as.character(ld$Chrom) == as.character(chr), , drop = FALSE])

  if (parallel == TRUE) {
    # The split is by chromosome, so more workers than chromosomes cannot help. The plan in
    # place beforehand is put back afterwards, whether or not the run succeeds
    workers  = max(1L, min(cpu_cores(), length(ld)))
    # Starting the workers and sending them their chromosomes counts nothing, and takes seconds
    report_status(sprintf("Starting %d workers", workers))
    old_plan = future::plan(multisession, workers = workers)
    on.exit(future::plan(old_plan), add = TRUE)
  }

  hs_with_progress({
    p = progressor(steps = length(chromosomes))

    # The chromosome is passed alongside its pairs, since a chromosome with none has no Chrom to
    # read it from
    block_chromosome = function(chr, chromosome) {
      signal_chromosome_stage(chr, "blocking")
      chrom_blocks = chromo_blocking(
        chr       = chr,
        ld        = chromosome,
        map       = map,
        method    = method,
        tolerance = tolerance,
        threshold = threshold,
        start     = start,
        tol_reset = tol_reset
      )
      # Signalled ahead of the tick, which prints the line for this chromosome above the bar
      signal_chromosome_stage(chr, "done", n_blocks = length(chrom_blocks),
                              n_multi_marker = sum(lengths(chrom_blocks) >= 2L))
      p()
      return(chrom_blocks)
    }

    # seed = TRUE gives each worker a parallel-safe RNG stream. Blocking draws no random
    # numbers, but loading packages on a worker can, and future warns when it does
    blocks_list = track_chromosome_stages(
      if (parallel == TRUE) {
        furrr::future_map2(chromosomes, ld, block_chromosome, .options = furrr::furrr_options(seed = TRUE))
      } else {
        purrr::map2(chromosomes, ld, block_chromosome)
      },
      chromosomes = chromosomes,
      describe_done = function(chromosome, d) {
        sprintf("%s Chromosome %s: %d blocks (%d with 2+ markers)", cli::symbol$tick,
                chromosome, d$n_blocks, d$n_multi_marker)
      },
      p = p
    )
  })

  names(blocks_list) = as.character(chromosomes)
  return(blocks_list)
}

# extend_block -----------------------------------------------------------------
# NOTE: This is an R implementation and it is much slower than the C++ version in extend_block.cpp. (3.5× to 17.5× depending on method and settings)
#       It is retained here for clarity and testing purposes.
# markers one at a time until the LD threshold is no longer met.
#
# direction    : -1 to extend left, +1 to extend right
# edge_marker  : the marker currently at the boundary of the block in the
#                direction of extension
# marker_names : ordered list of marker names for the chromosome,
#                sorted by physical position
# marker_idx   : named integer lookup of marker name -> position index,
#                pre-built in chromo_blocking for O(1) position lookups
# assigned     : lookup table of marker name -> TRUE/FALSE indicating whether
#                each marker has already been placed in a block
# ld_lookup    : named numeric lookup of "Name1,Name2" -> LD value,
#                pre-built in chromo_blocking for O(1) LD lookups
# block        : marker names currently in the block
# method       : "flanking" — LD of candidate vs edge marker only;
#                "average"  — mean LD of candidate vs all markers in the block
# threshold    : minimum LD value required to extend the block
# tolerance    : number of consecutive below-threshold markers allowed before
#                stopping (absorbed into the block if a later marker meets the threshold)
# tol_reset    : if TRUE, reset the tolerance counter after each accepted marker
extend_block = function(direction, edge_marker, marker_names, marker_idx,
                        assigned, ld_lookup, block, method, threshold,
                        tolerance, tol_reset) {

  tolerance_counter = 0
  failed_markers    = c()

  repeat {

    edge_index = marker_idx[[edge_marker]]

    if (direction == -1 && edge_index == 1)                  break
    if (direction ==  1 && edge_index == length(marker_names))  break

    step = length(failed_markers) + 1
    if (direction == -1) {
      candidate_marker = marker_names[edge_index - step]
    } else {
      candidate_marker = marker_names[edge_index + step]
    }

    if (length(candidate_marker) == 0 || is.na(candidate_marker)) break
    if (assigned[candidate_marker])                             break

    if (method == "flanking") {
      if (direction == -1) {
        # candidate is to the left so Name1 = candidate, Name2 = edge
        ld_vals = ld_lookup[paste(candidate_marker, edge_marker, sep = ",")]
      } else {
        # candidate is to the right so Name1 = edge, Name2 = candidate
        ld_vals = ld_lookup[paste(edge_marker, candidate_marker, sep = ",")]
      }
    }

    if (method == "average") {
      if (direction == -1) {
        # candidate is to the left so Name1 = candidate, Name2 = any block SNP
        ld_vals = ld_lookup[paste(candidate_marker, block, sep = ",")]
      } else {
        # candidate is to the right so Name1 = any block SNP, Name2 = candidate
        ld_vals = ld_lookup[paste(block, candidate_marker, sep = ",")]
      }
    }

    ld_mean = mean(ld_vals, na.rm = TRUE)

    if (ld_mean <= threshold || is.nan(ld_mean)) {
      if (tolerance_counter >= tolerance) {
        break
      } else {
        tolerance_counter = tolerance_counter + 1
        failed_markers = c(candidate_marker, failed_markers)
        next
      }
    }

    if (tol_reset) tolerance_counter = 0

    if (length(failed_markers) > 0) {
      # failed_markers holds the most recent failure first: the order they sit in going left,
      # and the reverse of it going right
      if (direction == -1) {
        block = c(candidate_marker, failed_markers, block)
      } else {
        block = c(block, rev(failed_markers), candidate_marker)
      }
      failed_markers = c()
    } else {
      if (direction == -1) {
        block = c(candidate_marker, block)
      } else {
        block = c(block, candidate_marker)
      }
    }

    edge_marker = candidate_marker
  }

  return(block)
}


# make_blocks ------------------------------------------------------------------
# NOTE: This is an R implementation and it is much slower than the C++ version in make_blocks.cpp (3.5× to 17.5× depending on method and settings)
#       It is retained here for clarity and testing purposes.
# Drives block formation for a single chromosome. Finds seed marker pairs and
# calls extend_block to grow each block left and right. Any markers not absorbed
# into a block remain unassigned and are handled by the caller.
#
# ld_lookup        : named numeric lookup of "Name1,Name2" -> LD value,
#                    pre-built in chromo_blocking for O(1) LD lookups
# ld_adj           : adjacent-only subset of the chromosome LD table
#                    (Locus2 == Locus1 + 1); used to find seed pairs
# marker_names     : ordered list of marker names for the chromosome,
#                    sorted by physical position
# marker_idx       : named integer lookup of marker name -> position index,
#                    pre-built in chromo_blocking for O(1) position lookups
# marker_positions : physical positions of each marker, matching the order of marker_names
# first_marker     : name of the first (leftmost) marker on the chromosome
# last_marker      : name of the last (rightmost) marker on the chromosome
# assigned         : lookup table of marker name -> TRUE/FALSE indicating whether
#                    each marker is already in a block
# method           : LD evaluation method passed through to extend_block
# threshold        : minimum LD value required to seed or extend a block
# tolerance        : consecutive below-threshold markers allowed during extension
# tol_reset        : whether to reset the tolerance counter on each accepted marker
# start            : "LD"        — seed from the highest-LD adjacent pair first;
#                    "beginning" — sweep left to right from the first marker
make_blocks = function(ld_lookup, ld_adj, marker_names, marker_idx,
                       marker_positions, first_marker, last_marker, assigned,
                       method, threshold, tolerance, tol_reset, start) {

  chrom_blocks = list()

  if (start == "LD") {

    repeat {

      # Nothing left to seed from, including a chromosome whose adjacent pairs all fell below
      # an r^2 floor, which arrives here with none at all
      if (nrow(ld_adj) == 0) break

      max_ld_idx = which.max(ld_adj$LD)
      max_ld     = ld_adj$LD[max_ld_idx]
      if (max_ld <= threshold) break

      seed_marker_left  = as.character(ld_adj$Name1[max_ld_idx])
      seed_marker_right = as.character(ld_adj$Name2[max_ld_idx])

      # if either seed marker is already in a block, drop this pair and move on
      if (assigned[seed_marker_left] || assigned[seed_marker_right]) {
        ld_adj = ld_adj[-max_ld_idx, ]
        next
      }

      block = c(seed_marker_left, seed_marker_right)

      block = extend_block(
        direction    = -1,
        edge_marker  = seed_marker_left,
        marker_names = marker_names,
        marker_idx   = marker_idx,
        assigned     = assigned,
        ld_lookup    = ld_lookup,
        block        = block,
        method       = method,
        threshold    = threshold,
        tolerance    = tolerance,
        tol_reset    = tol_reset
      )

      block = extend_block(
        direction    = 1,
        edge_marker  = seed_marker_right,
        marker_names = marker_names,
        marker_idx   = marker_idx,
        assigned     = assigned,
        ld_lookup    = ld_lookup,
        block        = block,
        method       = method,
        threshold    = threshold,
        tolerance    = tolerance,
        tol_reset    = tol_reset
      )

      assigned[block] = TRUE
      chrom_blocks[[length(chrom_blocks) + 1]] = block

      # remove all adjacent pairs that involve markers now in this block
      pairs_in_block = with(ld_adj, Name1 %in% block | Name2 %in% block)
      ld_adj = ld_adj[!pairs_in_block, ]

      if (nrow(ld_adj) == 0) break
    }

  } else if (start == "beginning") {

    position   = 1
    total_snps = length(marker_names)

    repeat {

      seed_marker = as.character(marker_names[position])
      block          = seed_marker

      block = extend_block(
        direction    = 1,
        edge_marker  = seed_marker,
        marker_names = marker_names,
        marker_idx   = marker_idx,
        assigned     = assigned,
        ld_lookup    = ld_lookup,
        block        = block,
        method       = method,
        threshold    = threshold,
        tolerance    = tolerance,
        tol_reset    = tol_reset
      )

      assigned[block] = TRUE
      chrom_blocks[[length(chrom_blocks) + 1]] = block

      position = marker_idx[[block[length(block)]]] + 1
      if (position > total_snps) break
    }
  }

  return(list(chrom_blocks, assigned))
}

# make_blocks_c ---------------------------------------------------------------
# Wrapper around the C++ implementation of make_blocks. Accepts the same
# arguments and returns the same result, but delegates to compiled code.
# This is much faster than the R implementation, especially on larger chromosomes, and is the default in chromo_blocking.
make_blocks_c = function(ld_lookup, ld_adj, marker_names, marker_idx,
                          marker_positions, first_marker, last_marker, assigned,
                          method, threshold, tolerance, tol_reset, start) {
  make_blocks_cpp(
    ld_lookup    = ld_lookup,
    ld_adj       = ld_adj,
    marker_names = marker_names,
    marker_idx   = marker_idx,
    assigned     = assigned,
    method       = method,
    threshold    = threshold,
    tolerance    = as.integer(tolerance),
    tol_reset    = tol_reset,
    start        = start
  )
}

# chromo_blocking --------------------------------------------------------------
# Coordinates haploblock formation for a single chromosome. Prepares the
# chromosome-level data, builds the O(1) lookup structures, calls make_blocks,
# then adds any unassigned markers as singleton blocks.
#
# chr       : chromosome identifier (matches values in ld$Chrom)
# ld        : pairwise LD table, pre-filtered to this chromosome
# map       : marker map table with columns SNP, Chromosome, Position
# method    : LD evaluation method ("flanking" or "average")
# tolerance : consecutive below-threshold markers allowed during block extension
# tol_reset : whether to reset the tolerance counter on each accepted marker
# threshold : minimum LD value to seed or extend a block
# start     : seed strategy ("LD" or "beginning")
chromo_blocking = function(chr, ld, map, method, tolerance, tol_reset,
                           threshold, start) {

  ld_chrom = ld[ld$Chrom == chr, ]
  ld_adj   = ld_chrom[ld_chrom$Locus2 == ld_chrom$Locus1 + 1, ]
  # A pair with no LD value cannot seed a block. It is dropped here, for both implementations:
  # the C++ maximum would otherwise pick it, as every comparison with NaN is false
  ld_adj   = ld_adj[!is.na(ld_adj$LD), ]

  # The marker list comes from the map, which holds every marker, rather than from
  # the LD table, which holds pairs. A marker whose pairs all fall below the r^2
  # floor the caller used - pairwise_ld(min_r2 = ), PLINK's --ld-window-r2 - is
  # absent from the table altogether, so reading the list from there drops it from
  # the blocking entirely instead of leaving it as a block of its own.
  #
  # The chromosome and position are read by column rather than by name, as
  # check_file() and check_ld_matrix() do, since a map reaches here both before and
  # after order_map(), which renames columns 1 to 3 to SNP, Chromosome, Position.
  on_chrom = !is.na(map[[2]]) & map[[2]] == chr
  if (!any(on_chrom)) {
    stop("The map has no markers on chromosome ", chr, ", which the LD table has ",
         "pairs for. Check that ld and map describe the same markers, and that the ",
         "chromosome labels match - order_map() numbers text labels.")
  }

  marker_names     = as.character(map[[1]][on_chrom])
  marker_positions = as.numeric(map[[3]][on_chrom])

  # Both are reordered together: they are read positionally from here on
  marker_order     = order(marker_positions)
  marker_names     = marker_names[marker_order]
  marker_positions = marker_positions[marker_order]

  first_marker = marker_names[1]
  last_marker  = marker_names[length(marker_names)]

  assigned        = rep(FALSE, length(marker_names))
  names(assigned) = marker_names

  # build once per chromosome; passed down to avoid rebuilding on every extension step
  ld_lookup  = setNames(ld_chrom$LD, paste(ld_chrom$Name1, ld_chrom$Name2, sep = ","))
  marker_idx = setNames(seq_along(marker_names), marker_names)

  # call the main blocking function implemented in C++
  result = make_blocks_c(
    ld_lookup        = ld_lookup,
    ld_adj           = ld_adj,
    marker_names     = marker_names,
    marker_idx       = marker_idx,
    marker_positions = marker_positions,
    first_marker     = first_marker,
    last_marker      = last_marker,
    assigned         = assigned,
    method           = method,
    threshold        = threshold,
    tolerance        = tolerance,
    tol_reset        = tol_reset,
    start            = start
  )

  # Alternatively, to use the R implementation of make_blocks, comment out the above call to make_blocks_c and uncomment the line below to call make_blocks instead.
  # result = make_blocks(
  #   ld_lookup        = ld_lookup,
  #   ld_adj           = ld_adj,
  #   marker_names     = marker_names,
  #   marker_idx       = marker_idx,
  #   marker_positions = marker_positions,
  #   first_marker     = first_marker,
  #   last_marker      = last_marker,
  #   assigned         = assigned,
  #   method           = method,
  #   threshold        = threshold,
  #   tolerance        = tolerance,
  #   tol_reset        = tol_reset,
  #   start            = start
  # )

  chrom_blocks = result[[1]]
  assigned     = result[[2]]

  unassigned = names(assigned)[!assigned]
  for (snp in unassigned) {
    chrom_blocks[[length(chrom_blocks) + 1]] = snp
  }

  return(chrom_blocks)
}

