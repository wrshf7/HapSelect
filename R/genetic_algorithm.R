#############################################
#### Unified Genetic Algorithm Framework ####
#############################################

############################
# 0. Block Selection       #
############################
select_top_blocks = function(haploblock_obj, n = NULL, perc_total = NULL, perc_of_total_var = NULL){

  #check only one value was provided
  if(sum(c(!is.null(n), !is.null(perc_total), !is.null(perc_of_total_var))) != 1 | any(c(is.character(n), is.character(perc_total), is.character(perc_of_total_var)))){
    stop("Please ensure only one of the following is non-null and numerical: number of blocks, percentage of total blocks, or blocks comprising percentage of total block variance is specified.")
  }

  #if percentages were specified, check they're within range
  if(!is.null(perc_total) && (perc_total <= 0 || perc_total > 1)){
    stop("Please ensure percentages are specified between 0 and 1.")
  }

  if(!is.null(perc_of_total_var) && (perc_of_total_var < 0 || perc_of_total_var > 1)){
    stop("Please ensure percentages are specified between 0 and 1.")
  }

  if(!is.null(n) && (length(n) != 1 || is.na(n) || n < 1 || n != round(n))){
    stop("n must be a whole number of at least 1: the number of blocks to keep.")
  }

  #order the blocks by variance
  haploblocks_df = haploblock_obj$Haploblocks
  haploblocks_df = haploblocks_df[order(haploblocks_df$Block_Var, decreasing = TRUE), ]

  #how many of the ordered blocks to keep, by whichever parameter was not null
  if(!is.null(n)){
    # Check if n exceeds the number of available blocks
    if(n > nrow(haploblocks_df)) {
      stop("n exceeds the number of available blocks.")
    }
    n_keep = n

    #at least a certain percentage of blocks (ceiling)
  } else if(!is.null(perc_total)){
    n_keep = ceiling(nrow(haploblocks_df) * perc_total)

    #percentage of blocks explaining at least a certain percentage of variance (ceiling)
  } else {
    cumulative_var = cumsum(haploblocks_df$Block_Var) / sum(haploblocks_df$Block_Var)
    n_keep = which(cumulative_var >= perc_of_total_var)[1]
  }

  # Subset the top blocks and the corresponding rows of the effect matrix, then transpose it so
  # individuals are rows and blocks columns, as the GA reads it. drop = FALSE keeps a single
  # block a one-row matrix, which would otherwise become a vector and transpose to one row
  haploblocks_df = haploblocks_df[seq_len(n_keep), , drop = FALSE]
  block_id = haploblocks_df$Block_ID
  haploblock_obj$Haploblocks_GA = haploblocks_df
  haploblock_obj$Haplotype_Effect_Matrix_GA = as.data.frame(t(haploblock_obj$Haplotype_Effect_Matrix[block_id, , drop = FALSE]))

  return(haploblock_obj)
}

############################
# 1. Strategy definitions  #
############################

VALID_STRATEGIES_LOCAL <- c(
  "selfing",
  "no_selfing"
)

VALID_STRATEGIES_OHS <- c(
  "OPV",
  "Haploid_OHS",
  "OHS"
)

validate_strategy <- function(strategy, type = c("localGEBV", "Haplotype")) {
  type <- match.arg(type)

  if (type == "localGEBV" && !(strategy %in% VALID_STRATEGIES_LOCAL)) {
    stop("Invalid strategy for localGEBV")
  }

  if (type == "Haplotype" && !(strategy %in% VALID_STRATEGIES_OHS)) {
    stop("Invalid strategy for Haplotype")
  }
}


####################################################################################################
###### 2. Helper: extract active matrices and build haplotype metadata and reporting function ######
####################################################################################################

#custom monitoring function - if sign is flipped for fitness calculation, then flip the sign here too
#had to use this because there was no straight forward way to get the GA to minimize, so it's all in custom functions
#this means that reporting needed to be conducted in custom functions too
#custom_monitor returns a one line summary of the generation, printed when no bar is drawn;
#ga_status() is the bar's status when one is
#a generation's fitness on the user's scale: best and mean, plus the spread
ga_fitness_summary <- function(obj, maximize = TRUE){

  best <- max(obj@fitness, na.rm = TRUE)
  mean_fit <- mean(obj@fitness, na.rm = TRUE)

  if(!maximize){
    best <- -best
    mean_fit <- -mean_fit
  }

  #the spread of fitness does not change sign when the fitness does
  list(best = best, mean = mean_fit, sd = stats::sd(obj@fitness, na.rm = TRUE))
}

custom_monitor <- function(obj, maximize = TRUE, sd = FALSE){

  fitness <- ga_fitness_summary(obj, maximize = maximize)

  summary <- sprintf("Best = %.3f | Mean = %.3f", fitness$best, fitness$mean)

  if(sd){
    summary <- sprintf("%s | SD = %.3f", summary, fitness$sd)
  }

  summary
}

#how many generations have passed since the best fitness last improved: 0 on the generation
#that found it. eps is GA's tolerance, so rounding noise does not count as an improvement.
#A generation with no fitness (NA) counts as one without improvement, and with no fitness at
#all there is nothing to count from
#GA counts its own `run` one higher, including the generation that found the best, so it stops
#once this reaches run - 1
ga_stall <- function(obj){
  best <- obj@summary[seq_len(obj@iter), "max"]
  if(all(is.na(best))) return(0L)
  first_best <- which(best >= max(best, na.rm = TRUE) - GA::gaControl("eps"))[1]
  as.integer(length(best) - first_best)
}

#the status beside the progress bar for a generation, cut back until it fits in width characters
#the stall is out of run - 1, which is where GA stops, so a run that stops early ends full
#
#   Iter 37 | Stall 3/49 | Best = 1.088 | Mean = 1.076 | SD = 0.012
#   Iter 37 | Stall 3/49 | Best = 1.088 | Mean = 1.076
#   Iter 37 | Best = 1.088 | Mean = 1.076
#   Iter 37 | Best = 1.088
ga_status <- function(obj, maximize = TRUE, run = NA, width = Inf){
  fitness <- ga_fitness_summary(obj, maximize = maximize)
  iter <- sprintf("Iter %d", obj@iter)
  stall <- sprintf("Stall %d/%s", ga_stall(obj), run - 1)
  best <- sprintf("Best = %.3f", fitness$best)
  mean_fit <- sprintf("Mean = %.3f", fitness$mean)
  sd_fit <- sprintf("SD = %.3f", fitness$sd)

  candidates <- c(
    paste(iter, stall, best, mean_fit, sd_fit, sep = " | "),
    paste(iter, stall, best, mean_fit, sep = " | "),
    paste(iter, best, mean_fit, sep = " | "),
    paste(iter, best, sep = " | ")
  )
  fits <- candidates[nchar(candidates) <= width]
  if(length(fits) > 0L) fits[[1]] else candidates[[length(candidates)]]
}

# The GA chooses n_founders distinct individuals, and every strategy scores pairs of them, so it
# needs at least 2 and no more than there are
check_n_founders <- function(n_founders, n_individuals) {
  if(!is.numeric(n_founders) || length(n_founders) != 1 || is.na(n_founders) ||
     n_founders != round(n_founders) || n_founders < 2 || n_founders > n_individuals){
    stop(sprintf(
      "n_founders must be a whole number from 2 to %d, the number of individuals to choose from. %s were asked for, from %d individuals.",
      n_individuals, paste(format(n_founders), collapse = ", "), n_individuals
    ), call. = FALSE)
  }
}

get_effect_matrix <- function(obj) {
  if (!is.null(obj$Haplotype_Effect_Matrix_GA)) {
    obj$Haplotype_Effect_Matrix_GA
  } else {
    stop("Be sure to use `select_top_blocks()` and use the object output here!")
  }
}

get_block_matrix <- function(obj) {
  if (!is.null(obj$Haploblocks_GA)) {
    obj$Haploblocks_GA
  } else {
    stop("Be sure to use `select_top_blocks()` and use the object output here!")
  }
}

# Build row metadata for the effect matrix, assuming row names are in the format "individual_chromosome".
# Used for ohs fitness function to map from selected individuals to their corresponding chromosome rows.
build_haplotype_row_metadata <- function(effect_matrix){
  rn <- rownames(effect_matrix)

  # Split row names into individual and chromosome components
  parts <- strsplit(rn, "_")

  # Assumes the last part is the chromosome and the preceding parts form the individual identifier
  individual <- vapply(parts, function(x) paste(x[-length(x)], collapse = "_"), character(1))
  chromosome <- vapply(parts, function(x) x[length(x)], character(1))

  metadata = data.frame(
    row = seq_len(nrow(effect_matrix)),
    individual = individual,
    chromosome = chromosome,
    stringsAsFactors = FALSE
  )
  return(metadata)
}

#############################################################
#### 3. CORE GA ENGINE (individual-based, fully shared) #####
#############################################################

.genetic_algorithm_core <- function(
    fitness_fn,
    n_individuals,
    n_founders,
    popSize = 100,
    maxiter = 500,
    run = 50,
    pmutation = 0.1,
    pcrossover = 0.1,
    maximize = maximize,
    monitor = monitor
){

  # population initializer
  # create the initial populations by random sampling
  custom_population <- function(object){
    t(replicate(object@popSize,
                sample(1:n_individuals, n_founders, replace = FALSE)))
  }

  # Custom mutation operator for subset-selection GA.
  #
  # INPUTS
  #   object:
  #     GA object passed automatically by GA::ga().
  #     Contains the current population in:
  #       object@population
  #
  #   parents:
  #     Integer vector of row indices identifying the candidate
  #     solutions selected by GA for mutation.
  #
  #     IMPORTANT:
  #     These are NOT the founder IDs themselves.
  #     They are row numbers of solutions within the current
  #     GA population.
  #
  #     Example:
  #       parents = c(4, 17, 32)
  #
  #     means mutate population members:
  #       object@population[4, ]
  #       object@population[17, ]
  #       object@population[32, ]
  #
  #
  # MUTATION LOGIC
  #
  #   Each candidate solution is a vector of founder IDs:
  #
  #       c(12, 44, 7, 98, 31)
  #
  #   representing a subset of selected individuals.
  #
  #   For each solution selected for mutation:
  #
  #     1. Randomly choose one founder position.
  #
  #     2. Identify all individuals not already present in
  #        the current subset.
  #
  #     3. Replace the chosen founder with one randomly
  #        sampled unused individual.
  #
  #   This preserves:
  #
  #     - fixed subset size (n_founders)
  #     - uniqueness of founder IDs
  #     - valid founder IDs between 1:n_individuals
  #
  #
  # OUTPUT
  #
  #   Returns a matrix with:
  #
  #     rows = mutated solutions
  #     cols = founder positions
  #
  #   Dimensions:
  #
  #     length(parents) x n_founders
  #
  #   Example:
  #
  #     [,1] [,2] [,3] [,4] [,5]
  #   [1,]  12   44   55   98   31
  #   [2,]   7   21   83   16   99
  #
  #   GA expects the returned matrix to contain the mutated
  #   versions of the population members specified by
  #   'parents'. These rows replace the corresponding
  #   individuals in the next generation.
  #
  #
  # NOTE
  #
  #   Mutation probability is controlled by GA::ga()
  #   through the pmutation argument.
  #
  #   This function only defines HOW a selected solution
  #   is mutated, not WHETHER mutation occurs.
  #
  custom_mutation <- function(object, parents){

    #matrix of popSize (number of pops) x # of parents (founders) in a pop
    out <- matrix(
      NA,
      nrow = length(parents), #this is providing the pops that need to be mutated!
      ncol = n_founders
    )


    #parents is a list of the popSize containing n_founders if I recall correctly
    for(i in seq_along(parents)){


      #extract the set of founders from the current pop to make a mutation
      sol <- object@population[parents[i], ]

      #choose a random individual in that population
      pos <- sample(seq_along(sol), 1)

      #find new individuals that could replace it
      available <- setdiff(
        seq_len(n_individuals),
        sol
      )

      #sample from those new individuals to replace a population member
      if(length(available) > 0){
        sol[pos] <- sample(available, 1)
      }

      #return the new set of parents to the current population
      out[i, ] <- sol
    }

    return(out)
  }

  # crossover
  # Custom crossover operator for subset-selection GA.
  #
  # INPUTS
  #   object:
  #     GA object passed automatically by GA::ga().
  #
  #   parents:
  #     Integer vector of length 2 containing the row
  #     indices of the two candidate solutions selected
  #     for crossover.
  #
  #     Example:
  #
  #       parents = c(8, 21)
  #
  #     means crossover:
  #
  #       object@population[8, ]
  #       object@population[21, ]
  #
  #
  # REPRESENTATION
  #
  #   Each solution is a vector of founder IDs:
  #
  #       c(12, 44, 7, 98, 31)
  #
  #   representing a subset of selected individuals.
  #
  #   Founder order has no biological meaning and the
  #   solution should be interpreted as a set.
  #
  #
  # CROSSOVER LOGIC
  #
  #   1. Randomly sample approximately half of the founders
  #      from parent 1.
  #
  #   2. Combine those founders with all founders from
  #      parent 2.
  #
  #   3. Remove duplicates.
  #
  #   4. Repeat the process in the opposite direction to
  #      create a second child.
  #
  #   This allows each child to inherit founders from both
  #   parental subsets.
  #
  #
  # REPAIR STEP
  #
  #   After combining founders, the resulting child may
  #   contain too many or too few founders.
  #
  #   Too many founders:
  #     Randomly sample down to n_founders.
  #
  #   Too few founders:
  #     Randomly add individuals not already present
  #     until n_founders founders are present.
  #
  #   This guarantees:
  #
  #     - fixed subset size
  #     - unique founder IDs
  #     - valid founder IDs
  #
  #
  # OUTPUT
  #
  #   Returns a list containing:
  #
  #     children:
  #       Matrix of offspring solutions.
  #
  #       Dimensions:
  #         2 x n_founders
  #
  #     fitness:
  #       Fitness values of the offspring.
  #
  #   Example:
  #
  #     $children
  #          [,1] [,2] [,3] [,4] [,5]
  #     child1   5   12   44   61   88
  #     child2   3   17   44   72   91
  #
  #     $fitness
  #     [1] 152.3 149.7
  #
  #   This is the structure expected by GA::ga().
  #
  #
  # NOTE
  #
  #   This is a set-based crossover rather than a classical
  #   positional crossover.
  #
  #   Founder order is not meaningful, so the operator
  #   effectively mixes parental subsets and then repairs
  #   the resulting offspring to satisfy the subset-size
  #   constraint.
  #
  custom_crossover <- function(object, parents){

    #select the vectors of parents provided by the GA
    p1 <- object@population[parents[1], ]
    p2 <- object@population[parents[2], ]

    #select a random half from each population
    take1 <- sample(seq_along(p1), ceiling(length(p1)/2))
    take2 <- sample(seq_along(p2), ceiling(length(p2)/2))

    #create the unique sets of parents
    child1 <- unique(c(
      p1[take1],
      p2
    ))

    child2 <- unique(c(
      p2[take2],
      p1
    ))

    #if there are too few/too many parents, we need to bring in more (mutation)
    #or extract the needed number
    repair <- function(child){

      #unique individuals
      child <- unique(child)

      #sample up or down
      if(length(child) > n_founders){
        child <- sample(child, n_founders)
      }

      if(length(child) < n_founders){

        available <- setdiff(
          seq_len(n_individuals),
          child
        )

        child <- c(
          child,
          sample(
            available,
            n_founders - length(child)
          )
        )
      }

      #return the new population
      child
    }

    child1 <- repair(child1)
    child2 <- repair(child2)

    children <- rbind(child1, child2)

    #calculate fitness
    fitness_values = apply(children, 1, fitness_fn)

    #return the new pops and fitness values
    list(
      children = children,
      fitness = fitness_values
    )
  }

  # run GA
  # GA calls the monitor once per iteration, so the progress bar ticks once per iteration
  # With monitor on, each tick also carries the generation's iteration, stall count and fitness
  # summary as the bar's status, cut back to fit the console.
  # With no bar to carry it (machine logging, or a batch run) the summary is printed instead
  hs_with_progress({
    p <- progressr::progressor(steps = maxiter)

    monitor_fn <- function(obj){
      #each generation's fitness also goes on the machine readable stream, for a live chart
      fitness <- ga_fitness_summary(obj, maximize = maximize)
      report_metric("ga_generation", iter = obj@iter, best = fitness$best,
                    mean = fitness$mean, sd = fitness$sd, stall = ga_stall(obj))

      if(monitor && progress_drawn()){
        p(message = ga_status(obj, maximize = maximize, run = run, width = status_width()))
      } else {
        if(monitor){
          cat(sprintf("Iter %4d | %s\n", obj@iter, custom_monitor(obj, maximize = maximize, sd = TRUE)))
        }
        p()
      }
    }

    ga_result <- GA::ga(
      type = "real-valued",
      fitness = fitness_fn,
      lower = rep(1, n_founders),
      upper = rep(n_individuals, n_founders),
      popSize = popSize,
      maxiter = maxiter,
      run = run,
      pcrossover = pcrossover,
      pmutation = pmutation,
      population = custom_population,
      mutation = custom_mutation,
      crossover = custom_crossover,
      monitor = monitor_fn
    )

    # GA can stop early, usually once the best fitness has not improved for `run` iterations
    # Report the remaining iterations so the bar finishes at maxiter rather than part way
    if(ga_result@iter < maxiter){
      p(amount = maxiter - ga_result@iter)
    }
  })

  ga_result
}

########################################################
#####          4. LOCALGEBV FITNESS               #####
########################################################

fitness_localGEBV <- function(
    effect_matrix,
    maximize = TRUE,
    strategy = c(
      "selfing",
      "no_selfing"
    )
){

  strategy <- match.arg(strategy)

  #if the goal is to minimize, then flip the sign
  #highly positive values become highly negative whereas lowly positive values are only slightly negative
  #negative values then become large positive values

  if(!maximize){
    effect_matrix <- effect_matrix * -1
  }

  # DESCRIPTION of selected_ind()
  #   Evaluates a candidate subset of individuals based on their
  #   ability to produce high-performing progeny across multiple
  #   genomic blocks using local GEBV values.
  #
  #   The function considers all pairwise combinations of selected
  #   individuals (and optionally selfing pairs), computes expected
  #   progeny values per block, and returns the sum of the best
  #   possible cross for each block.
  #
  #
  # ARGUMENTS (closure input via outer function)
  #   effect_matrix :
  #     Numeric matrix of localGEBV values.
  #     Rows = individuals
  #     Columns = genomic blocks (localGEBV)
  #
  #   strategy :
  #     Character string controlling mating design:
  #       - "selfing"    : allows self-pair combinations
  #       - "no_selfing" : only distinct individual crosses allowed
  #
  #
  # INPUT (to returned function)
  #   selected_ind :
  #     Integer vector of selected individual indices (subset solution
  #     proposed by the GA).
  #
  #
  # RETURNS
  #   Numeric scalar fitness value:
  #     Sum over blocks of the maximum expected progeny GEBV
  #     obtainable from any pair of selected individuals.
  #
  #
  # METHOD
  #   1. Subset the effect matrix for selected individuals.
  #
  #   2. Construct all possible pairwise combinations of individuals:
  #        - includes all unique i < j pairs
  #        - optionally includes selfing pairs (i, i)
  #
  #   3. For each genomic block:
  #        a. Extract localGEBV values for selected individuals
  #        b. Compute progeny values for each pair:
  #             (parent1 + parent2) / 2
  #        c. Identify the best (maximum) expected progeny value
  #
  #   4. Sum the best values across all blocks to form final fitness.
  #
  #
  # BIOLOGICAL INTERPRETATION
  #   This function approximates a selection objective where:
  #     - Each block contributes independently to fitness
  #     - The best possible mating combination per block is assumed
  #     - The GA searches for subsets of individuals that maximize
  #       cross potential across the genome
  #
  #
  # ASSUMPTIONS
  #   - Diploid additive model (mid-parent value)
  #   - No epistasis between blocks in fitness aggregation
  #   - All individuals contribute equally within selected subset
  #
  #
  # FUTURE EXTENSIONS (not implemented)
  #   - Polyploid adjustment (replace /2 with ploidy-aware scaling)
  #   - Weighted block contributions
  #   - Explicit mate allocation instead of best-pair approximation
  #
  #
  # EDGE CASES
  #   - If fewer than 2 individuals are selected and selfing is disabled,
  #     returns 0 fitness.
  #

  #passed in the GA
  function(selected_ind){

    #pull localGEBV
    selected <- effect_matrix[selected_ind, , drop = FALSE]

    # individual pairings

    if(nrow(selected) < 2 && strategy == "no_selfing"){
      return(0)
    }

    #make the individual pairings
    combos <- combn(
      seq_len(nrow(selected)),
      2,
      simplify = TRUE
    )

    combos <- t(combos)

    #add self to self if valid
    if(strategy == "selfing"){

      self_pairs <- cbind(
        seq_len(nrow(selected)),
        seq_len(nrow(selected))
      )

      combos <- rbind(
        combos,
        self_pairs
      )
    }

    total_score <- 0

    #compute max progeny GEBV for each block
    #for each block, evaluate each pair's fitness by averaging localGEBV (mid-parent value across selected individuals)
    for(block in seq_len(ncol(selected))){

      vals <- selected[, block]

      scores <- (vals[combos[,1]] + vals[combos[,2]]) / 2 # future spot to update for ploidy difference

      total_score <- total_score + max(scores, na.rm = TRUE)
    }

    total_score
  }
}

########################################################
##### 5. OHS FITNESS (full haplotype-aware engine) #####
########################################################

# OHS fitness function
#
# Creates and returns a fitness evaluation function for use by the
# genetic algorithm. The returned function evaluates a candidate
# founder subset under the Optimal Haplotype Selection (OHS)
# framework.
#
# INPUTS
#   effect_matrix :
#     Matrix of haplotype effects.
#
#     Rows correspond to chromosomes/haplotypes.
#     Columns correspond to genomic blocks.
#
#   row_metadata :
#     Metadata describing each row of effect_matrix.
#
#     Required columns:
#       row         = row index in effect_matrix
#       individual  = individual identifier
#       chromosome  = chromosome identifier
#
#   maximize :
#     Logical.
#
#     If FALSE, haplotype effects are multiplied by -1 so that
#     minimization problems can be solved using the GA's
#     maximization framework.
#
#   strategy :
#     Determines which chromosome pairings are permitted:
#
#       self_allow_duplicate_chromosomes
#         Allows all chromosome pairings, including pairing a
#         chromosome with itself.
#
#       self_no_duplicate_chromosomes
#         Allows selfing but prevents a chromosome from pairing
#         with itself.
#
#       no_self_unique_individuals
#         Only allows chromosome pairings originating from
#         different individuals.
#
#
# PRECOMPUTED OBJECTS
#
#   individual_map :
#     Maps each individual to the corresponding rows of
#     effect_matrix.
#
#     This is constructed once when the fitness function is
#     created and reused throughout the GA run.
#
#
# RETURNS
#
#   A function taking:
#
#       selected_ind
#
#   where selected_ind is an integer vector of founder indices
#   proposed by the GA.
#
#   The returned function evaluates the subset and returns a
#   single scalar fitness value.
#
#
# FITNESS CALCULATION
#
#   1. Expand founder indices into chromosome rows.
#
#   2. Generate all valid chromosome pairings according to the
#      selected strategy.
#
#   3. For each genomic block:
#
#        a. Compute haplotype scores for every valid chromosome
#           pair.
#
#        b. Identify the best chromosome pair.
#
#        c. Add the best score to the running total.
#
#   4. Return the sum across all blocks.
#
#
# BIOLOGICAL INTERPRETATION
#
#   The objective approximates the theoretical best haplotype
#   combination obtainable from the selected founder set at
#   each genomic block.
#
#   The GA therefore searches for founder subsets that maximize
#   genome-wide haplotype potential.

fitness_haplotype <- function(
    effect_matrix,
    row_metadata,
    maximize = TRUE,
    strategy = c(
      "OPV",
      "Haploid_OHS",
      "OHS"
    )
){

  strategy <- match.arg(strategy)

  #if the goal is to minimize, then flip the sign
  #highly positive values become highly negative whereas lowly positive values are only slightly negative
  #negative values then become large positive values

  if(!maximize){
    effect_matrix <- effect_matrix * -1
  }

  individual_map <- split(
    row_metadata$row,
    row_metadata$individual
  )

  # Compute the fitness of a candidate founder subset under the OHS framework.
  function(selected_ind){

    # expand selected individuals into chromosomes
    selected_names <- names(individual_map)[selected_ind]

    selected_rows <- unlist(
      individual_map[selected_names]
    )

    meta <- row_metadata[selected_rows, ]

    # chromosome pairings
    if(length(selected_rows) < 2){
      return(0)
    }

    # unique chromosome pairs
    combos <- combn(
      seq_along(selected_rows),
      2,
      simplify = TRUE
    )

    combos <- t(combos)

    # optionally allow selfing
    if(strategy == "OPV"){

      self_pairs <- cbind(
        seq_along(selected_rows),
        seq_along(selected_rows)
      )

      combos <- rbind(
        combos,
        self_pairs
      )
    }

    # strategy filtering - depending on the strategy chosen
    r1 <- combos[,1]
    r2 <- combos[,2]

    same_row <- r1 == r2

    same_individual <-
      meta$individual[r1] ==
      meta$individual[r2]

    # strategy rules
    keep <- rep(TRUE, nrow(combos))

    if(strategy == "Haploid_OHS"){
      keep <- !same_row
    }

    if(strategy == "OHS"){
      keep <- !same_individual
    }

    combos <- combos[keep, , drop = FALSE]

    # compute optimal score
    total_score <- 0

    #edge case: no valid chromosome pairs after strategy filtering
    if(nrow(combos) == 0){
      return(total_score)
    }

    #compute pairwise chromosome localGEBV (addition of haplotype GEBV)
    for(block in seq_len(ncol(effect_matrix))){

      #pull out chromosomes of selected parents
      vals <- effect_matrix[selected_rows, block]

      #for each valid chromosome combo (based on filtering above), compute haplo sum
      #currently limited to diploid! This is a point of future expansion.
      scores <- vals[combos[,1]] + vals[combos[,2]] #eventually need to alter for polyploid

      total_score <- total_score + max(scores, na.rm = TRUE)
    }

    total_score
  }
}

########################################################
#####       6. localGEBV wrapper                   #####
########################################################

local_gebv_parent_selection <- function(
    haploblock_obj,
    strategy = c("selfing", "no_selfing"),
    n_founders = 20,
    popSize = 100,
    maxiter = 500,
    run = 50,
    pmutation = 0.6,
    pcrossover = 0.6,
    maximize = TRUE,
    monitor = TRUE
){
  report_step("local_gebv_parent_selection")

  strategy <- match.arg(strategy)

  validate_strategy(
    strategy,
    type = "localGEBV"
  )

  #check maximize is specified correctly
  if(length(maximize) != 1 || any(is.na(maximize)) || any(is.null(maximize)) || any(!is.logical(maximize))){
    stop("Please ensure the maximize argument is only specified as TRUE or FALSE.")
  }

  effect_matrix <- as.matrix(
    get_effect_matrix(haploblock_obj)
  )

  check_n_founders(n_founders, nrow(effect_matrix))

  fitness_fn <- fitness_localGEBV(
    effect_matrix = effect_matrix,
    strategy = strategy,
    maximize = maximize
  )

  ga_result <- .genetic_algorithm_core(
    fitness_fn = fitness_fn,
    n_individuals = nrow(effect_matrix),
    n_founders = n_founders,
    popSize = popSize,
    maxiter = maxiter,
    run = run,
    pmutation = pmutation,
    pcrossover = pcrossover,
    maximize = maximize,
    monitor = monitor
  )

  solution <- ga_result@solution

  if(is.matrix(solution)){
    solution <- solution[1, ]
  }

  solution <- sort(as.integer(solution))

  unique_individuals <- rownames(effect_matrix)

  selected_founders = data.frame(
    indices     = solution,
    individuals = unique_individuals[solution]
  )

  #modify outputs if minimization is specified
  #minimization occurs by flipping the sign of the fitness (multiplication by -1) in order to make "lower" values more positive and greater
  #this is because the GA only maximizes values. Therefore, the "max" value is actually the minimum.
  #values must be re-transformed back to the original scale by multiplying by -1.
  if(!maximize){
    ga_result@fitnessValue = -ga_result@fitnessValue
    ga_result@fitness = -ga_result@fitness
    ga_result@summary = -ga_result@summary
  }

  return(list(GA = ga_result, selected_founders = selected_founders))
}

########################################################
#####             7. Haplotype wrapper                   #####
########################################################

haplotype_parent_selection <- function(
    haploblock_obj,
    strategy = c(
      "OPV",
      "Haploid_OHS",
      "OHS"
    ),
    n_founders = 20,
    popSize = 100,
    maxiter = 500,
    run = 50,
    pmutation = 0.6,
    pcrossover = 0.6,
    maximize = TRUE,
    monitor = TRUE
){
  report_step("haplotype_parent_selection")

  strategy <- match.arg(strategy)

  validate_strategy(
    strategy,
    type = "Haplotype"
  )

  #check maximize is specified correctly
  if(length(maximize) != 1 || any(is.na(maximize)) || any(is.null(maximize)) || any(!is.logical(maximize))){
    stop("Please ensure the maximize argument is only specified as TRUE or FALSE.")
  }

  effect_matrix <- as.matrix(
    get_effect_matrix(haploblock_obj)
  )

  row_metadata <- build_haplotype_row_metadata(
    effect_matrix
  )

  n_individuals <- length(
    unique(row_metadata$individual)
  )

  check_n_founders(n_founders, n_individuals)

  fitness_fn <- fitness_haplotype(
    effect_matrix = effect_matrix,
    row_metadata = row_metadata,
    maximize = maximize,
    strategy = strategy
  )

  ga_result <- .genetic_algorithm_core(
    fitness_fn = fitness_fn,
    n_individuals = n_individuals,
    n_founders = n_founders,
    popSize = popSize,
    maxiter = maxiter,
    run = run,
    pmutation = pmutation,
    pcrossover = pcrossover,
    maximize = maximize,
    monitor = monitor
  )

  solution <- ga_result@solution

  if(is.matrix(solution)){
    solution <- solution[1, ]
  }

  # Map solution indices back to individual identifiers
  solution <- sort(as.integer(solution))
  unique_individuals <- sort(unique(row_metadata$individual))

  # Create a data frame of selected founders with their corresponding individual identifiers
  selected_founders = data.frame(
    indices     = solution,
    individuals = unique_individuals[solution]
  )

  #modify outputs if minimization is specified
  #minimization occurs by flipping the sign of the fitness (multiplication by -1) in order to make "lower" values more positive and greater
  #this is because the GA only maximizes values. Therefore, the "max" value is actually the minimum.
  #values must be re-transformed back to the original scale by multiplying by -1.

  if(!maximize){
    ga_result@fitnessValue = -ga_result@fitnessValue
    ga_result@fitness = -ga_result@fitness
    ga_result@summary = -ga_result@summary
  }

  return(list(GA = ga_result, selected_founders = selected_founders))
}
