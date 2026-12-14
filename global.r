# use cairo for the bitmap devices: the application runs headless, without X11
options(bitmapType="cairo")

# this file contains the functions used in both the "checkMyIndex" script and shiny application
# parallel is used by generateListOfIndexesCombinations() (see NB_COMBINATIONS_PARALLEL_THRESHOLD)
# ggplot2 is used by plotSolutionHeatmap() (solution heatmap rendering): every call is
# namespaced (ggplot2::), so the package loads lazily, at the first heatmap rendering, instead
# of at every application start; the Rscript command line, which never renders the heatmap,
# never loads it
library(parallel)

checkMyIndexVersion <- "2.0.1"

# minimum number of combinations of indexes from which the 2-workers parallel
# cluster used by generateListOfIndexesCombinations() is worth it: measured
# break-even (cluster creation and data transfer overhead is about 0.3s, and
# a plain lapply is faster below this point)
NB_COMBINATIONS_PARALLEL_THRESHOLD <- 3e4

# maximum number of combinations of indexes below which nbSamplesPerLane is
# reduced to speed up the search, and hard stop above which the search is
# abandoned
MAX_COMBINATIONS_OPTIM <- 2e5
MAX_COMBINATIONS_HARD_STOP <- 1e9

# maximum number of cells (combination size x number of combinations) the
# combination matrix may hold (~4 bytes per cell as integers): bounds the
# memory of the materialized combinations even when completeLane bypasses the
# nbSamplesPerLane reduction above. Measured blow-up before this guard: 96
# indexes with m=6 passed the 1e9-combination hard stop and materialized
# ~1 TB of per-combination data.frames
MAX_COMBINATION_CELLS <- 25e6

# each of these constants is the default value of the matching parameter of
# generateListOfIndexesCombinations(), overridable per call (tests, benchmarks)

readIndexesFile <- function(file, label=basename(file)){
  if (!file.exists(file)){
    stop("The file '", label, "' does not exist.")
  }
  # check the structure before loading: the file must contain exactly two
  # non-empty tab-separated columns (id, sequence) on every non-blank line.
  # The comment handling replicates read.table's (a # starts a comment to the
  # end of the line, anywhere in the line), so annotated files that used to
  # work keep working. This pre-scan avoids locale-dependent read.table
  # errors; note that strsplit drops trailing empty fields, so the fields are
  # cut from the tab positions themselves, as read.table counts them (a
  # trailing tab is a third field). read.table is called with quote="" below:
  # an unterminated quote would otherwise silently swallow the rest of the
  # file (lost rows), and with quoting disabled the pre-scan and read.table
  # split the file identically
  lines <- readLines(file, warn=FALSE)
  lines <- sub("#.*$", "", lines)
  nonblank <- nzchar(lines)
  nb <- lines[nonblank]
  tab.pos <- gregexpr("\t", nb, fixed=TRUE)
  fields <- lapply(seq_along(tab.pos), function(k){
    p <- tab.pos[[k]]
    line <- nb[k]
    if (p[1] == -1) return(line)
    substring(line, c(1, p + 1), c(p - 1, nchar(line)))
  })
  n.fields <- lengths(fields)
  if (any(n.fields != 2)){
    i <- which(n.fields != 2)[1]
    stop("The file '", label, "' must contain exactly two tab-separated columns (id, sequence): line ",
         which(nonblank)[i], " has ", n.fields[i], " field(s). If the file comes from Excel, check that it is tab-separated (TSV).")
  }
  # no empty (or whitespace-only) field: a leading tab yields an unnamed index
  # that would silently end up in the solution, and so does a whitespace-only id
  empty <- which(vapply(fields, function(f) any(trimws(f) == ""), logical(1)))
  if (length(empty) > 0){
    stop("The file '", label, "' has an empty field on line ", which(nonblank)[empty[1]],
         ": ids and sequences must be non-empty.")
  }
  # the sequence column is coerced to character: read.table would otherwise
  # infer a numeric column for an all-numeric sequence file, which crashes the
  # ACGT check below with a cryptic locale-dependent strsplit error (the id
  # column keeps read.table's inference, as before)
  index <- tryCatch({read.table(file, header=FALSE, sep="\t", quote="", stringsAsFactors=FALSE, col.names=c("id","sequence"))},
                    error = function(e) stop("An error occurred when loading the file '", label, "': ", conditionMessage(e)))
  index$sequence <- as.character(index$sequence)
  checkInputIndexes(index, label)
  return(index)
}

addColors <- function(index, chemistry){
  # convert bases into colors
  if (chemistry == "4"){
    # A/C are red and G/T are green
    index$color <- chartr("ACGT", "RRGG", index$sequence)
  }
  if (chemistry == "2"){
    # G has no color, A is orange, C is red and T is green
    index$color <- chartr("GACT", "-ORG", index$sequence)
  }
  if (chemistry == "1"){
    # G has no color, A is detected as green and T as orange (with the
    # one-channel chemistry only the G bases matter for compatibility)
    index$color <- chartr("GTCA", "-ORG", index$sequence)
  }
  return(index)
}

# load an index file and add the colors corresponding to the chemistry: the
# shared core of the Shiny inputIndex/inputIndex2 reactives and of the CLI
# file loading (the Shiny reactives then add the display score column)
loadIndexFile <- function(file, chemistry, label=basename(file)){
  index <- readIndexesFile(file, label=label)
  index <- addColors(index, chemistry)
  return(index)
}

checkInputIndexes <- function(index, label="the input file"){
  if (nrow(index) == 0){
    stop("The file '", label, "' contains no index.")
  }
  # the literal text "NA" is converted to a missing value by read.table: it
  # would otherwise either crash the checks below (strsplit on NA) or silently
  # end up in the solution
  if (any(is.na(index$id)) || any(is.na(index$sequence))){
    stop("The file '", label, "' contains missing values: the literal text \"NA\" is interpreted as a missing value by R, please rename the affected ids/sequences (e.g. N_A).")
  }
  if (any(duplicated(index$id))){
    stop("The file '", label, "' contains duplicated index ids, please check your input file.")
  }
  if (any(duplicated(index$sequence))){
    stop("The file '", label, "' contains duplicated index sequences, please check your input file.")
  }
  if (!(all(unlist(strsplit(index$sequence,"")) %in% c("A","C","T","G")))){
    hints <- c(if (any(grepl("[acgt]", index$sequence))) "check for lowercase letters" else NULL,
               if (any(grepl('"', index$sequence, fixed=TRUE))) "check for stray quote characters" else NULL)
    stop("The sequences of the file '", label, "' contain other characters than A, T, C and G",
         if (length(hints) > 0) paste0(" (", paste(hints, collapse="; "), ")") else "",
         ", please check your input file.")
  }
  if (length(table(sapply(index$sequence, nchar))) > 1){
    stop("The sequences of the file '", label, "' do not have all the same length, please check your input file.")
  }
}

# function to compute the Hamming distance between two indexes
# (single-pair primitive, no longer used internally: distNindexes compares
# all pairs vectorized)
dist2indexes <- function(seq1, seq2){
  seq1 <- unlist(strsplit(seq1, ""))
  seq2 <- unlist(strsplit(seq2, ""))
  if (length(seq1)!=length(seq2)) stop("Impossible to calculate the distance as the two sequences do not have the same length.")
  return(sum(seq1!=seq2))
}

# function to compute the minimum Hamming distance between N indexes/sequences
# vectorized: one strsplit per sequence (n instead of the 2*n^2 strsplit calls
# of the previous mapply(dist2indexes, ...) implementation), then the n^2
# pairwise comparisons are a single vectorized comparison + rowSums
distNindexes <- function(sequences){
  n <- length(sequences)
  if (length(unique(nchar(sequences))) > 1)
    stop("Impossible to calculate the distance as the sequences do not have the same length.")
  mat <- do.call(rbind, strsplit(sequences, ""))  # n x sequence-length character matrix
  i <- rep(seq_len(n), each=n)
  j <- rep(seq_len(n), times=n)
  dists <- matrix(rowSums(mat[i, , drop=FALSE] != mat[j, , drop=FALSE]), nrow=n, ncol=n)
  diag(dists) <- Inf
  return(dists)
}

# function to compute the scores
# the score of each index is the minimum number of mismatches with the others
minMismatchScores <- function(sequences) apply(distNindexes(sequences), 2, min)

# caption displayed above the i7 and i5 input tables (textIndex/textIndex2
# outputs): one template for both indexes; kind is "1 (i7)" or "2 (i5)" and
# emptyMessage is the text shown when no index is loaded (a prompt for i7,
# "" for the optional i5)
indexTableCaption <- function(index, kind, emptyMessage){
  if (is.null(index)){
    return(emptyMessage)
  }
  paste0("The table below shows the ", nrow(index), " indexes ", kind, " uploaded with the colors corresponding
             to the chosen Illumina chemistry and the minimum number of mismatches with the other indexes.
             Note that the smallest number of mismatches between two indexes of this list is ", min(index$score), ".")
}

areColorsCompatible <- function(colors, chemistry){
  # return TRUE if the given color strings are compatible (i.e. can be used
  # within the same pool/lane): core of areIndexesCompatible, called directly
  # by the index-matrix search (B2) with the colors of one combination.
  # Self-contained (base calls only): the function is passed as an argument
  # to the PSOCK workers of the parallel filtering, which serialize closures
  # but not the .GlobalEnv bindings they refer to
  n <- length(colors)
  if (n==1) return(TRUE)
  matColors <- do.call("rbind", strsplit(colors, ""))
  if (chemistry == "4"){
    sumRed <- apply(matColors, 2, function(x) sum(x=="R"))
    sumGreen <- n - sumRed
    return(all(sumRed >= 1 & sumGreen >= 1))
  }
  if (chemistry %in% c("1","2")){
    sumNoColor <- apply(matColors, 2, function(x) sum(x=="-"))
    return(all(sumNoColor < n))
  }
}

areIndexesCompatible <- function(index, chemistry, column="color"){
  # return TRUE if the input indexes are compatible (i.e. can be used within the same pool/lane)
  areColorsCompatible(index[[column]], chemistry)
}

removeGGIndexes <- function(index, chemistry, column="sequence"){
  # indexes starting with GG cannot be used with the two-channel chemistry
  if (chemistry == "2") index <- index[!(substr(index[, column], 1, 2) == "GG"),]
  return(index)
}

removeGGPairedIndexes <- function(index, index2, chemistry){
  # with Illumina UDIs the i7/i5 indexes are paired by row: a pair is removed
  # as soon as one of its two indexes starts with GG (two-channel chemistry)
  if (chemistry == "2"){
    is.gg <- substr(index$sequence, 1, 2) == "GG" | substr(index2$sequence, 1, 2) == "GG"
    index <- index[!is.gg,]
    index2 <- index2[!is.gg,]
  }
  return(list(index=index, index2=index2))
}

generateListOfIndexesCombinations <- function(index, nbSamplesPerLane, completeLane, selectCompIndexes, chemistry,
                                              parallelThreshold = NB_COMBINATIONS_PARALLEL_THRESHOLD,
                                              maxCombinationsOptim = MAX_COMBINATIONS_OPTIM,
                                              maxCombinationsHardStop = MAX_COMBINATIONS_HARD_STOP,
                                              maxCombinationCells = MAX_COMBINATION_CELLS){
  # indexes starting with GG cannot be used with the two-channel chemistry:
  # they are excluded from the combinations, but the returned row indices
  # refer to the index data.frame AS RECEIVED (the search functions look the
  # colors and ids up in it directly, so the indices must not shift)
  keep <- seq_len(nrow(index))
  if (chemistry == "2") keep <- keep[substr(index$sequence, 1, 2) != "GG"]
  nbSamplesPerLane <- min(length(keep), nbSamplesPerLane)
  # optimize nbSamplesPerLane to generate a reduced number of combinations of indexes
  while (!completeLane && choose(length(keep), nbSamplesPerLane) > maxCombinationsOptim && nbSamplesPerLane > 2) nbSamplesPerLane <- nbSamplesPerLane - 1
  # stop if too many combinations to test
  if (choose(length(keep), nbSamplesPerLane) > maxCombinationsHardStop) stop("Too many candidate combinations of indexes to easily find a solution, please use different parameters.")
  # memory budget: refuse to materialize combinations that would not fit in
  # memory; applies even when completeLane bypasses the reduction above
  if (choose(length(keep), nbSamplesPerLane) * nbSamplesPerLane > maxCombinationCells) stop("Too many candidate combinations of indexes to easily find a solution, please use different parameters.")
  # combinations as ROW INDICES into index: an integer matrix of
  # nbSamplesPerLane x nbCombinations (~4 bytes per cell, against ~1.8 KB per
  # combination for the previous one-data.frame-per-combination
  # representation). combn enumerates each combination in increasing input
  # order, as the previous index[index$id %in% ids,] selection did
  if (length(keep) == 0){
    # every index starts with GG: no combination can be generated (the empty
    # matrix makes the search report that no solution exists)
    return(matrix(integer(0), nrow=0, ncol=0))
  }
  possibleCombinations <- combn(x=keep, m=nbSamplesPerLane, simplify=TRUE)
  # select only combinations of compatible indexes before searching for a
  # solution: the colors are looked up in the parent index, no per-combination
  # data.frame is built anymore. Building the combinations is now a single
  # combn call, so the 2-workers cluster is only worth it for this filtering
  # step (it used to parallelize the data.frame construction as well)
  if (selectCompIndexes){
    compatible <- if (ncol(possibleCombinations) <= parallelThreshold){
      vapply(seq_len(ncol(possibleCombinations)),
             function(j) areColorsCompatible(index$color[possibleCombinations[, j]], chemistry), logical(1))
    } else{
      cl <- makeCluster(2)
      # the registration must stay inside this if: stopCluster(NULL) errors when
      # no cluster was created
      on.exit(stopCluster(cl))
      chunk.size <- ceiling(ncol(possibleCombinations)/2)
      # areColorsCompatible travels as an argument: a PSOCK worker resolves
      # names in its own (empty) .GlobalEnv, so a free reference to the
      # function would not be found in the Rscript command line and in the
      # shiny app, which both define the global.r functions in .GlobalEnv.
      # Passing the closure as an argument serializes it to the workers, and
      # the function is self-contained (base calls only), so it survives
      unlist(parLapply(cl=cl,
                       X=list(possibleCombinations[, 1:chunk.size, drop=FALSE],
                              possibleCombinations[, (chunk.size+1):ncol(possibleCombinations), drop=FALSE]),
                       fun=function(chunk, colors, chemistry, compatible.fn){
                         vapply(seq_len(ncol(chunk)), function(j) compatible.fn(colors[chunk[, j]], chemistry), logical(1))
                       }, colors=index$color, chemistry=chemistry, compatible.fn=areColorsCompatible),
          use.names=FALSE)
    }
    possibleCombinations <- possibleCombinations[, compatible, drop=FALSE]
  }
  return(possibleCombinations)
}

# Shiny-side wrapper of generateListOfIndexesCombinations: passes only the
# columns the combination generator needs (id, sequence, color), dropping the
# display-only score column. NOT suitable for the UDI-paired combined
# data.frame, which carries the i5 columns under suffixed names: the CLI
# paired branch calls generateListOfIndexesCombinations directly
buildIndexCombos <- function(index, nbSamplesPerLane, completeLane, selectCompIndexes, chemistry){
  generateListOfIndexesCombinations(index = index[, c("id", "sequence", "color")],
                                    nbSamplesPerLane = nbSamplesPerLane,
                                    completeLane = completeLane,
                                    selectCompIndexes = selectCompIndexes,
                                    chemistry = chemistry)
}

searchOneSolution <- function(indexesList, index, indexesList2=NULL, index2=NULL,
                              nbLanes, multiplexingRate, unicityConstraint, chemistry,
                              i7i5pairing){
  # goal: look for a solution (i.e. a combination of combination of indexes) such that
  #  - each index is used only once if required (unicityConstraint = index)
  #  - each combination of indexes is used only once if required (unicityConstraint = lane)
  # two steps:
  #  1) fill the lanes with as many samples per lane as in indexesList (may be lower than multiplexingRate for optimization purposes)
  #  2) if this number is lower than the desired multiplexing rate, complete the solution returned at step 1 adding indexes
  # dispatches to the single-indexing (or paired dual-indexing) search or to
  # the dual-indexing search; can return NULL if no solution is found (need
  # to re-run in that case)
  if (is.null(index2) || is.null(indexesList2)){
    return(searchOneSolutionSingle(indexesList=indexesList, index=index,
                                   nbLanes=nbLanes, multiplexingRate=multiplexingRate,
                                   unicityConstraint=unicityConstraint, chemistry=chemistry,
                                   i7i5pairing=i7i5pairing))
  }
  return(searchOneSolutionDual(indexesList=indexesList, index=index,
                               indexesList2=indexesList2, index2=index2,
                               nbLanes=nbLanes, multiplexingRate=multiplexingRate,
                               unicityConstraint=unicityConstraint, chemistry=chemistry,
                               i7i5pairing=i7i5pairing))
}

searchOneSolutionSingle <- function(indexesList, index, nbLanes, multiplexingRate,
                                    unicityConstraint, chemistry, i7i5pairing){
  # single-indexing, or paired dual-indexing (treated as single-indexing on
  # the i7/i5 index pairs)
  # indexesList: nbSamplesPerLane x nCombinations integer matrix of row
  # indices into index (compact B2 representation)
  inputNbSamplesPerLane <- nrow(indexesList)
  compatibleCombinations <- vector(mode="list", length=nbLanes)
  k <- 1
  while (k <= nbLanes){
    if (ncol(indexesList) == 0){
      # no available combination of indexes anymore, try again!
      return(NULL)
    } else{
      i <- sample(seq_len(ncol(indexesList)), 1, FALSE)
      cols <- indexesList[, i]
      if (!i7i5pairing){
        if (areColorsCompatible(index$color[cols], chemistry)){
          compatibleCombinations[[k]] <- index[cols, , drop=FALSE]
          # remove either the combination used or all the combinations for which an index has already been selected
          if (unicityConstraint=="index"){
            usedMask <- index$id %in% index$id[cols]
            indexesList <- indexesList[, !colSums(matrix(usedMask[indexesList], nrow=nrow(indexesList))), drop=FALSE]
          }
          if (unicityConstraint=="lane") indexesList <- indexesList[, -i, drop=FALSE]
          k <- k+1
        } else{
          indexesList <- indexesList[, -i, drop=FALSE]
        }
      } else{
        if (areColorsCompatible(index$color[cols], chemistry) && areColorsCompatible(index$color2[cols], chemistry)){
          compatibleCombinations[[k]] <- index[cols, , drop=FALSE]
          k <- k+1
        } else{
          indexesList <- indexesList[, -i, drop=FALSE]
        }
      }
    }
  }
  solution <- data.frame(sample=1:(nbLanes*inputNbSamplesPerLane), 
                         pool=rep(1:nbLanes, each=inputNbSamplesPerLane), 
                         do.call("rbind", compatibleCombinations))
  if (multiplexingRate > inputNbSamplesPerLane){
    # only a partial solution has been found, need to complete it
    if (chemistry == "2"){
      index <- removeGGIndexes(index, chemistry)
      if (i7i5pairing) index <- removeGGIndexes(index, chemistry, column="sequence2")
    }
    solution <- completeSolution(partialSolution = solution,
                                 index = index,
                                 multiplexingRate = multiplexingRate,
                                 unicityConstraint = unicityConstraint)
  }
  if (!is.null(solution)){
    if (i7i5pairing){
      names(solution)[3:5] <- paste0(names(solution)[3:5], "1")
      solution$score1 <- unlist(tapply(solution$sequence1, solution$pool, minMismatchScores))
      solution$score2 <- unlist(tapply(solution$sequence2, solution$pool, minMismatchScores))
      # re-order columns
      solution <- solution[, c("sample", "pool", 
                               "id1", "sequence1", "color1", "score1", 
                               "id2", "sequence2", "color2", "score2")]
    } else{
      solution$score <- unlist(tapply(solution$sequence, solution$pool, minMismatchScores))
    }
  }
  return(solution)
}

searchOneSolutionDual <- function(indexesList, index, indexesList2, index2,
                                  nbLanes, multiplexingRate, unicityConstraint, chemistry,
                                  i7i5pairing){
  # dual-indexing without pairing
  # reminder: unicityConstraint has been set to "none" to simplify the algorithm
  # and also because it is not so important with dual-indexing
  # (i7i5pairing is always FALSE here: paired indexes are handled by
  # searchOneSolutionSingle(); the argument is kept only to preserve the
  # original code)
  # indexesList/indexesList2: nbSamplesPerLane x nCombinations integer
  # matrices of row indices into index/index2 (compact B2 representation)
  inputNbSamplesPerLane <- nrow(indexesList)
  inputNbSamplesPerLane2 <- nrow(indexesList2)
  compatibleCombinations <- vector(mode="list", length=nbLanes)
  compatibleCombinations2 <- vector(mode="list", length=nbLanes)
  k <- 1
  while (k <= nbLanes){
    if (ncol(indexesList) == 0 || ncol(indexesList2) == 0){
      # no available combination of indexes anymore, try again!
      return(NULL)
    } else{
      i <- sample(seq_len(ncol(indexesList)), 1, FALSE)
      cols <- indexesList[, i]
      if (areColorsCompatible(index$color[cols], chemistry)){
        compatibleCombinations[[k]] <- index[cols, , drop=FALSE]
        i2 <- ifelse(i7i5pairing, i, sample(seq_len(ncol(indexesList2)), 1, FALSE))
        if (areColorsCompatible(index2$color[indexesList2[, i2]], chemistry)){
          compatibleCombinations2[[k]] <- index2[indexesList2[, i2], , drop=FALSE]
          k <- k+1
        } else{
          indexesList2 <- indexesList2[, -i2, drop=FALSE]
        }
      } else{
        indexesList <- indexesList[, -i, drop=FALSE]
      }
    }
  }
  solution <- data.frame(sample=1:(nbLanes*inputNbSamplesPerLane), 
                         pool=rep(1:nbLanes, each=inputNbSamplesPerLane), 
                         do.call("rbind", compatibleCombinations))
  solution2 <- data.frame(sample=1:(nbLanes*inputNbSamplesPerLane2), 
                          pool=rep(1:nbLanes, each=inputNbSamplesPerLane2), 
                          do.call("rbind", compatibleCombinations2))
  # remove indexes starting with GG before completing the solutions (two-channel chemistry)
  index <- removeGGIndexes(index, chemistry)
  index2 <- removeGGIndexes(index2, chemistry)
  # only a partial solution has been found, need to complete it
  if (min(multiplexingRate, nrow(index)) > inputNbSamplesPerLane){
    solution <- completeSolution(partialSolution = solution,
                                 index = index,
                                 multiplexingRate = min(multiplexingRate, nrow(index)),
                                 unicityConstraint = unicityConstraint)
  }
  if (min(multiplexingRate, nrow(index2)) > inputNbSamplesPerLane2){
    solution2 <- completeSolution(partialSolution = solution2,
                                  index = index2,
                                  multiplexingRate = min(multiplexingRate, nrow(index2)),
                                  unicityConstraint = unicityConstraint)
  }
  names(solution) <- paste0(names(solution), "1")
  names(solution2) <- paste0(names(solution2), "2")
  # generate all the possible couple of indexes
  solution.merged <- merge(solution, solution2, by.x="pool1", by.y="pool2")
  solution <- list()
  for (pool in unique(solution.merged$pool1)){
    # look for the most diverse couple of indexes can be slightly difficult
    # we thus encapsulate it into a while() loop
    solution.pool.OK <- FALSE
    while (!solution.pool.OK){
      solution.merged.pool <- solution.merged[which(solution.merged$pool1 == pool),]
      counts.id1 <- numeric(length(unique(solution.merged.pool$id1)))
      names(counts.id1) <- unique(solution.merged.pool$id1)
      counts.id2 <- numeric(length(unique(solution.merged.pool$id2)))
      names(counts.id2) <- unique(solution.merged.pool$id2)
      solution.tmp.pool <- list()
      for (i in 1:multiplexingRate){
        for (k in sample(1:nrow(solution.merged.pool), nrow(solution.merged.pool), FALSE)){
          counts.id1.k <- counts.id1 + (names(counts.id1) == solution.merged.pool[k, "id1"])
          counts.id2.k <- counts.id2 + (names(counts.id2) == solution.merged.pool[k, "id2"])
          maxdiff <- function(x) max(x) - min(x)
          # make sure no index is used n+2 times and another n times
          # i.e. indexes must be used a homogeneous number of times
          if (maxdiff(counts.id1.k) <= 1 && maxdiff(counts.id2.k) <= 1){
            counts.id1 <- counts.id1.k
            counts.id2 <- counts.id2.k
            # accumulate the selected rows in a list and rbind them only once below
            solution.tmp.pool <- c(solution.tmp.pool, list(solution.merged.pool[k,]))
            solution.merged.pool <- solution.merged.pool[-k,]
            break
          }
        }
      }
      solution.tmp.pool <- do.call("rbind", solution.tmp.pool)
      if (nrow(solution.tmp.pool) == multiplexingRate) solution.pool.OK <- TRUE
    }
    solution[[pool]] <- solution.tmp.pool
  }
  solution <- do.call("rbind", solution)
  solution <- solution[order(solution$pool1, solution$id1, solution$id2),]
  # add scores
  # note: after the merge() above the pool column is named "pool1"
  solution$score1 <- unlist(tapply(solution$sequence1, solution$pool1, minMismatchScores))
  solution$score2 <- unlist(tapply(solution$sequence2, solution$pool1, minMismatchScores))
  solution <- data.frame(sample=1:(nbLanes*multiplexingRate),
                         pool=solution$pool1,
                         id1=solution$id1,
                         sequence1=solution$sequence1,
                         color1=solution$color1,
                         score1=solution$score1,
                         id2=solution$id2,
                         sequence2=solution$sequence2,
                         color2=solution$color2,
                         score2=solution$score2,
                         stringsAsFactors = FALSE)
  return(solution)
}

completeSolution <- function(partialSolution, index, multiplexingRate, unicityConstraint){
  # the partial solution has the same number of samples in every lane: pool
  # ids run from 1 to the number of lanes, and nrow()/nbLanes is the number
  # of samples per lane
  nbLanes <- max(partialSolution$pool)
  samplesPerLane <- nrow(partialSolution)/nbLanes
  nbSamplesToAdd <- multiplexingRate - samplesPerLane # to each lane
  partialSolution$sample <- NULL
  # accumulate the added rows in a list and rbind them only once below
  indexesAdded <- list()
  for (l in unique(partialSolution$pool)){
    if (unicityConstraint == "index"){
      # remove all the indexes already used
      index.remaining <- index[!(index$id %in% partialSolution$id),]
    } else{
      # remove the indexes already used in the current lane
      index.remaining <- index[!(index$id %in% partialSolution$id[partialSolution$pool==l]),]
    }
    if (nbSamplesToAdd > nrow(index.remaining)) return(NULL) # not enough remaining indexes to complete the solution
    indexesToAdd <- index.remaining[sample(1:nrow(index.remaining), nbSamplesToAdd, FALSE),]
    indexesToAdd$pool <- l
    # move the just-added pool column to the front, by name (the original
    # moved it by column arithmetic: pool was always the last column)
    indexesAdded <- c(indexesAdded, list(indexesToAdd[, c("pool", setdiff(names(indexesToAdd), "pool"))]))
  }
  partialSolution <- rbind.data.frame(partialSolution, do.call("rbind", indexesAdded))
  finalSolution <- data.frame(sample=1:nrow(partialSolution), 
                              partialSolution[order(partialSolution$pool, partialSolution$id),])
  return(finalSolution)
}

findSolution <- function(indexesList, index, indexesList2=NULL, index2=NULL,
                         nbSamples, multiplexingRate, unicityConstraint, nbMaxTrials, 
                         completeLane, selectCompIndexes, chemistry, i7i5pairing){
  # this function run searchOneSolution() nbMaxTrials times until finding a solution based on the parameters defined
  if (!unicityConstraint %in% c("none", "index", "lane")) stop("unicityConstraint parameter must be equal to 'none', 'lane' or 'index'.")
  if (unicityConstraint=="index" && nbSamples > nrow(index)) stop("More samples than available indexes: cannot use each index only once.")
  if (nbSamples %% multiplexingRate != 0) stop("Number of samples must be a multiple of the multiplexing rate.")
  if ((!is.null(index2) || !is.null(indexesList2)) && unicityConstraint != "none") stop("unicityConstraint parameter must be equal to 'none' with dual-indexing.")
  nbLanes <- nbSamples/multiplexingRate
  if (unicityConstraint!="none" && completeLane && selectCompIndexes && ncol(indexesList) < nbLanes){
    stop("There are only ", ncol(indexesList), " combinations of compatible indexes to fill ", nbLanes, " lanes.")
  }
  nbTrials <- 1
  while (nbTrials <= nbMaxTrials){
    solution <- searchOneSolution(indexesList = indexesList,
                                  index = index,
                                  indexesList2 = indexesList2,
                                  index2 = index2,
                                  nbLanes = nbLanes,
                                  multiplexingRate = multiplexingRate,
                                  unicityConstraint = unicityConstraint,
                                  chemistry = chemistry,
                                  i7i5pairing = i7i5pairing)
    if (!is.null(solution)){
      # check solution only for single-indexing as dual-indexing has no constraint
      if (is.null(indexesList2) && is.null(index2) && !i7i5pairing){
        checkProposedSolution(solution = solution, unicityConstraint = unicityConstraint, chemistry = chemistry)
      } else{
        checkProposedSolution2(solution = solution, chemistry = chemistry)
      }
      return(solution)
    } else{
      nbTrials <- nbTrials + 1
    }
  }
  stop(paste("No solution found after", nbMaxTrials, "trials using these parameters, you can modify them or increase the number of trials."))
}

# pieces of solution checking shared by the single- and dual-indexing checks
checkSameNumberOfSamplesPerPool <- function(solution){
  if (length(table(table(solution$pool))) > 1){
    stop("The solution proposed uses different numbers of samples per lane. Thanks to report this error to Hugo Varet (hugo.varet@pasteur.fr)")
  }
}

checkCompatibleIndexesPerPool <- function(solution, pools, chemistry){
  # solution must contain the columns id and color; pools gives the pool/lane
  # label of each row (solution$pool for single-indexing)
  if (any(!sapply(split(solution, pools), areIndexesCompatible, chemistry))){
    stop("The solution proposed uses incompatible indexes. Thanks to report this error to Hugo Varet (hugo.varet@pasteur.fr)")
  }
}

checkGGIndexes <- function(sequences, pools, chemistry){
  # indexes starting with GG cannot be used with the two-channel chemistry,
  # and all the indexes of a pool cannot start with GG with the one-channel
  # chemistry
  if (chemistry == "2" && any(substr(sequences, 1, 2) == "GG")){
    stop("Indexes starting with GG are not compatible with the chosen chemistry. Thanks to report this error to Hugo Varet (hugo.varet@pasteur.fr)")
  }
  if (chemistry == "1" && any(sapply(split(sequences, pools), function(s) all(substr(s, 1, 2) == "GG")))){
    stop("Having all the indexes of a pool starting with GG is not compatible with the chosen chemistry. Thanks to report this error to Hugo Varet (hugo.varet@pasteur.fr)")
  }
}

# single-indexing solution checking
checkProposedSolution <- function(solution, unicityConstraint, chemistry){
  # indexes not unique
  if (unicityConstraint=="index" && any(duplicated(solution$id))){
    stop("The solution proposed uses some indexes several times. Thanks to report this error to Hugo Varet (hugo.varet@pasteur.fr)")
  }
  # indexes not unique within a pool/lane
  if (any(sapply(split(solution$id, solution$pool), function(x) any(duplicated(x))))){
    stop("The solution proposed uses some indexes several times within a lane. Thanks to report this error to Hugo Varet (hugo.varet@pasteur.fr)")
  }
  # several pools/lanes with the same combination of indexes
  if (unicityConstraint=="lane" && any(duplicated(split(solution$id, solution$pool)))){
    stop("The solution proposed uses some combinations of indexes several times. Thanks to report this error to Hugo Varet (hugo.varet@pasteur.fr)")
  }
  checkSameNumberOfSamplesPerPool(solution)
  checkCompatibleIndexesPerPool(solution, solution$pool, chemistry)
  checkGGIndexes(solution$sequence, solution$pool, chemistry)
}

# dual-indexing solution checking
checkProposedSolution2 <- function(solution, chemistry){
  # indexes not unique within a pool/lane
  if (any(sapply(split(paste(solution$id1, solution$id2, sep="-"), solution$pool), function(x) any(duplicated(x))))){
    stop("The solution proposed uses some dual-index combinations several times within a lane. Thanks to report this error to Hugo Varet (hugo.varet@pasteur.fr)")
  }
  checkSameNumberOfSamplesPerPool(solution)
  # indexes not compatible in at least one pool/lane
  checkCompatibleIndexesPerPool(data.frame(id=solution$id1, sequence=solution$sequence1, color=solution$color1, stringsAsFactors = FALSE), solution$pool, chemistry)
  checkCompatibleIndexesPerPool(data.frame(id=solution$id2, sequence=solution$sequence2, color=solution$color2, stringsAsFactors = FALSE), solution$pool, chemistry)
  checkGGIndexes(solution$sequence1, solution$pool, chemistry)
  checkGGIndexes(solution$sequence2, solution$pool, chemistry)
}

plotSolutionHeatmap <- function(solution){
  # nothing to plot before the first search (also avoids an error on the
  # press-transition race where the old plot element is still in the DOM);
  # an empty data.frame would fail later (max of an empty vector, fortify)
  if (is.null(solution) || nrow(solution) == 0) return(invisible())
  if ("id1" %in% names(solution)){
    # dual indexing, need to format the solution data.frame as for single-indexing
    solution <- data.frame(sample=solution$sample, pool=solution$pool,
                           id=paste(solution$id1, solution$id2, sep="-"),
                           sequence=paste(solution$sequence1, solution$sequence2),
                           color=paste(solution$color1, solution$color2),
                           stringsAsFactors = FALSE)
  }
  # long format: one row per base cell
  long <- do.call("rbind", lapply(seq_len(nrow(solution)), function(i){
    data.frame(pool=solution$pool[i], sample=solution$sample[i], id=solution$id[i],
               position=seq_len(nchar(solution$sequence[i])),
               base=strsplit(solution$sequence[i], "")[[1]],
               col=strsplit(solution$color[i], "")[[1]],
               stringsAsFactors=FALSE)
  }))
  L <- max(long$position)
  # y per CELL (long$sample), not per solution row: a data.frame recycling
  # would silently scatter each index's bases across rows (staircase effect)
  long$y <- factor(long$sample, levels=rev(unique(solution$sample)))
  long$pool.lab <- factor(paste("Pool", long$pool), levels=paste("Pool", sort(unique(long$pool))))
  # palette: R/G/O encode the Illumina channel of each base (see addColors);
  # R is a true red (no longer leaning orange, so R and O stay distinct in
  # chemistries 1-2 where both appear) and G a pure green, punchier against
  # the white and grey cells; black bold text keeps 4.2:1+ contrast on every
  # fill (white would drop to 1.98:1 on orange)
  fill.values <- c("R"="#D62828", "G"="#228B22", "-"="white", "O"="#FFA500", " "="grey92")
  # room for the index ids after the last tile (user feedback: the pool
  # column must not crowd the ids). When a graphics device is open (renderPlot
  # evaluates the expression inside its png device), the reserve is measured
  # there: the real width of the longest id at its drawn size and the real
  # panel width (device width minus the fixed gtable columns), so the gap
  # between the ids and the pool strip keeps its 12 CSS px target (the
  # rendered ink gap measures ~10-11 px: glyph extents run slightly wider
  # than the strwidth advance) whatever the device size or resolution.
  # Without a device (CLI, structural checks) keep the previous
  # calibration: ~5.6 px per character at text size 3.0 on a 900 px / 72
  # dpi device.
  heat.plot <- function(e) {
    ggplot2::ggplot(long, ggplot2::aes(x=position, y=y, fill=col)) +
      ggplot2::geom_tile(width=1, height=1, color="grey78", linewidth=0.25) +
      ggplot2::geom_text(ggplot2::aes(label=base), size=3.6, color="black", fontface="bold") +
      ggplot2::geom_text(data=long[long$position == 1, ],
                         ggplot2::aes(x=L + 0.6, y=y, label=id), hjust=0, size=3.0,
                         color="black", inherit.aes=FALSE) +
      ggplot2::facet_grid(rows=ggplot2::vars(pool.lab), scales="free_y") +
      ggplot2::scale_fill_manual(values=fill.values, guide="none") +
      ggplot2::scale_x_continuous(breaks=NULL,
                                  expand=ggplot2::expansion(mult=c(0.005, 0), add=c(0, e))) +
      ggplot2::labs(y="Sample", x=NULL) +
      ggplot2::coord_cartesian(clip="off") +
      ggplot2::theme_void() +
      ggplot2::theme(axis.text.y=ggplot2::element_text(color="black", size=9),
            axis.title.y=ggplot2::element_text(angle=90, size=10, margin=ggplot2::margin(r=2)),
            strip.background=ggplot2::element_rect(fill="grey90", color=NA),
            strip.text.y=ggplot2::element_text(angle=0, size=9, face="bold",
                                               margin=ggplot2::margin(l=8, r=8)),
            panel.spacing.y=grid::unit(7, "pt"),
            plot.margin=ggplot2::margin(4, 6, 4, 4))
  }
  expand.add <- max((max(nchar(solution$id)) * 5.6 + 32) * L / 800, 0.15)
  if (dev.cur() > 1){
    # the ids (x = L+0.6) extend the data range, so the x scale runs from
    # 0.5 - 0.005*(L+0.1) to L+0.6+e: the anchor sits S units right of the
    # lower limit and ends the scale with the gap, e = S*(id+gap)/(P-id-gap)
    measured <- tryCatch({
      dpi <- dev.size("px")[1] / dev.size("in")[1]
      gap.px <- 9.6 * dpi / 72             # target 12 CSS px at 90 dpi (ink ~10-11)
      worst <- solution$id[which.max(nchar(solution$id))]
      # measure at the drawn size: cex = 3 mm * 2.845276 (ggplot2's .pt) /
      # par("ps") gives the geom_text size in pt; a par("ps") measurement
      # rescaled linearly drifts by 2-5% with the resolution (up to ~5% at
      # the app's 90 dpi — enough to erase the gap on long ids)
      id.px <- strwidth(worst, units="inches", cex=3 * 2.845276 / par("ps")) * dpi
      # panel width: the single null (flexible) gtable column, everything
      # else is fixed furniture that does not depend on the expansion
      g <- ggplot2::ggplotGrob(heat.plot(expand.add))
      wtype <- grid::unitType(g$widths)
      abs.in <- sum(vapply(seq_along(g$widths), function(i)
        if (wtype[i] == "null") 0
        else grid::convertWidth(g$widths[i], "inches", valueOnly=TRUE), 0))
      panel.px <- dev.size("px")[1] - abs.in * dpi
      # never squeeze a tile below ~12 CSS px (pathological ids): cap the
      # reserved width and let the text overlap the strip instead
      id.px <- min(id.px, panel.px - gap.px - 9.6 * L * dpi / 72)
      S <- 1.005 * (L + 0.1)
      max(S * (id.px + gap.px) / (panel.px - id.px - gap.px), 0.15)
    }, error=function(e) NULL)
    if (!is.null(measured)) expand.add <- measured
  }
  heat.plot(expand.add)
}
