# A1: independent Bernoulli assignments in row order.
# prob gives each row's probability of labels[1]; source labels are 1/2,
# and the target reuses this kernel with 0/2. The caller owns the RNG stream.
# Supplied uniforms couple allocations without consuming another random draw.
# Alignment is positional; when both vectors name their rows, names must agree.
rand_A1 <- function(prob, labels = c(1L, 2L), uniforms = NULL) {
  if (!is.numeric(prob) || is.complex(prob) || !is.null(dim(prob)) ||
      any(!is.finite(prob)) || any(prob < 0 | prob > 1))
    stop("prob must be a finite row-aligned probability vector.", call. = FALSE)
  if (!is.atomic(labels) || !is.null(dim(labels)) || length(labels) != 2L ||
      anyNA(labels) || anyDuplicated(labels))
    stop("labels must contain two distinct non-missing arm labels.", call. = FALSE)
  if (is.null(uniforms)) uniforms <- runif(length(prob))
  else if (!is.numeric(uniforms) || is.complex(uniforms) || !is.null(dim(uniforms)) ||
           length(uniforms) != length(prob) || any(!is.finite(uniforms)) ||
           any(uniforms < 0 | uniforms >= 1) ||
           (!is.null(names(prob)) && !is.null(names(uniforms)) && !identical(names(prob),names(uniforms))))
    stop("uniforms must be row-aligned finite values in [0,1).", call. = FALSE)
  A <- ifelse(uniforms < prob, labels[1L], labels[2L])
  list(A = A, probabilities = prob, labels = labels)
}

# A2: permuted blocks of four within enrollment-ordered strata G=0/1.
# prob_by_stratum gives arm-1 margins in stratum order; arm labels are 1/2.
# Every terminal block uses a fresh full permutation and retains its prefix.
# The caller owns the RNG stream; strata are processed in order 0, then 1.
rand_A2 <- function(G, prob_by_stratum) {
  if (!is.numeric(G) || is.complex(G) || !is.null(dim(G)) ||
      anyNA(G) || !all(G %in% 0:1))
    stop("G must be a row-aligned vector of binary strata 0/1.", call. = FALSE)
  if (!is.numeric(prob_by_stratum) || is.complex(prob_by_stratum) ||
      !is.null(dim(prob_by_stratum)) || length(prob_by_stratum) != 2L ||
      any(!is.finite(prob_by_stratum)) ||
      any(prob_by_stratum < 0 | prob_by_stratum > 1) ||
      any(4L * prob_by_stratum != floor(4L * prob_by_stratum)))
    stop("prob_by_stratum must give two margins compatible with blocks of four.", call. = FALSE)
  lists <- lapply(0:1, function(g) which(G == g))
  A <- integer(length(G))
  for (g in 0:1) {
    idx <- lists[[g + 1L]]
    template <- c(rep(1L, 4L * prob_by_stratum[g + 1L]),
                  rep(2L, 4L * (1 - prob_by_stratum[g + 1L])))
    if (length(idx)) for (start in seq.int(1L, length(idx), by = 4L)) {
      k <- min(4L, length(idx) - start + 1L)
      perm <- template[sample.int(4L)]
      A[idx[start + seq_len(k) - 1L]] <- perm[seq_len(k)]
    }
  }
  list(A = A, probabilities = prob_by_stratum[G + 1L], labels = c(1L, 2L),
       terminal_counts = lengths(lists) %% 4L)
}

# A3: pair the j-th enrolled row of G=0 with the j-th row of G=1.
# Bernoulli .5 assigns arms 1/2 to the first member and the opposite arm to
# the second; unpaired rows follow in enrollment order. The caller owns the
# RNG stream; using A1 preserves the paired-then-unpaired uniform draws.
rand_A3 <- function(G) {
  if (!is.numeric(G) || is.complex(G) || !is.null(dim(G)) ||
      anyNA(G) || !all(G %in% 0:1))
    stop("G must be a row-aligned vector of binary strata 0/1.", call. = FALSE)
  lists <- lapply(0:1, function(g) which(G == g))
  Ng <- lengths(lists)
  A <- integer(length(G))
  pairs <- min(Ng)
  if (pairs) {
    first <- rand_A1(prob = rep(.5, pairs))$A
    A[lists[[1L]][seq_len(pairs)]] <- first
    A[lists[[2L]][seq_len(pairs)]] <- 3L - first
  }
  rest <- which(A == 0L)
  if (length(rest)) A[rest] <- rand_A1(prob = rep(.5, length(rest)))$A
  list(A = A, probabilities = rep(.5, length(G)), labels = c(1L, 2L),
       paired_count = pairs, unpaired_count = length(rest))
}

# A4: one equiprobable trial sign, independent rounding for odd strata 0/1,
# then uniform selection within each stratum. G preserves enrollment order.
# The prescribed imbalance min(floor(sqrt(n)), floor(Ng/2)) has a two-point
# limit, not a Gaussian limit. Margins are .5 and arm labels are 1/2.
# The caller owns the RNG stream; even empty G consumes the trial-sign draw.
rand_A4 <- function(G) {
  if (!is.numeric(G) || is.complex(G) || !is.null(dim(G)) ||
      anyNA(G) || !all(G %in% 0:1))
    stop("G must be a row-aligned vector of binary strata 0/1.", call. = FALSE)
  n <- length(G)
  lists <- lapply(0:1, function(g) which(G == g))
  Ng <- setNames(lengths(lists), c("0", "1"))
  sign <- if (runif(1L) < .5) -1L else 1L
  dg <- pmin(floor(sqrt(n)), floor(Ng / 2))
  rounding <- vapply(Ng, function(N) if (N %% 2L) {
    if (runif(1L) < .5) -.5 else .5
  } else 0, numeric(1L))
  M <- as.integer(Ng / 2 + c(-1, 1) * sign * dg + rounding)
  A <- rep(2L, n)
  for (g in 1:2) if (M[g] > 0L) {
    chosen <- lists[[g]][sample.int(Ng[g], M[g], replace = FALSE)]
    A[chosen] <- 1L
  }
  list(A = A, probabilities = rep(.5, n), labels = c(1L, 2L),
       sign = sign, rounding = rounding, dg = dg)
}

# B1: independent Bernoulli assignments with row-aligned arm-1 probabilities
# (.25 for G=0 and .75 for G=1 in this study). Arm labels are 1/2.
# The caller owns the RNG stream; each row consumes one uniform draw.
rand_B1 <- function(prob) {
  if (!is.numeric(prob) || is.complex(prob) || !is.null(dim(prob)) ||
      any(!is.finite(prob)) || any(prob < 0 | prob > 1))
    stop("prob must be a finite row-aligned probability vector.", call. = FALSE)
  A <- ifelse(runif(length(prob)) < prob, 1L, 2L)
  list(A = A, probabilities = prob, labels = c(1L, 2L))
}

# B2: permuted blocks of four within enrollment-ordered strata G=0/1.
# prob_by_stratum gives arm-1 margins (.25/.75 here); arm labels are 1/2.
# The short block loop is explicit, as in A2, including every terminal prefix.
# The caller owns the RNG stream; strata are processed in order 0, then 1.
rand_B2 <- function(G, prob_by_stratum) {
  if (!is.numeric(G) || is.complex(G) || !is.null(dim(G)) ||
      anyNA(G) || !all(G %in% 0:1))
    stop("G must be a row-aligned vector of binary strata 0/1.", call. = FALSE)
  if (!is.numeric(prob_by_stratum) || is.complex(prob_by_stratum) ||
      !is.null(dim(prob_by_stratum)) || length(prob_by_stratum) != 2L ||
      any(!is.finite(prob_by_stratum)) ||
      any(prob_by_stratum < 0 | prob_by_stratum > 1) ||
      any(4L * prob_by_stratum != floor(4L * prob_by_stratum)))
    stop("prob_by_stratum must give two margins compatible with blocks of four.", call. = FALSE)
  lists <- lapply(0:1, function(g) which(G == g))
  A <- integer(length(G))
  for (g in 0:1) {
    idx <- lists[[g + 1L]]
    template <- c(rep(1L, 4L * prob_by_stratum[g + 1L]),
                  rep(2L, 4L * (1 - prob_by_stratum[g + 1L])))
    if (length(idx)) for (start in seq.int(1L, length(idx), by = 4L)) {
      k <- min(4L, length(idx) - start + 1L)
      perm <- template[sample.int(4L)]
      A[idx[start + seq_len(k) - 1L]] <- perm[seq_len(k)]
    }
  }
  list(A = A, probabilities = prob_by_stratum[G + 1L], labels = c(1L, 2L),
       terminal_counts = lengths(lists) %% 4L)
}
