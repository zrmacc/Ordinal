#' Bootstrap counts.
#'
#' @param counts Counts in each level.
#' @return Bootstrapped counts.
BootCounts <- function(counts) {
  n <- sum(counts)
  frq <- counts / n
  out <- as.numeric(stats::rmultinom(n = 1, size = n, prob = frq))
  return(out)
}


#' Permute counts.
#'
#' @param counts0 Counts per level in the reference arm.
#' @param counts1 Counts per level in the treatment arm.
#' @return Levels by 2 matrix of permuted counts.
PermCounts <- function(counts0, counts1) {
  # Conditional randomization fixes arm sizes and pooled category counts.
  if (!length(counts0) || length(counts0) != length(counts1))
    stop("Supply matching categories.")
  pooled <- counts0 + counts1
  out0 <- numeric(length(pooled))
  slots <- sum(counts0)
  total <- sum(pooled)
  for (i in seq_len(length(pooled) - 1L)) {
    total <- total - pooled[i]
    out0[i] <- stats::rhyper(1, pooled[i], total, slots)
    slots <- slots - out0[i]
  }
  out0[length(pooled)] <- slots
  out1 <- pooled - out0
  out <- cbind(out0, out1)
  colnames(out) <- c("Arm0", "Arm1")
  return(out)
}
