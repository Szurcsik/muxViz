###################################################################
## INTERNAL HELPERS FOR SPARSE COMPUTATIONS
###################################################################

# Below this order the full (dense) eigen-decomposition is used: it is fast and
# it is what the Lanczos/Arnoldi solvers are not designed for.
.DENSE_EIGEN_MAX <- 100
# Largest order for which falling back to a dense decomposition is acceptable
# when the iterative solver does not converge.
.DENSE_FALLBACK_MAX <- 2000

#' Coerce any (dense, sparse, symmetric, diagonal, logical...) matrix to a
#' general numeric column-compressed sparse matrix, without explicit zeros
#' @noRd
.AsSparse <- function(A) {
  if (!methods::is(A, "Matrix")) {
    A <- Matrix::Matrix(as.matrix(A), sparse = TRUE)
  }
  A <- methods::as(A, "dMatrix")
  A <- methods::as(A, "generalMatrix")
  A <- methods::as(A, "CsparseMatrix")
  return(Matrix::drop0(A))
}

#' An all-zero n x n sparse matrix
#' @noRd
.EmptySparse <- function(n) {
  return(Matrix::sparseMatrix(
    i = integer(0),
    j = integer(0),
    x = numeric(0),
    dims = c(n, n)
  ))
}

#' TRUE if the matrix is symmetric, up to floating point noise.
#' Note that sum(A - t(A)) is zero for *any* square matrix, hence the abs().
#' @noRd
.IsSymmetric <- function(A, tol = 1e-12) {
  if (nrow(A) != ncol(A)) return(FALSE)
  scale <- max(abs(A))
  if (scale == 0) return(TRUE)
  return(max(abs(A - Matrix::t(A))) <= tol * scale)
}

#' igraph object from a (weighted) adjacency matrix. The graph is undirected if
#' and only if the matrix is symmetric, and edge weights are never altered.
#' @noRd
.GraphFromMatrix <- function(A) {
  if (.IsSymmetric(A)) {
    # mode="max" and not as.undirected(): the latter would collapse the two
    # directions of each edge by *summing* them, thus doubling all weights
    return(igraph::graph_from_adjacency_matrix(A, mode = "max", weighted = TRUE))
  }
  return(igraph::graph_from_adjacency_matrix(A, mode = "directed", weighted = TRUE))
}

#' Undirected version of a graph (as.undirected was renamed in igraph 2.1.0)
#' @noRd
.AsUndirected <- function(g) {
  if (!igraph::is_directed(g)) return(g)
  fun <- if ("as_undirected" %in% getNamespaceExports("igraph")) {
    "as_undirected"
  } else {
    "as.undirected"
  }
  return(getExportedValue("igraph", fun)(g, mode = "collapse"))
}

#' Trace of A %*% A %*% A without computing the last product
#' @noRd
.TraceCube <- function(A) {
  A <- .AsSparse(A)
  return(sum((A %*% A) * Matrix::t(A)))
}

#' Row-normalise a non-negative sparse matrix. Null rows are left null.
#' @noRd
.RowNormalize <- function(A) {
  s <- Matrix::rowSums(A)
  s[s != 0] <- 1 / s[s != 0]
  return(Matrix::Diagonal(x = as.numeric(s)) %*% A)
}

#' Fix the sign of an eigenvector, and remove numerical noise around zero
#' @noRd
.CleanEigenvector <- function(v) {
  v[abs(v) < 1e-12] <- 0
  if (sum(v) < 0) v <- -v
  return(v)
}

#' Leading eigenpair of a symmetric operator
#'
#' If the leading eigenvalue is degenerate (e.g. disconnected or bipartite
#' networks), its eigenvector is not unique. Here the projection of the uniform
#' vector on the eigenspace is returned, so that the result is well defined and,
#' for non-negative matrices, non-negative.
#'
#' @param M symmetric matrix, or a function(x, args) returning M \%*\% x
#' @param n order of the matrix
#' @return list(vector, value), or NULL if there is no convergence
#' @noRd
.LeadingEigenSymmetric <- function(M, n) {
  if (!is.function(M) && n <= .DENSE_EIGEN_MAX) {
    return(.LeadingEigenSymmetricDense(M))
  }
  start <- rep(1 / sqrt(n), n)
  res <- .TryEigs(RSpectra::eigs_sym, M, n, k = 1, which = "LA", start = start)
  if (is.null(res)) return(NULL)
  return(list(vector = res$vectors[, 1], value = res$values[1]))
}

#' @noRd
.LeadingEigenSymmetricDense <- function(M) {
  tmp <- eigen(as.matrix(M), symmetric = TRUE)
  lambda <- tmp$values[1]
  gap <- 1e-10 * max(abs(tmp$values), .Machine$double.eps)
  Q <- tmp$vectors[, tmp$values >= lambda - gap, drop = FALSE]
  v <- as.numeric(Q %*% colSums(Q))
  norm <- sqrt(sum(v ^ 2))
  # the uniform vector can be orthogonal to the eigenspace if M has negative entries
  if (norm < 1e-8) v <- Q[, 1] else v <- v / norm
  return(list(vector = v, value = lambda))
}

#' Call RSpectra, with a larger subspace if the first attempt does not converge
#' @noRd
.TryEigs <- function(solver, M, n, k, which, start) {
  for (ncv in c(40, 120)) {
    opts <- list(
      ncv = min(n, max(ncv, 2 * k + 2)),
      maxitr = 5000,
      tol = 1e-13,
      initvec = start
    )
    res <- tryCatch(
      suppressWarnings(
        if (is.function(M)) {
          solver(M, k = k, which = which, n = n, opts = opts)
        } else {
          solver(M, k = k, which = which, opts = opts)
        }
      ),
      error = function(e) NULL
    )
    if (!is.null(res) && res$nconv >= k && all(is.finite(res$values))) {
      return(res)
    }
  }
  return(NULL)
}

#' Stationary distribution of a random walk with uniform teleportation,
#' computed by power iteration on the sparse transition matrix.
#'
#' It is the leading left eigenvector of
#' \eqn{\alpha P + (1 - \alpha) / n}, where the rows of nodes without outgoing
#' links are set to \eqn{1 / n}: that matrix is dense and is never built.
#' @noRd
.PageRankVector <- function(A, alpha = 0.85, tol = 1e-14, maxit = 1000) {
  n <- nrow(A)
  dangling <- Matrix::rowSums(A) == 0
  tP <- Matrix::t(.RowNormalize(A))
  x <- rep(1 / n, n)
  for (it in seq_len(maxit)) {
    leaked <- sum(x[dangling])
    y <- alpha * as.numeric(tP %*% x) + (alpha * leaked + (1 - alpha)) / n
    y <- y / sum(y)
    if (sum(abs(y - x)) < tol) return(y)
    x <- y
  }
  # The error shrinks at least by a factor alpha per iteration: after 1000
  # iterations only rounding noise is left
  return(y)
}

#' Solve (I - a * A) x = 1 with BiCGSTAB, or with a sparse LU if it does not
#' converge
#' @noRd
.SolveKatz <- function(A, a, tol = 1e-12, maxit = 5000) {
  n <- nrow(A)
  b <- rep(1, n)
  op <- function(x) x - a * as.numeric(A %*% x)
  bnorm <- sqrt(n)
  x <- p <- v <- numeric(n)
  r <- r0 <- b
  rho <- al <- om <- 1
  for (it in seq_len(maxit)) {
    rho.new <- sum(r0 * r)
    beta <- (rho.new / rho) * (al / om)
    p <- r + beta * (p - om * v)
    v <- op(p)
    al <- rho.new / sum(r0 * v)
    s <- r - al * v
    if (is.finite(al) && sqrt(sum(s ^ 2)) <= tol * bnorm) {
      x <- x + al * p
      break
    }
    t <- op(s)
    om <- sum(t * s) / sum(t * t)
    x <- x + al * p + om * s
    r <- s - om * t
    rho <- rho.new
    if (!all(is.finite(c(al, om, rho)))) break
    if (sqrt(sum(r ^ 2)) <= tol * bnorm) break
  }
  # do not trust the recursive residual, compute the true one
  if (all(is.finite(x)) && sqrt(sum((b - op(x)) ^ 2)) <= 1e-9 * bnorm) {
    return(x)
  }
  return(as.numeric(Matrix::solve(Matrix::Diagonal(n) - a * A, b)))
}

#' Leading right singular vector of a sparse matrix, i.e. the leading
#' eigenvector of t(A) \%*\% A. The product is not built for large matrices, as
#' it can be much denser than A.
#' @noRd
.LeadingSingularVector <- function(A) {
  n <- ncol(A)
  res <- NULL
  if (n > .DENSE_EIGEN_MAX) {
    tA <- Matrix::t(A)
    res <- .LeadingEigenSymmetric(
      function(x, args) as.numeric(tA %*% (A %*% x)), n
    )
    if (is.null(res)) .CheckDenseFallback(n)
  }
  if (is.null(res)) {
    res <- .LeadingEigenSymmetricDense(Matrix::t(A) %*% A)
  }
  return(.CleanEigenvector(res$vector))
}
