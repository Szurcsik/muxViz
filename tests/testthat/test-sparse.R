# N = 20 uses the dense solver, N = 90 (order 270) the sparse one
cases <- expand.grid(N = c(20, 90), directed = c(FALSE, TRUE), weighted = c(FALSE, TRUE))

for (k in seq_len(nrow(cases))) {
  N <- cases$N[k]
  label <- paste(names(cases), unlist(cases[k, ]), collapse = ", ")

  test_that(paste("centralities match the dense definitions:", label), {
    set.seed(100 + k)
    L <- 3
    n <- N * L
    S <- supra(random_layers(L, N, directed = cases$directed[k], weighted = cases$weighted[k]))
    A <- as.matrix(S)

    lead <- dense_leading(t(A))
    expect_equal(as.numeric(GetMultiEigenvectorCentrality(S, L, N)), per_node(lead, L, N),
                 tolerance = 1e-8)

    lambda <- max(Re(eigen(A)$values))
    katz <- solve(diag(n) - 0.99999 / lambda * A, rep(1, n))
    expect_equal(as.numeric(GetMultiKatzCentrality(S, L, N)), per_node(katz, L, N),
                 tolerance = 1e-8)

    expect_equal(as.numeric(GetMultiHubCentrality(S, L, N)),
                 per_node(dense_leading(A %*% t(A)), L, N), tolerance = 1e-8)
    expect_equal(as.numeric(GetMultiAuthCentrality(S, L, N)),
                 per_node(dense_leading(t(A) %*% A), L, N), tolerance = 1e-8)

    P <- 0.85 * A / rowSums(A) + 0.15 / n
    expect_equal(as.numeric(GetMultiPageRankCentrality(S, L, N)),
                 per_node(dense_leading(t(P)), L, N), tolerance = 1e-8)
    expect_equal(as.numeric(GetMultiRWCentrality(S, L, N, "classical")),
                 per_node(dense_leading(t(A / rowSums(A))), L, N), tolerance = 1e-8)
  })

  test_that(paste("clustering matches the dense definition:", label), {
    set.seed(200 + k)
    L <- 2
    n <- N * L
    S <- supra(random_layers(L, N, directed = cases$directed[k], weighted = cases$weighted[k]))
    A <- as.matrix(S)
    FF <- 1 - diag(n)
    A3 <- A %*% A %*% A
    F3 <- A %*% FF %*% A
    expect_equal(GetAverageGlobalClustering(S, L, N),
                 sum(diag(A3)) / (max(A) * sum(diag(F3))))
    if (!cases$weighted[k]) {
      P <- rbind(diag(N), diag(N))
      expect_equal(as.numeric(GetLocalClustering(S, L, N)),
                   diag(t(P) %*% A3 %*% P) / diag(t(P) %*% F3 %*% P))
    }
  })
}

test_that("PageRank handles nodes without outgoing links", {
  set.seed(5)
  n <- 150
  A <- igraph::as_adjacency_matrix(igraph::sample_gnm(n, 200, directed = TRUE))
  out <- rowSums(as.matrix(A))
  expect_gt(sum(out == 0), 0)
  P <- 0.85 * as.matrix(A) / ifelse(out > 0, out, 1) + 0.15 / n
  P[out == 0, ] <- 1 / n
  expect_equal(as.numeric(GetMultiPageRankCentrality(A, 1, n)),
               per_node(dense_leading(t(P)), 1, n), tolerance = 1e-8)
  # same as the leading eigenvector of the explicit transition matrix
  M <- quiet(BuildSupraTransitionMatrixFromSupraAdjacencyMatrix(A, 1, n, "pagerank"))
  expect_equal(as.matrix(M), P, ignore_attr = TRUE)
})

test_that("GetLargestEigenv on special matrices", {
  for (n in c(20, 300)) {
    # regular network: the uniform vector is an exact eigenvector
    ring <- igraph::as_adjacency_matrix(igraph::make_ring(n))
    res <- GetLargestEigenv(ring)
    expect_equal(res$LMatrix, 2)
    expect_equal(res$QMatrix, rep(1 / sqrt(n), n))

    # two identical disconnected networks: degenerate eigenvalue
    star <- igraph::as_adjacency_matrix(igraph::make_star(n / 2, mode = "undirected"))
    res <- GetLargestEigenv(Matrix::bdiag(star, star))
    expect_equal(res$LMatrix, sqrt(n / 2 - 1))
    expect_equal(res$QMatrix[1:(n / 2)], res$QMatrix[n / 2 + 1:(n / 2)], tolerance = 1e-6)
    expect_true(all(res$QMatrix >= 0))

    # directed cycle: complex spectrum, real leading eigenvalue
    cycle <- igraph::as_adjacency_matrix(igraph::make_ring(n, directed = TRUE))
    expect_equal(GetLargestEigenv(cycle)$LMatrix, 1)
  }
  # base matrices are accepted
  expect_equal(GetLargestEigenv(rbind(c(2, 1), c(1, 2)))$LMatrix, 3)
})

test_that("diagR", {
  expect_equal(as.matrix(diagR(1:4, 4)), diag(1:4), ignore_attr = TRUE)
  up <- matrix(0, 4, 4)
  up[cbind(1:3, 2:4)] <- 1:3
  expect_equal(as.matrix(diagR(1:3, 4, 1)), up, ignore_attr = TRUE)
  expect_equal(as.matrix(diagR(1:3, 4, -1)), t(up), ignore_attr = TRUE)
  expect_equal(as.matrix(diagR(5, 3)), diag(5, 3), ignore_attr = TRUE)
  expect_error(diagR(1:2, 4), "length")
  # a dense 1e5 x 1e5 matrix would need 80 GB
  expect_lt(as.numeric(utils::object.size(diagR(1, 1e5))), 1e7)
})

test_that("large networks are feasible", {
  skip_on_cran()
  set.seed(6)
  L <- 4
  N <- 5000
  S <- supra(lapply(1:L, function(l)
    igraph::as_adjacency_matrix(igraph::sample_pa(N, m = 3, directed = FALSE))))
  elapsed <- system.time({
    for (f in list(GetMultiPageRankCentrality, GetMultiEigenvectorCentrality,
                   GetMultiKatzCentrality, GetMultiHubCentrality)) {
      v <- f(S, L, N)
      expect_length(v, N)
      expect_true(all(is.finite(v)) && all(v >= 0))
      expect_equal(max(v), 1)
    }
    expect_true(is.finite(GetAverageGlobalClustering(S, L, N)))
  })[["elapsed"]]
  expect_lt(elapsed, 60)
})
