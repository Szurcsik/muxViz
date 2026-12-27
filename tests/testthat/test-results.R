test_that("the aggregate has no spurious self-loop and correct weights", {
  g <- igraph::make_graph(c(1, 2, 2, 3, 3, 4), n = 5, directed = FALSE)
  igraph::E(g)$weight <- c(1, 2, 3)
  W <- GetAggregateMatrixFromNetworkList(list(g, g))
  expect_equal(as.matrix(W), 2 * as.matrix(igraph::as_adjacency_matrix(g, attr = "weight")))

  agg <- GetAggregateNetworkFromNetworkList(list(g, g))
  expect_false(igraph::is_directed(agg))
  expect_equal(igraph::gsize(agg), 3)
  expect_equal(igraph::E(agg)$weight, c(2, 4, 6))

  A <- igraph::as_adjacency_matrix(g, attr = "weight")
  agg <- GetAggregateNetworkFromSupraAdjacencyMatrix(supra(list(A, A)), 2, 5)
  expect_equal(igraph::E(agg)$weight, c(2, 4, 6))
})

test_that("directed networks stay directed", {
  g <- igraph::make_graph(c(1, 2, 2, 3), n = 4, directed = TRUE)
  agg <- GetAggregateNetworkFromNetworkList(list(g, g))
  expect_true(igraph::is_directed(agg))
  expect_equal(igraph::as_edgelist(agg), rbind(c(1, 2), c(2, 3)))

  A <- igraph::as_adjacency_matrix(g)
  g.list <- SupraAdjacencyToNetworkList(supra(list(A, A)), 2, 4)
  expect_true(all(vapply(g.list, igraph::is_directed, logical(1))))
  expect_equal(igraph::as_edgelist(g.list[[1]]), rbind(c(1, 2), c(2, 3)))
})

test_that("directed inter-layer links do not make layers directed", {
  A <- adj(c(1, 2, 2, 3), 4)
  S <- BuildSupraAdjacencyMatrixFromEdgeColoredMatrices(
    list(A, A), BuildLayersTensor(2, 1, "temporal"), 2, 4
  )
  g.list <- SupraAdjacencyToNetworkList(S, 2, 4)
  expect_false(any(vapply(g.list, igraph::is_directed, logical(1))))
  expect_equal(igraph::gsize(g.list[[1]]), 2)
})

test_that("nodes isolated in the first layer keep their component", {
  # node 1 is linked only in layer 2, node 6 nowhere
  S <- Matrix::bdiag(adj(c(2, 3, 3, 4, 4, 5), 6), adj(c(1, 2, 2, 3), 6))
  expect_equal(quiet(GetConnectedComponents(S, 2, 6)), c(1, 1, 1, 1, 1, 2))
  expect_equal(quiet(GetGiantConnectedComponent(S, 2, 6)), 1:5)
})

test_that("components are those of the aggregate network", {
  set.seed(4)
  N <- 200
  a <- igraph::sample_gnm(N, 120)
  b <- igraph::sample_gnm(N, 100)
  S <- Matrix::bdiag(igraph::as_adjacency_matrix(a), igraph::as_adjacency_matrix(b))
  expected <- igraph::components(igraph::union(a, b))$membership
  expect_equal(
    quiet(GetConnectedComponents(S, 2, N)),
    match(expected, unique(expected))
  )
  expect_message(GetConnectedComponents(S, 2, N), "merging")
})

test_that("k-coreness", {
  ring <- adj(as.vector(rbind(1:5, c(2:5, 1))), 5)
  full <- igraph::as_adjacency_matrix(igraph::make_full_graph(5))
  S <- supra(list(ring, full))
  expect_equal(GetMultiKCoreCentrality(S, 2, 5), rep(4, 5))
  expect_equal(GetMultiKCoreCentrality(S, 2, 5, Combine = "min"), rep(2, 5))
})

test_that("triangles are counted once", {
  cycle <- c(1, 2, 2, 3, 3, 1)
  expect_equal(GetGlobalNumberTriangles(adj(cycle, 3, directed = TRUE), 1, 3), 1)
  expect_equal(GetGlobalNumberTriangles(adj(cycle, 3), 1, 3), 1)
  K5 <- igraph::as_adjacency_matrix(igraph::make_full_graph(5))
  expect_equal(GetGlobalNumberTriangles(K5, 1, 5), choose(5, 3))
})

test_that("identical layers overlap completely, whatever their number", {
  for (directed in c(TRUE, FALSE)) {
    A <- adj(c(1, 2, 2, 3, 3, 4), 4, directed)
    for (L in 2:4) {
      S <- supra(rep(list(A), L))
      expect_equal(GetAverageGlobalOverlapping(S, L, 4), 1)
      expect_equal(GetAverageGlobalOverlapping(S, L, 4, fastBinary = TRUE), 1)
    }
  }
  # one shared link out of two, in each of three layers
  S <- supra(list(adj(c(1, 2, 2, 3), 5), adj(c(1, 2, 3, 4), 5), adj(c(1, 2, 4, 5), 5)))
  expect_equal(GetAverageGlobalOverlapping(S, 3, 5), 0.5)
})

test_that("network of layers", {
  chain <- as.matrix(BuildLayersTensor(3, 2, "ordered"))
  expect_equal(chain, 2 * rbind(c(0, 1, 0), c(1, 0, 1), c(0, 1, 0)), ignore_attr = TRUE)
  expect_equal(as.matrix(BuildLayersTensor(3, 2, "ordinal")), chain)
  expect_equal(
    as.matrix(BuildLayersTensor(3, 1, "temporal")),
    rbind(c(0, 1, 0), c(0, 0, 1), 0), ignore_attr = TRUE
  )
  expect_error(BuildLayersTensor(3, 1, "nope"), "Unknown MultisliceType")
})

test_that("the physical random walk is stochastic with nodes isolated in a layer", {
  for (isolated in c(1, 3, 5)) {
    nodes <- setdiff(1:5, isolated)
    a <- Matrix::Matrix(0, 5, 5, sparse = TRUE)
    a[nodes, nodes] <- 1
    Matrix::diag(a) <- 0
    b <- igraph::as_adjacency_matrix(igraph::make_full_graph(5))
    P <- as.matrix(quiet(
      BuildSupraTransitionMatrixFromSupraAdjacencyMatrix(supra(list(a, b)), 2, 5, "physical")
    ))
    expect_equal(rowSums(P), rep(1, 10), ignore_attr = TRUE)
    expect_true(all(P >= 0))
    # from layer 2 the walker switches to layer 1, where it is isolated: it waits
    expect_equal(P[5 + isolated, isolated], 1)
    # other nodes: switch and then move to a random neighbor
    expect_equal(P[5 + nodes[1], nodes[2]], 1 / 3)
    expect_equal(P[nodes[1], 5 + isolated], 1 / 4)
  }
})

test_that("the physical random walk requires coupled layers", {
  A <- igraph::as_adjacency_matrix(igraph::make_full_graph(3))
  expect_error(
    BuildSupraTransitionMatrixFromSupraAdjacencyMatrix(Matrix::bdiag(A, A), 2, 3, "physical"),
    "coupled"
  )
})

test_that("Infomap receives directed links", {
  skip_on_os("windows")
  folder <- tempfile()
  dir.create(folder)
  old <- setwd(folder)
  on.exit(setwd(old))
  # placeholder for the external executable: only its input file is checked
  writeLines(c("#!/bin/sh", "exit 0"), "fake")
  Sys.chmod("fake", "755")
  A <- adj(c(1, 2, 2, 3), 3, directed = TRUE)
  written <- function(isDirected) {
    try(quiet(suppressWarnings(GetMultilayerCommunities_Infomap(
      supra(list(A, A)), 2, 3, bin.path = file.path(folder, "fake"), isDirected = isDirected
    ))), silent = TRUE)
    lines <- readLines("multimap_infomap.edges")
    lines[3:(which(lines == "*Inter") - 1)]
  }
  expect_setequal(written(TRUE), c("1 1 2 1", "1 2 3 1", "2 1 2 1", "2 2 3 1"))
  expect_true("1 2 1 0.5" %in% written(FALSE))
})

test_that("triads neglect directions", {
  # 1-4-5 is closed in layer 1, 7-8-9 in layer 2, and 1-2-3 only across layers
  A <- adj(c(1, 2, 2, 3, 1, 4, 4, 5, 5, 1), 9, directed = TRUE)
  B <- adj(c(3, 1, 7, 8, 8, 9, 9, 7), 9, directed = TRUE)
  triads <- quiet(GetMultiplexTriads(supra(list(A, B)), 2, 9))
  count <- table(triads$type)
  expect_equal(as.vector(count[c("aggregate", "state", "multiplex")]), c(3, 2, 1))
})
