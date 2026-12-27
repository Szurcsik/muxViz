quiet <- function(expr) {
  utils::capture.output(res <- suppressMessages(expr))
  res
}

# supra-adjacency matrix of a multiplex with all-to-all unit coupling
supra <- function(layers, omega = 1) {
  L <- length(layers)
  N <- nrow(layers[[1]])
  quiet(BuildSupraAdjacencyMatrixFromEdgeColoredMatrices(
    layers, BuildLayersTensor(L, omega, "categorical"), L, N
  ))
}

random_layers <- function(L, N, m = 3 * N, directed = FALSE, weighted = FALSE) {
  lapply(seq_len(L), function(l) {
    g <- igraph::sample_gnm(N, m, directed = directed)
    if (weighted) igraph::E(g)$weight <- stats::runif(m, 0.1, 50)
    igraph::as_adjacency_matrix(g, attr = if (weighted) "weight")
  })
}

adj <- function(edges, n, directed = FALSE) {
  igraph::as_adjacency_matrix(igraph::make_graph(edges, n = n, directed = directed))
}

# straightforward dense reference implementations
dense_leading <- function(A) {
  e <- eigen(A)
  v <- Re(e$vectors[, which.max(Re(e$values))])
  v * sign(sum(v))
}
per_node <- function(v, L, N) {
  v <- rowSums(matrix(v, N, L))
  v / max(v)
}
