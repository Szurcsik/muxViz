heavy_layers <- function(w) {
  lapply(1:2, function(l) {
    g <- igraph::sample_gnm(50, 150)
    igraph::E(g)$weight <- w * seq_len(150)
    g
  })
}

test_that("weights are not turned into parallel edges in layouts", {
  set.seed(1)
  g.list <- heavy_layers(1e6)
  g <- muxViz:::.GetLayoutNetwork(g.list)
  distinct <- igraph::gsize(igraph::union(g.list[[1]], g.list[[2]]))
  expect_equal(igraph::gsize(g), distinct)
  expect_true(all(igraph::E(g)$weight > 0))

  # the unit of measure is irrelevant
  g1 <- muxViz:::.GetLayoutNetwork(lapply(g.list, function(x) {
    igraph::E(x)$weight <- igraph::E(x)$weight / 1e6
    x
  }))
  expect_equal(igraph::E(g)$weight, igraph::E(g1)$weight)
})

test_that("all layouts work with huge weights", {
  set.seed(2)
  g.list <- heavy_layers(1e6)
  for (layout in c("fr", "drl", "auto", "kk", "comp", "dh")) {
    lay <- layoutMultiplex(g.list, layout = layout)
    expect_equal(dim(lay), c(50, 2))
    expect_true(all(is.finite(lay)))
  }
  expect_error(layoutMultiplex(g.list, layout = "nope"), "Not a valid layout")
})

test_that("components do not depend on weights", {
  set.seed(3)
  layers <- random_layers(2, 40, m = 30)
  S <- supra(layers)
  expect_equal(
    quiet(GetConnectedComponents(S * 1e7, 2, 40)),
    quiet(GetConnectedComponents(S, 2, 40))
  )
  expect_equal(
    quiet(GetConnectedComponents(S * 1e-3, 2, 40)),
    quiet(GetConnectedComponents(S, 2, 40))
  )
})
