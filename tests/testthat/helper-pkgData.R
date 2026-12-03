# LazyData is off, as Bioconductor asks, so the datasets in data/ are not bound
# in the package namespace: a bare `deepMatchR_example` in a test file would
# fail with "object not found". utils::data() puts them in the global
# environment, which the test environment reaches through the search path, so
# the bare names resolve for the whole suite exactly as lazy loading used to.
# Package code must not rely on this -- it goes through .pkgData() instead.
utils::data(
  list = c("deepMatchR_example", "deepMatchR_eplets", "deepMatchR_wmda_splits"),
  package = "deepMatchR"
)
