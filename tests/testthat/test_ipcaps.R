context("test ipcaps")

test_that("test ipcaps",{

  BED.file <- system.file("extdata","ipcaps_example.bed",package="IPCAPS")
  LABEL.file <- system.file("extdata","ipcaps_example_individuals.txt.gz",package="IPCAPS")

  res <- ipcaps(bed=BED.file,label.file=LABEL.file,lab.col=2,out=file.path(tempdir(), "test_ipcaps"))

  expect_type(res, "list")
  expect_length(res, 2)

  unlink(res$output.dir, recursive = TRUE)
})
