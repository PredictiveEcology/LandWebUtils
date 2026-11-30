## plotFMA() and plotLandWeb() write two PNGs each: the base-graphics map at a fixed pixel size and
## the ggplot version through ggsave(), both with ragg::agg_png().

## width and height in pixels, from the PNG's IHDR chunk
png_dim <- function(f) {
  con <- file(f, "rb")
  on.exit(close(con))
  sig <- readBin(con, "raw", 8L)
  expect_identical(sig, as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a)))
  readBin(con, "raw", 8L) ## IHDR length and type
  readBin(con, "integer", 2L, size = 4L, endian = "big")
}

square <- function(x0, y0, d) {
  sf::st_polygon(list(rbind(c(x0, y0), c(x0 + d, y0), c(x0 + d, y0 + d), c(x0, y0 + d), c(x0, y0))))
}

test_that("plotFMA() and plotLandWeb() write both PNGs at their sizes", {
  crs <- "EPSG:3978"
  provs <- sf::st_sf(Name = "prov", geometry = sf::st_sfc(square(0, 0, 1e5), crs = crs))
  x <- sf::st_sf(Name = "fma", geometry = sf::st_sfc(square(2e4, 2e4, 3e4), crs = crs))
  tmp <- withr::local_tempdir()

  f <- file.path(tmp, "fma.png")
  plotFMA(x, provs, title = "FMA", png = f)
  expect_identical(png_dim(f), c(1200L, 800L))
  expect_identical(png_dim(file.path(tmp, "fma_gg.png")), c(3600L, 2400L)) ## 12 x 8 in at 300 dpi

  f <- file.path(tmp, "landweb.png")
  plotLandWeb(x, provs, title = "LandWeb", png = f)
  expect_identical(png_dim(f), c(1800L, 1200L))
  expect_identical(png_dim(file.path(tmp, "landweb_gg.png")), c(5400L, 3600L)) ## 18 x 12 in at 300 dpi
})
