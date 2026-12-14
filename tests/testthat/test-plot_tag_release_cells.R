# get_data_fitted_plot marks each tag release in its own region, year and season, and nowhere else.

library(SPoRC)
library(testthat)

test_that("each release marks its own cell in the data plot", {

  data <- collapse_input(nr = 2, nx = 2)$data
  data$use_conv_fish_tagging <- 1
  data$conv_tag_release_indicator <- cbind(c(1, 2, 2), c(3, 5, 6), c(1, 1, 1)) # region, year, season of three releases

  p <- suppressWarnings(suppressMessages(get_data_fitted_plot(list(data), "tags")))
  marked <- p$data[grepl("^Tagging", p$data$Type) & p$data$value == 1, ]

  # three releases, three cells, which are the releases'
  expect_equal(nrow(marked), 3)
  marked_cells <- paste(marked$Region, marked$Year, marked$Seas)
  release_cells <- paste(paste("Region", data$conv_tag_release_indicator[,1]), data$conv_tag_release_indicator[,2],
                         data$conv_tag_release_indicator[,3]) # the plot labels regions by name
  expect_setequal(marked_cells, release_cells)

})
