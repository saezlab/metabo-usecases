test_that("share bars keep the order of rows and parts", {
    data <- expand.grid(
        row = factor(c("First", "Second"), c("First", "Second")),
        part = factor(c("yes", "no"), c("yes", "no"))
    )
    data$share <- c(0.8, 0.3, 0.2, 0.7)
    data$note <- "n"
    plot <- plot_share_bars(
        data, c(yes = "#006384", no = "#BEBEBE"), "Share", "Note"
    )
    bars <- ggplot2::layer_data(plot, 1)

    # first row on top, first part from zero
    expect_equal(bars$xmax[bars$y == 2 & bars$xmin == 0], 0.8)
    expect_equal(bars$xmax[bars$y == 1 & bars$xmin == 0], 0.3)
    expect_true(readability_check(plot, 89)$pass)
})

test_that("the heatmap leaves missing shares empty and marks small ones", {
    data <- data.frame(
        row = factor(c("a", "b", "c", "d")), column = factor("x"),
        share = c(0, 0.004, 0.52, NA)
    )
    plot <- plot_share_heatmap(data, "Share")

    expect_equal(ggplot2::layer_data(plot, 2)$label, c("0", "<1", "52"))
})

test_that("saving a panel writes the plot and its values", {
    skip_if_not_installed("withr")
    dir <- withr::local_tempdir()
    plot <- ggplot2::ggplot(mtcars, ggplot2::aes(wt, mpg)) +
        ggplot2::geom_point() + theme_bw_metabo(89)
    save_figure_panel(plot, "example", dir, 60, 40, mtcars)

    expect_true(all(file.exists(
        file.path(dir, "out", c("example.pdf", "example.png")),
        file.path(dir, "source_data", "example.csv")
    )))
})

test_that("the set matrix marks exactly the sets of each combination", {
    sets <- c(a = "Set A", b = "Set B", c = "Set C")
    plot <- plot_set_matrix(c("a+c", "none", "b"), sets)
    dots <- ggplot2::layer_data(plot, 4)

    # first set on top (row 3), and an empty column for "none"
    expect_setequal(paste(dots$x, dots$y), c("1 3", "1 1", "3 2"))
    expect_error(plot_set_matrix("a+d", sets), "without a label")
})

test_that("the landscape draws near bars last and flat cells without sides", {
    cells <- data.frame(
        x = c(1, 2, 2), y = c(1, 1, 2), height = c(2, 0, 1), fill = "#006384"
    )
    faces <- ggplot2::layer_data(plot_landscape(cells), 1)

    # three faces for a bar, one for the flat cell
    expect_equal(length(unique(faces$group)), 7L)
    # the nearest cell is drawn last
    last <- faces[faces$group == max(faces$group), ]
    expect_equal(min(last$y), 0.54 * 2 * sqrt(0.5) * 0.5 + 0.5)
    cells$height[1] <- -1
    expect_error(plot_landscape(cells), "0 or more")
})
