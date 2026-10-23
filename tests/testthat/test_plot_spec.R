skip_if_no_mini <- function() skip_if_not_installed("GiottoData")

.spec_mini <- function() {
    suppressMessages(GiottoData::loadGiottoMini("visium", verbose = FALSE))
}

.resolve <- function(g, s, ...) suppressMessages(resolveSpec(g, s, ...))

.spatial <- function(...) {
    plotSpec(coord = "fixed") +
        specLayer("point", x = "sdimx", y = "sdimy", ...)
}


# spec ####

test_that("channels are sorted into fields, constants and vectors", {
    l <- specLayer("point",
        x = "sdimx", color = "red", size = 2, opacity = I(0.5),
        fill = c(a = 1, b = 2),
        y = GiottoClass::svkey("Dim.2", dim_reduction_to_use = "umap")
    )
    kinds <- vapply(l$encoding, `[[`, character(1L), "kind")
    expect_identical(kinds[c("x", "color", "size", "opacity", "fill", "y")],
        c(x = "field", color = "value", size = "value", opacity = "value",
            fill = "vector", y = "field"))
    expect_identical(l$encoding$y$field$key,
        list(dim_reduction_to_use = "umap"))
})

test_that("bad channels are rejected where they are written", {
    expect_error(specLayer("point", colour = "a"), "unknown channel")
    expect_error(specLayer("point", "sdimx"), "must be named")
    expect_error(specLayer("point", color = c(1, 2)), "named by")
    expect_error(specLayer("point", x = "a", filter = list(field = "b")),
        "exactly one of")
    expect_error(plotSpec() + 1, "cannot add")
})

test_that("a spec holds no data and serializes as plain lists", {
    skip_if_not_installed("jsonlite")
    s <- .spatial(color = specField("Gna12",
        expression_values = "normalized", scale = specScale("log")))
    plain <- function(x) if (is.list(x)) lapply(unclass(x), plain) else x
    js <- jsonlite::toJSON(plain(s), auto_unbox = TRUE, null = "null")
    expect_match(js, "\"expression_values\":\"normalized\"", fixed = TRUE)
})


# resolve ####

test_that("one table per scope, with shared lookups sharing a column", {
    skip_if_no_mini()
    g <- .spec_mini()
    s <- .spatial(color = "leiden_clus") +
        specLayer("text", x = "sdimx", y = "sdimy", text = "leiden_clus")
    r <- .resolve(g, s)

    expect_named(r$data, "data_cell_rna")
    expect_named(r$data$data_cell_rna,
        c("cell_ID", "sdimx", "sdimy", "leiden_clus"))
    expect_identical(r$layers[[2]]$encoding$text$column, "leiden_clus")
})

test_that("the same name from two locations gets two columns", {
    skip_if_no_mini()
    g <- .spec_mini()
    s <- plotSpec() + specLayer("point",
        x = specField("Gna12", expression_values = "raw"),
        y = specField("Gna12", expression_values = "normalized"))
    r <- .resolve(g, s)
    d <- r$data[[1]]
    expect_named(d, c("cell_ID", "Gna12", "Gna12_1"))
    expect_false(isTRUE(all.equal(d$Gna12, d$Gna12_1)))
})

test_that("only cell metadata integers are read as categories", {
    skip_if_no_mini()
    g <- .spec_mini()
    # raw counts are integer-valued with few levels too
    r <- .resolve(g, .spatial(color = "Gna12"))
    expect_identical(r$scales$color$type, "quantitative")

    r <- .resolve(g, .spatial(color = "leiden_clus"))
    expect_identical(r$scales$color$type, "nominal")
    expect_length(r$scales$color$colors, 7L)

    r <- .resolve(g, .spatial(
        color = specField("leiden_clus", type = "quantitative")))
    expect_identical(r$scales$color$type, "quantitative")
})

test_that("a view narrows every lookup", {
    skip_if_no_mini()
    g <- .spec_mini()
    e <- GiottoClass::ext(g, spat_unit = "cell")
    g <- suppressMessages(GiottoClass::crop(g,
        terra::ext(c(e[1], mean(e[1:2]), e[3], e[4])), view = "left"))
    s <- .spatial(color = "leiden_clus")

    full <- .resolve(g, s)$data[[1]]
    left <- .resolve(g, s, view = "left")$data[[1]]
    expect_lt(nrow(left), nrow(full))
    expect_true(all(left$sdimx <= mean(e[1:2])))
})

test_that("conflicting types on one channel are an error", {
    skip_if_no_mini()
    g <- .spec_mini()
    s <- .spatial(color = "leiden_clus") +
        specLayer("point", x = "sdimx", y = "sdimy", color = "Gna12")
    expect_error(.resolve(g, s), "mapped as both")
})


# engines ####

test_that("ggplot output renders, filtered and faceted", {
    skip_if_no_mini()
    g <- .spec_mini()
    s <- plotSpec(facet = specFacet("leiden_clus", ncol = 3)) +
        specLayer("point", x = "sdimx", y = "sdimy", color = "Gna12",
            filter = list(field = "leiden_clus", oneOf = c(1, 2)))
    p <- suppressMessages(renderSpec(g, s,
        show_plot = FALSE, save_plot = FALSE, return_plot = TRUE))
    b <- ggplot2::ggplot_build(p)
    expect_true(all(b$data[[1]]$PANEL %in% 1:2))
    expect_lt(nrow(b$data[[1]]), 624L)
})

test_that("ggplot and Vega-Lite get the same colours", {
    skip_if_no_mini()
    g <- .spec_mini()
    r <- .resolve(g, .spatial(color = "leiden_clus"))
    p <- renderSpec(r)
    gg_cols <- unique(ggplot2::ggplot_build(p)$data[[1]]$colour)
    vl <- renderSpec(r, engine = "vegalite")
    vl_cols <- unclass(vl$layer[[1]]$encoding$color$scale$range)
    expect_setequal(gg_cols, vl_cols)
})

test_that("Vega-Lite escapes field names and writes valid JSON", {
    skip_if_no_mini()
    skip_if_not_installed("jsonlite")
    g <- .spec_mini()
    s <- plotSpec() + specLayer("point",
        x = specField("Dim.1", dim_reduction_to_use = "umap"),
        y = specField("Dim.2", dim_reduction_to_use = "umap"),
        filter = list(field = "leiden_clus", oneOf = 1))
    f <- tempfile(fileext = ".json")
    vl <- suppressMessages(renderSpec(g, s, engine = "vegalite",
        engine_param = list(file = f)))
    back <- jsonlite::fromJSON(f, simplifyVector = FALSE)
    lyr <- back$layer[[1]]
    expect_identical(lyr$encoding$x$field, "Dim\\.1")
    # a one-value oneOf must stay an array
    expect_identical(lyr$transform[[1]]$filter$oneOf, list(1L))
    expect_length(back$datasets$data_cell_rna, 624L)
})

test_that("a mark with no Vega-Lite equivalent says so", {
    skip_if_no_mini()
    g <- .spec_mini()
    s <- plotSpec() + specLayer("violin", x = "leiden_clus", y = "Gna12")
    expect_error(suppressMessages(renderSpec(g, s, engine = "vegalite")),
        "no Vega-Lite equivalent")
})

test_that("data endings hand on the prepared tables", {
    skip_if_no_mini()
    g <- .spec_mini()
    r <- .resolve(g, .spatial(color = "leiden_clus"))

    d <- renderSpec(r, engine = "data.table")
    expect_identical(d, r$data)

    skip_if_not_installed("nanoarrow")
    st <- renderSpec(r, engine = "arrowstream")
    expect_s3_class(st[[1]], "nanoarrow_array_stream")
    expect_equal(nrow(as.data.frame(st[[1]])), nrow(r$data[[1]]))

    skip_if_not_installed("arrow")
    dir <- tempfile()
    paths <- renderSpec(r, engine = "parquet", engine_param = list(dir = dir))
    back <- arrow::read_parquet(paths[[1]])
    expect_equal(as.data.frame(back), as.data.frame(r$data[[1]]),
        ignore_attr = TRUE)
})
