skip_if_no_mini <- function() skip_if_not_installed("GiottoData")

.spec_mini <- function() {
    suppressMessages(GiottoData::loadGiottoMini("visium", verbose = FALSE))
}

.resolve <- function(g, s, ...) suppressMessages(resolveSpec(s, g, ...))

.spatial <- function(...) {
    plotSpec(coord = "fixed") +
        specLayer("point", x = "x_index", y = "y_index", ...)
}


# spec ####

test_that("channels are sorted into fields, constants and vectors", {
    l <- specLayer("bar",
        x = "x_index", color = "red", size = 2, opacity = I(0.5),
        fill = c(a = 1, b = 2),
        y = GiottoClass::svkey("Dim.2", dim_reduction_to_use = "umap")
    )
    kinds <- vapply(l$encoding, `[[`, character(1L), "kind")
    # a colour-like string is settled against the object at resolve
    expect_identical(kinds[c("x", "color", "size", "opacity", "fill", "y")],
        c(x = "field", color = "name_or_value", size = "value",
            opacity = "value", fill = "vector", y = "field"))
    expect_identical(l$encoding$y$field$key,
        list(dim_reduction_to_use = "umap"))

    # an svkey's item name goes back to its slot's param
    l <- specLayer("point",
        x = GiottoClass::svkey("Gene_1", expression_values = "raw"),
        y = GiottoClass::svkey("leiden_clus", slot = "cell_metadata"))
    expect_identical(l$encoding$x$field$key, list(expression_values = "raw"))
    expect_identical(l$encoding$y$field$key, list(slot = "cell_metadata"))
})

test_that("bare names are fields, never variables; !! injects", {
    x_index <- 1:3 # must not leak in
    l <- specLayer("point", x = x_index, y = y_index, color = leiden_clus)
    expect_identical(l$encoding$x$field$feats, "x_index")
    expect_identical(l$encoding$color$kind, "field")

    # a colour name written bare is data, not a colour
    expect_identical(specLayer("point", color = red)$encoding$color$kind,
        "field")

    cols <- c(a = "#FF0000", b = "#0000FF")
    expect_identical(specLayer("point", color = !!cols)$encoding$color$kind,
        "vector")
    nm <- "Gna12"
    expect_identical(specLayer("point", x = !!nm)$encoding$x$field$feats,
        "Gna12")
    f <- specField("Dim.1", dim_reduction_to_use = "umap")
    expect_identical(specLayer("point", x = !!f)$encoding$x$field, f)

    expect_identical(specFacet(leiden_clus)$by$field$feats, "leiden_clus")
})

test_that("bare names resolve against the object", {
    skip_if_no_mini()
    g <- .spec_mini()
    s <- plotSpec() +
        specLayer("point", x = x_index, y = y_index, color = leiden_clus)
    expect_named(.resolve(g, s)$data[[1]],
        c("cell_ID", "x_index", "y_index", "leiden_clus"))
})

test_that("bad channels are rejected where they are written", {
    expect_error(specLayer("point", colour = "a"), "unknown channel")
    expect_error(specLayer("point", "x_index"), "must be named")
    expect_error(specLayer("point", color = c(1, 2)), "named by")
    expect_error(specLayer("point", x = "a", filter = list(field = "b")),
        "exactly one of")
    expect_error(plotSpec() + 1, "cannot add")
    expect_error(plotSpec(facet = specFacet("a")) + specFacet("b"),
        "already has a facet")
    expect_error(specLayer("text", x = "a", stroke = "red"),
        "apply to point and polygon marks")
    expect_error(specLayer("point", x = "a", geom = "geom"),
        "applies to polygon marks")
    expect_error(specLayer("point", color = "a", fill = "b"), "give one")
    expect_error(specLayer("point", shape = 16), "take both a fill")
    expect_error(specLayer("point", x = "a", background = TRUE),
        "give the layer a filter")
    expect_error(specLayer("text", x = "a", background = TRUE,
        filter = list(field = "b", equal = 1)), "point and polygon layers")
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
        specLayer("text", x = "x_index", y = "y_index", text = "leiden_clus")
    r <- .resolve(g, s)

    expect_named(r$data, "data_cell_rna")
    expect_named(r$data$data_cell_rna,
        c("cell_ID", "x_index", "y_index", "leiden_clus"))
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
    expect_true(all(left$x_index <= mean(e[1:2])))
})

test_that("scope defaults: field > call > active", {
    skip_if_no_mini()
    # active spat_unit is z0; leiden_clus lives on aggregate
    g <- suppressMessages(
        GiottoData::loadGiottoMini("vizgen", verbose = FALSE))
    s <- .spatial(color = "leiden_clus")
    expect_error(.resolve(g, s), "leiden_clus not found")

    r <- .resolve(g, s, spat_unit = "aggregate")
    expect_named(r$data, "data_aggregate_rna")

    # a field's own location wins over the call
    s2 <- plotSpec() + specLayer("point",
        x = specField("x_index", spat_unit = "z1"),
        y = specField("y_index", spat_unit = "z1"))
    expect_named(.resolve(g, s2, spat_unit = "aggregate")$data, "data_z1_rna")
})

test_that("a name that is also a colour: data wins, I() forces colour", {
    skip_if_no_mini()
    g <- .spec_mini()
    g$orange <- seq_len(624) %% 3

    expect_message(r <- resolveSpec(.spatial(color = "orange"), g),
        "both a colour and a name")
    expect_identical(r$layers[[1]]$encoding$color$kind, "field")

    r <- .resolve(g, .spatial(color = I("orange")))
    expect_identical(r$layers[[1]]$encoding$color,
        list(kind = "value", value = "orange"))

    # not in the object: a colour
    r <- .resolve(g, .spatial(color = "red"))
    expect_identical(r$layers[[1]]$encoding$color$kind, "value")
})

test_that("supplied colours are drawn as given", {
    skip_if_no_mini()
    g <- .spec_mini()
    ids <- GiottoClass::spatIDs(g, spat_unit = "cell")
    cols <- stats::setNames(rep(c("#FF0000", "#0000FF"), length.out = 624),
        ids)
    r <- .resolve(g, .spatial(color = !!cols))
    expect_identical(r$scales$color$type, "identity")

    p <- renderSpec(r)
    built <- ggplot2::ggplot_build(p)$data[[1]]$fill
    expect_setequal(unique(built), c("#FF0000", "#0000FF"))

    vl <- asVegaLite(r)
    enc <- vl$layer[[1]]$encoding$color
    expect_true("scale" %in% names(enc))
    expect_null(enc$scale)
})

test_that("conflicting types on one channel are an error", {
    skip_if_no_mini()
    g <- .spec_mini()
    s <- .spatial(color = "leiden_clus") +
        specLayer("point", x = "x_index", y = "y_index", color = "Gna12")
    expect_error(.resolve(g, s), "mapped as both")
})


# engines ####

test_that("ggplot output renders, filtered and faceted", {
    skip_if_no_mini()
    g <- .spec_mini()
    s <- plotSpec(facet = specFacet("leiden_clus", ncol = 3)) +
        specLayer("point", x = "x_index", y = "y_index", color = "Gna12",
            filter = list(field = "leiden_clus", oneOf = c(1, 2)))
    p <- suppressMessages(renderSpec(s, g,
        show_plot = FALSE, save_plot = FALSE, return_plot = TRUE))
    b <- ggplot2::ggplot_build(p)
    expect_true(all(b$data[[1]]$PANEL %in% 1:2))
    expect_lt(nrow(b$data[[1]]), 624L)
})

test_that("points are bordered shapes, stroke 0 unless given", {
    skip_if_no_mini()
    g <- .spec_mini()
    b <- ggplot2::ggplot_build(renderSpec(.resolve(g,
        .spatial(color = "leiden_clus"))))$data[[1]]
    expect_true(all(b$shape == 21L))
    expect_true(all(b$stroke == 0))

    r <- .resolve(g, .spatial(color = "leiden_clus", stroke = "white",
        strokeWidth = 0.2, shape = "square"))
    b <- ggplot2::ggplot_build(renderSpec(r))$data[[1]]
    expect_true(all(b$shape == 22L & b$stroke == 0.2 & b$colour == "white"))
    enc <- asVegaLite(r)$layer[[1]]$encoding
    expect_identical(enc$stroke$value, "white")
    expect_equal(enc$strokeWidth$value, round(0.2 * ggplot2::.stroke / 2, 2))
    expect_identical(enc$shape$value, "square")

    # default border spelled out for Vega-Lite too
    enc <- asVegaLite(.resolve(g,
        .spatial(color = "leiden_clus")))$layer[[1]]$encoding
    expect_identical(enc$strokeWidth$value, 0)
})

test_that("a point with no colour gets a visible default fill", {
    skip_if_no_mini()
    g <- .spec_mini()
    r <- .resolve(g, .spatial())
    b <- ggplot2::ggplot_build(renderSpec(r))$data[[1]]
    expect_true(all(b$fill == "lightblue"))
    enc <- asVegaLite(r)$layer[[1]]$encoding
    expect_identical(enc$color$value, "lightblue")
    # a fill given either way is kept
    b <- ggplot2::ggplot_build(renderSpec(.resolve(g,
        .spatial(fill = "red"))))$data[[1]]
    expect_true(all(b$fill == "red"))
})

test_that("filters AND their predicates; background draws the rest", {
    skip_if_no_mini()
    g <- .spec_mini()
    s <- .spatial(color = "leiden_clus",
        filter = list(
            list(field = "leiden_clus", oneOf = c(1, 2, 3)),
            list(field = "x_index", lt = 5000)
        ),
        background = list(opacity = 0.3))
    r <- .resolve(g, s)
    expect_length(r$layers, 2L)
    expect_true(r$layers[[1]]$filter$negate)

    b <- ggplot2::ggplot_build(renderSpec(r))$data
    d <- r$data[[1]]
    fg <- d$leiden_clus %in% 1:3 & d$x_index < 5000
    expect_identical(nrow(b[[2]]), sum(fg))
    expect_identical(nrow(b[[1]]), sum(!fg))
    expect_true(all(b[[1]]$fill == "lightgrey" & b[[1]]$alpha == 0.3))

    tf <- asVegaLite(r)$layer[[1]]$transform[[1]]
    expect_named(tf$filter, "not")
    expect_length(tf$filter$not$and, 2L)
})

test_that("the legend covers drawn rows; colours stay put across filters", {
    skip_if_no_mini()
    g <- .spec_mini()
    all <- .resolve(g, .spatial(color = "leiden_clus"))$scales$color
    sub <- .resolve(g, .spatial(color = "leiden_clus",
        filter = list(field = "leiden_clus", oneOf = c(2, 3))))$scales$color
    expect_equal(sub$domain, c(2, 3))
    expect_identical(sub$colors, all$colors[c("2", "3")])
})

test_that("mapped shapes take at most five categories", {
    skip_if_no_mini()
    g <- .spec_mini()
    expect_error(.resolve(g, .spatial(shape = "leiden_clus")),
        "at most 5 categories")
})

test_that("two channels landing on one ggplot scale is an error", {
    skip_if_no_mini()
    g <- .spec_mini()
    s <- .spatial(stroke = "leiden_clus") +
        specLayer("text", x = "x_index", y = "y_index", text = "leiden_clus",
            color = "Gna12")
    expect_error(renderSpec(.resolve(g, s)), "through one `colour` scale")
})

test_that("values past a gradient's domain take its end colours", {
    skip_if_no_mini()
    g <- .spec_mini()
    v <- spatValues(g, "Gna12", verbose = FALSE)$Gna12
    dom <- stats::quantile(v, c(0.25, 0.75), names = FALSE)
    r <- .resolve(g, .spatial(color = specField("Gna12",
        scale = specScale(domain = dom))))
    b <- ggplot2::ggplot_build(renderSpec(r))$data[[1L]]
    expect_false(anyNA(b$fill))
    ends <- r$scales$color$colors[c(1L, length(r$scales$color$colors))]
    expect_setequal(toupper(substr(b$fill[v <= dom[[1L]]], 1L, 7L)),
        toupper(substr(ends[[1L]], 1L, 7L)))
    enc <- asVegaLite(r)$layer[[1L]]$encoding
    expect_true(enc$color$scale$clamp)
})

test_that("ggplot and Vega-Lite get the same colours", {
    skip_if_no_mini()
    g <- .spec_mini()
    r <- .resolve(g, .spatial(color = "leiden_clus"))
    p <- renderSpec(r)
    # points are filled shapes: the mapped colour is the fill
    gg_cols <- unique(ggplot2::ggplot_build(p)$data[[1]]$fill)
    vl <- asVegaLite(r)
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
    vl <- suppressMessages(asVegaLite(s, g, file = f))
    back <- jsonlite::fromJSON(f, simplifyVector = FALSE)
    lyr <- back$layer[[1]]
    expect_identical(lyr$encoding$x$field, "Dim\\.1")
    # a one-value oneOf must stay an array
    expect_identical(lyr$transform[[1]]$filter$oneOf, list(1L))
    expect_length(back$datasets$data_cell_rna, 624L)
})

test_that("an engine refuses marks it cannot draw before fetching", {
    # not a giotto object: the check must run before anything is resolved
    s <- plotSpec() + specLayer("bar", x = "leiden_clus")
    expect_error(renderSpec(s, list(), engine = "fastplotR"),
        "cannot draw mark\\(s\\): bar")
    s <- plotSpec() + specLayer("violin", x = "leiden_clus", y = "Gna12") +
        specLayer("point", x = "leiden_clus", y = "Gna12")
    expect_error(asVegaLite(s, list()), "needs a spec of its own")
})

test_that("a violin is a density per group in Vega-Lite", {
    skip_if_no_mini()
    g <- .spec_mini()
    s <- plotSpec() + specLayer("violin", x = "leiden_clus", y = "Gna12",
        fill = "leiden_clus")
    vl <- suppressMessages(asVegaLite(s, g))
    expect_identical(vl$mark$type, "area")
    dens <- vl$transform[[length(vl$transform)]]
    expect_identical(dens$density, "Gna12")
    expect_identical(unclass(dens$groupby), "leiden_clus")
    expect_identical(vl$encoding$column$field, "leiden_clus")
    expect_identical(vl$encoding$x$stack, "center")
    # the same fill colours ggplot draws
    gg <- ggplot2::ggplot_build(suppressMessages(renderSpec(s, g,
        show_plot = FALSE, save_plot = FALSE, return_plot = TRUE)))
    expect_setequal(unique(gg$data[[1]]$fill),
        unclass(vl$encoding$color$scale$range))
})

test_that("a resolved spec renders without the object", {
    skip_if_no_mini()
    g <- .spec_mini()
    r <- .resolve(g, .spatial(color = "leiden_clus"))
    expect_s3_class(renderSpec(r), "ggplot")
    expect_error(renderSpec(r, g), "already resolved")
    expect_error(renderSpec(.spatial(color = "leiden_clus")),
        "a giotto object is needed")
})

test_that("ggplot rasterizes points past the threshold, same colours", {
    skip_if_no_mini()
    g <- .spec_mini()
    r <- .resolve(g, .spatial(color = "leiden_clus",
        filter = list(field = "leiden_clus", oneOf = 1:3), background = list()))
    geoms <- function(p) vapply(p$layers,
        function(l) class(l$geom)[[1L]], character(1L), USE.NAMES = FALSE)

    vec <- renderSpec(r)
    expect_identical(geoms(vec), c("GeomPoint", "GeomPoint"))
    # the count is every point drawn, background included
    expect_message(ras <- renderSpec(r,
        engine_param = list(raster_threshold = 624)),
        "624 drawn points >= raster_threshold 624")
    expect_identical(geoms(ras), c("GeomScattermore", "GeomScattermore"))
    expect_identical(
        ggplot2::ggplot_build(ras)$data[[2]]$colour,
        ggplot2::ggplot_build(vec)$data[[2]]$fill)

    expect_identical(geoms(renderSpec(r, engine_param = list(
        points = "vector", raster_threshold = 1))), c("GeomPoint", "GeomPoint"))
    expect_identical(geoms(renderSpec(r, engine_param = list(
        points = "raster"))), c("GeomScattermore", "GeomScattermore"))
    expect_error(renderSpec(.resolve(g, .spatial(size = "Gna12")),
        engine_param = list(points = "raster")),
        "cannot draw `size`")
})

test_that("fastplotR gets the ggplot colours, per point", {
    skip_if_no_mini()
    skip_if_not_installed("fastplotR")
    g <- .spec_mini()
    r <- .resolve(g, .spatial(color = "Gna12"))
    gg_cols <- ggplot2::ggplot_build(renderSpec(r))$data[[1]]$fill
    f <- tempfile(fileext = ".png")
    # fastplotR cannot refit a canvas without a dataset around its guide
    # band, and warns that the geometry is squeezed
    cv <- suppressWarnings(suppressMessages(renderSpec(r, engine = "fastplotR",
        engine_param = list(file = f, backend = "fastplotR"))))
    expect_s3_class(cv, "sp_canvas")
    expect_identical(toupper(cv$layers[[1]]$col), toupper(gg_cols))
    expect_true(file.exists(f))
})

test_that("fastplotR refuses what it cannot draw", {
    skip_if_no_mini()
    skip_if_not_installed("fastplotR")
    g <- .spec_mini()
    fp <- function(s) renderSpec(.resolve(g, s), engine = "fastplotR")
    expect_error(fp(.spatial(size = "Gna12")), "cannot draw a mapped `size`")
    expect_error(fp(.spatial(strokeWidth = 1)), "no point borders")
    expect_error(fp(.spatial(shape = "triangle-down")), "draws the shapes")
    expect_error(fp(.spatial() + specFacet("leiden_clus")), "does not facet")
})


# polygons ####

.vizgen <- function() {
    suppressMessages(GiottoData::loadGiottoMini("vizgen", verbose = FALSE))
}

test_that("a polygon layer draws its unit's outlines with ggplot", {
    skip_if_no_mini()
    skip_if_not_installed("wk")
    g <- .vizgen()
    s <- plotSpec(coord = "fixed") +
        specLayer("polygon", color = "leiden_clus")
    r <- .resolve(g, s, spat_unit = "aggregate")
    expect_identical(r$layers[[1]]$encoding$geom$type, "geometry")
    p <- renderSpec(r)
    expect_s3_class(p$layers[[1]]$geom, "GeomPolygon")
    b <- ggplot2::ggplot_build(p)$data[[1]]
    # one group per polygon part (some cells are multipolygons)
    gm <- terra::geom(getPolygonInfo(g, "aggregate"))
    expect_identical(length(unique(b$group)),
        nrow(unique(gm[, c("geom", "part")])))
    expect_setequal(unique(b$fill), unname(r$scales$color$colors))
    # no border unless asked for
    expect_true(all(is.na(b$colour)))
})

test_that("a polygon layer takes a filter and a background", {
    skip_if_no_mini()
    skip_if_not_installed("wk")
    g <- .vizgen()
    s <- plotSpec() + specLayer("polygon", color = "leiden_clus",
        filter = list(field = "leiden_clus", oneOf = 1:2), background = TRUE)
    p <- renderSpec(.resolve(g, s, spat_unit = "aggregate"))
    b <- ggplot2::ggplot_build(p)$data
    expect_length(b, 2L)
    expect_identical(unique(b[[1]]$fill), "lightgrey")
    expect_length(unique(b[[2]]$fill), 2L)
})

test_that("Vega-Lite draws polygons as geoshape over WKB", {
    skip_if_no_mini()
    skip_if_not_installed("jsonlite")
    g <- .vizgen()
    s <- plotSpec() + specLayer("polygon", color = "leiden_clus")
    vl <- suppressMessages(asVegaLite(s, g, spat_unit = "aggregate"))
    lyr <- vl$layer[[1]]
    expect_identical(lyr$mark$type, "geoshape")
    expect_identical(lyr$encoding$shape, list(field = "geom",
        type = "geojson"))
    expect_identical(vl$usermeta$giotto$geometry, "wkb")
    expect_type(vl$datasets[[1]]$geom[[1]], "raw")
})

test_that("fastplotR refuses polygons before fetching", {
    s <- plotSpec() + specLayer("polygon", color = "leiden_clus")
    expect_error(renderSpec(s, list(), engine = "fastplotR"),
        "cannot draw mark\\(s\\): polygon")
})

test_that("a filter keeps the same rows in memory and in duckdb", {
    skip_if_not_installed("duckdb")
    dt <- data.table::data.table(cell_ID = letters[1:6],
        v = c(1, 2, NA, 4, 5, 6), k = c("a", "b", "a", NA, "b", "a"))
    f <- list(preds = list(list(column = "v", op = "gt", value = 1),
        list(column = "k", op = "oneOf", value = c("a", "b"))))
    con <- DBI::dbConnect(duckdb::duckdb())
    on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
    duckdb::duckdb_register(con, "t", dt)
    lazy <- dplyr::tbl(con, "t")
    ids <- function(x, f) {
        sort(dplyr::pull(dplyr::collect(.spec_filter_tbl(x, f)), "cell_ID"))
    }
    expect_identical(ids(dt, f), c("b", "e", "f"))
    expect_identical(ids(lazy, f), ids(dt, f))
    # the background draws the rest, missing values included
    f$negate <- TRUE
    expect_identical(ids(dt, f), c("a", "c", "d"))
    expect_identical(ids(lazy, f), ids(dt, f))
})


# window ####

test_that("a window reads the cells around it and spans the plot", {
    skip_if_no_mini()
    g <- .spec_mini()
    s <- .spatial(color = "leiden_clus")
    all <- .resolve(g, s)
    r <- .resolve(g, s, xlim = c(4000, 5000), ylim = c(-4500, -3500))
    expect_identical(r$window, c(4000, 5000, -4500, -3500))
    expect_lt(.spec_count(r, r$layers[[1L]]), .spec_count(all, all$layers[[1L]]))
    expect_identical(r$scales$x$domain, c(4000, 5000))
    expect_identical(r$scales$y$domain, c(-4500, -3500))

    # the legend lists what is centred in the window
    xy <- merge(
        data.table::as.data.table(spatValues(g, c("x_index", "y_index"),
            verbose = FALSE)),
        data.table::as.data.table(spatValues(g, "leiden_clus",
            verbose = FALSE)),
        by = "cell_ID")
    inside <- xy[x_index >= 4000 & x_index <= 5000 &
        y_index >= -4500 & y_index <= -3500]
    expect_setequal(r$scales$color$domain,
        as.character(unique(inside$leiden_clus)))
    # with the colours they have unwindowed
    expect_identical(r$scales$color$colors,
        all$scales$color$colors[names(r$scales$color$colors)])

    pp <- ggplot2::ggplot_build(renderSpec(r))$layout$panel_params[[1L]]
    expect_equal(pp$x.range, c(4000, 5000))
    expect_equal(pp$y.range, c(-4500, -3500))

    expect_error(renderSpec(r, xlim = c(0, 1)), "already resolved")
    expect_error(.resolve(g, s, xlim = c(5, 5)), "no area")
})

test_that("an open side of the window spans the data", {
    skip_if_no_mini()
    g <- .spec_mini()
    r <- .resolve(g, .spatial(), xlim = c(4000, 5000))
    xy <- spatValues(g, c("x_index", "y_index"), verbose = FALSE)
    expect_equal(r$window[3:4], range(xy$y_index))
})

test_that("outlines crossing the window edge are read and clipped", {
    skip_if_no_mini()
    skip_if_not_installed("wk")
    g <- .vizgen()
    ex <- as.vector(GiottoClass::ext(g, spat_unit = "aggregate"))
    w <- c(mean(ex[1:2]) + c(-100, 100), mean(ex[3:4]) + c(-100, 100))
    s <- plotSpec(coord = "fixed") + specLayer("polygon", color = "leiden_clus")
    r <- .resolve(g, s, spat_unit = "aggregate", ext = w)

    xy <- data.table::as.data.table(spatValues(g, c("x_index", "y_index"),
        spat_unit = "aggregate", verbose = FALSE))
    drawn <- xy[cell_ID %in% .spec_drawn(r, r$layers[[1L]])$cell_ID]
    centred <- drawn$x_index >= w[1] & drawn$x_index <= w[2] &
        drawn$y_index >= w[3] & drawn$y_index <= w[4]
    # every cell centred inside, plus margin cells reaching in
    expect_identical(sum(centred), nrow(xy[x_index >= w[1] & x_index <= w[2] &
        y_index >= w[3] & y_index <= w[4]]))
    expect_gt(sum(!centred), 0L)

    b <- ggplot2::ggplot_build(renderSpec(r))
    expect_lt(min(b$data[[1L]]$x), w[1])
    expect_equal(b$layout$panel_params[[1L]]$x.range, w[1:2])
})

test_that("the window is in the plotted space", {
    skip_if_no_mini()
    g <- .vizgen()
    g <- rescale(g, fx = 2, fy = 2, x0 = 0, y0 = 0, space = "x2")
    ex <- as.vector(GiottoClass::ext(g, spat_unit = "aggregate"))
    w <- c(mean(ex[1:2]) + c(-100, 100), mean(ex[3:4]) + c(-100, 100))
    s <- plotSpec(coord = "fixed") + specLayer("polygon", color = "leiden_clus")
    native <- .resolve(g, s, spat_unit = "aggregate", ext = w)
    doubled <- .resolve(g, s, spat_unit = "aggregate", space = "x2",
        ext = 2 * w)
    expect_setequal(.spec_drawn(doubled, doubled$layers[[1L]])$cell_ID,
        .spec_drawn(native, native$layers[[1L]])$cell_ID)
})

test_that("a window applies to what a view selected", {
    skip_if_no_mini()
    g <- .spec_mini()
    g <- crop(g, c(3000, 4500, -6000, 0), view = "left")
    s <- .spatial()
    r <- .resolve(g, s, view = "left", xlim = c(4000, 5000))
    x <- .spec_drawn(r, r$layers[[1L]])$x_index
    expect_true(all(x <= 4500))
    expect_identical(giottoViews(g), "left")
})

test_that("Vega-Lite gets the window as the x/y domain, clipped", {
    skip_if_no_mini()
    g <- .spec_mini()
    vl <- asVegaLite(.spatial(color = "leiden_clus"), g,
        xlim = c(4000, 5000), ylim = c(-4500, -3500))
    l <- vl$layer[[1L]]
    expect_true(l$mark$clip)
    expect_equal(as.numeric(l$encoding$x$scale$domain), c(4000, 5000))
    expect_false(l$encoding$x$scale$nice)
    expect_false(any(.spec_window_cols %in% names(vl$datasets[[1L]])))
})
