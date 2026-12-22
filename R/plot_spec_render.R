# Plot spec: engines ####

# renderSpec() resolves a spec (plot_spec_resolve.R, engine-neutral) and hands
# the result to an engine's adapter, which shapes it into what that engine
# draws from. Adapters make no data or colour decisions of their own.

.spec_engines <- c("ggplot", "fastplotR")


#' @title Render a plot spec
#' @name renderSpec
#' @description
#' Draw a [plotSpec()] with an engine. The spec is resolved against the
#' object first ([resolveSpec()]), which does not depend on the engine; the
#' engine's adapter then shapes the result into what it draws from.
#'
#' * `"ggplot"`: a ggplot object, shown, saved and returned like every other
#'   Giotto plot.
#' * `"fastplotR"`: a fastplotR plot (`sp_canvas`), drawn when saved with
#'   `fastplotR::sp_save()` or `engine_param$file`. Spatial point and text
#'   layers only. fastplotR picks its own backend (grid or Rust) unless
#'   `engine_param$backend` says otherwise. Experimental; needs fastplotR's
#'   `sp_` API.
#'
#' For the spec as Vega-Lite, see [asVegaLite()]; for the data a spec draws,
#' `resolveSpec(spec, gobject)$data`.
#' @param spec a [plotSpec()], or a `resolvedSpec` from [resolveSpec()]
#' @param gobject giotto object. Not needed when `spec` is a `resolvedSpec`.
#' @param engine what draws the plot. See Description.
#' @param spat_unit,feat_type optional default spatial unit and feature type.
#' See [resolveSpec()].
#' @param view,space optional view and space names. See [resolveSpec()].
#' @param ext,xlim,ylim optional plot window, in plotted coordinates. See
#' [resolveSpec()]. Outlines crossing its edge are clipped there.
#' @param engine_param named list of engine options:
#' * `ggplot`: `points` (`"auto"` (default), `"vector"` or `"raster"`) and
#'   `raster_threshold`. `"auto"` draws point layers with
#'   `scattermore::geom_scattermore()` once the plot draws at least
#'   `raster_threshold` points in total (after filters), default
#'   `getOption("giotto.plot_raster_threshold", 1e5)`. The raster's resolution
#'   is `giotto.plot_point_raster`, as for the other plot functions.
#'   Rasterized points take a constant size and no border or shape.
#' * `fastplotR`: `file` (save to a .png, .pdf or .svg), `width` / `height`
#'   (pixels; the one left out follows the data's aspect, default 1200 on the
#'   longer side), `dpi` (default 300), `backend` (`"auto"`, `"fastplotR"` or
#'   `"rust"`; left out, fastplotR's `sp.backend` option or `"auto"`),
#'   `legend_position` (left out, fastplotR's default).
#' @inheritParams plot_output_params
#' @param verbose be verbose
#' @returns a ggplot object, or a fastplotR `sp_canvas`
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#' s <- plotSpec(coord = "fixed") +
#'     specLayer("point", x = "x_index", y = "y_index", color = "leiden_clus")
#'
#' renderSpec(s, g)
#'
#' # resolve once, render many
#' r <- resolveSpec(s, g)
#' renderSpec(r)
#' @export
renderSpec <- function(spec,
    gobject = NULL,
    engine = c("ggplot", "fastplotR"),
    spat_unit = NULL,
    feat_type = NULL,
    view = NULL,
    space = NULL,
    ext = NULL,
    xlim = NULL,
    ylim = NULL,
    engine_param = list(),
    show_plot = NULL,
    return_plot = NULL,
    save_plot = NULL,
    save_param = list(),
    default_save_name = "renderSpec",
    verbose = NULL) {
    engine <- match.arg(engine, .spec_engines)
    checkmate::assert_list(engine_param, names = "unique")
    r <- .spec_resolved(spec, gobject, check = function(s) {
        # before resolving, so an unsupported mark costs no fetch
        .spec_check_engine(s, engine)
    }, spat_unit = spat_unit, feat_type = feat_type, view = view,
        space = space, ext = ext, xlim = xlim, ylim = ylim,
        verbose = verbose, site = "renderSpec")

    switch(engine,
        ggplot = {
            p <- .spec_build_ggplot(r,
                points = engine_param$points %null% "auto",
                threshold = engine_param$raster_threshold %null%
                    getOption("giotto.plot_raster_threshold", 1e5),
                verbose = verbose
            )
            if (is.null(gobject)) {
                # no instructions to read: show only when asked
                if (isTRUE(show_plot)) print(p)
                return(invisible(p))
            }
            plot_output_handler(
                gobject = gobject, plot_object = p,
                save_plot = save_plot, return_plot = return_plot,
                show_plot = show_plot, default_save_name = default_save_name,
                save_param = save_param
            )
        },
        fastplotR = {
            package_check("fastplotR", repository = "github",
                github_repo = "drieslab/fastplotR")
            cv <- .spec_build_fastplotr(r, engine_param)
            if (!is.null(engine_param$file)) {
                fastplotR::sp_save(cv, engine_param$file)
            }
            if (isTRUE(show_plot)) fastplotR::sp_draw(cv)
            cv
        }
    )
}

# A resolvedSpec from what a caller was given: one passed in as is (the
# resolve settings were applied already), or a plotSpec resolved against
# `gobject` after `check` has looked at it.
.spec_resolved <- function(spec, gobject, check, spat_unit, feat_type, view,
    space, ext = NULL, xlim = NULL, ylim = NULL, verbose, site) {
    if (inherits(spec, "resolvedSpec")) {
        given <- list(gobject, spat_unit, feat_type, view, space, ext, xlim,
            ylim)
        if (!all(vapply(given, is.null, logical(1L)))) {
            stop(sprintf(paste(
                "[%s] `spec` is already resolved; `gobject`, `spat_unit`,",
                "`feat_type`, `view`, `space` and the window (`ext`, `xlim`,",
                "`ylim`) were applied by resolveSpec()."
            ), site), call. = FALSE)
        }
        check(spec$spec)
        return(spec)
    }
    checkmate::assert_class(spec, "plotSpec")
    check(spec)
    if (is.null(gobject)) {
        stop(sprintf("[%s] a giotto object is needed to resolve the spec.",
            site), call. = FALSE)
    }
    resolveSpec(spec, gobject,
        spat_unit = spat_unit, feat_type = feat_type,
        view = view, space = space, ext = ext, xlim = xlim, ylim = ylim,
        verbose = verbose
    )
}


# shared helpers ####

# marks each engine can draw
.spec_engine_marks <- function(engine) {
    switch(engine,
        fastplotR = c("point", "text"),
        .spec_marks
    )
}

.spec_check_engine <- function(spec, engine) {
    marks <- unique(vapply(spec$layers, `[[`, character(1L), "mark"))
    bad <- setdiff(marks, .spec_engine_marks(engine))
    if (length(bad)) {
        stop(sprintf(paste(
            "[renderSpec] engine \"%s\" cannot draw mark(s): %s.",
            "Use engine = \"ggplot\", or another mark."
        ), engine, paste(bad, collapse = ", ")), call. = FALSE)
    }
    invisible(TRUE)
}

# A layer's filter as a dplyr filter, so it runs where the table is: all
# predicates hold, and `negate` keeps the rows they drop. A predicate on a
# missing value is false, so a background draws those rows.
.spec_filter_tbl <- function(x, f) {
    if (is.null(f)) return(x)
    keep <- Reduce(function(a, b) rlang::expr(!!a & !!b),
        lapply(f$preds, .spec_pred_expr))
    keep <- rlang::expr(coalesce(!!keep, FALSE))
    if (isTRUE(f$negate)) keep <- rlang::expr(!(!!keep))
    dplyr::filter(x, !!keep)
}

.spec_pred_expr <- function(f) {
    x <- rlang::sym(f$column)
    v <- f$value
    switch(f$op,
        equal = rlang::expr(!!x == !!v),
        oneOf = rlang::expr(!!x %in% !!v),
        range = rlang::expr(!!x >= !!v[[1L]] & !!x <= !!v[[2L]]),
        lt = rlang::expr(!!x < !!v),
        lte = rlang::expr(!!x <= !!v),
        gt = rlang::expr(!!x > !!v),
        gte = rlang::expr(!!x >= !!v)
    )
}

# The columns a layer draws from, read for that layer's rows.
.spec_drawn <- function(r, l) {
    cols <- unique(c("cell_ID", vapply(Filter(function(e) e$kind == "field",
        l$encoding), `[[`, character(1L), "column"), r$facet$column))
    x <- dplyr::select(.spec_filter_tbl(r$data[[l$data]], l$filter),
        dplyr::all_of(cols))
    data.table::as.data.table(dplyr::collect(x))
}

# How many rows a layer draws, counted where the table is.
.spec_count <- function(r, l) {
    dplyr::pull(dplyr::count(.spec_filter_tbl(r$data[[l$data]], l$filter)),
        "n")
}


# ggplot ####

.spec_gg_aes <- c(
    x = "x", y = "y", color = "colour", fill = "fill", stroke = "colour",
    strokeWidth = "stroke", size = "size", opacity = "alpha",
    shape = "shape", text = "label"
)

.spec_gg_transform <- c(
    linear = "identity", log = "log10", sqrt = "sqrt", symlog = "pseudo_log"
)

# Points are always filled shapes (21-25), so `color` fills them and
# `stroke` is the border. A borderless filled shape draws smaller than
# R's plain dot, which dense spatial plots need.
.spec_gg_aes_for <- function(ch, mark, raster = FALSE) {
    # rasterized points are plain dots: `color` is their colour
    if (mark %in% .spec_filled_marks && ch == "color" && !raster) {
        return("fill")
    }
    if (mark == "polygon" && ch == "strokeWidth") return("linewidth")
    .spec_gg_aes[[ch]]
}

# A layer's WKB outlines as vertices, each carrying its polygon's columns.
# `group` is a part, `subgroup` a ring, so holes are drawn as holes.
.spec_gg_vertices <- function(dt, geom_col) {
    package_check("wk", repository = "CRAN")
    co <- wk::wk_coords(wk::wkb(lapply(dt[[geom_col]], as.raw)))
    attrs <- dt[co$feature_id, setdiff(colnames(dt), geom_col), with = FALSE]
    attrs[, `:=`(.gx = co$x, .gy = co$y, .part = co$part_id,
        .ring = co$ring_id)]
    attrs
}

.spec_build_ggplot <- function(r, points = "auto", threshold = 1e5,
    verbose = NULL) {
    points <- match.arg(points, c("auto", "vector", "raster"))
    p <- ggplot2::ggplot() + ggplot2::theme_classic()
    # spec channel -> the ggplot aesthetics its scale must cover
    scale_aes <- list()

    # One switch for the whole plot, on the points it draws, as fastplotR's
    # backend = "auto" decides on what the view shows. Counted before any
    # row is read.
    n_points <- sum(vapply(r$layers, function(l) {
        if (l$mark == "point") .spec_count(r, l) else 0
    }, numeric(1L)))
    raster <- points == "raster" || (points == "auto" && n_points >= threshold)
    if (raster && points == "auto") {
        vmsg(.v = verbose, sprintf(paste(
            "[renderSpec] %s drawn points >= raster_threshold %s:",
            "rasterizing points. Use engine_param = list(points = \"vector\")",
            "to keep them as shapes."
        ), format(n_points, big.mark = ","), format(threshold, big.mark = ",")))
    }
    if (raster) {
        package_check("scattermore", repository = "CRAN")
        pixels <- .spec_gg_raster_pixels(r)
    }

    for (i in seq_along(r$layers)) {
        l <- r$layers[[i]]
        dt <- .spec_drawn(r, l)
        ras <- raster && l$mark == "point"

        mapping <- list()
        params <- list()
        if (l$mark == "point") {
            params <- if (ras) {
                list(pixels = pixels, pointsize = 1.5)
            } else {
                list(shape = 21L, stroke = 0, colour = "black")
            }
        }
        if (l$mark == "polygon") {
            params <- list(colour = "black", linewidth = 0)
            dt <- .spec_gg_vertices(dt, l$encoding$geom$column)
            mapping <- list(x = quote(.data$.gx), y = quote(.data$.gy),
                group = quote(.data$.part), subgroup = quote(.data$.ring))
        }
        for (ch in names(l$encoding)) {
            e <- l$encoding[[ch]]
            if (ras && !.spec_gg_raster_ok(ch, e)) {
                stop(sprintf(paste(
                    "[renderSpec] rasterized points cannot draw `%s` as",
                    "given. Use engine_param = list(points = \"vector\")."
                ), ch), call. = FALSE)
            }
            if (ras && ch %in% c("stroke", "strokeWidth", "shape")) next
            if (ch == "geom") next
            # a background's point size and shape mean nothing to an outline
            if (l$mark == "polygon" && ch %in% c("size", "shape")) next
            aes_name <- .spec_gg_aes_for(ch, l$mark, ras)
            if (e$kind == "value") {
                v <- e$value
                if (ch == "shape") v <- .spec_shapes[[v]]
                if (ras && ch == "size") aes_name <- "pointsize"
                params[[aes_name]] <- v
                next
            }
            if (e$type %in% c("nominal", "ordinal")) {
                levs <- r$scales[[ch]]$domain %null%
                    sort(unique(dt[[e$column]]))
                dt[[e$column]] <- factor(dt[[e$column]], levels = levs)
            }
            mapping[[aes_name]] <- bquote(.data[[.(e$column)]])
            params[[aes_name]] <- NULL
            scale_aes[[ch]] <- union(scale_aes[[ch]], aes_name)
        }
        if (!is.null(r$facet)) {
            fc <- r$facet$column
            dt[[fc]] <- factor(dt[[fc]])
        }
        # a border of width 0 is no border, as for points
        if (l$mark == "polygon" && is.null(mapping$colour) &&
            identical(params$linewidth, 0)) {
            params$colour <- NA
        }

        geom <- switch(l$mark,
            point = if (ras) {
                scattermore::geom_scattermore
            } else {
                ggplot2::geom_point
            },
            text = ggplot2::geom_text,
            bar = if (is.null(l$encoding$y)) {
                ggplot2::geom_bar
            } else {
                ggplot2::geom_col
            },
            boxplot = ggplot2::geom_boxplot,
            violin = ggplot2::geom_violin,
            line = ggplot2::geom_line,
            polygon = ggplot2::geom_polygon
        )
        p <- p + do.call(geom, c(
            list(data = dt, mapping = do.call(ggplot2::aes, mapping)),
            params
        ))
    }

    # e.g. `color` on text and `stroke` on points both land on ggplot's
    # colour aesthetic, which holds one scale
    owners <- unlist(lapply(names(scale_aes), function(ch) {
        stats::setNames(rep(ch, length(scale_aes[[ch]])), scale_aes[[ch]])
    }))
    clash <- unique(names(owners)[duplicated(names(owners))])
    if (length(clash)) {
        stop(sprintf(paste(
            "[renderSpec] ggplot draws %s through one `%s` scale.",
            "Map only one of them, or use a constant."
        ), paste0("`", unique(owners[names(owners) %in% clash]), "`",
            collapse = " and "), clash[[1L]]), call. = FALSE)
    }

    labs <- list()
    for (ch in names(scale_aes)) {
        p <- p + .spec_gg_scale(ch, r$scales[[ch]], scale_aes[[ch]])
        for (a in scale_aes[[ch]]) labs[[a]] <- r$scales[[ch]]$title
    }
    p <- p + do.call(ggplot2::labs, labs)

    if (!is.null(r$facet)) {
        p <- p + ggplot2::facet_wrap(
            ggplot2::vars(.data[[r$facet$column]]), ncol = r$facet$ncol
        )
    }
    # Limits on the coord, not the scales: scale limits drop every vertex
    # outside them, which redraws a polygon crossing the edge as another
    # shape. The coord clips it.
    lims <- if (is.null(r$window)) list() else {
        list(xlim = r$window[1:2], ylim = r$window[3:4], expand = FALSE)
    }
    if (identical(r$coord, "fixed")) {
        p <- p + do.call(ggplot2::coord_fixed, lims)
    } else if (length(lims)) {
        p <- p + do.call(ggplot2::coord_cartesian, lims)
    }
    if (!is.null(r$title)) p <- p + ggplot2::ggtitle(r$title)
    p
}

# scattermore draws dots of one size; a border, a shape or a mapped size
# has nothing to land on
.spec_gg_raster_ok <- function(ch, e) {
    if (e$kind != "value") return(ch %in% c("x", "y", "color", "opacity"))
    switch(ch,
        strokeWidth = all(e$value == 0),
        shape = identical(e$value, "circle"),
        TRUE
    )
}

# giotto.plot_point_raster pixels, shaped to the data's extent
.spec_gg_raster_pixels <- function(r) {
    px <- getOption("giotto.plot_point_raster", 5e5)
    dims <- vapply(c("x", "y"), function(ch) {
        s <- r$scales[[ch]]
        if (is.null(s) || s$type != "quantitative") return(NA_real_)
        diff(s$domain)
    }, numeric(1L))
    if (anyNA(dims) || any(dims <= 0)) return(rep(ceiling(sqrt(px)), 2L))
    ceiling(dims * sqrt(px / prod(dims)))
}

.spec_gg_scale <- function(ch, s, aesthetics) {
    if (s$type == "identity") {
        return(ggplot2::scale_colour_identity(aesthetics = aesthetics))
    }
    tr <- .spec_gg_transform[[s$transform]]
    if (ch %in% .spec_color_channels) {
        if (s$type == "quantitative") {
            # a value past the domain takes the end colour, not the NA grey:
            # a given domain (or a window's) is a colour range, not a filter
            return(ggplot2::scale_colour_gradientn(
                colours = s$colors, limits = s$domain, transform = tr,
                values = .spec_gg_mid_values(s), aesthetics = aesthetics,
                oob = scales::squish
            ))
        }
        return(ggplot2::scale_colour_manual(
            values = s$colors, limits = names(s$colors),
            aesthetics = aesthetics
        ))
    }
    if (ch == "shape") {
        return(ggplot2::scale_shape_manual(
            values = stats::setNames(.spec_shapes[s$shapes], names(s$shapes)),
            limits = names(s$shapes)
        ))
    }
    if (s$type != "quantitative" || identical(tr, "identity")) {
        return(NULL)
    }
    fun <- switch(ch,
        x = ggplot2::scale_x_continuous,
        y = ggplot2::scale_y_continuous,
        size = ggplot2::scale_size_continuous,
        opacity = ggplot2::scale_alpha_continuous,
        return(NULL)
    )
    fun(transform = tr)
}

# Gradient stop positions placing the middle colour at the midpoint, the same
# placement as Vega-Lite's `domainMid`.
.spec_gg_mid_values <- function(s) {
    if (is.null(s$midpoint)) return(NULL)
    n <- length(s$colors)
    m <- (s$midpoint - s$domain[[1L]]) / diff(s$domain)
    half <- ceiling(n / 2)
    c(seq(0, m, length.out = half), seq(m, 1, length.out = n - half + 1L)[-1L])
}


# Vega-Lite ####

.spec_vl_schema <- "https://vega.github.io/schema/vega-lite/v5.json"

.spec_vl_marks <- c(
    point = "point", text = "text", bar = "bar", boxplot = "boxplot",
    line = "line", violin = "area", polygon = "geoshape"
)

.spec_vl_channels <- c(
    x = "x", y = "y", color = "color", fill = "fill", stroke = "stroke",
    strokeWidth = "strokeWidth", size = "size", opacity = "opacity",
    shape = "shape", text = "text"
)

# Vega-Lite reads `.` and `[]` in a field name as nested access ("Dim.1")
.spec_vl_field <- function(x) gsub("([.\\[\\]])", "\\\\\\1", x, perl = TRUE)

# ggplot units -> Vega-Lite pixels at 96 dpi: point size (mm) to symbol
# area (px^2), stroke to line width (px)
.spec_vl_size <- function(s) round(pi / 4 * (s * ggplot2::.pt * 96 / 72)^2, 1)
.spec_vl_stroke <- function(s) round(s * ggplot2::.stroke / 2, 2)

.spec_build_vegalite <- function(r, data = c("inline", "url", "none"),
    dir = NULL, width = 400) {
    data <- match.arg(data)

    datasets <- NULL
    if (data != "none") {
        r$data <- lapply(r$data, function(d) {
            d <- dplyr::select(d, -dplyr::any_of(.spec_window_cols))
            as.data.frame(dplyr::collect(d))
        })
    }
    if (data == "inline") {
        datasets <- r$data
        data_ref <- function(dn) list(name = dn)
    } else if (data == "none") {
        data_ref <- function(dn) list(name = dn)
    } else {
        package_check("jsonlite", repository = "CRAN")
        dir.create(dir, showWarnings = FALSE, recursive = TRUE)
        for (dn in names(r$data)) {
            jsonlite::write_json(r$data[[dn]],
                file.path(dir, paste0(dn, ".json")),
                dataframe = "rows", digits = NA, na = "null"
            )
        }
        data_ref <- function(dn) list(url = paste0(dn, ".json"))
    }

    size <- list(width = width)
    if (identical(r$coord, "fixed") && !is.null(r$scales$x) &&
        !is.null(r$scales$y) && r$scales$x$type == "quantitative" &&
        r$scales$y$type == "quantitative") {
        # Vega-Lite has no fixed-ratio coord: size the plot to the domains
        size$height <- round(
            width * diff(r$scales$y$domain) / diff(r$scales$x$domain)
        )
    }

    out <- list(`$schema` = .spec_vl_schema)
    if (!is.null(r$title)) out$title <- r$title
    if (!is.null(datasets)) out$datasets <- datasets
    if (any(vapply(r$layers, `[[`, character(1L), "mark") == "polygon")) {
        # Vega-Lite's geoshape reads GeoJSON; the geometry here is WKB
        # (base64 in JSON), which only a reader of this extension draws
        out$usermeta <- list(giotto = list(geometry = "wkb"))
    }

    l1 <- r$layers[[1L]]
    if (l1$mark == "violin") {
        # one view, faceted by group (.spec_check_vegalite())
        v <- .spec_vl_violin(l1, r)
        v$data <- data_ref(l1$data)
        return(structure(c(out, v), class = c("vegaliteSpec", "list")))
    }
    vl_layers <- lapply(r$layers, function(l) .spec_vl_layer(l, r))
    if (is.null(r$facet)) {
        for (i in seq_along(vl_layers)) {
            vl_layers[[i]]$data <- data_ref(r$layers[[i]]$data)
        }
        out <- c(out, size, list(layer = vl_layers))
    } else {
        out$data <- data_ref(r$facet$dataset)
        out$facet <- list(
            field = .spec_vl_field(r$facet$column), type = "nominal",
            title = r$facet$title
        )
        if (!is.null(r$facet$ncol)) out$columns <- r$facet$ncol
        out$spec <- c(size, list(layer = vl_layers))
    }
    structure(out, class = c("vegaliteSpec", "list"))
}

.spec_vl_layer <- function(l, r) {
    # unsupported marks were refused by .spec_check_engine()
    mark <- list(type = .spec_vl_marks[[l$mark]])
    if (l$mark == "point") mark$filled <- TRUE
    # the window's edge cuts what crosses it
    if (!is.null(r$window)) mark$clip <- TRUE

    enc <- list()
    for (ch in names(l$encoding)) {
        e <- l$encoding[[ch]]
        if (ch == "geom") {
            enc$shape <- list(field = .spec_vl_field(e$column),
                type = "geojson")
            next
        }
        if (l$mark == "polygon" && ch %in% c("size", "shape")) next
        vch <- .spec_vl_channels[[ch]]
        if (e$kind == "value") {
            v <- e$value
            if (ch == "size" && l$mark == "point") v <- .spec_vl_size(v)
            if (ch == "strokeWidth") v <- .spec_vl_stroke(v)
            enc[[vch]] <- list(value = v)
            next
        }
        if (e$type == "identity") {
            # `scale: null` draws the field's values as colours
            enc[[vch]] <- list(field = .spec_vl_field(e$column),
                type = "nominal", scale = NULL)
            next
        }
        enc[[vch]] <- c(
            list(field = .spec_vl_field(e$column), type = e$type,
                title = e$title),
            .spec_vl_scale(ch, r$scales[[ch]], window = !is.null(r$window))
        )
    }
    if (l$mark == "bar" && is.null(enc$y)) {
        enc$y <- list(aggregate = "count", type = "quantitative")
    }
    if (l$mark %in% .spec_filled_marks) {
        # same defaults as the ggplot side: black border of width 0
        enc$stroke <- enc$stroke %null% list(value = "black")
        enc$strokeWidth <- enc$strokeWidth %null% list(value = 0)
    }

    out <- list(mark = mark, encoding = enc)
    if (!is.null(l$filter)) {
        preds <- lapply(l$filter$preds, function(f) {
            pred <- list(field = .spec_vl_field(f$column))
            pred[[f$op]] <- if (f$op %in% c("oneOf", "range")) {
                I(f$value)
            } else {
                f$value
            }
            pred
        })
        pred <- if (length(preds) == 1L) preds[[1L]] else list(and = preds)
        if (isTRUE(l$filter$negate)) pred <- list(not = pred)
        out$transform <- list(list(filter = pred))
    }
    out
}

# Vega-Lite has no violin mark: a density transform per group, drawn as an
# area centred on each group's column (Vega-Lite's own violin example).
.spec_vl_violin <- function(l, r) {
    base <- .spec_vl_layer(l, r)
    enc <- base$encoding
    group <- l$encoding$x$column
    value <- l$encoding$y$column
    fill <- enc$color %null% enc$fill
    groupby <- unique(c(group, if (!is.null(fill$field)) l$encoding[[
        if (!is.null(enc$color)) "color" else "fill"]]$column))
    out <- list(
        width = 80,
        transform = c(base$transform, list(list(
            density = .spec_vl_field(value),
            groupby = I(.spec_vl_field(groupby))
        ))),
        mark = list(type = "area", orient = "horizontal"),
        encoding = list(
            y = list(field = "value", type = "quantitative",
                title = l$encoding$y$title),
            x = list(field = "density", type = "quantitative",
                stack = "center", impute = NULL, title = NULL,
                axis = list(labels = FALSE, values = I(0), grid = FALSE,
                    ticks = TRUE)),
            column = list(field = .spec_vl_field(group), type = "nominal",
                spacing = 0, title = l$encoding$x$title,
                header = list(titleOrient = "bottom",
                    labelOrient = "bottom", labelPadding = 0))
        )
    )
    if (!is.null(fill)) out$encoding$color <- fill
    out
}

.spec_vl_scale <- function(ch, s, window = FALSE) {
    if (is.null(s)) return(list())
    sc <- list()
    if (s$type == "quantitative") {
        if (!identical(s$transform, "linear")) sc$type <- s$transform
        if (ch %in% c("x", "y")) sc$zero <- FALSE
        if (ch %in% c("x", "y") && window) {
            sc$domain <- I(s$domain)
            sc$nice <- FALSE
        }
    }
    if (ch == "shape") {
        sc$domain <- I(s$domain)
        sc$range <- I(unname(s$shapes))
    }
    if (ch %in% .spec_color_channels) {
        if (s$type == "quantitative") {
            sc$domain <- I(s$domain)
            sc$range <- I(unname(s$colors))
            if (!is.null(s$midpoint)) sc$domainMid <- s$midpoint
            sc$clamp <- TRUE
        } else {
            sc$domain <- I(s$domain)
            sc$range <- I(unname(s$colors))
        }
    }
    if (!length(sc)) return(list())
    list(scale = sc)
}


#' @title A plot spec as Vega-Lite
#' @name asVegaLite
#' @description
#' The spec resolved against an object and written out as a Vega-Lite spec:
#' the same data, scales and colours [renderSpec()] draws with. Mainly for
#' export, to view or edit in any Vega-Lite tool.
#'
#' A violin is drawn as a density per group, faceted by group, so a spec
#' holding one is a single layer without its own facet.
#' @param spec a [plotSpec()], or a `resolvedSpec` from [resolveSpec()]
#' @param gobject giotto object. Not needed when `spec` is a `resolvedSpec`.
#' @param spat_unit,feat_type,view,space,ext,xlim,ylim see [resolveSpec()]
#' @param data where the data goes: `"inline"` in the spec, `"files"` as
#' JSON files beside `file` (referenced by relative URL), or `"none"`
#' (datasets are named but not included)
#' @param file optional path to write the spec to, as JSON
#' @param width plot width in pixels
#' @param pretty indent the JSON written to `file`
#' @param verbose be verbose
#' @returns a `vegaliteSpec` list; invisibly when written to `file`
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#' s <- plotSpec(coord = "fixed") +
#'     specLayer("point", x = "x_index", y = "y_index", color = "leiden_clus")
#' vl <- asVegaLite(s, g)
#' vl
#' @export
asVegaLite <- function(spec,
    gobject = NULL,
    spat_unit = NULL,
    feat_type = NULL,
    view = NULL,
    space = NULL,
    ext = NULL,
    xlim = NULL,
    ylim = NULL,
    data = c("inline", "files", "none"),
    file = NULL,
    width = 400,
    pretty = TRUE,
    verbose = NULL) {
    data <- match.arg(data)
    if (data == "files" && is.null(file)) {
        stop("[asVegaLite] data = \"files\" writes the data beside `file`.",
            call. = FALSE)
    }
    r <- .spec_resolved(spec, gobject, check = .spec_check_vegalite,
        spat_unit = spat_unit, feat_type = feat_type, view = view,
        space = space, ext = ext, xlim = xlim, ylim = ylim,
        verbose = verbose, site = "asVegaLite")
    vl <- .spec_build_vegalite(r,
        data = if (data == "files") "url" else data,
        dir = if (!is.null(file)) dirname(file), width = width
    )
    if (is.null(file)) return(vl)
    package_check("jsonlite", repository = "CRAN")
    writeLines(.spec_vl_json(vl, pretty = pretty), file)
    invisible(vl)
}

# A violin is a faceted view of its own in Vega-Lite, so it cannot share the
# plot with other layers or a facet of the spec's.
.spec_check_vegalite <- function(spec) {
    marks <- vapply(spec$layers, `[[`, character(1L), "mark")
    if ("violin" %in% marks &&
        (length(marks) > 1L || !is.null(spec$facet))) {
        stop(paste("[asVegaLite] a violin is drawn faceted by group in",
            "Vega-Lite, so it needs a spec of its own: one layer, no facet."),
            call. = FALSE)
    }
    invisible(TRUE)
}

.spec_vl_json <- function(x, pretty = TRUE) {
    jsonlite::toJSON(unclass(x),
        auto_unbox = TRUE, dataframe = "rows", digits = NA, na = "null",
        null = "null", pretty = pretty
    )
}

#' @export
print.vegaliteSpec <- function(x, ...) {
    # a violin is a single view, with no layer list
    n_layer <- max(1L, length(x$layer %null% x$spec$layer))
    cat("<vegaliteSpec>", n_layer, "layer(s)")
    if (!is.null(x$datasets)) {
        cat(", inline data:", paste(sprintf("%s (%d rows)",
            names(x$datasets), vapply(x$datasets, nrow, integer(1L))),
            collapse = ", "))
    } else {
        cat(", data by reference")
    }
    cat("\n  write with asVegaLite(file =); view at",
        "https://vega.github.io/editor\n")
    invisible(x)
}


# fastplotR ####

# fastplotR draws in world units on a fixed canvas, so a spec goes over as
# explicit points with their colours already mapped from the resolved scales.
# Which renderer draws them (grid or Rust) is fastplotR's call.

# fastplotR's (Rust) shape codes, for the spec shapes it has
.spec_fp_shapes <- c(circle = 0L, square = 1L, `triangle-up` = 2L,
    diamond = 3L)
.spec_fp_mapped <- c("x", "y", "color", "text")
.spec_fp_constant <- c("color", "size", "opacity", "shape", "text",
    "stroke", "strokeWidth")
.spec_fp_trans <- c(linear = "identity", log = "log10", sqrt = "sqrt")

.spec_build_fastplotr <- function(r, param = list()) {
    if (!is.null(r$facet)) {
        stop("[renderSpec] engine \"fastplotR\" does not facet.",
            call. = FALSE)
    }
    if (!is.null(r$title)) {
        stop("[renderSpec] engine \"fastplotR\" draws no plot title.",
            call. = FALSE)
    }
    for (ch in c("x", "y")) {
        s <- r$scales[[ch]]
        if (is.null(s) || s$type != "quantitative" ||
            !identical(s$transform, "linear")) {
            stop(sprintf(paste(
                "[renderSpec] engine \"fastplotR\" draws spatial layers:",
                "`%s` must map a linear quantitative field."
            ), ch), call. = FALSE)
        }
    }
    for (l in r$layers) .spec_fp_check_layer(l)

    # ggplot's default 5% expansion, so edge points are not cut in half
    pad <- function(d) {
        w <- diff(d)
        if (w == 0) w <- 1
        d + c(-1, 1) * 0.05 * w
    }
    # a window is the canvas as given
    if (is.null(r$window)) {
        xd <- pad(r$scales$x$domain)
        yd <- pad(r$scales$y$domain)
    } else {
        xd <- r$window[1:2]
        yd <- r$window[3:4]
    }
    asp <- diff(yd) / diff(xd)
    width <- param$width
    height <- param$height
    if (is.null(width) && is.null(height)) {
        if (asp <= 1) width <- 1200 else height <- 1200
    }
    width <- width %null% (height / asp)
    height <- height %null% (width * asp)
    dpi <- param$dpi %null% 300

    cv_args <- list(
        bbox = list(xmin = xd[[1L]], xmax = xd[[2L]],
            ymin = yd[[1L]], ymax = yd[[2L]]),
        width = round(width), height = round(height), dpi = dpi
    )
    # left out, fastplotR's sp.backend option or "auto" decides
    cv_args$backend <- param$backend
    cv <- do.call(fastplotR::sp_canvas, cv_args)

    for (l in r$layers) {
        dt <- .spec_drawn(r, l)
        if (!nrow(dt)) next
        enc <- l$encoding
        x <- dt[[enc$x$column]]
        y <- dt[[enc$y$column]]
        col <- .spec_fp_colors(enc$color, r$scales$color, dt)
        alpha <- enc$opacity$value %null% 1
        # spec sizes are ggplot's (mm); fastplotR's are output pixels
        size_pt <- (enc$size$value %null% 1.5) * ggplot2::.pt
        if (l$mark == "point") {
            cv <- cv + fastplotR::sp_points(x, y,
                col = col, alpha = alpha,
                size = max(1L, round(size_pt / 2 * dpi / 72)),
                pch = .spec_fp_shapes[[enc$shape$value %null% "circle"]]
            )
        } else {
            label <- if (enc$text$kind == "value") {
                enc$text$value
            } else {
                dt[[enc$text$column]]
            }
            cv <- cv + fastplotR::sp_text(x, y,
                label = rep_len(as.character(label), length(x)),
                col = col,
                size = if (!is.null(enc$size)) size_pt * dpi / 72
            )
        }
    }

    s <- r$scales$color
    if (!is.null(s) && s$type != "identity") {
        # left out, fastplotR's default placement
        guide_args <- list(title = s$title)
        guide_args$position <- param$legend_position
        cv <- cv + if (s$type == "quantitative") {
            do.call(fastplotR::sp_colorbar, c(list(
                scale = fastplotR::sp_scale_continuous(
                    palette = s$colors, limits = s$domain,
                    midpoint = s$midpoint, trans = .spec_fp_trans[[s$transform]]
                )
            ), guide_args))
        } else {
            do.call(fastplotR::sp_legend, c(list(
                items = as.character(s$domain), palette = s$colors
            ), guide_args))
        }
    }
    cv
}

.spec_fp_check_layer <- function(l) {
    for (ch in names(l$encoding)) {
        e <- l$encoding[[ch]]
        const <- e$kind == "value"
        if (!(ch %in% if (const) .spec_fp_constant else .spec_fp_mapped)) {
            stop(sprintf(
                "[renderSpec] engine \"fastplotR\" cannot draw a %s `%s`.",
                if (const) "constant" else "mapped", ch
            ), call. = FALSE)
        }
    }
    sw <- l$encoding$strokeWidth$value
    if (!is.null(sw) && any(sw != 0)) {
        stop("[renderSpec] engine \"fastplotR\" draws no point borders;",
            " leave `strokeWidth` at 0.", call. = FALSE)
    }
    shape <- l$encoding$shape$value
    if (!is.null(shape) && !shape %in% names(.spec_fp_shapes)) {
        stop(sprintf(
            "[renderSpec] engine \"fastplotR\" draws the shapes: %s.",
            paste(names(.spec_fp_shapes), collapse = ", ")
        ), call. = FALSE)
    }
    s <- l$encoding$color
    if (!is.null(s) && s$kind == "field" &&
        identical(s$scale$transform, "symlog")) {
        stop("[renderSpec] engine \"fastplotR\" has no symlog colour scale.",
            call. = FALSE)
    }
    invisible(TRUE)
}

# One colour per row, mapped as the ggplot engine maps them; NA as ggplot's
# na.value.
.spec_fp_colors <- function(e, s, dt) {
    if (is.null(e)) return("black")
    if (e$kind == "value") return(e$value)
    v <- dt[[e$column]]
    if (e$type == "identity") return(as.character(v))
    cols <- if (e$type == "quantitative") {
        .spec_fp_ramp(v, s)
    } else {
        unname(s$colors[as.character(v)])
    }
    cols[is.na(cols)] <- "grey50"
    cols
}

.spec_fp_ramp <- function(v, s) {
    tf <- switch(s$transform,
        linear = identity, log = log10, sqrt = sqrt,
        symlog = function(x) asinh(x / 2)
    )
    u <- scales::rescale(tf(v), from = tf(s$domain))
    u <- pmin(pmax(u, 0), 1)
    scales::gradient_n_pal(s$colors, values = .spec_gg_mid_values(s))(u)
}
