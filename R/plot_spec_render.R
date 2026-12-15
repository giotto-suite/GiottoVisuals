# Plot spec: engines ####

# Engines translate a resolvedSpec; they make no data or colour decisions of
# their own (see plot_spec_resolve.R).

.spec_engines <- c(
    "ggplot", "vegalite", "fastplotr", "data.table", "arrowstream", "parquet"
)


#' @title Render a plot spec
#' @name renderSpec
#' @description
#' Draw a [plotSpec()] with an engine, or hand its prepared data and plot
#' description to something else.
#'
#' * `"ggplot"`: a ggplot object, shown, saved and returned like every other
#'   Giotto plot.
#' * `"vegalite"`: a Vega-Lite spec (a list) with the prepared data either
#'   inline or written beside it. Write it with `engine_param$file`.
#' * `"fastplotr"`: a fastplotR plot (`sp_canvas`), drawn when saved with
#'   `fastplotR::sp_save()` or `engine_param$file`. Spatial point and text
#'   layers only. fastplotR picks its own backend (grid or Rust) unless
#'   `engine_param$backend` says otherwise. Experimental; needs fastplotR's
#'   `sp_` API.
#' * `"data.table"`, `"arrowstream"`, `"parquet"`: the prepared tables
#'   only, one per spatial unit and feature type, for engines outside R.
#'   Columns are `cell_ID` plus one per field.
#' @param x a giotto object, or a `resolvedSpec` from [resolveSpec()]
#' @param spec a [plotSpec()]. Not needed when `x` is a `resolvedSpec`.
#' @param engine where the plot goes. See Description.
#' @param spat_unit,feat_type optional default spatial unit and feature type.
#' See [resolveSpec()].
#' @param view,space optional view and space names. See [resolveSpec()].
#' @param engine_param named list of engine options:
#' * `vegalite`: `data` (`"inline"` (default) or `"url"`), `dir` (where
#'   `"url"` data files are written), `file` (write the spec as JSON),
#'   `width` (default 400).
#' * `ggplot`: `points` (`"auto"` (default), `"vector"` or `"raster"`) and
#'   `raster_threshold`. `"auto"` draws point layers with
#'   `scattermore::geom_scattermore()` once the plot draws at least
#'   `raster_threshold` points in total (after filters), default
#'   `getOption("giotto.plot_raster_threshold", 1e5)`. The raster's resolution
#'   is `giotto.plot_point_raster`, as for the other plot functions.
#'   Rasterized points take a constant size and no border or shape.
#' * `fastplotr`: `file` (save to a .png, .pdf or .svg), `width` / `height`
#'   (pixels; the one left out follows the data's aspect, default 1200 on the
#'   longer side), `dpi` (default 300), `backend` (`"auto"`, `"fastplotR"` or
#'   `"rust"`; left out, fastplotR's `sp.backend` option or `"auto"`),
#'   `legend_position` (left out, fastplotR's default).
#' * `parquet`: `dir` (required).
#' @inheritParams plot_output_params
#' @param verbose be verbose
#' @returns depends on `engine`: a ggplot object, a `vegaliteSpec` list, a
#' fastplotR `sp_canvas`, a named list of data.tables or nanoarrow streams,
#' or the written parquet paths.
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#' s <- plotSpec(coord = "fixed") +
#'     specLayer("point", x = "sdimx", y = "sdimy", color = "leiden_clus")
#'
#' renderSpec(g, s)
#'
#' # same data, same colours, as Vega-Lite
#' vl <- renderSpec(g, s, engine = "vegalite")
#'
#' # resolve once, render many
#' r <- resolveSpec(g, s)
#' renderSpec(r, engine = "data.table")
#' @export
renderSpec <- function(x,
    spec = NULL,
    engine = c(
        "ggplot", "vegalite", "fastplotr", "data.table", "arrowstream",
        "parquet"
    ),
    spat_unit = NULL,
    feat_type = NULL,
    view = NULL,
    space = NULL,
    engine_param = list(),
    show_plot = NULL,
    return_plot = NULL,
    save_plot = NULL,
    save_param = list(),
    default_save_name = "renderSpec",
    verbose = NULL) {
    engine <- match.arg(engine, .spec_engines)
    checkmate::assert_list(engine_param, names = "unique")

    gobject <- NULL
    if (inherits(x, "resolvedSpec")) {
        if (!is.null(spec) || !is.null(view) || !is.null(space) ||
            !is.null(spat_unit) || !is.null(feat_type)) {
            stop(paste(
                "[renderSpec] `x` is already resolved; `spec`, `spat_unit`,",
                "`feat_type`, `view` and `space` were applied by",
                "resolveSpec()."
            ), call. = FALSE)
        }
        .spec_check_engine(x$spec, engine)
        r <- x
    } else {
        if (is.null(spec)) {
            stop("[renderSpec] `spec` is required with a giotto object.",
                call. = FALSE)
        }
        # before resolving, so an unsupported mark costs no fetch
        .spec_check_engine(spec, engine)
        gobject <- x
        r <- resolveSpec(gobject, spec,
            spat_unit = spat_unit, feat_type = feat_type,
            view = view, space = space, verbose = verbose
        )
    }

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
        vegalite = {
            vl <- .spec_build_vegalite(r,
                data = engine_param$data %null% "inline",
                dir = engine_param$dir,
                width = engine_param$width %null% 400
            )
            if (!is.null(engine_param$file)) {
                writeVegaLite(vl, engine_param$file)
            }
            vl
        },
        fastplotr = {
            package_check("fastplotR", repository = "github",
                github_repo = "drieslab/fastplotR")
            cv <- .spec_build_fastplotr(r, engine_param)
            if (!is.null(engine_param$file)) {
                fastplotR::sp_save(cv, engine_param$file)
            }
            if (isTRUE(show_plot)) fastplotR::sp_draw(cv)
            cv
        },
        data.table = r$data,
        arrowstream = {
            package_check("nanoarrow", repository = "CRAN")
            lapply(r$data, nanoarrow::as_nanoarrow_array_stream)
        },
        parquet = {
            package_check("arrow", repository = "CRAN")
            dir <- engine_param$dir
            if (is.null(dir)) {
                stop("[renderSpec] engine \"parquet\" needs engine_param$dir.",
                    call. = FALSE)
            }
            dir.create(dir, showWarnings = FALSE, recursive = TRUE)
            paths <- vapply(names(r$data), function(dn) {
                f <- file.path(dir, paste0(dn, ".parquet"))
                arrow::write_parquet(r$data[[dn]], f)
                f
            }, character(1L))
            invisible(paths)
        }
    )
}


# shared helpers ####

# marks each engine can draw; data endings take any spec
.spec_engine_marks <- function(engine) {
    switch(engine,
        vegalite = names(.spec_vl_marks),
        fastplotr = c("point", "text"),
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

# all predicates hold; `negate` keeps the rows they drop
.spec_filter_rows <- function(dt, f) {
    if (is.null(f)) return(rep(TRUE, nrow(dt)))
    keep <- Reduce(`&`, lapply(f$preds, .spec_pred_rows, dt = dt))
    if (isTRUE(f$negate)) !keep else keep
}

.spec_pred_rows <- function(dt, f) {
    x <- dt[[f$column]]
    v <- f$value
    keep <- switch(f$op,
        equal = x == v,
        oneOf = x %in% v,
        range = x >= v[[1L]] & x <= v[[2L]],
        lt = x < v,
        lte = x <= v,
        gt = x > v,
        gte = x >= v
    )
    !is.na(keep) & keep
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
    if (mark == "point" && ch == "color" && !raster) return("fill")
    .spec_gg_aes[[ch]]
}

.spec_build_ggplot <- function(r, points = "auto", threshold = 1e5,
    verbose = NULL) {
    points <- match.arg(points, c("auto", "vector", "raster"))
    p <- ggplot2::ggplot() + ggplot2::theme_classic()
    # spec channel -> the ggplot aesthetics its scale must cover
    scale_aes <- list()

    # One switch for the whole plot, on the points it draws, as fastplotR's
    # backend = "auto" decides on what the view shows.
    drawn <- lapply(r$layers, function(l) {
        dt <- r$data[[l$data]]
        dt[.spec_filter_rows(dt, l$filter)]
    })
    n_points <- sum(vapply(seq_along(drawn), function(i) {
        if (r$layers[[i]]$mark == "point") nrow(drawn[[i]]) else 0L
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
        dt <- drawn[[i]]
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
        for (ch in names(l$encoding)) {
            e <- l$encoding[[ch]]
            if (ras && !.spec_gg_raster_ok(ch, e)) {
                stop(sprintf(paste(
                    "[renderSpec] rasterized points cannot draw `%s` as",
                    "given. Use engine_param = list(points = \"vector\")."
                ), ch), call. = FALSE)
            }
            if (ras && ch %in% c("stroke", "strokeWidth", "shape")) next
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
            line = ggplot2::geom_line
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
    if (identical(r$coord, "fixed")) p <- p + ggplot2::coord_fixed()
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
            return(ggplot2::scale_colour_gradientn(
                colours = s$colors, limits = s$domain, transform = tr,
                values = .spec_gg_mid_values(s), aesthetics = aesthetics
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
    line = "line"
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

.spec_build_vegalite <- function(r, data = c("inline", "url"), dir = NULL,
    width = 400) {
    data <- match.arg(data)

    vl_layers <- lapply(r$layers, function(l) .spec_vl_layer(l, r))

    datasets <- NULL
    if (data == "inline") {
        datasets <- lapply(r$data, function(d) d)
        data_ref <- function(dn) list(name = dn)
    } else {
        if (is.null(dir)) {
            stop("[renderSpec] Vega-Lite url data needs engine_param$dir.",
                call. = FALSE)
        }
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

    enc <- list()
    for (ch in names(l$encoding)) {
        e <- l$encoding[[ch]]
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
            .spec_vl_scale(ch, r$scales[[ch]])
        )
    }
    if (l$mark == "bar" && is.null(enc$y)) {
        enc$y <- list(aggregate = "count", type = "quantitative")
    }
    if (l$mark == "point") {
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

.spec_vl_scale <- function(ch, s) {
    if (is.null(s)) return(list())
    sc <- list()
    if (s$type == "quantitative") {
        if (!identical(s$transform, "linear")) sc$type <- s$transform
        if (ch %in% c("x", "y")) sc$zero <- FALSE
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
        } else {
            sc$domain <- I(s$domain)
            sc$range <- I(unname(s$colors))
        }
    }
    if (!length(sc)) return(list())
    list(scale = sc)
}


#' @title Write a Vega-Lite spec
#' @name writeVegaLite
#' @description Write a spec from `renderSpec(engine = "vegalite")` as JSON.
#' @param x a `vegaliteSpec`
#' @param file path to write
#' @param pretty indent the JSON
#' @returns `file`, invisibly
#' @export
writeVegaLite <- function(x, file, pretty = TRUE) {
    checkmate::assert_class(x, "vegaliteSpec")
    package_check("jsonlite", repository = "CRAN")
    writeLines(.spec_vl_json(x, pretty = pretty), file)
    invisible(file)
}

.spec_vl_json <- function(x, pretty = TRUE) {
    jsonlite::toJSON(unclass(x),
        auto_unbox = TRUE, dataframe = "rows", digits = NA, na = "null",
        null = "null", pretty = pretty
    )
}

#' @export
print.vegaliteSpec <- function(x, ...) {
    n_layer <- length(x$layer %null% x$spec$layer)
    cat("<vegaliteSpec>", n_layer, "layer(s)")
    if (!is.null(x$datasets)) {
        cat(", inline data:", paste(sprintf("%s (%d rows)",
            names(x$datasets), vapply(x$datasets, nrow, integer(1L))),
            collapse = ", "))
    } else {
        cat(", url data")
    }
    cat("\n  write with writeVegaLite(); view at https://vega.github.io/editor\n")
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
        stop("[renderSpec] engine \"fastplotr\" does not facet.",
            call. = FALSE)
    }
    if (!is.null(r$title)) {
        stop("[renderSpec] engine \"fastplotr\" draws no plot title.",
            call. = FALSE)
    }
    for (ch in c("x", "y")) {
        s <- r$scales[[ch]]
        if (is.null(s) || s$type != "quantitative" ||
            !identical(s$transform, "linear")) {
            stop(sprintf(paste(
                "[renderSpec] engine \"fastplotr\" draws spatial layers:",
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
    xd <- pad(r$scales$x$domain)
    yd <- pad(r$scales$y$domain)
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
        dt <- r$data[[l$data]]
        dt <- dt[.spec_filter_rows(dt, l$filter)]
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
                "[renderSpec] engine \"fastplotr\" cannot draw a %s `%s`.",
                if (const) "constant" else "mapped", ch
            ), call. = FALSE)
        }
    }
    sw <- l$encoding$strokeWidth$value
    if (!is.null(sw) && any(sw != 0)) {
        stop("[renderSpec] engine \"fastplotr\" draws no point borders;",
            " leave `strokeWidth` at 0.", call. = FALSE)
    }
    shape <- l$encoding$shape$value
    if (!is.null(shape) && !shape %in% names(.spec_fp_shapes)) {
        stop(sprintf(
            "[renderSpec] engine \"fastplotr\" draws the shapes: %s.",
            paste(names(.spec_fp_shapes), collapse = ", ")
        ), call. = FALSE)
    }
    s <- l$encoding$color
    if (!is.null(s) && s$kind == "field" &&
        identical(s$scale$transform, "symlog")) {
        stop("[renderSpec] engine \"fastplotr\" has no symlog colour scale.",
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
    u[u < 0 | u > 1] <- NA
    scales::gradient_n_pal(s$colors, values = .spec_gg_mid_values(s))(u)
}
