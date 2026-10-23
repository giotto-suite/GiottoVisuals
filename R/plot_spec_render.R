# Plot spec: engines ####

# Engines translate a resolvedSpec; they make no data or colour decisions of
# their own (see plot_spec_resolve.R).

.spec_engines <- c("ggplot", "vegalite", "data.table", "arrowstream", "parquet")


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
#' * `"data.table"`, `"arrowstream"`, `"parquet"`: the prepared tables
#'   only, one per spatial unit and feature type, for engines outside R.
#'   Columns are `cell_ID` plus one per field.
#' @param x a giotto object, or a `resolvedSpec` from [resolveSpec()]
#' @param spec a [plotSpec()]. Not needed when `x` is a `resolvedSpec`.
#' @param engine where the plot goes. See Description.
#' @param view,space optional view and space names. See [resolveSpec()].
#' @param engine_param named list of engine options:
#' * `vegalite`: `data` (`"inline"` (default) or `"url"`), `dir` (where
#'   `"url"` data files are written), `file` (write the spec as JSON),
#'   `width` (default 400).
#' * `parquet`: `dir` (required).
#' @inheritParams plot_output_params
#' @param verbose be verbose
#' @returns depends on `engine`: a ggplot object, a `vegaliteSpec` list, a
#' named list of data.tables or nanoarrow streams, or the written parquet
#' paths.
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
    engine = c("ggplot", "vegalite", "data.table", "arrowstream", "parquet"),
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
        if (!is.null(spec) || !is.null(view) || !is.null(space)) {
            stop(paste(
                "[renderSpec] `x` is already resolved; `spec`, `view` and",
                "`space` were applied by resolveSpec()."
            ), call. = FALSE)
        }
        r <- x
    } else {
        if (is.null(spec)) {
            stop("[renderSpec] `spec` is required with a giotto object.",
                call. = FALSE)
        }
        gobject <- x
        r <- resolveSpec(gobject, spec, view = view, space = space,
            verbose = verbose)
    }

    switch(engine,
        ggplot = {
            p <- .spec_build_ggplot(r)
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

.spec_filter_rows <- function(dt, f) {
    if (is.null(f)) return(rep(TRUE, nrow(dt)))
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
    x = "x", y = "y", color = "colour", fill = "fill", size = "size",
    opacity = "alpha", shape = "shape", text = "label"
)

.spec_gg_transform <- c(
    linear = "identity", log = "log10", sqrt = "sqrt", symlog = "pseudo_log"
)

.spec_build_ggplot <- function(r) {
    p <- ggplot2::ggplot() + ggplot2::theme_classic()

    for (l in r$layers) {
        dt <- r$data[[l$data]]
        dt <- dt[.spec_filter_rows(dt, l$filter)]

        mapping <- list()
        params <- list()
        for (ch in names(l$encoding)) {
            e <- l$encoding[[ch]]
            aes_name <- .spec_gg_aes[[ch]]
            if (e$kind == "value") {
                params[[aes_name]] <- e$value
                next
            }
            if (e$type != "quantitative") {
                levs <- r$scales[[ch]]$domain %null% sort(unique(dt[[e$column]]))
                dt[[e$column]] <- factor(dt[[e$column]], levels = levs)
            }
            mapping[[aes_name]] <- bquote(.data[[.(e$column)]])
        }
        if (!is.null(r$facet)) {
            fc <- r$facet$column
            dt[[fc]] <- factor(dt[[fc]])
        }

        geom <- switch(l$mark,
            point = ggplot2::geom_point,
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

    for (ch in names(r$scales)) {
        p <- p + .spec_gg_scale(ch, r$scales[[ch]])
    }
    labs <- lapply(r$scales, `[[`, "title")
    names(labs) <- .spec_gg_aes[names(labs)]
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

.spec_gg_scale <- function(ch, s) {
    tr <- .spec_gg_transform[[s$transform]]
    aes_name <- .spec_gg_aes[[ch]]
    if (ch %in% c("color", "fill")) {
        if (s$type == "quantitative") {
            fun <- if (ch == "color") {
                ggplot2::scale_colour_gradientn
            } else {
                ggplot2::scale_fill_gradientn
            }
            return(fun(
                colours = s$colors, limits = s$domain, transform = tr,
                values = .spec_gg_mid_values(s)
            ))
        }
        fun <- if (ch == "color") {
            ggplot2::scale_colour_manual
        } else {
            ggplot2::scale_fill_manual
        }
        return(fun(values = s$colors, limits = names(s$colors)))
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
    point = "circle", text = "text", bar = "bar", boxplot = "boxplot",
    line = "line"
)

.spec_vl_channels <- c(
    x = "x", y = "y", color = "color", fill = "fill", size = "size",
    opacity = "opacity", shape = "shape", text = "text"
)

# Vega-Lite reads `.` and `[]` in a field name as nested access ("Dim.1")
.spec_vl_field <- function(x) gsub("([.\\[\\]])", "\\\\\\1", x, perl = TRUE)

# ggplot point size (mm, plus geom_point's default 0.5 stroke) -> Vega-Lite
# circle area (px^2), at 96 dpi
.spec_vl_size <- function(s) {
    d_pt <- s * ggplot2::.pt + 0.5 * ggplot2::.stroke / 2
    round(pi / 4 * (d_pt * 96 / 72)^2, 1)
}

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
    vmark <- .spec_vl_marks[l$mark]
    if (is.na(vmark)) {
        stop(sprintf(paste(
            "[renderSpec] mark \"%s\" has no Vega-Lite equivalent.",
            "Use engine = \"ggplot\", or another mark."
        ), l$mark), call. = FALSE)
    }
    mark <- list(type = unname(vmark))

    enc <- list()
    for (ch in names(l$encoding)) {
        e <- l$encoding[[ch]]
        vch <- .spec_vl_channels[[ch]]
        if (e$kind == "value") {
            v <- e$value
            if (ch == "size" && l$mark == "point") v <- .spec_vl_size(v)
            enc[[vch]] <- list(value = v)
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

    out <- list(mark = mark, encoding = enc)
    if (!is.null(l$filter)) {
        f <- l$filter
        pred <- list(field = .spec_vl_field(f$column))
        pred[[f$op]] <- if (f$op %in% c("oneOf", "range")) {
            I(f$value)
        } else {
            f$value
        }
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
    if (ch %in% c("color", "fill")) {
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
