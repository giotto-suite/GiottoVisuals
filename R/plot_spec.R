# Plot spec: constructors ####

# A plot spec is a plain, unresolved description of a plot: layers, each with
# a mark and encoding channels, plus plot-level defaults. It holds no gobject
# and no data, so it can be built once and resolved against any object, view
# or space. See design.Rmd, "Plot spec".

.spec_marks <- c(
    "point", "text", "bar", "boxplot", "violin", "line", "polygon"
)
.spec_channels <- c(
    "x", "y", "color", "fill", "stroke", "strokeWidth", "size", "opacity",
    "shape", "text", "geom"
)
# marks drawn as filled shapes with a border
.spec_filled_marks <- c("point", "polygon")
.spec_color_channels <- c("color", "fill", "stroke")
# point shapes that take a fill and a border (ggplot 21-25)
.spec_shapes <- c(
    circle = 21L, square = 22L, diamond = 23L, `triangle-up` = 24L,
    `triangle-down` = 25L
)
# drawn under a layer's filtered-out rows; spatPlot2D()'s other_* defaults
.spec_background_default <- list(color = "lightgrey", size = 1, opacity = 0.1)
.spec_types <- c("quantitative", "nominal", "ordinal")
.spec_scale_types <- c("linear", "log", "sqrt", "symlog")

# svkey location params a field may carry; they become the svkey at resolve
.spec_key_params <- c(
    "spat_unit", "feat_type", "expression_values", "spat_loc_name",
    "spat_enr_name", "poly_info", "dim_reduction_to_use",
    "dim_reduction_name", "slot"
)


#' @title Plot specs
#' @name plotSpec
#' @description
#' Describe a plot without drawing it. A spec is one or more layers, each
#' a mark plus encoding channels that map to values in the giotto object. It
#' holds no data: [resolveSpec()] fetches and prepares the values, and
#' [renderSpec()] draws them with an engine or hands the prepared data
#' on.
#'
#' Components are combined with `+`:
#'
#' ```
#' plotSpec() +
#'     specLayer("point", x = "x_index", y = "y_index", color = "leiden_clus")
#' ```
#'
#' The vocabulary follows Vega-Lite: marks, encoding channels, field
#' types (`quantitative`, `nominal`, `ordinal`) and scale types.
#'
#' @param ... `plotSpec()`: components to add, as with `+`.
#' `specLayer()`: encoding channels, see **Channels**.
#' @param facet a [specFacet()].
#' @param coord `"cartesian"` or `"fixed"`. `"fixed"` keeps one x unit equal
#' to one y unit, which spatial coordinates need.
#' @param title plot title.
#' @returns a `plotSpec`
#' @section Channels:
#' Channels are `x`, `y`, `color`, `fill`, `stroke`, `strokeWidth`, `size`,
#' `opacity`, `shape`, `text` and `geom` (polygons). As in [ggplot2::aes()],
#' a bare name is data: `x = x_index` looks up `x_index` in the object and never
#' reads a variable of that name. Inject a variable's value with `!!`
#' (`color = !!my_colors`). Other inputs are evaluated, and each channel
#' takes one of:
#' * a bare name, or a single string: a name looked up in the object, as with
#'   [GiottoClass::spatValues()]. For `color`, `fill` and `stroke`, a colour
#'   name or
#'   hex code is used as a constant unless the object has a feature or cell
#'   metadata column of that name, which wins (reported). Use `I()` to force
#'   the colour.
#' * a [specField()] or [GiottoClass::svkey()]: a name with its location
#'   (expression values, dim reduction, ...) spelled out.
#' * a number, or anything wrapped in `I()`: a constant for every row.
#' * a vector named by cell ID: values supplied directly. For the colour
#'   channels, a vector of colours is drawn as given, with no palette. A spec
#'   holding one is no longer serializable. Unnamed vectors are refused:
#'   rows are matched by ID because a view or filter changes their order.
#'
#' Points and polygons are drawn as filled shapes with a border: `color` (or
#' `fill`) is the fill (default `"lightblue"`, as in `spatPlot2D()`),
#' `stroke` the border colour (default black) and
#' `strokeWidth` its width (default 0). A borderless filled shape can be
#' drawn smaller than R's plain dot. `stroke` and `strokeWidth` apply to
#' points and polygons only. A constant `shape` is one of `"circle"`,
#' `"square"`, `"diamond"`, `"triangle-up"`, `"triangle-down"`; a mapped one
#' takes at most those five levels.
#'
#' A polygon's outline is its `geom` channel, which defaults to the polygons
#' named after the layer's spatial unit (`specField("geom")`). Name others
#' with `geom = specField("geom", poly_info = "nucleus")`.
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#'
#' s <- plotSpec(coord = "fixed") +
#'     specLayer("point", x = "x_index", y = "y_index", color = "leiden_clus",
#'         size = 1)
#' s
#'
#' renderSpec(s, g)
#' @export
plotSpec <- function(...,
    facet = NULL,
    coord = c("cartesian", "fixed"),
    title = NULL) {
    if (!is.null(title)) checkmate::assert_string(title)
    coord <- match.arg(coord)

    x <- structure(
        list(
            layers = list(),
            facet = NULL,
            coord = coord,
            title = title
        ),
        class = c("plotSpec", "giottoSpecPart")
    )
    if (!is.null(facet)) x <- x + facet
    for (part in list(...)) x <- x + part
    x
}


#' @describeIn plotSpec One layer: a mark and its encoding channels.
#' @param mark one of `"point"`, `"text"`, `"bar"`, `"boxplot"`,
#' `"violin"`, `"line"` or `"polygon"`.
#' @param filter optional. Selects the rows this layer draws. A field
#' predicate is a list with `field` plus one of `equal`, `oneOf`, `range`,
#' `lt`, `lte`, `gt`, `gte`, following Vega-Lite; `field` takes the same
#' inputs as a channel, except bare names: `list()` evaluates them, so
#' write `field = "leiden_clus"`. Pass a list of predicates to require all of
#' them.
#' @param background optional, point and polygon layers with a `filter`
#' only. Also draw
#' the rows the filter drops, underneath and without a legend. `TRUE` uses
#' light grey, size 1, opacity 0.1 (as [spatPlot2D()]'s `other_*`
#' defaults); a named list of constants (`color`, `size`, `opacity`,
#' `stroke`, `strokeWidth`, `shape`) overrides them.
#' @param name optional layer name.
#' @export
specLayer <- function(mark, ..., filter = NULL, background = NULL,
    name = NULL) {
    mark <- match.arg(mark, .spec_marks)
    if (!is.null(name)) checkmate::assert_string(name)

    enc <- lapply(rlang::enquos(..., .ignore_empty = "all"), .spec_capture)
    if (length(enc) && (is.null(names(enc)) || any(!nzchar(names(enc))))) {
        stop("[specLayer] encoding channels must be named.", call. = FALSE)
    }
    bad <- setdiff(names(enc), .spec_channels)
    if (length(bad)) {
        stop(sprintf(
            "[specLayer] unknown channel(s): %s. Channels are: %s",
            paste(bad, collapse = ", "),
            paste(.spec_channels, collapse = ", ")
        ), call. = FALSE)
    }
    enc <- Filter(Negate(is.null), enc)
    if (!mark %in% .spec_filled_marks &&
        any(c("stroke", "strokeWidth") %in% names(enc))) {
        stop(paste("[specLayer] `stroke` and `strokeWidth` apply to point",
            "and polygon marks."), call. = FALSE)
    }
    if (mark %in% .spec_filled_marks &&
        all(c("color", "fill") %in% names(enc))) {
        stop(sprintf(paste(
            "[specLayer] a %s is filled by `color` or `fill`; give one.",
            "Use `stroke` for the border."
        ), mark), call. = FALSE)
    }
    if (mark != "polygon" && "geom" %in% names(enc)) {
        stop("[specLayer] `geom` applies to polygon marks.", call. = FALSE)
    }
    enc <- Map(.spec_channel, enc, names(enc))
    if (mark == "polygon" && is.null(enc$geom)) {
        # the layer's own polygons, named at resolve
        enc$geom <- list(kind = "field", field = specField("geom"))
    }
    if (!is.null(enc$shape) && enc$shape$kind == "value") {
        enc$shape$value <- .spec_shape_name(enc$shape$value)
    }

    if (!is.null(filter)) filter <- .spec_filter(filter)
    if (!is.null(background)) {
        background <- .spec_background(background, mark, filter)
    }

    structure(
        list(mark = mark, encoding = enc, filter = filter,
            background = background, name = name),
        class = c("specLayer", "giottoSpecPart")
    )
}


#' @describeIn plotSpec A name to look up in the object, with its location.
#' @param feats name of the value to look up, as with
#' [GiottoClass::spatValues()]. One name per field.
#' @param type optional. `"quantitative"`, `"nominal"` or `"ordinal"`.
#' Inferred from the values when not given.
#' @param scale optional. A [specScale()].
#' @param spat_unit,feat_type,expression_values,spat_loc_name,spat_enr_name,poly_info,dim_reduction_to_use,dim_reduction_name,slot
#' where to look, as in [GiottoClass::svkey()].
#' @export
specField <- function(feats,
    type = NULL,
    scale = NULL,
    spat_unit = NULL,
    feat_type = NULL,
    expression_values = NULL,
    spat_loc_name = NULL,
    spat_enr_name = NULL,
    poly_info = NULL,
    dim_reduction_to_use = NULL,
    dim_reduction_name = NULL,
    slot = NULL) {
    checkmate::assert_string(feats)
    if (!is.null(type)) type <- match.arg(type, .spec_types)
    if (!is.null(scale) && !inherits(scale, "specScale")) {
        stop("[specField] `scale` must come from specScale().",
            call. = FALSE)
    }
    key <- list(
        spat_unit = spat_unit, feat_type = feat_type,
        expression_values = expression_values,
        spat_loc_name = spat_loc_name, spat_enr_name = spat_enr_name,
        poly_info = poly_info, dim_reduction_to_use = dim_reduction_to_use,
        dim_reduction_name = dim_reduction_name, slot = slot
    )
    key <- Filter(Negate(is.null), key)
    structure(
        list(feats = feats, key = key, type = type, scale = scale),
        class = "specField"
    )
}


#' @describeIn plotSpec How a field's values map to the channel.
#' @param transform `"linear"` (none), `"log"`, `"sqrt"` or `"symlog"`
#' (pseudo-log, which accepts zero).
#' @param palette for `color` and `fill`. A palette name understood by
#' [getColors()] or a vector of colours. Defaults follow the package
#' palette options.
#' @param domain optional. Limits for a quantitative field, or the levels
#' (and their order) for a nominal one.
#' @param midpoint optional. A midpoint for a diverging colour scale.
#' @export
specScale <- function(transform = "linear",
    palette = NULL,
    domain = NULL,
    midpoint = NULL) {
    transform <- match.arg(transform, .spec_scale_types)
    if (!is.null(palette)) checkmate::assert_character(palette)
    if (!is.null(midpoint)) checkmate::assert_number(midpoint)
    structure(
        list(
            transform = transform, palette = palette, domain = domain,
            midpoint = midpoint
        ),
        class = "specScale"
    )
}


#' @describeIn plotSpec Split the plot into panels by a nominal field.
#' @param by the field to facet by. Takes the same inputs as a channel.
#' @param ncol number of panel columns.
#' @export
specFacet <- function(by, ncol = NULL) {
    if (!is.null(ncol)) checkmate::assert_count(ncol, positive = TRUE)
    by <- .spec_channel(.spec_capture(rlang::enquo(by)), "facet")
    if (by$kind != "field") {
        stop("[specFacet] `by` must name a field.", call. = FALSE)
    }
    structure(list(by = by, ncol = ncol),
        class = c("specFacet", "giottoSpecPart")
    )
}


# composition ####

#' @export
`+.giottoSpecPart` <- function(e1, e2) {
    if (!inherits(e1, "plotSpec")) {
        stop("[plotSpec] the left side of `+` must be a plotSpec().",
            call. = FALSE)
    }
    if (inherits(e2, "specLayer")) {
        e1$layers[[length(e1$layers) + 1L]] <- e2
    } else if (inherits(e2, "specFacet")) {
        if (!is.null(e1$facet)) {
            stop("[plotSpec] the spec already has a facet.", call. = FALSE)
        }
        e1$facet <- e2
    } else if (is.list(e2) && !is.object(e2)) {
        for (part in e2) e1 <- e1 + part
    } else {
        stop(sprintf(
            "[plotSpec] cannot add a `%s`. Add a specLayer() or specFacet().",
            class(e2)[[1L]]
        ), call. = FALSE)
    }
    e1
}


# channel normalization ####

# Bare names are fields, as in aes(): recorded, never evaluated, so a
# variable of the same name cannot leak in. `!!` has already been injected
# by enquos(); everything else is evaluated where it was written.
.spec_capture <- function(q) {
    if (rlang::quo_is_symbol(q)) return(specField(rlang::as_name(q)))
    rlang::eval_tidy(q)
}

# Every channel becomes one of these kinds:
# - field:         a name to look up in the object (serializable)
# - value:         a constant for every row (serializable)
# - vector:        values supplied by the caller, keyed by cell ID
# - name_or_value: a colour (or shape) name. Decided by
#                  resolveSpec(), which has the object: data wins, as in the
#                  existing plot functions.
.spec_channel <- function(x, channel) {
    if (inherits(x, "specField")) {
        return(list(kind = "field", field = x))
    }
    if (inherits(x, "svkey")) {
        return(list(kind = "field", field = .spec_field_from_svkey(x)))
    }
    if (inherits(x, "AsIs")) {
        return(list(kind = "value", value = unclass(x)))
    }
    if (length(x) > 1L) {
        if (is.null(names(x))) {
            stop(sprintf(paste(
                "[specLayer] `%s`: a vector of values must be named by",
                "cell ID."
            ), channel), call. = FALSE)
        }
        return(list(kind = "vector", values = x))
    }
    if (is.character(x)) {
        if ((channel %in% .spec_color_channels && .is_color_code(x)) ||
            (channel == "shape" && x %in% names(.spec_shapes))) {
            return(list(kind = "name_or_value", field = specField(x),
                value = x))
        }
        return(list(kind = "field", field = specField(x)))
    }
    if (is.numeric(x) || is.logical(x)) {
        return(list(kind = "value", value = x))
    }
    stop(sprintf(
        "[specLayer] `%s`: cannot use a `%s` as a channel.",
        channel, class(x)[[1L]]
    ), call. = FALSE)
}

.spec_field_from_svkey <- function(k) {
    if (length(k@feats) != 1L) {
        stop("[specLayer] an svkey channel must name exactly one feat.",
            call. = FALSE)
    }
    if (!is.null(k@reduction) || !is.null(k@nn_type)) {
        stop("[specLayer] an svkey channel cannot carry `reduction` or ",
            "`nn_type`.", call. = FALSE)
    }
    # An svkey stores its slot's item as `name` (GiottoClass >= 0.8.7); a
    # field keeps the per-slot param it was built from.
    args <- list(slot = k@slot, spat_unit = k@spat_unit,
        feat_type = k@feat_type)
    if (!is.null(k@name)) {
        p <- .spec_slot_name_params[[k@slot %null% ""]]
        if (is.null(p)) {
            stop(sprintf(
                "[specLayer] an svkey naming an item needs one of the slots: %s",
                paste(names(.spec_slot_name_params), collapse = ", ")
            ), call. = FALSE)
        }
        args[[p]] <- k@name
    }
    args$dim_reduction_to_use <- k@reduction_method
    # a name param implies its slot
    if (!is.null(k@name) || !is.null(k@reduction_method)) args$slot <- NULL
    do.call(specField, c(list(feats = k@feats), args))
}

.spec_slot_name_params <- c(
    expression = "expression_values",
    spatial_locs = "spat_loc_name",
    spatial_enrichment = "spat_enr_name",
    spatial_info = "poly_info",
    dimension_reduction = "dim_reduction_name"
)

.spec_filter_ops <- c("equal", "oneOf", "range", "lt", "lte", "gt", "gte")

# A filter is a list of predicates, all required (Vega-Lite's `and`).
# `negate` selects the rows they drop, for a background.
.spec_filter <- function(f) {
    checkmate::assert_list(f, min.len = 1L)
    preds <- if (!is.null(names(f)) && "field" %in% names(f)) list(f) else f
    list(preds = lapply(preds, .spec_predicate), negate = FALSE)
}

.spec_predicate <- function(f) {
    if (!is.list(f) || is.null(f$field)) {
        stop(paste(
            "[specLayer] each `filter` predicate is a list with a `field`."
        ), call. = FALSE)
    }
    op <- intersect(names(f), .spec_filter_ops)
    if (length(op) != 1L) {
        stop(sprintf(
            "[specLayer] `filter` needs exactly one of: %s",
            paste(.spec_filter_ops, collapse = ", ")
        ), call. = FALSE)
    }
    by <- .spec_channel(f$field, "filter")
    if (by$kind != "field") {
        stop("[specLayer] `filter$field` must name a field.", call. = FALSE)
    }
    list(field = by, op = op, value = f[[op]])
}

.spec_shape_name <- function(x) {
    if (is.numeric(x) && x %in% .spec_shapes) {
        return(names(.spec_shapes)[match(x, .spec_shapes)])
    }
    if (is.character(x) && x %in% names(.spec_shapes)) return(x)
    stop(sprintf(paste(
        "[specLayer] point `shape` must be one of %s (or 21-25): shapes",
        "that take both a fill and a border."
    ), paste(names(.spec_shapes), collapse = ", ")), call. = FALSE)
}

.spec_background <- function(bg, mark, filter) {
    if (!mark %in% .spec_filled_marks) {
        stop("[specLayer] `background` applies to point and polygon layers.",
            call. = FALSE)
    }
    if (is.null(filter)) {
        stop(paste(
            "[specLayer] `background` draws the rows a `filter` drops;",
            "give the layer a filter."
        ), call. = FALSE)
    }
    if (isTRUE(bg)) bg <- list()
    checkmate::assert_list(bg, names = "unique")
    allowed <- c("color", "size", "opacity", "stroke", "strokeWidth", "shape")
    bad <- setdiff(names(bg), allowed)
    if (length(bad)) {
        stop(sprintf("[specLayer] `background` takes only: %s",
            paste(allowed, collapse = ", ")), call. = FALSE)
    }
    if (!all(vapply(bg, function(v) length(v) == 1L && is.atomic(v),
        logical(1L)))) {
        stop("[specLayer] `background` values are constants.", call. = FALSE)
    }
    if (!is.null(bg$shape)) bg$shape <- .spec_shape_name(bg$shape)
    utils::modifyList(.spec_background_default, bg)
}


# printing ####

.spec_channel_label <- function(ch) {
    switch(ch$kind,
        field = {
            f <- ch$field
            loc <- if (length(f$key)) {
                sprintf(" [%s]", paste(
                    sprintf("%s=%s", names(f$key), unlist(f$key)),
                    collapse = ", "
                ))
            } else {
                ""
            }
            sprintf("\"%s\"%s%s", f$feats, loc,
                if (is.null(f$type)) "" else paste0(" <", f$type, ">"))
        },
        value = paste("constant", format(ch$value)),
        name_or_value = sprintf("\"%s\" (name, else colour)", ch$value),
        vector = sprintf("supplied vector (%d)", length(ch$values))
    )
}

#' @export
print.plotSpec <- function(x, ...) {
    cat("<plotSpec>", length(x$layers), "layer(s)\n")
    if (!identical(x$coord, "cartesian")) {
        cat("  coord:", x$coord, "\n")
    }
    if (!is.null(x$facet)) {
        cat("  facet:", .spec_channel_label(x$facet$by), "\n")
    }
    for (i in seq_along(x$layers)) {
        l <- x$layers[[i]]
        cat(sprintf("  [%d] %s%s\n", i, l$mark,
            if (is.null(l$name)) "" else sprintf(" \"%s\"", l$name)))
        for (ch in names(l$encoding)) {
            cat(sprintf("      %-8s %s\n", ch,
                .spec_channel_label(l$encoding[[ch]])))
        }
        for (p in l$filter$preds) {
            cat(sprintf("      filter   %s %s %s\n",
                .spec_channel_label(p$field), p$op,
                paste(format(p$value), collapse = ", ")))
        }
        if (!is.null(l$background)) {
            cat(sprintf("      background %s\n", paste(
                names(l$background), unlist(l$background), sep = "=",
                collapse = ", ")))
        }
    }
    invisible(x)
}

#' @export
print.specLayer <- function(x, ...) {
    print(plotSpec() + x)
    invisible(x)
}
