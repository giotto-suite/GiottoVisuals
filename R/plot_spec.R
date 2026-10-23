# Plot spec: constructors ####

# A plot spec is a plain, unresolved description of a plot: layers, each with
# a mark and encoding channels, plus plot-level defaults. It holds no gobject
# and no data, so it can be built once and resolved against any object, view
# or space. See design.Rmd, "Plot spec".

.spec_marks <- c("point", "text", "bar", "boxplot", "violin", "line")
.spec_channels <- c(
    "x", "y", "color", "fill", "size", "opacity", "shape", "text"
)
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
#' plotSpec(spat_unit = "cell") +
#'     specLayer("point", x = "sdimx", y = "sdimy", color = "leiden_clus")
#' ```
#'
#' The vocabulary follows Vega-Lite: marks, encoding channels, field
#' types (`quantitative`, `nominal`, `ordinal`) and scale types.
#'
#' @param ... `plotSpec()`: components to add, as with `+`.
#' `specLayer()`: encoding channels, see **Channels**.
#' @param spat_unit,feat_type default spatial unit and feature type for every
#' field in the spec. Fields and layers may set their own.
#' @param facet a [specFacet()].
#' @param coord `"cartesian"` or `"fixed"`. `"fixed"` keeps one x unit equal
#' to one y unit, which spatial coordinates need.
#' @param title plot title.
#' @returns a `plotSpec`
#' @section Channels:
#' Channels are `x`, `y`, `color`, `fill`, `size`, `opacity`, `shape` and
#' `text`. Each takes one of:
#' * a single string: a name looked up in the object, as with
#'   [GiottoClass::spatValues()]. For `color` and `fill`, a colour name or
#'   hex code is used as a constant instead.
#' * a [specField()] or [GiottoClass::svkey()]: a name with its location
#'   (expression values, dim reduction, ...) spelled out.
#' * a number, or anything wrapped in `I()`: a constant for every row.
#' * a vector named by cell ID: values supplied directly. A spec holding one
#'   is no longer serializable.
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#'
#' s <- plotSpec(coord = "fixed") +
#'     specLayer("point", x = "sdimx", y = "sdimy", color = "leiden_clus",
#'         size = 1)
#' s
#'
#' renderSpec(g, s)
#' @export
plotSpec <- function(...,
    spat_unit = NULL,
    feat_type = NULL,
    facet = NULL,
    coord = c("cartesian", "fixed"),
    title = NULL) {
    if (!is.null(spat_unit)) checkmate::assert_string(spat_unit)
    if (!is.null(feat_type)) checkmate::assert_string(feat_type)
    if (!is.null(title)) checkmate::assert_string(title)
    coord <- match.arg(coord)

    x <- structure(
        list(
            spat_unit = spat_unit,
            feat_type = feat_type,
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
#' `"violin"` or `"line"`.
#' @param filter optional. A field predicate selecting the rows this layer
#' draws, as a list with `field` plus one of `equal`, `oneOf`, `range`,
#' `lt`, `lte`, `gt`, `gte`, following Vega-Lite. `field` takes the same
#' inputs as a channel.
#' @param name optional layer name.
#' @export
specLayer <- function(mark, ..., filter = NULL, name = NULL) {
    mark <- match.arg(mark, .spec_marks)
    if (!is.null(name)) checkmate::assert_string(name)

    enc <- list(...)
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
    enc <- Map(.spec_channel, enc, names(enc))

    if (!is.null(filter)) filter <- .spec_filter(filter)

    structure(
        list(mark = mark, encoding = enc, filter = filter, name = name),
        class = c("specLayer", "giottoSpecPart")
    )
}


#' @describeIn plotSpec A name to look up in the object, with its location.
#' @param feats name of the value to look up, as with
#' [GiottoClass::spatValues()]. One name per field.
#' @param type optional. `"quantitative"`, `"nominal"` or `"ordinal"`.
#' Inferred from the values when not given.
#' @param scale optional. A [specScale()].
#' @param expression_values,spat_loc_name,spat_enr_name,poly_info,dim_reduction_to_use,dim_reduction_name,slot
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
    by <- .spec_channel(by, "facet")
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

# Every channel becomes one of three kinds:
# - field:  a name to look up in the object (serializable)
# - value:  a constant for every row (serializable)
# - vector: values supplied by the caller, keyed by cell ID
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
        if (channel %in% c("color", "fill") && .is_color_code(x)) {
            return(list(kind = "value", value = x))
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
    args <- lapply(.spec_key_params, function(p) methods::slot(k, p))
    names(args) <- .spec_key_params
    do.call(specField, c(list(feats = k@feats), args))
}

.spec_filter_ops <- c("equal", "oneOf", "range", "lt", "lte", "gt", "gte")

.spec_filter <- function(f) {
    checkmate::assert_list(f, names = "unique")
    if (is.null(f$field)) {
        stop("[specLayer] `filter` needs a `field`.", call. = FALSE)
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
        vector = sprintf("supplied vector (%d)", length(ch$values))
    )
}

#' @export
print.plotSpec <- function(x, ...) {
    cat("<plotSpec>", length(x$layers), "layer(s)\n")
    if (!is.null(x$spat_unit) || !is.null(x$feat_type)) {
        cat(sprintf("  scope: [%s][%s]\n",
            x$spat_unit %null% "default", x$feat_type %null% "default"))
    }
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
        if (!is.null(l$filter)) {
            cat(sprintf("      filter   %s %s %s\n",
                .spec_channel_label(l$filter$field), l$filter$op,
                paste(format(l$filter$value), collapse = ", ")))
        }
    }
    invisible(x)
}

#' @export
print.specLayer <- function(x, ...) {
    print(plotSpec() + x)
    invisible(x)
}
