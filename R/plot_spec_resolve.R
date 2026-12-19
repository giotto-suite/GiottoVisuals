# Plot spec: resolve ####

# Everything an engine needs is decided here, once, before an engine is
# chosen: values fetched, field types settled, scale domains and colours
# fixed. Engines only translate, so ggplot and Vega-Lite output agree.
#
# The data is whatever spatValues() returns for the object: a data.table in
# memory, a lazy query (giotto.plot_carrier, duckdb by default) on a backed
# object. Resolving reads only what it decides from -- a zero-row schema,
# distinct values, min and max -- through dplyr verbs that run the same on
# either, so the rows themselves are read by the engine's adapter.

# Numeric cell metadata with at most this many distinct integer values is
# read as categories on channels that group or colour, since cluster labels
# are stored as numbers. Expression and coordinates never are: raw counts
# would match. Reported each time; override with specField(type =).
.spec_max_int_levels <- 20L

# channels whose numeric values may be categories
.spec_group_channels <- c("color", "fill", "stroke", "shape", "facet")


#' @title Resolve a plot spec against a giotto object
#' @name resolveSpec
#' @description
#' Fetch and prepare the values a [plotSpec()] needs: every field is looked
#' up with one [GiottoClass::spatValues()] call per spatial unit and feature
#' type, field types are settled, and scale domains and colours are fixed.
#' The result is independent of the engine that will draw it. Pass it to
#' [renderSpec()].
#' @param spec a [plotSpec()]
#' @param gobject giotto object
#' @param spat_unit,feat_type optional. Default spatial unit and feature type
#' for every field. A field's own location ([specField()],
#' [GiottoClass::svkey()]) wins over these; without either, the object's
#' active ones are used.
#' @param view,space optional names of a view and a space, applied to every
#' lookup. See [GiottoClass::spatValues()].
#' @param ext,xlim,ylim optional plot window for a spatial plot, in the
#' plotted coordinates (after `space`). `ext` is anything [terra::ext()]
#' reads, `xlim` and `ylim` replace its x or y range; an axis left open
#' spans the data. Cells are read when their centroid falls in the window
#' widened by a margin (twice the largest polygon's equal-area radius), so
#' outlines crossing the edge are drawn and clipped there; scale domains
#' and legends cover only cells centred inside it.
#' @param verbose be verbose
#' @returns a `resolvedSpec`: the prepared tables (`data`), the layers with
#' their channels pointing at table columns, and the plot-level scales. On a
#' disk-backed object the tables are lazy queries, as
#' `getOption("giotto.plot_carrier", "duckdb")` names (see
#' [GiottoClass::spatValues()]'s `output`); scales are computed from them
#' without reading their rows.
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#' s <- plotSpec() +
#'     specLayer("point", x = "x_index", y = "y_index", color = "leiden_clus")
#' r <- resolveSpec(s, g)
#' r
#' r$data
#' @export
resolveSpec <- function(spec, gobject, spat_unit = NULL, feat_type = NULL,
    view = NULL, space = NULL, ext = NULL, xlim = NULL, ylim = NULL,
    verbose = NULL) {
    checkmate::assert_class(spec, "plotSpec")
    if (!length(spec$layers)) {
        stop("[resolveSpec] the spec has no layers.", call. = FALSE)
    }

    # scope, most specific first: field > call > active. Unit names belong to
    # an object, so the spec carries none of its own.
    spec <- .spec_expand_background(spec)
    spec <- .spec_default_fill(spec)
    spec <- .spec_settle_names(gobject, spec, spat_unit, feat_type, verbose)

    # 1. index every field use and assign it a dataset + column
    idx <- .spec_index_fields(gobject, spec, spat_unit, feat_type)

    # the window is a crop step on a scratch view, so every fetch below
    # reads only the cells around it
    window <- .spec_window(ext, xlim, ylim)
    # category colours are assigned over every level, as for filters, so a
    # cluster keeps its colour at any window: levels read unwindowed, lazily
    level_data <- NULL
    if (!is.null(window)) {
        level_data <- .spec_level_data(gobject, idx, view, space, verbose)
        win <- .spec_window_view(gobject, window, idx$datasets, view, space)
        gobject <- win$gobject
        view <- win$view
        window <- win$window
        idx$datasets <- lapply(idx$datasets, .spec_window_keys)
    }

    # 2. fetch: one spatValues() call per dataset
    data <- lapply(idx$datasets, function(ds) {
        .spec_fetch(gobject, ds, view = view, space = space,
            verbose = verbose)
    })
    # each table's columns and storage types, from zero rows
    protos <- lapply(data, .spec_proto)

    # 3. supplied vectors become columns of their layer's dataset
    for (v in idx$vectors) {
        data[[v$dataset]] <- .spec_add_vector(data[[v$dataset]], v)
    }

    # 4. channels -> columns + types
    meta_cols <- lapply(idx$datasets, function(ds) {
        .spec_meta_cols(gobject, ds)
    })
    layers <- lapply(seq_along(spec$layers), function(i) {
        .spec_resolve_layer(spec$layers[[i]], i, idx, data, protos,
            meta_cols, verbose)
    })
    facet <- NULL
    if (!is.null(spec$facet)) {
        u <- idx$uses[[.spec_use_id("facet", 0L)]]
        col <- u$column
        facet <- list(
            column = col, dataset = u$dataset, title = u$title,
            ncol = spec$facet$ncol
        )
    }

    # 5. plot-level scales, shared by every layer that maps the channel
    scales <- .spec_resolve_scales(layers, data, protos, spec, window,
        level_data)

    structure(
        list(
            data = data,
            layers = layers,
            scales = scales,
            facet = facet,
            coord = spec$coord,
            window = window,
            title = spec$title,
            spec = spec
        ),
        class = "resolvedSpec"
    )
}


# field indexing ####

.spec_use_id <- function(channel, layer) paste(layer, channel, sep = ":")

# Walks the spec and records, for every field use, which dataset (one per
# spat_unit/feat_type scope) and which column will hold it. Identical lookups
# share a column.
# A field naming only a spat_unit gets that unit's default feat_type.
.spec_index_fields <- function(gobject, spec, spat_unit, feat_type) {
    datasets <- list()
    uses <- list()
    vectors <- list()

    scope_of <- function(f = NULL) {
        su <- set_default_spat_unit(gobject,
            spat_unit = f$key$spat_unit %null% spat_unit)
        ft <- set_default_feat_type(gobject,
            spat_unit = su, feat_type = f$key$feat_type %null% feat_type)
        c(su, ft)
    }
    ds_name <- function(sc) paste0("data_", sc[1], "_", sc[2])

    add_field <- function(f, use_id, channel) {
        sc <- scope_of(f)
        dn <- ds_name(sc)
        if (is.null(datasets[[dn]])) {
            datasets[[dn]] <<- list(
                spat_unit = sc[1], feat_type = sc[2], keys = list(),
                sigs = character()
            )
        }
        key <- f$key
        key$spat_unit <- sc[1]
        key$feat_type <- sc[2]
        # a polygon layer's outlines default to its unit's polygons
        if (identical(f$feats, "geom") && is.null(key$poly_info)) {
            key$poly_info <- sc[1]
        }
        key <- key[order(names(key))]
        sig <- paste(f$feats, paste(names(key), unlist(key), collapse = ";"))
        ds <- datasets[[dn]]
        hit <- match(sig, ds$sigs)
        if (is.na(hit)) {
            col <- f$feats
            taken <- names(ds$keys)
            if (col %in% c(taken, "cell_ID")) {
                col <- make.unique(c(taken, "cell_ID", col), sep = "_")
                col <- col[length(col)]
            }
            ds$keys[[col]] <- c(list(feats = f$feats), key)
            ds$sigs <- c(ds$sigs, sig)
            datasets[[dn]] <<- ds
        } else {
            col <- names(ds$keys)[[hit]]
        }
        uses[[use_id]] <<- list(
            dataset = dn, column = col, field = f, channel = channel,
            title = f$feats
        )
        dn
    }

    layer_ds <- character(length(spec$layers))
    for (i in seq_along(spec$layers)) {
        l <- spec$layers[[i]]
        used <- character()
        for (ch in names(l$encoding)) {
            e <- l$encoding[[ch]]
            if (e$kind == "field") {
                used <- c(used, add_field(e$field, .spec_use_id(ch, i), ch))
            }
        }
        for (j in seq_along(l$filter$preds)) {
            used <- c(used, add_field(l$filter$preds[[j]]$field$field,
                .spec_use_id(paste0("filter", j), i), "filter"))
        }
        used <- unique(used)
        if (length(used) > 1L) {
            stop(sprintf(paste(
                "[resolveSpec] layer %d mixes fields from different spatial",
                "units or feature types. Use one layer per scope."
            ), i), call. = FALSE)
        }
        if (!length(used)) {
            # constants and supplied vectors only: default scope
            used <- ds_name(scope_of())
            if (!any(vapply(l$encoding, function(e) e$kind == "vector",
                logical(1L)))) {
                stop(sprintf(paste(
                    "[resolveSpec] layer %d maps no data: give at least one",
                    "channel a field or a named vector."
                ), i), call. = FALSE)
            }
            if (is.null(datasets[[used]])) {
                stop(sprintf(paste(
                    "[resolveSpec] layer %d has only supplied vectors, and",
                    "no other layer fetches cell IDs to align them to."
                ), i), call. = FALSE)
            }
        }
        layer_ds[[i]] <- used
        for (ch in names(l$encoding)) {
            e <- l$encoding[[ch]]
            if (e$kind == "vector") {
                col <- sprintf(".vec_%d_%s", i, ch)
                vectors[[length(vectors) + 1L]] <- list(
                    dataset = used, column = col, values = e$values
                )
                uses[[.spec_use_id(ch, i)]] <- list(
                    dataset = used, column = col, field = NULL,
                    channel = ch, title = ch
                )
            }
        }
    }

    if (!is.null(spec$facet)) {
        fd <- add_field(spec$facet$by$field, .spec_use_id("facet", 0L),
            "facet")
        if (any(layer_ds != fd)) {
            stop(paste(
                "[resolveSpec] a faceted spec needs every layer in the",
                "facet field's spatial unit and feature type."
            ), call. = FALSE)
        }
    }

    list(
        datasets = datasets, uses = uses, vectors = vectors,
        layer_ds = layer_ds
    )
}

.spec_fetch <- function(gobject, ds, view, space, verbose) {
    keys <- lapply(ds$keys, function(k) do.call(svkey, k))
    x <- spatValues(gobject,
        svkey = keys, spat_unit = ds$spat_unit, feat_type = ds$feat_type,
        view = view, space = space, verbose = verbose,
        output = getOption("giotto.plot_carrier", "duckdb")
    )
    got <- colnames(x)
    if (length(got) != length(keys) + 1L) {
        stop(sprintf(paste(
            "[resolveSpec] expected %d value columns from spatValues() for",
            "[%s][%s], got %d."
        ), length(keys), ds$spat_unit, ds$feat_type, length(got) - 1L),
        call. = FALSE)
    }
    # the spec names its columns; spatValues() names them its own way
    dplyr::rename(x, !!!rlang::set_names(got, c("cell_ID", names(ds$keys))))
}

# A supplied vector, matched to the table by cell ID.
.spec_add_vector <- function(x, v) {
    vals <- data.table::data.table(cell_ID = names(v$values),
        value = unname(v$values))
    data.table::setnames(vals, "value", v$column)
    n_hit <- dplyr::pull(dplyr::count(
        dplyr::semi_join(x, vals, by = "cell_ID", copy = TRUE)), "n")
    if (n_hit == 0L) {
        stop(paste(
            "[resolveSpec] a supplied vector shares no names with the",
            "plotted cell IDs."
        ), call. = FALSE)
    }
    dplyr::left_join(x, vals, by = "cell_ID", copy = TRUE)
}

# The table's columns with their storage types, read from zero rows.
.spec_proto <- function(x) {
    as.data.frame(dplyr::collect(utils::head(x, 0L)))
}

# Up to `n` distinct values of a column, for deciding, not for drawing.
.spec_distinct <- function(x, column, filter = NULL, n = Inf,
    window = NULL) {
    x <- .spec_window_tbl(.spec_filter_tbl(x, filter), window)
    q <- dplyr::distinct(dplyr::select(x, dplyr::all_of(column)))
    if (is.finite(n)) q <- utils::head(q, n)
    v <- dplyr::pull(dplyr::collect(q), column)
    if (is.factor(v)) as.character(v) else v
}


# background ####

# A layer's background becomes its own layer underneath: same position
# channels, constant styling, and the layer's filter negated.
.spec_expand_background <- function(spec) {
    out <- list()
    for (l in spec$layers) {
        if (!is.null(l$background)) {
            pos <- l$encoding[intersect(c("x", "y", "geom"),
                names(l$encoding))]
            consts <- lapply(l$background, function(v) {
                list(kind = "value", value = v)
            })
            bg <- l
            bg$encoding <- c(pos, consts)
            bg$filter$negate <- TRUE
            bg$background <- NULL
            bg$name <- paste(l$name %null% "layer", "(background)")
            out[[length(out) + 1L]] <- bg
        }
        out[[length(out) + 1L]] <- l
    }
    spec$layers <- out
    spec
}

# A filled mark with no colour still draws: spatPlot2D()'s cell_color
# default, set here so every engine gets the same one.
.spec_default_fill <- function(spec) {
    for (i in seq_along(spec$layers)) {
        l <- spec$layers[[i]]
        if (!l$mark %in% .spec_filled_marks) next
        if (any(c("color", "fill") %in% names(l$encoding))) next
        spec$layers[[i]]$encoding$color <- list(kind = "value",
            value = "lightblue")
    }
    spec
}


# name or colour ####

# A colour-like string on color/fill becomes a field when the object has
# that name (feature or cell metadata, the places a colour name could
# plausibly collide), else a constant.
.spec_settle_names <- function(gobject, spec, spat_unit, feat_type,
    verbose = NULL) {
    su <- set_default_spat_unit(gobject, spat_unit = spat_unit)
    ft <- set_default_feat_type(gobject, spat_unit = su, feat_type = feat_type)
    known <- NULL
    for (i in seq_along(spec$layers)) {
        enc <- spec$layers[[i]]$encoding
        for (ch in names(enc)) {
            e <- enc[[ch]]
            if (e$kind != "name_or_value") next
            if (is.null(known)) {
                known <- c(
                    featIDs(gobject, feat_type = ft),
                    names(pDataDT(gobject, spat_unit = su, feat_type = ft))
                )
            }
            if (e$value %in% known) {
                vmsg(.v = verbose, sprintf(paste(
                    "[resolveSpec] '%s' (%s) is both a colour and a name in",
                    "the object; using the data. Use I(\"%s\") for the",
                    "colour."
                ), e$value, ch, e$value))
                enc[[ch]] <- list(kind = "field", field = e$field)
            } else {
                enc[[ch]] <- list(kind = "value", value = e$value)
            }
        }
        spec$layers[[i]]$encoding <- enc
    }
    spec
}


# types ####

# Columns that spatValues() took from cell metadata. Follows its search
# order: a name that is also a feature resolves to expression.
.spec_meta_cols <- function(gobject, ds) {
    loc_params <- setdiff(.spec_key_params,
        c("spat_unit", "feat_type", "slot"))
    feats <- featIDs(gobject, feat_type = ds$feat_type)
    meta <- names(pDataDT(gobject,
        spat_unit = ds$spat_unit, feat_type = ds$feat_type
    ))
    is_meta <- vapply(ds$keys, function(k) {
        if (!is.null(k$slot)) return(identical(k$slot, "cell_metadata"))
        if (any(loc_params %in% names(k))) return(FALSE)
        !(k$feats %in% feats) && k$feats %in% meta
    }, logical(1L))
    names(ds$keys)[is_meta]
}

# `proto` is the column with no rows (its storage type); `levels()` reads its
# distinct values only when the integer-category rule needs them.
.spec_infer_type <- function(proto, levels, channel, mark, title, from_meta,
    verbose = NULL) {
    if (is.ordered(proto)) return("ordinal")
    if (!is.numeric(proto)) return("nominal")
    categorical_x <- channel == "x" && mark %in% c("bar", "boxplot", "violin")
    if (!from_meta ||
        !(channel %in% .spec_group_channels || categorical_x)) {
        return("quantitative")
    }
    u <- levels(.spec_max_int_levels + 1L)
    u <- u[!is.na(u)]
    if (length(u) <= .spec_max_int_levels && all(u == round(u))) {
        vmsg(.v = verbose, sprintf(paste(
            "[resolveSpec] '%s' (%s): %d integer values, read as categories.",
            "Use specField(type = \"quantitative\") to override."
        ), title, channel, length(u)))
        return("nominal")
    }
    "quantitative"
}

.spec_resolve_layer <- function(l, i, idx, data, protos, meta_cols,
    verbose = NULL) {
    ds <- idx$layer_ds[[i]]
    enc <- lapply(names(l$encoding), function(ch) {
        e <- l$encoding[[ch]]
        if (e$kind == "value") {
            return(list(kind = "value", value = e$value))
        }
        u <- idx$uses[[.spec_use_id(ch, i)]]
        if (ch == "geom") {
            return(list(kind = "field", column = u$column,
                type = "geometry", title = u$title, scale = NULL))
        }
        # supplied colours are drawn as given
        if (e$kind == "vector" && ch %in% .spec_color_channels &&
            is.character(e$values) &&
            all(.is_color_code(e$values[!is.na(e$values)]))) {
            return(list(kind = "field", column = u$column,
                type = "identity", title = u$title, scale = NULL))
        }
        type <- u$field$type %null%
            .spec_infer_type(protos[[u$dataset]][[u$column]],
                levels = function(n) {
                    .spec_distinct(data[[u$dataset]], u$column, n = n)
                },
                ch, l$mark, u$title,
                from_meta = u$column %in% meta_cols[[u$dataset]],
                verbose = verbose
            )
        list(
            kind = "field", column = u$column, type = type,
            title = u$title, scale = u$field$scale
        )
    })
    names(enc) <- names(l$encoding)

    filter <- NULL
    if (!is.null(l$filter)) {
        preds <- lapply(seq_along(l$filter$preds), function(j) {
            p <- l$filter$preds[[j]]
            u <- idx$uses[[.spec_use_id(paste0("filter", j), i)]]
            list(column = u$column, op = p$op, value = p$value)
        })
        filter <- list(preds = preds, negate = l$filter$negate)
    }
    list(
        mark = l$mark, name = l$name, data = ds, encoding = enc,
        filter = filter
    )
}


# scales ####

# One scale per channel across all layers, as both ggplot and Vega-Lite
# share them by default. Colours are fixed here so every engine draws the
# same ones.
.spec_resolve_scales <- function(layers, data, protos, spec, window = NULL,
    level_data = NULL) {
    out <- list()
    for (ch in .spec_channels) {
        uses <- list()
        for (l in layers) {
            e <- l$encoding[[ch]]
            if (!is.null(e) && e$kind == "field") {
                uses[[length(uses) + 1L]] <- c(e,
                    list(data = l$data, filter = l$filter, window = window))
            }
        }
        if (!length(uses)) next

        types <- unique(vapply(uses, `[[`, character(1L), "type"))
        if (length(types) > 1L) {
            stop(sprintf(paste(
                "[resolveSpec] channel `%s` is mapped as both %s across",
                "layers. Set specField(type =) so they agree."
            ), ch, paste(types, collapse = " and ")), call. = FALSE)
        }
        if (types == "identity") {
            out[[ch]] <- list(type = "identity", title = uses[[1L]]$title)
            next
        }
        # an outline is drawn, not scaled
        if (types == "geometry") next
        sc <- Find(Negate(is.null), lapply(uses, `[[`, "scale")) %null%
            specScale()
        # The domain (legend, gradient range) covers the rows drawn. Category
        # colours are assigned over every level first, so a level keeps its
        # colour when a filter changes. Both are read as aggregates.
        all_levs <- NULL
        if (types == "quantitative" && ch %in% c("x", "y") &&
            !is.null(window)) {
            # a windowed spatial plot spans its window
            domain <- if (ch == "x") window[1:2] else window[3:4]
        } else if (types == "quantitative") {
            domain <- sc$domain %null% .spec_range(uses, data)
        } else {
            first <- protos[[uses[[1L]]$data]][[uses[[1L]]$column]]
            all_levs <- if (is.factor(first)) {
                levels(first)
            } else {
                lv <- if (is.null(level_data)) data else level_data()
                sort(unique(unlist(lapply(uses, function(u) {
                    .spec_distinct(lv[[u$data]], u$column)
                }))))
            }
            drawn <- unique(unlist(lapply(uses, function(u) {
                .spec_distinct(data[[u$data]], u$column, filter = u$filter,
                    window = u$window)
            })))
            domain <- sc$domain %null% all_levs[all_levs %in% drawn]
        }
        shapes <- NULL
        if (ch == "shape") {
            if (types == "quantitative" || length(domain) > length(.spec_shapes)) {
                stop(sprintf(paste(
                    "[resolveSpec] `shape` maps at most %d categories (the",
                    "shapes that take a fill and a border); '%s' has %s."
                ), length(.spec_shapes), uses[[1L]]$title,
                if (types == "quantitative") "continuous values" else
                    length(domain)), call. = FALSE)
            }
            shapes <- stats::setNames(
                names(.spec_shapes)[seq_along(domain)], as.character(domain))
        }
        out[[ch]] <- list(
            type = types, transform = sc$transform, domain = domain,
            midpoint = sc$midpoint, title = uses[[1L]]$title,
            colors = if (ch %in% .spec_color_channels) {
                if (types == "quantitative") {
                    .spec_scale_colors(types, domain, sc)
                } else {
                    .spec_scale_colors(types, sc$domain %null% all_levs,
                        sc)[as.character(domain)]
                }
            },
            shapes = shapes
        )
    }
    out
}

# min and max over the rows each use draws
.spec_range <- function(uses, data) {
    r <- vapply(uses, function(u) {
        col <- rlang::sym(u$column)
        q <- dplyr::summarise(
            .spec_window_tbl(.spec_filter_tbl(data[[u$data]], u$filter),
                u$window),
            lo = min(!!col, na.rm = TRUE), hi = max(!!col, na.rm = TRUE))
        unlist(dplyr::collect(q)[1L, c("lo", "hi")])
    }, numeric(2L))
    c(min(r[1L, ], na.rm = TRUE), max(r[2L, ], na.rm = TRUE))
}

.spec_scale_colors <- function(type, domain, sc) {
    if (type == "quantitative") {
        pal <- sc$palette %null% if (is.null(sc$midpoint)) {
            getOption("giotto.color_cs_pal", "viridis")
        } else {
            getOption("giotto.color_cd_pal", c("blue", "white", "red"))
        }
        cols <- if (length(pal) > 1L) pal else getColors(pal = pal, n = 9L)
        if (isTRUE(getOption("giotto.color_c_rev", FALSE))) cols <- rev(cols)
        return(cols)
    }
    fac <- set_default_color_discrete(
        colors = sc$palette, instr_pal = NULL, instr_rev = NULL,
        instr_strategy = NULL
    )
    stats::setNames(fac(length(domain)), as.character(domain))
}


# window ####

# centroid columns each dataset carries while a window is set, so scales can
# keep to the cells centred inside it
.spec_window_cols <- c(".win_x", ".win_y")

# c(xmin, xmax, ymin, ymax) with NA for an open side, or NULL for no window
.spec_window <- function(ext = NULL, xlim = NULL, ylim = NULL) {
    if (is.null(ext) && is.null(xlim) && is.null(ylim)) return(NULL)
    w <- rep(NA_real_, 4L)
    if (!is.null(ext)) w <- as.vector(terra::ext(ext))[1:4]
    for (lim in list(xlim, ylim)) {
        if (!is.null(lim)) checkmate::assert_numeric(lim, len = 2L)
    }
    if (!is.null(xlim)) w[1:2] <- sort(xlim)
    if (!is.null(ylim)) w[3:4] <- sort(ylim)
    w <- unname(as.numeric(w))
    if (any(!is.na(w[c(1, 3)]) & !is.na(w[c(2, 4)]) &
        w[c(1, 3)] >= w[c(2, 4)])) {
        stop("[resolveSpec] the plot window has no area.", call. = FALSE)
    }
    w
}

.spec_window_keys <- function(ds) {
    for (i in 1:2) {
        ds$keys[[.spec_window_cols[[i]]]] <- list(
            feats = c("sdimx", "sdimy")[[i]],
            spat_unit = ds$spat_unit, feat_type = ds$feat_type
        )
    }
    ds
}

# Records the window, widened by the margin, as a centroid crop on a scratch
# copy of `view` (the window applies to whatever the view selected). The
# step is drawn in `space`, so the resolver projects it and spatValues()
# returns plotted coordinates; nothing here transforms. Centroid membership
# rather than geom = "poly": the backed intersects test drops cells crossing
# the region edge.
.spec_window_view <- function(gobject, window, datasets, view, space) {
    units <- unique(vapply(datasets, `[[`, character(1L), "spat_unit"))
    if (anyNA(window)) {
        # an open side spans the data's centroids
        rng <- .spec_centroid_range(gobject, units, view, space)
        window[is.na(window)] <- rng[is.na(window)]
    }
    margin <- .spec_window_margin(gobject, datasets, space)
    region <- window + c(-1, 1, -1, 1) * margin

    taken <- giottoViews(gobject)
    nm <- make.unique(c(taken, ".plot_window"), sep = "_")
    nm <- nm[[length(nm)]]
    if (!is.null(view)) giottoView(gobject, nm) <- giottoView(gobject, view)
    gobject <- crop(gobject, region, geom = "centroid", view = nm,
        space = space)
    list(gobject = gobject, view = nm, window = window)
}

.spec_centroid_range <- function(gobject, units, view, space) {
    r <- vapply(units, function(su) {
        x <- spatValues(gobject, c("sdimx", "sdimy"), spat_unit = su,
            view = view, space = space, verbose = FALSE,
            output = getOption("giotto.plot_carrier", "duckdb"))
        q <- dplyr::summarise(x,
            x0 = min(.data$sdimx, na.rm = TRUE),
            x1 = max(.data$sdimx, na.rm = TRUE),
            y0 = min(.data$sdimy, na.rm = TRUE),
            y1 = max(.data$sdimy, na.rm = TRUE))
        unlist(dplyr::collect(q)[1L, ])
    }, numeric(4L))
    c(min(r[1L, ]), max(r[2L, ]), min(r[3L, ]), max(r[4L, ]))
}

# Twice the largest equal-area radius of the polygons any layer outlines,
# which reaches the far corner of a cell up to about 4:1 long. Point layers
# need none. The radius is GiottoDisk's write-time `max_poly_radius` on a
# backed polygon store and the same formula in memory.
.spec_window_margin <- function(gobject, datasets, space) {
    polys <- unique(unlist(lapply(datasets, function(ds) {
        vapply(Filter(function(k) identical(k$feats, "geom"), ds$keys),
            `[[`, character(1L), "poly_info")
    })))
    if (!length(polys)) return(0)
    r <- max(vapply(polys, function(p) {
        sv <- getPolygonInfo(gobject, name = p,
            return_giottoPolygon = TRUE, verbose = FALSE)@spatVector
        if (inherits(sv, "SpatVector")) {
            # no CRS on Giotto polygons; the area is planar either way
            a <- suppressWarnings(terra::expanse(sv))
            return(sqrt(max(a, na.rm = TRUE) / pi))
        }
        r <- if (methods::.hasSlot(sv, "params")) sv@params$max_poly_radius
        if (is.null(r) || is.na(r)) {
            warning(sprintf(paste(
                "[resolveSpec] polygons '%s' record no max_poly_radius;",
                "outlines crossing the window edge may be missing."
            ), p), call. = FALSE)
            return(0)
        }
        r
    }, numeric(1L)))
    2 * r * .spec_space_scale(gobject, space)
}

# How much `space` stretches distances: the largest ratio of a pair of
# centroids' distance in the space to their native distance. Pairs are kept
# within one sample, whose spaces may differ.
.spec_space_scale <- function(gobject, space, n = 200L) {
    if (is.null(space)) return(1)
    read <- function(space) {
        spatValues(gobject, c("sdimx", "sdimy"), space = space,
            verbose = FALSE,
            output = getOption("giotto.plot_carrier", "duckdb"))
    }
    raw <- data.table::as.data.table(dplyr::collect(utils::head(read(NULL), n)))
    id <- colnames(raw)[[1L]]
    ids <- raw[[id]]
    sp <- read(space)
    sp <- data.table::as.data.table(dplyr::collect(
        dplyr::filter(sp, .data[[id]] %in% !!ids)))
    sp <- sp[match(ids, sp[[id]])]
    xy <- c("sdimx", "sdimy")
    # a multi's IDs are `<sample>::<id>`
    smp <- ifelse(grepl("::", ids, fixed = TRUE), sub("::.*$", "", ids), "")
    ratios <- unlist(lapply(split(seq_along(ids), smp), function(i) {
        if (length(i) < 2L) return(NULL)
        d0 <- stats::dist(as.matrix(raw[i, xy, with = FALSE]))
        d1 <- stats::dist(as.matrix(sp[i, xy, with = FALSE]))
        keep <- d0 > 0
        d1[keep] / d0[keep]
    }))
    if (!length(ratios)) return(1)
    max(1, max(ratios, na.rm = TRUE))
}

# The datasets as read without the window, fetched on first use: only
# category levels need them.
.spec_level_data <- function(gobject, idx, view, space, verbose) {
    # taken now: the caller narrows all of these to the window next
    force(gobject); force(idx); force(view); force(space)
    cache <- NULL
    function() {
        if (is.null(cache)) {
            cache <<- lapply(idx$datasets, function(ds) {
                .spec_fetch(gobject, ds, view = view, space = space,
                    verbose = verbose)
            })
            for (v in idx$vectors) {
                cache[[v$dataset]] <<- .spec_add_vector(cache[[v$dataset]], v)
            }
        }
        cache
    }
}

# rows of cells centred inside the window, for deciding scales
.spec_window_tbl <- function(x, window) {
    if (is.null(window)) return(x)
    dplyr::filter(x,
        .data$.win_x >= !!window[[1L]] & .data$.win_x <= !!window[[2L]] &
        .data$.win_y >= !!window[[3L]] & .data$.win_y <= !!window[[4L]])
}


# printing ####

#' @export
print.resolvedSpec <- function(x, ...) {
    cat("<resolvedSpec>", length(x$layers), "layer(s)\n")
    cat("  data:\n")
    for (dn in names(x$data)) {
        d <- x$data[[dn]]
        # a lazy query is not counted just to print it
        rows <- if (is.data.frame(d)) sprintf("%d rows", nrow(d)) else "lazy"
        cat(sprintf("    %s: %s x [%s]\n", dn, rows,
            paste(setdiff(colnames(d), c("cell_ID", .spec_window_cols)),
                collapse = ", ")))
    }
    if (!is.null(x$window)) {
        cat(sprintf("  window: x [%s, %s], y [%s, %s]\n",
            format(x$window[[1L]], digits = 4),
            format(x$window[[2L]], digits = 4),
            format(x$window[[3L]], digits = 4),
            format(x$window[[4L]], digits = 4)))
    }
    cat("  scales:\n")
    for (ch in names(x$scales)) {
        s <- x$scales[[ch]]
        if (s$type == "identity") {
            cat(sprintf("    %-8s identity (colours as given)\n", ch))
            next
        }
        dom <- if (s$type == "quantitative") {
            sprintf("[%s, %s]", format(s$domain[[1L]], digits = 4),
                format(s$domain[[2L]], digits = 4))
        } else {
            sprintf("%d levels", length(s$domain))
        }
        cat(sprintf("    %-8s %s %s%s\n", ch, s$type, dom,
            if (identical(s$transform, "linear")) "" else
                paste0(" (", s$transform, ")")))
    }
    invisible(x)
}
