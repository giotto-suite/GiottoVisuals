# Plot spec: resolve ####

# Everything an engine needs is decided here, once, before an engine is
# chosen: values fetched, field types settled, scale domains and colours
# fixed. Engines only translate, so ggplot and Vega-Lite output agree.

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
#' @param verbose be verbose
#' @returns a `resolvedSpec`: the prepared tables (`data`), the layers with
#' their channels pointing at table columns, and the plot-level scales.
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#' s <- plotSpec() +
#'     specLayer("point", x = "sdimx", y = "sdimy", color = "leiden_clus")
#' r <- resolveSpec(s, g)
#' r
#' r$data
#' @export
resolveSpec <- function(spec, gobject, spat_unit = NULL, feat_type = NULL,
    view = NULL, space = NULL, verbose = NULL) {
    checkmate::assert_class(spec, "plotSpec")
    if (!length(spec$layers)) {
        stop("[resolveSpec] the spec has no layers.", call. = FALSE)
    }

    # scope, most specific first: field > call > active. Unit names belong to
    # an object, so the spec carries none of its own.
    spec <- .spec_expand_background(spec)
    spec <- .spec_settle_names(gobject, spec, spat_unit, feat_type, verbose)

    # 1. index every field use and assign it a dataset + column
    idx <- .spec_index_fields(gobject, spec, spat_unit, feat_type)

    # 2. fetch: one spatValues() call per dataset
    data <- lapply(idx$datasets, function(ds) {
        .spec_fetch(gobject, ds, view = view, space = space,
            verbose = verbose)
    })

    # 3. supplied vectors become columns of their layer's dataset
    for (v in idx$vectors) {
        data[[v$dataset]] <- .spec_add_vector(data[[v$dataset]], v)
    }

    # 4. channels -> columns + types
    meta_cols <- lapply(idx$datasets, function(ds) {
        .spec_meta_cols(gobject, ds)
    })
    layers <- lapply(seq_along(spec$layers), function(i) {
        .spec_resolve_layer(spec$layers[[i]], i, idx, data, meta_cols,
            verbose)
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
    scales <- .spec_resolve_scales(layers, data, spec)

    structure(
        list(
            data = data,
            layers = layers,
            scales = scales,
            facet = facet,
            coord = spec$coord,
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
    dt <- spatValues(gobject,
        svkey = keys, spat_unit = ds$spat_unit, feat_type = ds$feat_type,
        view = view, space = space, verbose = verbose
    )
    if (ncol(dt) != length(keys) + 1L) {
        stop(sprintf(paste(
            "[resolveSpec] expected %d value columns from spatValues() for",
            "[%s][%s], got %d."
        ), length(keys), ds$spat_unit, ds$feat_type, ncol(dt) - 1L),
        call. = FALSE)
    }
    data.table::setnames(dt, c("cell_ID", names(ds$keys)))
    dt
}

.spec_add_vector <- function(dt, v) {
    hit <- match(dt$cell_ID, names(v$values))
    if (all(is.na(hit))) {
        stop(paste(
            "[resolveSpec] a supplied vector shares no names with the",
            "plotted cell IDs."
        ), call. = FALSE)
    }
    dt[[v$column]] <- unname(v$values)[hit]
    dt
}


# background ####

# A layer's background becomes its own layer underneath: same position
# channels, constant styling, and the layer's filter negated.
.spec_expand_background <- function(spec) {
    out <- list()
    for (l in spec$layers) {
        if (!is.null(l$background)) {
            pos <- l$encoding[intersect(c("x", "y"), names(l$encoding))]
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

.spec_infer_type <- function(x, channel, mark, title, from_meta,
    verbose = NULL) {
    if (is.ordered(x)) return("ordinal")
    if (!is.numeric(x)) return("nominal")
    categorical_x <- channel == "x" && mark %in% c("bar", "boxplot", "violin")
    if (!from_meta ||
        !(channel %in% .spec_group_channels || categorical_x)) {
        return("quantitative")
    }
    u <- unique(x[!is.na(x)])
    if (length(u) <= .spec_max_int_levels && all(u == round(u))) {
        vmsg(.v = verbose, sprintf(paste(
            "[resolveSpec] '%s' (%s): %d integer values, read as categories.",
            "Use specField(type = \"quantitative\") to override."
        ), title, channel, length(u)))
        return("nominal")
    }
    "quantitative"
}

.spec_resolve_layer <- function(l, i, idx, data, meta_cols,
    verbose = NULL) {
    ds <- idx$layer_ds[[i]]
    enc <- lapply(names(l$encoding), function(ch) {
        e <- l$encoding[[ch]]
        if (e$kind == "value") {
            return(list(kind = "value", value = e$value))
        }
        u <- idx$uses[[.spec_use_id(ch, i)]]
        x <- data[[u$dataset]][[u$column]]
        # supplied colours are drawn as given
        if (e$kind == "vector" && ch %in% .spec_color_channels &&
            is.character(x) && all(.is_color_code(x[!is.na(x)]))) {
            return(list(kind = "field", column = u$column,
                type = "identity", title = u$title, scale = NULL))
        }
        type <- u$field$type %null%
            .spec_infer_type(x, ch, l$mark, u$title,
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
.spec_resolve_scales <- function(layers, data, spec) {
    out <- list()
    for (ch in .spec_channels) {
        uses <- list()
        for (l in layers) {
            e <- l$encoding[[ch]]
            if (!is.null(e) && e$kind == "field") {
                uses[[length(uses) + 1L]] <- c(e,
                    list(data = l$data, filter = l$filter))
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
        sc <- Find(Negate(is.null), lapply(uses, `[[`, "scale")) %null%
            specScale()
        # The domain (legend, gradient range) covers the rows drawn. Category
        # colours are assigned over every level first, so a level keeps its
        # colour when a filter changes.
        values_of <- function(drawn) {
            unlist(lapply(uses, function(u) {
                dt <- data[[u$data]]
                x <- dt[[u$column]]
                if (drawn) x <- x[.spec_filter_rows(dt, u$filter)]
                if (is.factor(x)) as.character(x) else x
            }), use.names = FALSE)
        }
        vals <- values_of(drawn = TRUE)
        all_levs <- NULL
        if (types == "quantitative") {
            domain <- sc$domain %null% range(vals[is.finite(vals)])
        } else {
            first <- data[[uses[[1L]]$data]][[uses[[1L]]$column]]
            all_levs <- if (is.factor(first)) {
                levels(first)
            } else {
                sort(unique(values_of(drawn = FALSE)))
            }
            domain <- sc$domain %null% all_levs[all_levs %in% vals]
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


# printing ####

#' @export
print.resolvedSpec <- function(x, ...) {
    cat("<resolvedSpec>", length(x$layers), "layer(s)\n")
    cat("  data:\n")
    for (dn in names(x$data)) {
        d <- x$data[[dn]]
        cat(sprintf("    %s: %d rows x [%s]\n", dn, nrow(d),
            paste(setdiff(names(d), "cell_ID"), collapse = ", ")))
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
