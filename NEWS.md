# GiottoVisuals 0.2.17 (in development)

## breaking changes
- spatial plots read spatial locations from the `x_index` / `y_index` / `z_index` columns of GiottoClass >= 0.9.1. The `sdimx` / `sdimy` / `sdimz` arguments keep their names and now default to those columns, so a column passed to them must use the new spelling.

## bug fixes
- `sankeyPlot()` on two `giottoPolygon`s works again with GiottoClass >= 0.9.2, where a polygon's `[]` returns its geometry table instead of a `SpatVector`.

# GiottoVisuals 0.2.16 (in development)

## breaking changes
- `FSV_show()` is removed. It plotted `spatialDE()` results only, and `spatialDE()` is removed from Giotto.

## enhancements
- `ridgePlot()` gains `group_as` and `group_order`. One feature with `group_by` is now drawn as one plot with a ridge per group on a shared axis (`group_as = "auto"`), instead of one panel per group with separate axes; several features keep one panel per group. `group_order = "mean"` or `"median"` orders the groups by the feature.
- `plotLabelComposition()` draws one stacked bar per group showing how it is composed of labels, such as the cell types in each spatial niche or cluster. The proportions come from `GiottoClass::calculateLabelProportions()` (`labels`), from a stored composition enrichment averaged per group (`spat_enr_name`, e.g. a neighborhood composition from `calculateLabelProportions(group_method = "spatialnetwork")`), or from a precomputed table (`proportions`). Bars are ordered by a hierarchical clustering of their composition (1 - correlation, ward.D, as in `Giotto::calculateClusterTree()`), with the dendrogram drawn to their right in the same ggplot, so `labs()`, `theme()` and other layers apply to the whole figure. Proportions or cell counts.
- new `plotSpec()`: describe a plot as layers of marks and channels without drawing it, then draw it with `renderSpec(spec, gobject)` as a ggplot or a fastplotR plot (spatial points and text), or write it as Vega-Lite with `asVegaLite()`. `resolveSpec()` does the data lookup on its own, for resolving once and drawing with several engines. Polygon layers (`specLayer("polygon", ...)`) draw a spatial unit's outlines. On a disk-backed object the data stays a lazy DuckDB query until drawn (`giotto.plot_carrier`); needs GiottoClass 0.8.14. The ggplot engine rasterizes points once a plot draws 100,000 or more (`giotto.plot_raster_threshold`). Experimental.
- `resolveSpec()`, `renderSpec()` and `asVegaLite()` take a plot window (`ext`, `xlim`, `ylim`, in plotted coordinates). Only cells around it are read, through a crop on the view, so a window on a disk-backed object reads a slice; outlines crossing its edge are drawn and clipped there. The legend lists what is centred in the window, and clusters keep their colours at any window.
- `plot()` on a `giottoTree` from `Giotto::calculateClusterTree()` gains `what = c("tree", "heatmap")`. `"tree"` is the plain `hclust` plot, as before; `"heatmap"` draws the correlation matrix the tree was built from, in leaf order with its branches above it, so the colours and branches always agree. It is a ggplot (branches from ggdendro, no ComplexHeatmap), on the sequential palette from `giotto.color_cs_pal` (viridis by default) over the observed range, with the diagonal left blank.
- `showClusterHeatmap()` gains `cluster_custom_order`, to lay the clusters out in a given order, such as a cluster tree's leaf order (`tree$labels[tree$order]`). The clusters are then not clustered and no dendrogram is drawn, so the plot shows the correlations in that arrangement without claiming a structure. `expression_values` also accepts any expression name, not only `"normalized"` / `"scaled"` / `"custom"`.
- image layers in spatial plots sample with `terra::spatSample(method = "display")`, which reads from the image's overviews when it has them, instead of `"regular"`, which ignored them. On a 10x JPEG-2000 `.ome.tif`, adding a whole-image layer went from ~2.3 s to ~0.2 s. Plotted pixel values now come from the overview level, so they are averaged rather than exact.
- plot functions accept `view` and `space`: the name of a view or coordinate-frame recipe slotted on the object. The object is pre-narrowed through `GiottoClass::resolveRecipe()` once, so every slot read in a plot shares one resolver pass. The pass is scoped to the plot's own `spat_unit` / `feat_type` (GiottoClass >= 0.7.3), so on an object whose units do not share cell IDs, such as cells and nuclei, `spatPlot2D(view = )` no longer fails with "invalid extent" from a unit the view had narrowed to nothing. Added to `spatPlot2D()`, `spatInSituPlotPoints()`, `spatInSituPlotHex()`, `spatInSituPlotDensity()`, `spatDeconvPlot()`, `spatFeatPlot2D()` and `spatCellPlot2D()`. Plots that read no coordinates take `view` only, since a space changes nothing they draw: the heatmap / violin / ridge / dot / dendrogram family and `dimPlot2D()`, `dimFeatPlot2D()`, `dimCellPlot2D()`.
- spatial plot functions take a `giottoMulti` and draw one panel per sample, composed with `cowplot::plot_grid()`. `samples` selects which children to draw; `":all:"` is the explicit form of the default.
- non-spatial and dim-reduction plots (`dotPlot()`, `violinPlot()`, `ridgePlot()`, `plotHeatmap()`, `plotMetaDataHeatmap()`, `showClusterHeatmap()`, `showClusterDendrogram()`, `dimPlot2D()`, `plotUMAP()`, `plotTSNE()`, `plotPCA()`) accept a `giottoMulti` directly, pooling cells across samples. Their getters already returned joint subobjects; only the class guard was rejecting them.
- `plot_output_handler()` accepts a `giottoMulti` as well as a `giotto`.
- `plotClusterTree()` draws an annotated cluster tree: the dendrogram, a
  coarse-to-fine ladder of one band per `k`, and per-cluster tracks for size
  and detection margin. The ladder is the point -- it shows how labels merge as
  the tree is cut more coarsely, which is what a reader needs to decide at what
  level to annotate. Labels resolve exactly as
  `Giotto::annotateClusterTree()` resolves them, so the figure and the columns
  written onto the object cannot disagree.
  `plotClusterTree(gobject, tree)` draws the tree on its own (`labels` is
  optional). With a tree from `Giotto::calculateClusterTree()`, the
  `cluster_column`, units and `view` its size track counts default to the ones
  the tree recorded; an explicit value overrides them with a warning when they
  differ. A tree whose leaves do not match the clusters in the data is an
  error.
- `plotClusterTree()` gains `h`, to draw bands cut at a tree height as well as
  by `k`; on a `calculateClusterTree()` tree with average linkage a height is
  1 - correlation. Bands now run from the coarsest at the top to the finest
  next to the leaf labels. Finer bands use shades of the coarsest band's hue,
  so groups stay distinct within a lineage, and leaf labels use a darker shade.
  The tree panel is shorter (`tree_height`, default 1.5), and a band name much
  wider than its block is split over two lines. The height axis reads
  "1 - correlation" only on that scale, "height" otherwise. A leaf without a
  label shows its cluster ID instead of "NA".

## bug fixes
- Spatial plots of a `giottoMulti` bring each sample's joint metadata columns (such as a multi-level clustering) into its panel for the plot's own `spat_unit` / `feat_type`, under the sample's names for them. They used to come from the default spatial unit only, and came out all `NA` for a sample whose name contains regex characters (`a+b`). A `spat_unit` or `feat_type` the multi does not declare is an error naming the declared ones, instead of being looked up in each sample under the multi's name.
- Spatial plots of a `giottoMulti` draw each sample as the multi reads it: the multi's subset and `view =` apply to every panel, including views that filter on joint-only metadata. A sample left with no cells is skipped with a message, or refused when named in `samples =`. Requires GiottoClass 0.8.3.
- `dimFeatPlot2D()`, `spatDimFeatPlot2D()` and `spatFeatPlot2D(point_shape = "no_border")` work with feature names that are not valid R names (e.g. `Nkx2-2`, `2010300C02Rik`); they were parsed as code.
- `plotMetaDataHeatmap()` with two metadata columns works with its default `show_plot`, `save_plot` and `return_plot` (`NULL`); it failed with "argument is of length zero".
- `plotStatDelaunayNetwork()` works again with its default `method`: it passed the unresolved choices on, which `GiottoClass::createSpatialDelaunayNetwork()` rejects ("'arg' must be of length 1").
- `spatDeconvPlot()` selects the cell type columns of the spatial enrichment by name instead of position, so it no longer fails when `cell_ID` is not the first column (e.g. DWLS results) ([#149](https://github.com/giotto-suite/GiottoVisuals/issues/149))
- `show_network = TRUE` draws again. A spatial network has been stored as an igraph since GiottoClass 0.6.0, so `getSpatialNetwork(output = "networkDT")` returns an edge list with no coordinates, while the drawing code still expected `sdimx_begin` / `sdimy_begin` / `sdimx_end` / `sdimy_end`. The endpoints are now attached by `GiottoClass::annotateSpatialNetwork()` at draw time. Affected `spatPlot2D()`, `spatFeatPlot2D()` and the plotly 2D/3D family. The failure was at render rather than at fetch, so a plot object built without error and only broke when printed or saved.

## changes
- `showClusterDendrogram()` is deprecated. Build the tree with
  `Giotto::calculateClusterTree()` and plot it with `plot()` or
  `ggdendro::ggdendrogram()`. That tree is the one the splits, node markers
  and annotations use; `showClusterDendrogram()` builds its own, which can
  differ. It still works, and warns once per session.
- `create_cluster_dendrogram()` is removed. Its only caller was
  `showClusterDendrogram()`, which now builds the dendrogram itself.
- minimum GiottoClass version is `>= 0.7.2`, for `annotateSpatialNetwork()`'s optional annotations.
- `spatInSituPlotPoints()`'s `xlim` / `ylim` now **compose** with `view` instead of resolving as a second, separate narrowing. The window is appended as a crop step onto the named view and the pair resolves in one pass, so giving both yields their intersection. The machinery for this existed but nothing reached it, because the caller's view was consumed before the window was recorded.
- a network drawn under a `view` shows only edges whose endpoints are drawn. This falls out of the endpoint lookup above — the view narrows the spatial locations and the edges follow — and matches what `select_cells` has always done. A `space` needs no handling: the locations the edges join to are already transformed.
- a `space` named on a spatial plot over a `giottoMulti` sets the panel set only when its membership is closed. A `combinedSpace` lays its members out relative to one another, so it defines the panels and refuses a `samples` outside it; a `perSampleSpace` is open by design, so it transforms every panel without constraining which are drawn.

# GiottoVisuals 0.2.15 (2026/05/14)

## bug fixes
- fix color gradient error when GiottoVisuals is not attached (loaded as dependency or via `::`): `giotto.color_cd_pal` and `giotto.color_cs_pal` options now have inline fallback defaults in `set_default_color_continuous()`
- `aes_string2()` fixed handling for column names that parse as numeric literals (e.g. "1", "2") that caused plotting to fail

## changes
- `auto_image_resample()` rewritten to use `terra::window()` instead of the two-method crop/oversample approach, simplifying the implementation and avoiding materialization of large crops to disk. `giottoAffineImage` is now also supported. Removed params: `flex_resample`, `max_crop`, `max_resample_scale` and their corresponding global options `giotto.plot_img_max_crop` and `giotto.plot_img_max_resample_scale`.
- feature value collection in `spatFeatPlot2D_single()`, `dimFeatPlot2D()`, `spatFeatPlot3D()`, `dimFeatPlot3D()`, `spatDimFeatPlot3D()`, and `violinPlot()` now uses `spatValues()`, replacing manual expression matrix extraction and transposition
- minimum GiottoClass version bumped to `>= 0.5.1`

# GiottoVisuals 0.2.14 (2025/11/19)

## bug fixes
- allow `coord_fix_ratio = TRUE` usage again after ggplot2 changes

## changes
- change `spatInSituPlotPoints()` param `spat_enr_names` to `spat_enr_name`

## enhancements
- `show_axes` param for `spatInSituPlotPoints()`

# GiottoVisuals 0.2.13 (2025/09/30)

## bug fixes
- update for removal of `ggplot2::aes_string()` in ggplot2 v4 [#1192](https://github.com/drieslab/Giotto/issues/1192) by jdub0211

## changes
- replacement of argument radius by pie_scale in `spatDeconvPlot()` to modify pie size.

# GiottoVisuals 0.2.12 (2025/05/06)

## new
- `ridgePlot()`

## bug fixes
- fix `spatInSituPlotDensity()` `polygon_alpha` default setting when polygons plotted last

## enhancements
- requested images not within the plotting window are now handled as warning instead of erroring
- `y_axis_title` param added to `plotMetaDataCellsHeatmap()`
- `spatInSituPlotDensity()` `xlim`/`ylim` now crops on polys
- `spatInSituPlotDensity()` feature plotting via `spatValues()`retrieval

# GiottoVisuals 0.2.11 (2025/01/17)

## enhancements
- improve efficiency of `spatInSituPlotDensity()`
- `use_overlap` param for `spatInSituPlotDensity()` to allow the unoverlapped data to be used for density

## bug fixes
- fix color code/name checking to allow hex codes in `cell_color` plotting param.

# GiottoVisuals 0.2.10 (2024/12/04)

## bug fixes
- fix missing `e` extent error during `spatInSituPlotPoints()` with `show_image = TRUE` introduced in v0.2.9 [#96](https://github.com/drieslab/GiottoVisuals/issues/96) by kunleng

# GiottoVisuals 0.2.9 (2024/11/18)

## bug fixes
- `spatInSituPlotPoints()` `xlim` and `ylim` params now also affect image resampling

## enhancements
- `group_by` and `group_by_subset` for `dimFeatPlot2D()` [#1069](https://github.com/drieslab/Giotto/issues/1069) by xhNorthwestern
- image plotting will now scale values to the 99th percentile when a specific max intensity is not set.

# GiottoVisuals 0.2.8 (2024/11/14)

## enhancements
- `spatPlot3D()` now works with non-categorical data. Uses same params as `spatPlot2D()` for color/gradient selection

## changes
- `spatPlot3D()` `other_point_size` default changed to 3 from 0.5 which was too hard to notice.


# GiottoVisuals 0.2.7 (2024/11/08)

## enhancements
- scattermore plotting for `spatPlot2D()` and `spatFeatPlot2D()`

## bug fixes
- fix color scaling bug for `spatFeatPlot2D()` introduced in 0.2.6

# GiottoVisuals 0.2.6 (2024/10/27)

## new
- `combine_aes()` for combining ggplot2 mappings in a last item wins manner. Allows more than 2 aes to be combined at the same time and provides an optional informative warning
- `gg_params()` for combining and sorting ggplot2 mappings, toplevel params, and data into an arg list for plotting.


# GiottoVisuals 0.2.5 (2024/09/27)

## new
- `gpsparam()` for generating an object containing plot saving parameters
- `cowplot::plot_grid()` re-exported
- `dotPlot()` visualization

## bug fixes
- fix `coord_fix_ratio` passing in `spatFeatPlot2D()` [#972](https://github.com/drieslab/Giotto/issues/972) by kaizen89

# GiottoVisuals 0.2.4 (2024/07/26)

## enhancements
- `giottoLargeImage` `max_window` and `colors` slot info is now followed during ggplot plotting
- `giottoAffineImage` compatibility for giotto ggplot2 plotting functions
- `gg_annotation_raster()` now also performs `geom_blank()` with the extent provided through `ext` param. This can be turned off by setting `geom_blank() = FALSE`

## new
- `geom_text_repel()` and `geom_label_repel()` from `ggplot2` are now re-exported

# GiottoVisuals 0.2.3 (2024/05/28)

## bug fixes
- hotfix for sprintf numerics usage %d -> %f

# GiottoVisuals 0.2.2 (2024/05/22)

## breaking changes
- option `"giotto.color_c_pal"` has been split into `"giotto.color_cd_pal"` and `"giotto.color_cs_pal"` for divergent and sequential continuous palettes

## enhancements
- some options are now initialized on library load to make them easier to access

# GiottoVisuals 0.2.0 (2024/05/13)

## changes
- _GiottoClass >= 0.3.0_ is now required. (object no longer has `@largeImages` slot)
- `largeImage_name` arg is deprecated. `image_name` arg should be used instead
- spatial y dim values are not vertically plotted
- deprecated `spatDimGenePlot3D()`, `spatGenePlot3D()`, `dimGenePlot3D` in favor of the 'feat' naming scheme

## bug fixes
- removed centroid point that unintentionally gets plotted in polygons

## enhancements
- `theme_param` arg has been added to some plotting functions that provides access to `ggplot2::theme()` finetuning
- `gg_annotation_raster()` now performs plot extent detection and resampling of largeImages
- resampling args are now globally settable (see `?auto_image_resample`)
- `polygon_alpha` default is now 1 when plotting polys without images, and 0.5 when plotting with images.


# GiottoVisuals 0.1.7 (2024/03/11)

## Changes
- Change default values show_plot = NA, return_plot = NA, save_plot = NA -> show_plot = NULL, return_plot = NULL, save_plot = NULL.
- Add examples to exported functions
- Update License

# GiottoVisuals 0.1.6 (2024/03/07)

## bug fixes
- fix `spatPlot2D()` and `spatFeatPlot2D()` largeImage plotting when using `group_by`
- fix `edge_alpha` arg in `spatFeatPlot2D()`

## new
- `mixRGB()` vectorized additive mixing in RGB space
- `mixHSV()` vectorized color mixing in HSV space



# GiottoVisuals 0.1.4 (2024/01/25)
## bug fixes
- fix plotting color gradient when using arg `point_shape = "no_border"`
- fix image NA value [#865](https://github.com/drieslab/Giotto/issues/865) by rbutleriii

## new
- `gg_annotation_raster()` internal generic for adding a `giottoImage`, `giottoLargeImage`, or `list` thereof to a `ggplot` object

# GiottoVisuals 0.1.2 (2023/01/12)

## bug fixes
- fix `ComplexHeatmap` saving size issue [#861](https://github.com/drieslab/Giotto/issues/861) by rbutleriii

# GiottoVisuals 0.1.1 (2023/12/16)

## Breaking Changes
- Removed: `getDistinctColors()` to *GiottoUtils*

## Added
- Add: `getDistinctColors()` and `getRainbowColors()` as re-exports from *GiottoUtils*

## Changes
- Changed: Package internal functions now have `.` prefix
- Changed: *GiottoUtils* and *GiottoClass* moved to Imports
- Changed: Other internal function naming changes to bring in line with updates to *GiottoUtils*


# GiottoVisuals 0.1.0 (23/11/29)

Initial release
