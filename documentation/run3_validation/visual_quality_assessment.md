# Visual quality assessment

## Figure inventory

Run2 raster figures: 19 | run3 raster figures: 28 | run3 vector PDFs: 28
Raster pixel dimensions are in `figure_inventory.csv`; the exporting builder records plot-specific physical dimensions in `function_execution_status.csv`. PDF outputs are vector files and retain their page dimensions.

## Presentation issues and corrections

Run2 review found correlation summary panel headings clipped at 8 × 5 inches; PCA outlier labels crowded; the missingness threshold plot collapsed to a vertical line because no exposure exceeded the 5% threshold; the circos plot was blank because its feature_type did not match the correlation result; and Markdown images were emitted as broken image-link text in the custom HTML renderer.

Run3 uses plot-specific export dimensions, 300 DPI PNG and vector PDF for compatible plots, a wider responsive HTML content area, image aspect-ratio preservation, click-to-open originals, and horizontal overflow for wide figures/tables. The missingness visualization now shows any observed missingness (threshold 0), PCA labels retain the package output but receive more canvas space, and circos is called with an exposure-exposure correlation result and feature_type='exposures'. ComplexHeatmap and pheatmap outputs are drawn with their native grid devices.

## Representative before and after

### plot_correlation_summary

Run2 (1440 × 900 px):
![Run2 plot_correlation_summary](../../tidyexposomics_full_showcase_run2/figures/plot_correlation_summary.png)
Run3 (4500 × 3300 px):
![Run3 plot_correlation_summary](../figures/plot_correlation_summary.png)

### plot_pca

Run2 (1440 × 900 px):
![Run2 plot_pca](../../tidyexposomics_full_showcase_run2/figures/plot_pca.png)
Run3 (4200 × 3000 px):
![Run3 plot_pca](../figures/plot_pca.png)

### plot_missing

Run2 (1440 × 900 px):
![Run2 plot_missing](../../tidyexposomics_full_showcase_run2/figures/plot_missing.png)
Run3 (3600 × 3300 px):
![Run3 plot_missing](../figures/plot_missing.png)

### plot_circos_correlation

Run2 (1440 × 900 px):
![Run2 plot_circos_correlation](../../tidyexposomics_full_showcase_run2/figures/plot_circos_correlation.png)
Run3 (3300 × 3300 px):
![Run3 plot_circos_correlation](../figures/plot_circos_correlation.png)

## Remaining limitations

Dimensions in the inventory are verified from PNG headers. Run3-only figures have no run2 comparison. Figure contents were inspected at original resolution through the local image viewer. Browser automation and desktop screenshots were unavailable in this environment, so viewport-specific browser behavior could not be verified.
Some native package plots include dense labels by design. The enlarged canvas and downloadable PDF improve access, but the figure may still require reader zooming. Responsive appearance was reviewed through generated HTML structure and direct images, not an automated browser screenshot.


## Complete figure-by-figure visual review

All 28 run3 PNGs were opened and inspected at original resolution. No image-source clipping, truncated legends/color scales, or cut-off annotations were observed. The figure-to-HTML mapping was checked structurally; image CSS keeps intrinsic aspect ratio, allows full content width, and has no fixed height. Browser screenshots were unavailable, so viewport-specific rendering remains unverified.

The run3 dimensions below are raster pixel dimensions. A matching vector PDF is available for each listed figure. Run2 values are included where a predecessor exists.
- **cohort_missingness** — 3300 × 2100 px; Run2 1440 × 900 px; Participant missingness violin summaries and group labels are visible.
- **DIABLO_sample_plot** — 3000 × 2100 px; Run2 1440 × 900 px; Overlapping participant scores form a dense cloud; axes, outcome legend, and title remain visible.
- **exposure_correlation_heatmap** — 5400 × 4800 px; Run2 2640 × 2200 px; Forty-by-forty matrix is dense at browser-fit scale; labels and scale are visible at full resolution.
- **omics_pca_by_view** — 3900 × 2400 px; Run2 2200 × 1210 px; Three-view PCA panels are point-dense; panel labels, axes, and legend remain in frame.
- **plot_association** — 3000 × 2100 px; Run2 1440 × 900 px; Forest-style estimates and confidence intervals; three rows, axis, title, and legend are visible.
- **plot_circos_correlation** — 3300 × 3300 px; Run2 1440 × 900 px; Circular chord layout is centered; feature labels and legend are not cropped.
- **plot_correlation_summary** — 4500 × 3300 px; Run2 1440 × 900 px; Panel headings and plot labels fit the larger canvas; no title clipping observed.
- **plot_correlation_tile** — 3000 × 2196 px; Run2 1440 × 900 px; Sparse four-by-four tile plot; rotated variable names and legend fit the available margins.
- **plot_exposure_omics_association** — 3600 × 2400 px; Run2 1440 × 900 px; Two large association bars reflect the sparse result; labels and axes are fully visible.
- **plot_exposures** — 3600 × 2400 px; Run2 1440 × 900 px; Four exposure boxplots with jittered values; category names and axes remain legible.
- **plot_factor_summary** — 3000 × 2100 px; Run2 1440 × 900 px; Two-factor summary is sparse but readable; bars, labels, and axis remain visible.
- **plot_manhattan** — 3000 × 2100 px; Run2 1440 × 900 px; Only a few tested points are present, leaving expected whitespace; plotted labels are in frame.
- **plot_missing** — 3600 × 3300 px; Run2 1440 × 900 px; Feature missingness lollipop plot spans the observed range; title and axes are visible.
- **plot_network** — 3600 × 3000 px; Run2 1440 × 900 px; Network nodes, edges, and legend fit in the canvas; no cropped layout observed.
- **plot_normality_summary** — 3000 × 2100 px; Run2 1440 × 900 px; Two summary categories and legend are clear; no label overlap observed.
- **plot_pca** — 4200 × 3000 px; Run2 1440 × 900 px; Participant points are dense; scores and labeled observations are inside the expanded canvas.
- **plot_sensitivity_summary** — 3300 × 2100 px; Run2 1440 × 900 px; Four sensitivity categories are shown; wide horizontal scale is intentional and labels fit.
- **plot_top_factor_features** — 4200 × 3000 px; Run2 1440 × 900 px; Five facets are dense but facet labels, feature labels, and legend remain visible.
- **plot_volcano** — 3900 × 2700 px; Run2 1440 × 900 px; Three facets contain sparse non-significant results; titles, axes, and point legend fit.
- **MOFA2_factor_correlations** — 3600 × 2400 px; Run3-only; Five-by-six tile matrix; diagonal variable labels and correlation color scale remain visible.
- **MOFA2_factor_scores** — 3900 × 2400 px; Run3-only; Participant scores overlap; factor axes and view/group legend are visible without clipping.
- **MOFA2_training_convergence** — 3000 × 2100 px; Run3-only; Training trace and axis annotations fit; no cut-off title or axis text observed.
- **MOFA2_variance_explained** — 3900 × 2400 px; Run3-only; Factor-by-view tile matrix; labels and color scale are visible.
- **MOFA2_weights_immune** — 3600 × 2400 px; Run3-only; Small feature-by-factor heatmap; vertical feature labels fit the expanded canvas.
- **MOFA2_weights_metabolomics** — 3600 × 2400 px; Run3-only; Small feature-by-factor heatmap; long vertical feature labels remain in frame.
- **MOFA2_weights_transcriptomics** — 3600 × 2400 px; Run3-only; Small feature-by-factor heatmap; feature labels and legend remain visible.
- **plot_exposure_impact** — 3000 × 2100 px; Run3-only; Two-category result leaves whitespace because the input result is sparse; category labels remain readable.
- **plot_sample_clusters** — 4200 × 2400 px; Run3-only; Five-hundred-two participant labels are inherently crowded; heatmap body and legends are available at full-resolution PNG/PDF.

## HTML versus exported-figure findings

- **Exported figures:** the run2 correlation summary had clipped headings, the missingness threshold view was visually uninformative, and the circos visualization was blank because the supplied correlation type did not match. Run3 expanded plot-specific canvases, displays any missingness, and supplies the matching exposure-correlation input.
- **HTML rendering:** run2 Markdown images could appear as broken image-link text, and the report layout constrained available display width. Run3 uses responsive wide pages, natural image height/aspect ratio, click-through originals, and horizontal overflow for wide content. No fixed-height image containers are present.
- **Remaining density:** the 40 × 40 exposure heatmap and participant-level cluster/PCA plots remain dense. Larger exports, vector PDF, and direct links address readability without shrinking the scientific content.
- **Before/after examples:** the four paired images above compare run2 and run3 pixel dimensions/content for correlation summary, PCA, missingness, and circos.
