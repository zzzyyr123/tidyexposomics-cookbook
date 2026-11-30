# Reproducibility notes

## Synthetic cohort

The case study uses the project's synthetic cohort generator with seed `20261120` and the run3 analysis seed `9042026`. The included source MAE and analysis-facing CSV files are synthetic. Generator source and demo script are in `examples/reproduction/R/simulation/` and `examples/reproduction/scripts/`. The `simulation_truth.csv` file is stored separately from analysis inputs and is used only for post hoc assessment; it must not be included in model fitting, selection, or tuning.

## Re-run the statistical showcase

The reproduction bundle includes the relevant input layout and the run3 R builder. From `examples/reproduction/`, a compatible R session can run:

```sh
Rscript scripts/build_tidyexposomics_full_showcase_run3.R
```

The builder refuses to overwrite an existing `reports/tidyexposomics_full_showcase_run3` output. It expects the included `data/` and `reports/tidyexposomics_explorer_run7/function_inventory.csv` files and local `R/` helper modules. It uses the synthetic source MAE. The released run3 CSV and figures are preserved separately in this static site; they are not outputs of this documentation page.

## Re-run the site

The public release is a static site. Its HTML, figures, tables, and reference pages are included, but the original development-site builder is not included as a standalone build tool because it depends on the broader learning-project tree and post hoc truth inputs. Therefore this bundle supports browsing the existing site but does not claim a one-command regeneration of the static Cookbook.

## Environment and analysis caveats

The source showcase used R 4.6.2, Bioconductor 3.23, and tidyexposomics 1.0.0; the complete session record and sanitized package/version manifest are in this directory. Re-execution requires compatible R/Bioconductor packages. The project renv status was out of sync during release preparation, so no clean `renv.lock` restore is claimed and the project's lockfile is not redistributed. The MOFA2 analysis additionally requires a compatible Python/mofapy2 environment; the included Python lock documents package pins but does not include the virtual environment. MOFA convergence was not verified in the saved run.

Analysis-specific complete-case sample sizes, model formulas, covariate choices, multiple-testing procedures, and limitations are described with the relevant report sections and function pages. The source materials include negative findings (including DIABLO's lack of improvement over the majority-class baseline) and exploratory/demo-only results. No scientific model was refit for this release.

## Data and model objects

The release includes the synthetic input MAE and analysis CSVs for reproducibility. Run3's serialized model/output RDS files and Excel workbook are intentionally excluded; the CSV result tables and figures are included. As a result, reproducing every saved in-memory integration object or workbook byte-for-byte is outside this release. This bundle does not contain real research data.
