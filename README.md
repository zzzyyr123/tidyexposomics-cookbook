# tidyexposomics Scientific Cookbook v1.0

**A reproducible guide to environmental epidemiology and multi-omics integration using synthetic population data.**

This standalone static site is an educational case study for environmental health researchers, biostatisticians, bioinformaticians, and R users learning tidyexposomics. It demonstrates a synthetic cohort workflow from study structure and data quality through association analysis and exploratory multi-omics methods. Multi-omics is demonstrated as an optional extension; several analyses focus on environmental exposures and health outcomes.

## Start here

- Open [`index.html`](index.html) for the full scientific report and cookbook.
- Use the on-page navigation for the report, 28 figure gallery, searchable 52-function reference, tables, and reproducibility.
- Browse [`functions/index.html`](functions/index.html) for standalone function/demonstration pages.
- Find synthetic analysis inputs and source scripts under [`examples/reproduction/`](examples/reproduction/README.md).
- See [reproducibility notes](documentation/reproducibility.md), [attribution](THIRD_PARTY_NOTICES.md), and the draft [citation file](CITATION.cff).

## Synthetic data and interpretation

All cohort values, identifiers, model results, and figures in this release are synthetic. They are not evidence about real populations, environmental exposures, disease risks, or treatment effects. Some examples use complete-case subsets and exploratory models; limitations and negative findings are documented with the results. The truth file is separated from analysis inputs and is used only for post hoc synthetic truth-recovery assessment.

## Reproduction scope

The static site works from local files or a static web server without a JavaScript framework or CDN. The examples bundle contains the synthetic source MAE/CSV inputs, generator, and run3 analysis builder. Re-executing the statistical analyses requires compatible R/Bioconductor and tidyexposomics dependencies; MOFA additionally needs its optional Python backend. This package does not include a reconciled `renv.lock` or local environment. Do not interpret the presence of code and outputs as proof of a clean-environment reproduction.

## Attribution and publication status

This review build contains placeholders for Cookbook authorship and license. It is not approved for public release until those questions and redistribution permissions are resolved. The tidyexposomics package and its authors are separate; attribution and package citation are in [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).

## Local preview

From this directory, a local preview can be served with Python's standard library:

```sh
python3 -m http.server 8000 --bind 127.0.0.1
```

Then open `http://127.0.0.1:8000/`. This serves files locally and sends no project data to an external service. A real GitHub Pages deployment must wait for explicit approval.
