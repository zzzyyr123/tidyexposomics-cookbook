# Scientific quality assessment

## Cohort and analytical scope

The analysis-facing synthetic MAE has 1,000 primary participants and four feature-by-participant assays (40 environmental exposures, 30 immune, 100 metabolomic, and 200 transcriptomic features). All four experiments map the same 1,000 participant IDs.
Most tidyexposomics examples use 502 complete cases after requiring four selected exposures, age/sex/BMI/smoking, two health outcomes, and 18 selected molecular features. This is a convenience analysis subset, not a global requirement for every function.
DIABLO uses its own 526 complete cases based only on its fixed molecular feature panel and asthma label.

## Computational success versus scientific evidence

A function call returning an object establishes only that the installed implementation ran on this synthetic input. It does not establish biological validity, causal effect, calibration, transportability, or replication. The association, differential-abundance, correlation, network, and integration results are synthetic demonstrations and are not empirical discoveries.

## What improved in run2 and run3 and run3 and run3

Invocation repairs use the installed package requirements; the filter_missing demonstration now uses a separate fixture with known above-threshold variables; the Manhattan and exposure-impact plots use their required metadata; exposure correlation and within-view PCA plots are generated from actual values; the successful clustering plot status is no longer overwritten.

## Known scientific limitations

Generic synthetic feature labels do not support pathway enrichment. MOFA trained through the native tidyexposomics wrapper using the isolated project-local Python environment, but only six features per view were supplied; its factors are a computational demonstration, not evidence of stable biological latent structure. DIABLO is evaluated against class imbalance and a majority baseline; its fixed procedure is not an externally validated prediction model. Complete-case analyses can alter cohort composition and answer a narrower question than analyses using all participants.

## Function-by-function audit

See `../audit/function_audit.csv` for intended purpose, run1 and run3 status, exact run1 errors, root causes, proposed fixes, and expected scientific outputs.
