## Overview

`growth_curve_plots.R` analyzes growth of em1, ec1, efa1, efm1, wp1, lp1 and ms1 across pH conditions and generates six types of plots from OD600 measurements.

## Included plots

- **Growth curves:** OD600 over time for each strain and pH condition, with means, standard errors and LOESS curves.
- **Growth rate vs. pH:** Strain-specific growth rates with LOESS confidence bands and quadratic-model statistics.
- **Carrying capacity vs. pH:** Strain-specific carrying capacities with LOESS confidence bands and quadratic-model statistics.
- **Growth rate response to pH:** Growth rate responses of all seven strains in a shared coordinate system.
- **r–K strategy:** Mean growth rate and carrying capacity for each strain, with median-based quadrants.
- **Predicted growth rate by species:** Random forest partial-dependence predictions by strain, ordered from lowest to highest.

## Input data

- `species`: strain name, entered directly as em1, ec1, efa1, efm1, wp1, lp1 or ms1.
- `time`: culture time in hours (h).
- `pH5_rep1` through `pH11_repN`: numeric OD600 measurements at pH 5–11, with replicate numbers indicated by `repN`.

## Dependencies

`dplyr`, `tidyr`, `ggplot2`, `broom`, `patchwork`, `growthcurver`, `randomForest`, `caret`, `pdp`, `ggnewscale`, `scales`.

## Usage

1. Replace `input_file <- "path/to/all_bacteria_pH.csv"` near the beginning of the R file with your CSV file path.
2. Open `growth_curve_plots.R` in RStudio.
3. Run the entire script using **Source**.
4. View the figures in the **Plots** pane; use the navigation arrows to switch between plots.
