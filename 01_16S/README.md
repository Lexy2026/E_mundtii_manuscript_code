# Publication figure code

This script draws publication figures for a silkworm gut 16S rRNA amplicon study:

- Enterococcus relative abundance and ASV composition
  (`Enterococcus_relative_abundance_and_ASV_composition`)
- Gut microbiota genus composition
  (`Gut_microbiota_genus_composition`)
- Enterococcus ASV and em1 16S rRNA sequence identity
  (`Enterococcus_ASV_em1_16S_rRNA_sequence_identity`)
- Enterococcus ASV relative abundance heatmap
  (`Enterococcus_ASV_relative_abundance_heatmap`)

Use R 4.4.3 with ggplot2 4.0.3, svglite 2.2.2 and ragg 1.4.0.
Base graphics, grid, grDevices and stats are included with R. Arial and
Cairo PDF support are required. The optional statistics function requires
dunn.test 1.3.7 and is not called automatically.

Prepare your own CSV inputs using the unchanged filenames and columns listed
in `required_columns` in the script. Set `input_dir` at the beginning of
`publication_figures.R` to their local directory, then run:

```text
Rscript --encoding=UTF-8 publication_figures.R
```

The script creates `outputs/` at runtime and saves PDF, SVG and 600-dpi PNG
files with the content-based names above. Experimental data are not included.
