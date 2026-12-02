# groupstats 0.2.0

* New `add_bracket_positions()`: x and y positions of significance brackets for the
  output of any pairwise test, for plotting with e.g. `ggpubr::stat_pvalue_manual()`.
  Brackets start just above the data between their own groups and are only stacked
  where they overlap; supports facets (also free x scales), dodged groups
  (`fill_col`), `hide_ns` and log10 axes.

# groupstats 0.1.0

* First release: the group-comparison functions from `R/statistics.R` of the
  Nierkens_Flowcytometry_Analysis_WorkFlow repository (commit 3a30646), as a package.
  Results are identical to that file.
