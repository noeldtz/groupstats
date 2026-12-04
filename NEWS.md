# groupstats 0.4.0

* New `plot_group_boxplot()`: boxplots with significance brackets from a test result, for groups,
  repeated measurements (`id_col`) and groups within each x level (`fill_col`). Moved from the CAR
  T-cell PhD analysis pipeline. ggplot2 and ggpubr are now dependencies.
* No changes to the statistics.

# groupstats 0.3.0

* `uni_binary_cat()`: `baseline_group = "one_vs_rest"` gives an odds ratio for each category
  vs. all other categories combined, also for variables with more than 2 categories.

# groupstats 0.2.1

* pbkrtest is now a dependency (was suggested), so `calc_lmm()` always uses
  Kenward-Roger degrees of freedom. Before, the degrees of freedom (and p-values)
  depended on whether pbkrtest happened to be installed.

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
