Version 0.1.26: Dec 2, 2026
-----------------------------------
New reports:

+ Add an `annotation_qc` report (moved from nf-core/airrflow). It removes
  sequences without a V call, accepts the IGI locus, rejects records with an
  empty locus, and accepts several loci of one class as `pcr_target_locus`.
+ Add a `genotype` report that brings genotype inference together under one
  `method` parameter: `bayesian` (TIgGER), `fraction` (TIgGER) and
  `allele_based` (PIgLET). Each method's output is put into the same columns,
  and the genotype plot is shaded by the method's confidence measure when the
  method has one.
+ Add a RAbHIT haplotype inference report (`rabhit_haplotype`).

Report changes:

+ Genotype report: `single_assignments` defaults to `TRUE` and keeps calls whose
  alleles share one reference sequence. There are new `max_mu_freq` and
  `unswitched_only` filters. With `method = "bayesian"`, genes whose `k_diff` is
  below `min_confidence` (default 1) keep all their reference alleles. A new table
  lists the reference genes that have no genotype.
+ Genotype plots are split by the `genotypeby` group as well as by locus or segment.
+ The `tigger_bayesian_genotype` report is still a separate report and keeps its
  column names, but it now runs the same inference as `genotype` with
  `method = "bayesian"`. Its `sequence_count` and `clone_count` now follow
  `single_assignments` instead of counting only single-assignment calls.
+ Single-cell QC report: if `checkcontamination` is `TRUE`, the sequence
  contaminants found across samples are saved to a file so you can inspect them.
+ Single-cell QC report: new `removecontamination` parameter. If both
  `checkcontamination` and `removecontamination` are `TRUE`, sequence
  contaminants are checked across samples and removed from the output
  repertoires. If `checkcontamination` is `TRUE` but `removecontamination` is
  `FALSE`, contaminated sequences are kept in the output repertoires.
+ Repertoire analysis report: the default region for mutation frequency (SHM)
  analysis is now `IMGT_V`. A new `mu_freq_region` parameter accepts any region
  that `shazam::observedMutations` supports. Mutation frequency values already
  in the dataset are overwritten.
+ Repertoire analysis report: add V gene usage and isotype distribution plots,
  and redesign the isotype plot.
+ Collapse duplicates report: new `num_fields` and `text_fields` parameters. They
  name the numeric columns that are summed across duplicates and the text columns
  whose unique values are merged. `consensus_count` and `duplicate_count` are
  always summed if present.
+ Collapse duplicates: in single-cell data, `cell_id` is always added to the
  collapsing groups.
+ Clonal assignment report: `hierarchicalClones` is called with
  `split_light = FALSE` on bulk or mixed bulk and single-cell data. This can
  change clone assignments compared with earlier versions.
+ Find threshold report: the distance plot is faceted by `cloneby`, and the
  introduction has been rewritten.
+ Reassign alleles report: when a novel allele table is given, only sequences
  assigned to a novel allele's parent allele are reassigned.
+ Reports are rendered as self-contained HTML.
+ Repertoires can be read from and written to `.tsv.gz`, and the output
  repertoires are gzip-compressed.

Breaking changes:

+ The `piglet_genotype` report is replaced by `genotype` with `method = "allele_based"`.
+ `infer_genotype()` has a new `method` argument in fourth position, before
  `genotypeby`, so calls that pass `genotypeby` by position must now name it.
  Its output columns `alleles` and `k_diff` are renamed to `candidate_alleles`
  and `confidence`.
+ `reassignAllelesVDJ()` is no longer exported. Use `reassign_loci()` instead.
+ `findDuplicates()` no longer has a `dry` argument.

Dependencies:

+ Remove the Rcpp dependency and the compiled code. Mutation counting now uses
  `alakazam::seqMismatchCount`.
+ Raise the minimum versions: `alakazam >= 1.5.0`, `tigger >= 1.2.0`,
  `plotly >= 4.12.0`.
+ Remove the temporary `ggplot2 <= 3.5.2` upper bound.
+ Add `patchwork` as a dependency.
+ Add `piglet (>= 1.5.2)` and `rabhit` as suggested dependencies. piglet is
  installed from GitHub (`ayeletperes/piglet`).
+ Support airr 2.0.0. Column types are given with full names instead of
  one-letter codes.

Bug fixes:

+ Fix genotype plots being cropped when a segment contained only a few genes.
+ Fix report rendering with Pandoc 3.x and later.
+ `dowser_lineage`: fix `consensus_count` being ignored because of white space.
  Derive `locus` from `v_call` when the column is missing, and fix how the log
  file name is chosen.
+ File size report: fix sample ID detection when one sample ID is a prefix of
  another (e.g. `hc1` and `hc1_t1`).
+ `consoleLogsAsGraphs`: fix samples with identical input files being merged.
+ Chimera analysis report: fix writing gzipped files.
+ Fill `c_call` from the C region whatever the locus.
+ Convergence report: no longer fails when `clone_id` is missing or when only
  one feature is plotted.
+ `select_clonal_representatives`: a sequence without a clone ID is its own
  representative.
+ `tigger_upper_bound`: skip sequences without `v_germline_end`.
+ QC reports: the fail file is written only when it has rows.

Contributors:

+ Add Ayelet Peres as an author.


Version 0.1.25: May 11, 2026
-----------------------------------
General:

+ Add proper error message if no cell is left after qc steps in single cell qc report.
+ Add novel allele inference project.
+ Add piglet and tigger bayesian genotype project. 
+ Delete repertoire analysis (eg.abundance, diversity and mutation frequency) from clonal assignment report  
+ Add an independent repertoire analysis report 
+ Combine C_gene subclass in tables and plots in repertoire analysis report
+ Increase the maximum height for clonal abundance and diversity plots
+ Add Clonal Overlap plots in repertoire analysis report
+ Add tigger as new dependency. Bumped alakazam requirement to >=1.3.0 to satisfy tigger requirements.


Bug fixes:

+ In the clonal assignment step, throw an error message if there’s no heavy chain in the sequences
+ In the repertoire analysis report, add appropriate handling for the boundary case where a sample contains only one clone



Version 0.1.24: October 31, 2025
-----------------------------------

Bug fixes:

+ Add temporary pin for ggplot2 to avoid compatibility bugs of ggplot2=4.4.0 with ggplotly
+ Fix bug in collapseDuplicates report


Version 0.1.23: October 17, 2025
-----------------------------------

Bug fixes:

+ Fixed bugs in file size report.


Version 0.1.22: October 16, 2025
-----------------------------------

General:

+ Improvements in define clones report
+ Some report file sizes bugfixes
+ Added filtering options in collapseDuplicates report
+ Added option to mask positions 5' and 3' in the sequence_alignment as part of the collapse duplicates report


Version 0.1.21: April 3, 2025
-------------------------------------------------------------------------------

General:

+ Added lifecycle dependency
+ Fixed duplicate counting for singletons.

Version 0.1.20: March 31, 2025
-------------------------------------------------------------------------------

General:

+ Fixed duplicate counting for singletons.

Version 0.1.19: November 25, 2024
-------------------------------------------------------------------------------

General:

+ Fixed defineClones no existing c_gene for TCR data.


Version 0.1.18: November 25, 2024
-------------------------------------------------------------------------------

General:

+ Fixed CollapseDuplicates to annotate isotype information in c_region or c_primer fields in the c_call field when c_call is NA.


Version 0.1.17: October 14, 2024
-------------------------------------------------------------------------------

General:

+ Fixed bug in single-cell QC report when database was empty.
+ Fixed bug in collapseDuplicates to provide as numeric field "duplicate_count" and "consensus_count".


Version 0.1.16: May 29, 2024
-------------------------------------------------------------------------------

General:

+ Fixed bug plotting mutation frequency.


Version 0.1.14: April 21, 2024
-------------------------------------------------------------------------------

General:

+ Fixed bug to run Dowser lineages with raxml
+ Added saving RDS object for Dowser formatted clones and trees

Version 0.1.13: March 12, 2024
-------------------------------------------------------------------------------

General:

+ Improved defineClones report and added mutation frequency calculation
+ Fixed bug that eliminated light chains from bulk or mixed sequencing data from
final repertoires.


Version 0.1.10: January 11, 2024
-------------------------------------------------------------------------------

General:

+ Added a copy of `fuse.js@6.4.6` to be able to render the reports when there is 
no internet access.


Version 0.1.5: September 15, 2023
-------------------------------------------------------------------------------

General:

+ Bumped versions to `dowser >= 1.2.0`, `ggplot2 >= 3.4.0` and `shazam >= 1.1.2`.
+ Updated some reports' text to be more concise and clear.
+ In the define clones report, added the option to focus the convergence analysis on 
  a particular V gene by setting `convergence_vgene`. Added the option to specify
  a threshold for the convergence analysis (`convergence_threshold`). Added a step
  to remove light chain only cells after `createGermlines`.
+ Updated the updated single cell qc report to remove cells with duplicated 
  sequences, not just the sequences.
  
+ Added additional parameters to the dowser lineages report: `num_fields`, `chain`, `cell`, 
  `heavy`, `collapse`, and `columns`. In the same report, added additional 
  validation steps to check that the fields passed to dowser functions have data.
  Updated the example input data and the default values of some parameters (
  `traits`: from `c_call` to `day`, `tips`: from `c_call` to `day`). Fixed the default value
  of `outname`, from `define-clones` to `dowser`.

Version 0.1.4: July 31, 2023
-------------------------------------------------------------------------------

General:

+ Aesthetic adjusments to figures and tables.

+ Added conditional evaluation logic to some chucks that don't need to be
  evaluated always.
  
Bug fixes:

+ In find threshold report, updated output path used to save the final tables
  to use the parameter `outname`. Changed the output file suffix `threshold_summary`
  to `threshold-summary`.  


Version 0.1.3: June 22, 2023
-------------------------------------------------------------------------------

General:

+ Find threshold report. Parametrized distance and threshold subsampling.
+ Define clones project. Added example data, available from url. Made `singlecell`
  optional, with default value `NULL`. `species` can be set to `auto` to auto
  detect from the field `species`.

Bug fixes:

+ The convergence UpSet was not showing in the report because it was missing
  a grid.draw statement.
  
+ Updated the logic in the find threshold report to show the distance to 
  nearest plot only if it is not `NULL`. 
  
+ Define clones project. Run chucks that require the `tissue` field only if
  it exists.
  
+ Updated figures widths and heights.

Version 0.1.2: June 2, 2023
-------------------------------------------------------------------------------

General:

+ Lineage report. Added parameters: `tips`, `traits`. All trees are saved to a .pdf
  and exported in graphml format.
  
+ Find threshold report. Added parameters: `findthreshold_method`, 
  `findthreshold_model`, `findthreshold_edge`, `findthreshold_cutoff`, 
   `findthreshold_spc`.
  
+ Define clones report. Limit the size of UpSet plots to 31 sets. 31 is the
  largest size allowed by `ComplexHeatmap::make_comb_mat`.
  
+ Create single page, self contained reports.

Bug fixes:

+ Fixed bug in collapse duplicates that caused the function to fail when all 
  values in d_call were NA.
  
+ In the define clones report. Added conditional chunk evaluation to chunks of 
  code that don't need to be executed if only light chain data is available. 
  
+ In the find threshold report. Skip distance plots and findThreshold if all
  distance values are NA and show a message.
  

Version 0.1.1: March 8, 2023
-------------------------------------------------------------------------------

Bug fixes:

+ Added the field `cell_id` to the set of selected columns used to subset the 
  input repertoire in the find threshold report.

General:

+ Use plotly in clone size plots.

+ Resize abundande plots.
 

Version 0.1.0: February 28, 2023
-------------------------------------------------------------------------------

Bug fixes:

+ Fixed a bug in collapse duplicates report, where it was trying to select columns
  that sometimes did not exist.

Breaks:

+ Renamed param `skip_overlap` to `skip_convergence` in the Define Clones report.

General:

+ Added dependencies: ComplexHeatmap, plotly
