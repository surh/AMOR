# AMOR 0.3-2 (dev)
Code review: bug fixes, less duplicated code and faster internals. No new
functionality.

1. **Possible breaking change:** `get_tax_level` (and so `collapse_by_taxonomy`
and `taxogram`) now treats `sepchar` as a literal string instead of a regular
expression. Separators like `"|"` (e.g. MetaPhlAn) or `"."` now work; escaped
separators like `"\\|"` must be replaced by the plain character.
2. **Possible breaking change:** `create_dataset` now rejects missing values
(`NA`) in `Tab`, naming the affected samples. Previously they were accepted,
but `clean` (and so `filter_dataset` and `subset_dataset(clean = TRUE)`)
failed with an unclear error. `read_dataset` on a table with blank or "NA"
counts now stops with this error.
3. `read_dataset` no longer converts metadata or taxonomy columns to logical
when their values would change (e.g. a column of "F" or "T" codes stays
character), as already documented. "TRUE"/"FALSE" columns are still logical.
4. `read_dataset` now skips comment lines before the header of "tsv" and
"csv" tables and of `map_file`, instead of failing with an unclear error.
5. `print.Dataset` no longer prints `NA` and warnings for a Dataset without
taxa, and only adds "..." when there are more than five IDs.
6. The default methods of `plotgg`, `collapse_by_taxonomy`, `pool_samples`,
`rarefaction`, `subset_dataset`, `heatgg`, `plotgg_rankabun`, `taxogram` and
`write_dataset` share one internal helper to build a Dataset from a tibble or
matrix, with the same error message for matrices without names.
7. `plotgg.PCA` and `plotgg.PCO` use `theme_blackbox`, and `normalize` uses
the common check for Map variables (its error when the Dataset has no Map is
reworded). `print.summary.PCA` and `print.summary.PCO` share one internal
printer. Minor internal cleanups in `read_dataset` and `write_dataset`.
8. `collapse_matrix` uses `rowsum` when `FUN = sum` (the default), which is
much faster for large tables and gives identical results. This also speeds up
`collapse_by_taxonomy`, `pool_samples`, `taxogram` and `plotgg_rankabun`.
9. `rarefaction` is faster and uses less memory. Results are identical to
previous versions for the same seed.
10. Regression tests for the fixes above.

# AMOR 0.3-1
1. Updating zenodo badge.
2. Updating TODO list.
3. Replaced Travis CI with GitHub Actions R-CMD-check workflow (r-lib/actions).
4. Added covr test coverage report and badge via GitHub Actions.
5. Package now requires R >= 4.0.0 (dependencies no longer support R 3.x).

# AMOR 0.3-0
**Breaking change:** Dataset objects are now built from tibbles with explicit
ID columns instead of row names. Only `create_dataset` and its accessors,
`beta_diversity`, `clean`, `collapse_matrix`, `get_tax_level`,
`collapse_by_taxonomy`, `find_good_samples`, `find_measurable_taxa`,
`filter_dataset`, `heatgg`, `normalize`, `PCA`, `PCO`, the `plotgg`
methods for them, `taxogram` (formerly `phylogram`), `plotgg_rankabun` and
`plotgg.Dataset` (formerly `plotgg_taxon` and `plotgg_var`), `pool_samples`,
`rarefaction`, `read_dataset` and `write_dataset` (formerly `read.am` and
`write.qiime`), `site_diversity`, `compare_site_diversity`, `total_richness`
and `subset_dataset` (replacing `remove_samples`, `remove_taxons` and
`subset.Dataset`) have been updated so far.

1. `create_dataset` now stores `Tab`, `Map` and `Tax` as tibbles. `Tab` and
`Tax` require a `taxon_id` column, and `Map` a `sample_id` column. IDs are
checked for missing and duplicated values, and sample/taxon sets must match
across tables. `Map` and `Tax` rows are reordered to follow `Tab`.
2. Legacy inputs (row-named matrix/data.frames) are converted with a message.
3. New `Meta` argument and `Dat$Meta` accessor, synonyms of `Map`. The
metadata is stored only once.
4. `samples`, `taxa` and `variables` work with the new ID columns.
5. Example data `Rhizo`, `Rhizo.map` and `Rhizo.tax` converted to tibbles
and documented. `Rhizo.tax` replaces the `ID` column with `taxon_id`.
6. Fixed `print.Dataset` reporting only one taxon when several are tied.
7. Removed `matrix_glm`, `matrix_glmNB` and `bootstrap_glm`, together with
their `summary` and `print` methods. Might break backwards compatibility.
`MASS` is no longer a dependency. The last version with these functions is
https://github.com/surh/AMOR/tree/8b17ae14b0341bbd15b5f8e7ed2c44b2ab3d0864
8. `beta_diversity` is now a generic function with a `Dataset` method. The
default method also accepts a tibble in the `Tab` format (`taxon_id` column
plus one numeric column per sample). The returned `dist` object is labelled
with the sample names.
9. `clean` works with tibble-based Datasets. Its example no longer depends on
`remove_samples` and `remove_taxons`.
10. `collapse_matrix` was rewritten in base R (`apply`/`tapply`) and moved to
`R/collapse.r`. It now errors on missing values in `groups` instead of
crashing, keeps the group name when everything collapses into a single group,
and drops unused factor levels. `plyr` is no longer a dependency.
11. `get_tax_level` is now a generic function. It accepts a Tax tibble, a
Dataset, or a character vector of taxonomy strings, always returns a character
vector, and returns `"unclassified"` for missing taxonomy.
12. `collapse_by_taxonomy` is now Dataset-first. The Dataset method always
returns a Dataset (previously a matrix when there was no `Map`). Its `Tax` has
the group names as `taxon_id`, keeps the original Tax columns that are constant
within groups, and holds the truncated `Taxonomy` when collapsing by level.
`Group` can now be a vector without a Tax. The default method accepts a Tab
tibble or a matrix, checks consistency with `create_dataset`, and returns the
collapsed table in the same format it received. Might break backwards
compatibility.
13. `measurable_taxa` was renamed to `find_measurable_taxa`.
`measurable_taxa` (and the already deprecated `findGoodOTUs`) still work with
their old behaviour, but emit a deprecation warning and will be removed in a
future version. `findGoodSamples` is now exported, also deprecated in favour
of `find_good_samples`. See `?"AMOR-deprecated"`.
14. `find_good_samples` and `find_measurable_taxa` are now generic utilities
that accept a Dataset, a Tab tibble or a matrix, and return a logical vector
named by sample or taxon. `find_measurable_taxa` no longer has `table` and
`clean` arguments, and returns an all-`FALSE` vector instead of `NULL` when no
taxon passes. Arguments are validated, and a stray `print` in method `AbsProp`
was removed.
15. `find_good_samples` now keeps samples with at least `min_counts` counts
(`>=`, previously `>`), matching its documentation, and `min_counts` defaults
to 1. Might break backwards compatibility.
16. New `filter_dataset` function that removes samples with
`find_good_samples` and then taxa with `find_measurable_taxa` (computed on the
remaining samples), optionally followed by `clean`. All parameters of both
functions can be set, and either filter can be turned off.
17. Fixed broken `@aliases` in `find_good_samples` documentation, which
created a duplicated `samples` help alias.
18. `heatgg` works with tibble-based Datasets. The Dataset method does the
work; the default method accepts a Tab tibble or a matrix, checks it against
`Map` with `create_dataset`, and calls it. `Map` is now optional.
19. `heatgg` uses `trans = "log1p"` (log(1 + x)) by default instead of `"log"`,
so zero counts are drawn with the lowest colour instead of blank tiles and no
longer produce warnings. The legend title now shows the transformation (e.g.
"Abundance (log1p)"), and `log1p` legends use 0, 10, 100, ... as breaks. Might
change the look of existing plots.
20. `heatgg` has a new `order.taxa.by` argument ("abundance" or
"prevalence"); `order.samples.by` accepts several variables; and samples keep
their Dataset order by default (previously alphabetical). Combining an
ordering or faceting with clustering of the same dimension is now an error
instead of being silently ignored.
21. `heatgg` can cluster only samples or only taxa
(`cluster = "samples"`/`"taxa"`; `TRUE`/`FALSE` still work). Clustered heatmaps
are now combined with `cowplot` and returned as a single plot that can be
printed or saved with `ggsave`. The `heatggclus` class and its `print` method
were removed. Might break backwards compatibility.
22. `heatgg` uses `tidyr::pivot_longer` instead of `reshape2::melt`, and no
longer uses ggplot2 functions deprecated in ggplot2 4.0 (`aes_string`,
`facet_grid(facets = )`, `trans =`). `tidyr` and `cowplot` were added to
Imports and ggplot2 >= 3.5.0 is required.
23. `heatgg` accepts `distfun = beta_diversity` to cluster with Bray-Curtis
dissimilarities (applied to rows automatically), and gives a clear error when
the distances contain missing values (e.g. two taxa without counts). New
`hclust.method` argument passed to `hclust` (default "complete", as before).
Facets that split samples by rows (e.g. `fraction ~ .`) can now be combined
with `cluster = "taxa"`.
24. `normalize` works with tibble-based Datasets. By default (`norm = NULL`)
it now divides each sample by its total abundance, giving relative
frequencies; `norm` can also be the name of a numeric Map variable or a
numeric vector. It no longer multiplies by 100: use the new `scale` argument
(e.g. `scale = 100` for percentages). Zero or missing normalization values
give an error naming the samples. Might break backwards compatibility.
25. `PCA` and `PCO` work with tibble-based Datasets, and also accept a Tab
tibble or a matrix (and `PCO` a `dist` object). `PCO` accepts
`distfun = beta_diversity` for Bray-Curtis ordinations, and gives a clear
error when distances are missing. `PCA` returns all components by default
(`dim = NULL`), keeps matrices when `dim = 1`, and gives a clear error for
constant taxa with `cor = TRUE`. The `dim` argument is validated in both.
26. New `print` methods for `PCA` and `PCO` objects, and `summary`/`print`
methods accept `...`.
27. `plotgg.PCA` and `plotgg.PCO` work with tibble metadata (matched by
`sample_id`), check that components and aesthetic variables exist, and use
the current ggplot2 API (`.data`, `linewidth`, no `aes_string` or
`require(grid)`). They now live in `R/PCA.r` and `R/PCO.r`, and
`plotgg.site.diversity` in `R/site_diversity.r`.
28. The `plotgg` generic is now `plotgg(x, ...)` and its help page lists all
its methods with links. The first argument of `plotgg.site.diversity` was
renamed from `sitediv` to `x`. Might break backwards compatibility.
29. `theme_blackbox` uses `linewidth` instead of the deprecated `size`, and no
longer draws the panel border around legend keys.
30. `phylogram` was renamed to `taxogram`. `phylogram` still works, passing
all its arguments to `taxogram`, but emits a deprecation warning and will be
removed in a future version (see `?"AMOR-deprecated"`).
31. `taxogram` works with tibble-based Datasets. The Dataset method does the
work; the default method accepts a Tab tibble or a matrix, plus optional
`Map` and `Tax`, and builds a Dataset with `create_dataset`, which checks that
they are consistent. New `level`, `Group` and `sepchar` arguments collapse taxa
with `collapse_by_taxonomy` before plotting, and `ntaxa` also uses it to
group the less abundant taxa into `other_name`.
32. `taxogram` stacks and lists taxa by decreasing total abundance, with
`other_name` last, and shows samples in the Dataset order (previously
alphabetical). The plot data always includes the Map variables, so facets can
be added later. Facet variables are checked, and `facet` without `Map` is now
an error instead of being silently ignored. Only the x-axis labels are
rotated. Might change the look of existing plots.
33. `taxogram` uses `tidyr::pivot_longer` and `geom_col` instead of
`reshape2::melt`, `aes_string` and `geom_bar(stat = "identity")`.
34. `plotgg_rankabun2` was merged into `plotgg_rankabun`: Poisson intervals
are now an option, `poisson_ci = TRUE`. `plotgg_rankabun2` still works, calling
`plotgg_rankabun(..., poisson_ci = TRUE)`, but emits a deprecation warning and
will be removed in a future version (see `?"AMOR-deprecated"`). Its
`sample.id.name` argument is ignored.
35. `plotgg_rankabun` works with tibble-based Datasets. The Dataset method
does the work; the default method accepts a Tab tibble or a matrix, with an
optional `Map`, and builds a Dataset with `create_dataset`.
36. The confidence level of the Poisson intervals can be chosen with
`conf_level` (previously always 95%), and the interval with `ci_method`:
`"exact"` (default, same as `poisson.test`) or `"normal"` (the old normal
approximation, now truncated at 0 instead of going below 0). Intervals
require counts and `FUN = mean`, and also work without `groupby` (one per
sample). Might change the look of existing plots.
37. `plotgg_rankabun` shows the rank of each taxon on the x-axis instead of
an unreadable axis of taxon names, which are kept in the plot data. All lines
share the same ranking: by the `sortby` group (or sample), or else by `FUN`
over all samples. `groupby` now works without `sortby` (previously ignored),
and the Map variables in `groupby` and the values in `sortby` are checked.
Might break backwards compatibility.
38. `plotgg_rankabun` uses `collapse_matrix` instead of `pool_samples`, and
`tidyr::pivot_longer` and `.data` instead of `reshape2::melt` and
`aes_string`. Hardcoded column names in the old `plotgg_rankabun2`, which
made it fail unless `groupby = "fraction"`, are gone.
39. New `plotgg` method for Datasets, `plotgg.Dataset`, which merges
`plotgg_taxon` and `plotgg_var`: `plotgg(Dat, taxon = )` plots the abundances
of a taxon and `plotgg(Dat, variable = )` a numeric Map variable. The
x-axis variable is now called `x_var` (the generic's `x` is the object), and
the y-axis label is the taxon ID or variable name by default (`ylab` changes
it). A new `plotgg.default` method takes an abundance table (tibble or
matrix) plus its required `Map`, and builds a Dataset with `create_dataset`.
Abundances are matched to the metadata by `sample_id`.
40. `plotgg_taxon` and `plotgg_var` still work, passing their arguments to
`plotgg`, but emit a deprecation warning and will be removed in a future
version (see `?"AMOR-deprecated"`). `plotgg_var` still accepts a metadata
table alone. `plotgg_taxon` keeps its old "Abundance" y-axis label.
41. The new `plotgg.Dataset` can draw violins (`geom = "violin"`) instead of
boxplots, and the points are optional (`points = FALSE`). Their position and
look can be changed with `jitter.width`, `dodge.width`, `point.size` and
`point.shape`, which default to the old values. `x_var` can be left out to
show all samples in one group. Without `col`, it no longer shows a spurious
"black" fill legend. It uses `.data` and `linewidth` instead of
`aes_string` and `size`.
42. The `plotgg` help page lists the new Dataset method, and the
`create_dataset` help has plotting examples.
43. `pool_samples` works with tibble-based Datasets and always returns a
Dataset (previously a matrix unless the Dataset had `Tax` or
`return.dataset = TRUE`). Its `Map` has the group names as `sample_id`,
plus the original Map columns that are constant within groups (e.g. the
grouping variable), and its `Tax` is kept. `return.dataset` was removed (it
is ignored with a warning). The default method accepts a Tab tibble or a
matrix, with optional `Map` and `Tax`, and builds a Dataset with
`create_dataset`. Column numbers in `groups` now count the `sample_id`
column, as in `collapse_by_taxonomy`, and missing values in `groups` give an
error. Might break backwards compatibility.
44. `pool_samples` is documented as the complement of `collapse_by_taxonomy`
(pooling samples instead of taxa); both use `collapse_matrix`.
45. `rarefaction` works with tibble-based Datasets and always returns a
Dataset; the default method accepts a Tab tibble or a matrix (previously
only a matrix, returning a matrix), with optional `Map` and `Tax`. It gives
clear errors for non-count data, invalid `sample` values, and samples with
fewer counts than the sample size (naming them). The same seed gives the
same result as before. Might break backwards compatibility.
46. New `read_dataset` and `write_dataset` replace `read.am` and
`write.qiime`, which still work but emit a deprecation warning and will be
removed in a future version (see `?"AMOR-deprecated"`). `read.am` keeps its
old arguments, including `simplify`.
47. `read_dataset` reads tibble-based Datasets from QIIME 1 and QIIME 2
(tables exported with `biom convert --to-tsv`, the default format "qiime"),
plain tsv/csv, mothur (`.shared`, with `label` to choose a cutoff) and DADA2
(sequence tables as `.rds` or text) files. Optional `tax_file` (QIIME 2
`taxonomy.tsv`, mothur `.cons.taxonomy`, DADA2 `assignTaxonomy` output or
any table) and `map_file` (QIIME 2 or QIIME 1 metadata, or any table) add
`Tax` and `Map`. Taxonomy columns in the table are detected automatically,
taxonomy strings are cleaned (spaces after ";" and mothur confidence values
removed), and IDs are always read as character. Extra taxa or samples in
the taxonomy or metadata files are dropped with a message.
48. `write_dataset` writes Datasets (or Tab tibbles/matrices) in "qiime"
(default), tsv, csv and mothur formats, optionally with the taxonomy as a
column (`taxonomy = TRUE`) and with `tax_file` and `map_file`, in formats
that QIIME 2 and mothur can import and that `read_dataset` reads back
unchanged. The "qiime" header is now "# Constructed from biom file"
(previously "# QIIME v1.3.0 OTU table"). Native QIIME 2 `.qza` and BIOM
files are not supported yet.
49. `site_diversity` and `compare_site_diversity` work with tibble-based
Datasets, and their default methods accept a Tab tibble or a matrix (plus
`Map`), building a Dataset with `create_dataset`. They return tibbles of
class `site.diversity`, with the same columns as before, and the same seed
gives the same results as before. `site_diversity` is now a generic, and its
`factor` and `group` arguments are optional (all samples are used, as group
"all"). `compare_site_diversity` now works with character Map columns
(previously it failed unless the column was a factor) and skips samples with
missing values. Arguments, groups and the output of `divfun` are checked.
50. `plotgg.site.diversity` now uses its `p` argument for the interval
(previously always 95%). The ribbon is drawn under the line without an
outline, the axes are labelled, and `p` and the input are checked.
51. `total_richness` accepts a Dataset, a Tab tibble or a vector (one
sample) besides a matrix. The examples of the diversity functions show a
Shannon diversity function that does not need `vegan`.
52. New `subset_dataset` function to keep the samples that meet a condition
on their metadata (`samples`, evaluated in `Map`) and/or the taxa that meet a
condition on their taxonomy (`taxa`, evaluated in `Tax`), in one call.
Conditions can give logical vectors (`NA` counts as `FALSE`) or the IDs to
keep; `sample_id` and `taxon_id` can always be used, and inverting a
condition removes samples or taxa. Options `drop` (drop unused factor levels)
and `clean` (apply `clean`). It is Dataset-first, and its default method
builds a Dataset from a Tab tibble or matrix with optional `Map` and `Tax`.
53. `subset.Dataset` now calls `subset_dataset`, so `subset(Dat, ...)` works
with tibble-based Datasets and can also select taxa. Its second argument is
now called `samples` (`subset =` is still accepted), and it accepts `...`.
54. `remove_samples` and `remove_taxons` still work, but emit a deprecation
warning and will be removed in a future version; use `subset_dataset` with
an inverted condition (see `?"AMOR-deprecated"`).
55. New "Getting started with AMOR" vignette (`vignette("AMOR")`), a short
first analysis of the example data: creating and filtering a Dataset, PCoA,
taxogram, heatmap, alpha diversity, site diversity and plots of individual
taxa. It is also the "Get started" page of the website
(https://surh.github.io/AMOR).
56. `taxogram` no longer leaves empty space in the legend when there are
fewer taxa than `nrow.legend`; with ggplot2 4 the legend could be cut off.
57. Fixed matrix checking in `collapse_by_taxonomy`, `pool_samples`,
and `rarefaction` (Issue https://github.com/surh/AMOR/issues/32).

# AMOR 0.2-2
1. Updated `collapse_matrix`to work with R version 4+ which now always defines
matrices as type of array (Issue https://github.com/surh/AMOR/issues/32).

# AMOR 0.2-1
1. Fixed phylogram when Map has multiple columns (Issue https://github.com/surh/AMOR/issues/28).

# AMOR 0.2-0
1. Added support in subset.Dataset for when only one sample remains.
2. Added travis CI build testing (Issue https://github.com/surh/AMOR/issues/6)
3. Fixed bug with plotgg_rankabun caused by update of pool_samples. Added
option to force return of a dataset object from pool samples.
4. Fixed bug with plotgg_rankabun2 caused because some columns of the
aggregated dataset became tables instead of vectors.
5. Moved functions out of AMOR.r into their own files and removed
unecessary functions. Might break backwards compatibility.
6. Removed functions that identify samples for rarefaction.
This has been deprecated since rarefaction is not recomended
to deal with uneven sampling. Might break backwards compatibility.
7. Eliminated summarizeOTUDistribution. Never implemented.
8. Removed normalizeSample function. Might break backwards compatibility.
9. Roxygen documentation and examples for get_tax_level.
10. Removed read.pool function. Might break backwards compatibility
11. Documentation and examples for write.qiime.
12. Roxygen2 documentation for bootglm and associated methods.
13. Homgenizing method variable names for PCA and PCO. Might break
backwards compatibility.
14. Moving documentation to roxygen2 for functions beta_diverstity,
clean, create_dataset, find_good_samples, findGOODSamples, matrix_glm,
matrix_glmNB, plotgg_rankabun2, plotgg_rankabun, phylogram,
plotgg_taxon, plotgg_var, rarefaction, remove_samples,
remove_taxons, site_diversity, compare_site_diversity and
total_richness. (Issue https://github.com/surh/AMOR/issues/4)
15. Switched theme_blackbox to a function and added roxygen documentation.
Might break backwards compatibility.
16. Added codecov support (Issue https://github.com/surh/AMOR/issues/7)

# AMOR 0.1-2
1. Fixed bug introduced on previous release regarding in remove_samples.

# AMOR 0.1-1
1. Fixed bug in remove_taxons, it now works correctly when only one
sample or taxon remains.
2. Fixed bug in remove_samples, it now works correclty when only
one sample or taxon remains.

# AMOR 0.1-0
1. Fixed error in summary.PCO. It required an object called Dat.pco
2. Added fill option to plotgg. Included in documentation
3. Added option to collapse_by_taxonomy with a custom factor
4. Fixed bug in collapse_by_taxonomy.Dataset so now it can take no group
5. collapse_matrix now uses plyr instead of apply functions. This allows for
consistent return of matrix with dimension names when the grouping factor
contains one level (Issue https://github.com/surh/AMOR/issues/10). This breaks
backwards compatibility. Roxygen2 documentation for collapse_matrix
7. Updated pool_samples. Changed naming conventions of parameters,
and removed the option to return a Dataset object from default method. These
changes break backwards compatibility. Pool samples can also now take a vector
or grouping factor. Updated and moved documentation to
roxygen2 and updated examples (Issue https://github.com/surh/AMOR/issues/11).

# AMOR 0.0-15
1. Adding samples & taxa functions
2. Fixed glitch in clean when only one variable in map
3. Mainteinance for heatgg function. Now there is an appropriate class and print method for when
clusering is used. Also documentation was moved to roxygen and updated. Old code was removed.
4. plotgg mainteinance. Now plots proportion of variance in the indicated axis, and value of PCO
function now has dimension names in the points variable.
5. Created variables function, and updated documentation for samples & taxa.
6. Mainteinance to the basic Dataset functions. Moved some functions from AMOR.r to create_dataset.r,
and added a Dataset print method.
7. Added simplify option to read.am
8. Replaced findGoodOTUs with measurable_taxa function.

# AMOR 0.0-14
1. Added space option to phylogram
2. Set width in geom_bar of phylogram to 1.
3. Added summary and print methods for PCA and PCO
4. Continued switching documentation to roxygen
5. Added README

# AMOR 0.0-13
1. Added subset.Dataset method.
2. Changed clean function, now it cheks that all the entries in a row/column are equal to zero to remove. Slighlty slower but more general.

# AMOR 0.0-12
1. read.am always returns a Dataset object. Documented
2. Added Dataset method for write.qiime and homogenized variable names. Documented

# AMOR 0.0-11
1. fixed glitched where MASS package was not being loaded and one couldn't use the matrix_glmNB function.
2. remove_samples now applies droplevels by default, and can be turned of by the user.
3. Added functions plotgg_var and plotgg_taxon which make boxplots of a variable in the mapping file or a taxon in the abundance matrix.
4. Now the pool_samples function return Dataset objects
5. Added plotgg_rankabun function and Dataset methods.
6. Also added experimental function plotgg_rankabun2
7. Improved phylogram function to return only plot and now it can also take an argument for showing only the top n taxa, and collapsing the rest. Also added Datast method for it.
8. Fixed glitch in PCA function. Totvar was not being calculated
9. Fixed glitch in remove_samples functiin, now it can handle Dataset onjects with NULL map.
10. Added ggdendro dependency which is required for the heatgg function
11. Addedd heatgg function with support for sample faceting and 2D clustering.
12. Added site_diversity functions and a plotgg method for it.

# AMOR 0.0-10
1. fixed bug in pool_samples. The test set was always being used.
2. read.am returns a dataset object if taxonomy is passed.
3. Fixed glitch in collapse_by_taxonomy help

# AMOR 0.0-9
1. Changed the PCA function, now it does not call pca from labdsv, but prcomp directly.
2. Changed PCO function, now it does not call pco, but cmdscale directly.
3. Fixed plotgg.PCA so that it returns all the data (including biplot) in the main object
4. Created PCO method for plotgg
5. Created clean, remove_samples and remove_taxons functions and docummented them.
6. Added Rhizo.tax as data distributed with the package
7. Added collapse_matrix functiona and documented it
8. labdsv now is suggested but not required. vegan is suggested as well.
9. Added collapse_by_taxonomy and documentation.
10. Added pool_samples and documented
11. Updated create_dataset to make both Map and Tab optional

# AMOR 0.0-8
1. Added matrix_glmNB function
2. Change pca and pco functions to PCA and PCO so they don't interfere with labdsv.
They are just wrappers for the labdsv functions. Documented both.
3. Function PCA was modified so that the pca object returned by its Dataset method contains
Map and Tax slots.
4. plotgg generic function and plotgg.pca method created
5. Changed rrarefy function to rarefaction, and also altered so the columns are samples
now. Created S3 method for Dataset objects and documented.

# AMOR 0.0-7
1. Important mainteinance to matrix_glm and bootstrap_glm.
2. Docummentation improved (read.am, write.qiime)
3. Added data Rhizo and Rhizo.map
4. Added PCA and PCoA methods for Dataset objects. Relies ehavily in the labdsv package
5. Updated matrix_glm to take ... argument and pass it to glm. bootstrap_glm was modified
accordingly.
6. Updated matrix_glm to take return design matrix X.
7. Updated docummentation

# AMOR 0.0-6
1. Added create_dataset() function which defines the "Dataset" class
2. Added the matrix_glm methods, and documentation. Includes a summary
method and a print method for the summary.
3. Added the bootstrap_glm methods, and documentation. Includes a summary
method and a print method for the summary.
4. Expanded documentation

# AMOR 0.0-5
1. Fixed bug for specifying the number of rows in the legend.

# AMOR 0.0-4
1. Reorganized functions into files according to general purpose.
2. Added an option to specify the maximum number of rows in the legend
of the function phylogram.
3. Added function beta_diversity, which calculates Bray-Curtis dissimilarity
so we don't need the vegan function anymore.
4. Removed vegan from the list of dependencies.
