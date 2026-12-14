# PROSECCO

**PRO**jection and **SE**lection of globular **C**luster **C**andidates and **O**utliers — version 0.5.0

PROSECCO selects extragalactic globular cluster (GC) candidates from a multi-band photometry catalogue. It projects the catalogue values (magnitudes, colours, etc.) into an auxiliary space with PCA, MLPCA or UMAP. Then it picks the untagged objects that look like a reference sample of confirmed GCs in that space. The selection uses statistical matching, as in R's MatchIt.

**Authors:** Rafael S. de Souza, Nicholas Schweder-Souza and Pedro dos Santos-Lopes

**Documentation:** https://prosecco.readthedocs.io · **Source code:** https://github.com/E-A-T-galaxies-group/prosecco

---

## How it works

1. **Read the catalogue.** The input is a CSV file or a pandas DataFrame. It needs the value columns and a reference column (`ref` by default) where confirmed GCs are flagged with `1`. If you have magnitudes but no colours, `make_colors` builds the colours first, and `make_color_errors` their errors.
2. **Handle missing values.** Objects with more than `max_missing` missing values are removed, and so are objects with every value missing. The rest of the gaps are filled in with MissForest. If you give error columns, their gaps are filled in too. After `make_colors`, which imputes the magnitudes itself, there is nothing left to remove or impute (see [Building colours from magnitudes](#building-colours-from-magnitudes)).
3. **Build the auxiliary space** with one of these methods:
   - **PCA**: standard principal component analysis.
   - **MLPCA**: maximum-likelihood PCA. It uses the uncertainties to remove noise from the data, then runs a PCA on the cleaned data.
   - **UMAP**: a non-linear embedding.
4. **Choose the dimensions.** You can set a fixed number with `n_dims`. Otherwise PROSECCO uses the fewest components that reach `explained_variance` (99% by default). For UMAP, the number of dimensions is the number of principal components a PCA of the same data needs to reach that variance.
5. **Plot the variance.** PROSECCO plots the cumulative explained variance, with the number of dimensions used marked.
6. **Select.** Each untagged object is matched to the reference objects in the auxiliary space and gets a weight. Untagged objects with a weight above `weight_cut` are labelled as candidates.
7. **Plot the selection.** PROSECCO plots the sample, the candidates and the confirmed GCs in the first two dimensions. Both plots are shown by default, and you can hide or save them.
8. **Build the equations.** For PCA and MLPCA, PROSECCO writes the equations of every component used as combinations of the input variables, prints the first two, and can save them all as a CSV table.
9. **Output.** The function returns the catalogue with the new coordinates, the weights and the labels. It can also save the result as a CSV, the plots as PDFs and the equations as a CSV table, all named after the output catalogue.

---

## Installation

```bash
pip install prosecco
```

This installs PROSECCO and all its dependencies.

To install the latest version from GitHub instead:

```bash
git clone https://github.com/E-A-T-galaxies-group/prosecco.git
cd prosecco
pip install .
```

`pip install .` reads `pyproject.toml` and installs the same dependencies.

### Dependencies

| Package | Used for |
|---|---|
| `numpy` | arrays and numerical work |
| `pandas` | reading, handling and writing the catalogue |
| `scipy` | the SVD inside MLPCA |
| `scikit-learn` | PCA and the nearest-neighbour (euclidean) matching |
| `matplotlib` | the cumulative explained variance and projection plots |
| `umap-learn` | `method='UMAP'` |
| `missforest` | imputing missing values, when `max_missing > 0` |
| `lightgbm` | needed by `missforest`, which does not install it itself |
| `pymatchit-causal` | matching with distances other than the default `'euclidean'` (imported as `pymatchit`) |

To install them by name, use:

```bash
pip install numpy pandas scipy scikit-learn matplotlib umap-learn missforest lightgbm pymatchit-causal
```

**pymatchit** is the Python port of R's MatchIt, used for matching distances other than the default `'euclidean'`, such as `distance='glm'`. Its package name is `pymatchit-causal`, and it is imported as `pymatchit`. Don't install the package called `pymatchit`: that one is an unrelated URL router.

---

## Quick start

```python
import prosecco

catalogue = prosecco.prosecco(
    'catalogue.csv',
    ['u-g', 'u-r', 'u-i', 'g-r', 'g-i', 'r-i'],
    save=True,                      # writes catalogue_output.csv
    save_plot=True,                 # writes catalogue_cumulative_explained_variance.pdf
)                                   # and catalogue_PC1_vs_PC2.pdf; both plots are also shown

catalogue['labels'].value_counts()
```

### More examples

PCA with a chosen variance threshold, allowing up to 2 missing values per object:

```python
values = ['u-g', 'u-r', 'u-i', 'g-r', 'g-i', 'r-i']

catalogue = prosecco.prosecco('catalogue.csv', values,
                              method='PCA',
                              explained_variance=0.99,   # or n_dims=3
                              max_missing=2,
                              save=True)
```

MLPCA, which needs the uncertainties as the third argument:

```python
errors = ['err_u-g', 'err_u-r', 'err_u-i', 'err_g-r', 'err_g-i', 'err_r-i']

catalogue = prosecco.prosecco('catalogue.csv', values, errors, method='MLPCA')
```

UMAP with a fixed number of dimensions and a seed, so the results can be reproduced:

```python
catalogue = prosecco.prosecco('catalogue.csv', values,
                              method='UMAP', n_dims=3,
                              n_neighbors=50, min_dist=0.1,
                              random_state=42)
```

A DataFrame already in memory (it is not modified). To save the result, you must give an output name:

```python
import pandas as pd

df = pd.read_csv('catalogue.csv')
result = prosecco.prosecco(df, values, output_catalogue='my_result.csv')
```

---

## Building colours from magnitudes

If your catalogue has magnitudes but no colours, `make_colors` builds every colour from the magnitude columns you name. Each pair of magnitudes gives one colour, in the order you list them, and the colour is the first magnitude minus the second. With `g`, `i` and `r` you get `g-i`, `g-r` and `i-r`; `i-g` is not added, because it is just `g-i` with the opposite sign.

```python
import prosecco

magnitudes = ['euclid_Y', 'euclid_J', 'euclid_H', 'fds_u', 'fds_g', 'fds_r', 'fds_i', 'des_z', 'des_y']
catalogue, colors = prosecco.make_colors('catalogue.csv', magnitudes, max_missing=2)

result = prosecco.prosecco(catalogue, colors, output_catalogue='catalogue_output.csv')
```

`make_colors` works in three steps:

1. **Remove sources.** Sources with more than `max_missing` missing magnitudes are removed. The default, `None`, keeps every source.
2. **Impute magnitudes.** The missing magnitudes of the sources kept are filled in with MissForest. Sources with every magnitude missing are removed, since there's nothing to impute them from.
3. **Build colours.** The colours are built from the filled-in magnitudes, so every colour of every source kept exists.

It prints a report of the missing magnitudes and of the imputation. The names of the new columns are returned, not printed:

```text
========================= Missing magnitudes =========================
Missing magnitudes per source (3000 sources, 9 magnitudes):
  0 missing: 1836 sources  [kept]
  1 missing: 987 sources  [kept]
  2 missing: 133 sources  [kept]
  3 missing: 24 sources  [removed]
  4 missing: 15 sources  [removed]
  5 missing: 2 sources  [removed]
44 sources removed for having more than 2 missing magnitudes; 2956 remain

==================== Imputation of the magnitudes ====================
Imputing 1253 missing magnitudes of 1120 sources with MissForest
The magnitudes themselves keep their missing values; the column 'imputed_magnitudes' lists the ones filled in for each source

```

Because no colour is missing, `prosecco` keeps every source `make_colors` kept, with no setting needed. It doesn't impute anything either, and its "Missing values" step says so:

```text
max_missing=0, carried over from make_colors: it imputed the missing magnitudes, so no colour is missing.
```

It returns two things:

- **`catalogue`:** the catalogue without the removed sources. At the end it has an `imputed_magnitudes` column, then the colour columns.
- **`colors`:** the list of the new column names, ready to pass to `prosecco` as the value columns.

### Imputed magnitudes

- **Originals untouched.** The magnitude columns keep their missing values, so your original measurements stay as they were. Only the colours use the filled-in values.
- **Which ones were imputed.** The `imputed_magnitudes` column lists, for each source, the magnitudes that were filled in, separated by `;`. For example, `fds_u;des_y`, or empty for a source with none. To find sources with imputed photometry, use `catalogue['imputed_magnitudes'] != ''`.
- **Why magnitudes and not colours.** Imputing the magnitudes keeps the colours of a source consistent with each other: (Y−J) + (J−H) is exactly (Y−H). Imputing 36 colours one by one wouldn't guarantee that. It's also faster: 9 columns to impute instead of 36.
- **Accuracy.** In a test with 9 bands where the true values were known, the imputed u−g colours were within about 0.3 mag of the truth, while u−g itself spreads about 1 mag across the sample. How well it works depends on how strongly your bands correlate.
- **Time.** In that test, imputing 3 000 sources took a few seconds. Expect several minutes for tens of thousands of sources.

### Without imputation

With `impute=False`, nothing is filled in, and a colour is missing wherever one of its two magnitudes is missing. Then `prosecco`'s own `max_missing` matters, and it counts missing *colours*, not magnitudes. With N magnitudes, a source missing k of them has N(N−1)/2 − (N−k)(N−k−1)/2 colours missing. For 9 magnitudes (36 colours):

| Missing magnitudes | Missing colours |
|---|---|
| 1 | 8 |
| 2 | 15 |
| 3 | 21 |

You don't have to work this out. `make_colors` stores the number that matches the sources it kept, and `prosecco` uses it automatically when you don't give it a `max_missing` of its own, and says so:

```text
max_missing=15, carried over from make_colors: it kept sources missing up to 2 of 9 magnitudes, which is up to 15 missing colours. Give max_missing to change it.
```

`prosecco` then imputes the missing colours itself, colour by colour. Some notes on this mode:

- **Your own value wins.** If you give `prosecco` a `max_missing`, it uses yours. If yours removes sources that `make_colors` kept, it prints a note saying so.
- **Only for its own colours.** The number is used only when the value columns are colours from `make_colors`. For other columns, the default is 0.
- **Not kept in files.** The number travels with the DataFrame, in `catalogue.attrs`, but is lost if you save the catalogue to a CSV file and read it back. Then give `prosecco` the number yourself, from the table above.
- **Empty rows.** Objects with every value missing are always removed, since there's nothing to impute them from.

### Other details

- **Column names.** The colour names use the full column names, so `mag_g` and `mag_r` give `mag_g-mag_r`.
- **Number of colours.** With N magnitudes you get N × (N − 1) / 2 colours, for example 36 from 9 bands.
- **Input.** The input can be a CSV file or a DataFrame. A DataFrame is not modified; you get a new one back.
- **Errors.** It stops with an error if fewer than two magnitudes are given, a magnitude is repeated, a column is missing or not numeric, `max_missing` is not `None` or a whole number of 0 or more, or a colour column or `imputed_magnitudes` already exists in the catalogue (nothing is overwritten).
- **Printing.** `verbose=False` hides the report and the printed list.

---

## Building colour errors

`make_color_errors` builds the error of every colour from the errors of the magnitudes, for the same pairs and in the same order as `make_colors`. The two lists of names line up, so they can go straight into `prosecco` as value and error columns, for example for MLPCA:

```python
mags = ['u', 'g', 'r', 'i', 'z']
errs = ['err_u', 'err_g', 'err_r', 'err_i', 'err_z']

catalogue, colors = prosecco.make_colors('catalogue.csv', mags)
catalogue, errors = prosecco.make_color_errors(catalogue, mags, errs)

result = prosecco.prosecco(catalogue, colors, errors, method='MLPCA')
```

The error of the colour a−b is √(σ_a² + σ_b²). This assumes the errors of the two magnitudes are independent, which is the usual case for magnitudes measured in different images.

You give it the magnitude names and their error columns, in the same order. The magnitude names only set the names and the order of the colour errors; their values aren't used.

An imputed magnitude has no measured error, so the colour errors that use it stay missing (`make_color_errors` doesn't impute errors). If you pass them to `prosecco`, for example for MLPCA, `prosecco` fills them in with MissForest along with the values. The `imputed_magnitudes` column shows which sources these are.

It prints the same kind of report as `make_colors`, for the missing magnitude errors, and returns the extended catalogue and the list of new column names. `max_missing` works the same way, counting missing magnitude errors, and the default `None` keeps every source.

### Naming the colour errors

`name_format` sets the names, with `{color}` standing for the colour name. The default is `'err_{color}'`. Some options:

| `name_format` | Name for the g−r error | Notes |
|---|---|---|
| `'err_{color}'` (default) | `err_g-r` | Matches the common `err_g` style for magnitude errors. Sorts all the errors together. |
| `'{color}_err'` | `g-r_err` | Each error sorts next to its colour. |
| `'sigma_{color}'` | `sigma_g-r` | Reads as the statistical symbol σ. |
| `'e({a}-{b})'` | `e(g-r)` | The notation used in papers. Fine as a column name, though the parentheses make it awkward to type. |
| `'{err_a}-{err_b}'` | `err_g-err_r` | Built from the error column names. Avoid it: it reads like a subtraction of two errors, which it isn't. |

The placeholders are `{color}` (e.g. `g-r`), `{a}` and `{b}` (the two magnitude names), and `{err_a}` and `{err_b}` (the two error column names). Whatever you choose, keeping the colour name inside the error name, as all but the last option do, makes it easy to match each error to its colour.

---

## Plots

Every run makes two plots, which are shown together at the end of the run.

### 1. Cumulative explained variance

This plot shows how many dimensions the selection needs. It has:

- the cumulative explained variance of each component, drawn as black points joined by a line;
- grey reference lines at 95% (dash-dot) and 99% (dashed);
- a red dotted line for your own choice:
  - with `explained_variance`, the value you gave, labelled `(chosen)`, when it isn't 95% or 99% (for example `97% (chosen)`);
  - with `n_dims`, the variance those dimensions reach, rounded to a whole percentage (for example `82% (n_dims = 2)`). If it rounds to 95% or 99%, no new line is drawn, and the existing line's label says so instead (`99% (n_dims = 4)`);
- a red diamond on the number of dimensions used in the selection.

The plot always shows the principal components, but what they are depends on the method:

| Method | Components plotted |
|---|---|
| `PCA` | the PCs of the values |
| `MLPCA` | the PCs of the de-noised data |
| `UMAP` | the PCs of the values. Their number sets how many UMAP dimensions are used. |

### 2. Projection and selection

This plot shows the result of the selection in two dimensions of the auxiliary space: `PC1` vs `PC2` by default, or `MLPC`/`UMAP` for the other methods. It has:

- the catalogue sources as small silver points;
- the selected candidates as red triangles;
- the confirmed GCs as black stars.

The legend uses your `label_result_name` (made plural, "Candidates") and `label_ref_name`.

**Axis limits.** A few objects with extreme values can stretch the axes and squeeze the rest of the sample into a corner. To avoid that, each axis is centred on the sample median and covers 90% of the catalogue along that axis. The limits are set by the 90% quantile of the distances to the median, so the rarest values fall outside. **All the candidates are always plotted:** if any candidate falls outside those limits, the axis is widened to include it, plus a small margin. The run prints the limits and how many objects and confirmed GCs are left outside them. You can change this:

- `projection_coverage=0.99` shows more of the sample. `projection_coverage=None` shows every object.
- `projection_xlim=(-4, 4)` and `projection_ylim=(-1, 1)` fix the limits of an axis, and replace the coverage limits on that axis. Fixed limits are kept exactly as given, even if some candidates fall outside; the run prints how many.

Since each axis keeps 90% on its own, the plotted region holds somewhat less than 90% of the objects.
 Use `projection_dims` to plot other dimensions, for example `projection_dims=(1, 3)` for PC1 vs PC3. If UMAP has only one dimension (`n_dims=1`), this plot is skipped.

### Showing and saving the plots

By default both plots are shown and not saved. These options change that:

- `show_plot=False` hides the plots.
- `save_plot=True` saves both plots. Their names are built from the output catalogue's name when you give `output_catalogue`, or otherwise from the input catalogue's name (see [File names](#file-names)):
  - `<name>_cumulative_explained_variance.pdf`
  - `<name>_PC1_vs_PC2.pdf` (named after the dimensions plotted)
- `variance_plot_file='name.pdf'` and `projection_plot_file='name.pdf'` save the plots under names of your choice. Giving either name also turns on `save_plot`, and the other plot keeps its default name. The extension sets the format (`.pdf`, `.png`, …).

```python
# default: both shown, not saved
prosecco.prosecco('catalogue.csv', values)

# hide them
prosecco.prosecco('catalogue.csv', values, show_plot=False)

# show them and save them with the default names
prosecco.prosecco('catalogue.csv', values, save_plot=True)

# save them under names of your choice
prosecco.prosecco('catalogue.csv', values,
                  variance_plot_file='figures/PCA_variance.png',
                  projection_plot_file='figures/PC1vsPC2.pdf')

# save them without showing them, e.g. in a batch script
prosecco.prosecco('catalogue.csv', values, save_plot=True, show_plot=False)
```

When the plots are shown but not saved, the run ends with a reminder of how to save them:

```text
The plots were not saved: to save them as .pdf files, set save_plot=True (or give names with variance_plot_file='name.pdf' and projection_plot_file='name.pdf')
```

With a DataFrame as input, give `output_catalogue` (the plot names are then built from it) or both plot file names. With `show_plot=False` and `save_plot=False`, no plots are made.

### Drawing the plots on their own

Both plots are also available as functions. For example, from a result returned by `prosecco`:

```python
from sklearn.decomposition import PCA
from prosecco import plot_cumulative_variance, plot_projection

pca = PCA().fit(X)
fig, ax = plot_cumulative_variance(pca.explained_variance_ratio_, n_used=9,
                                   filename='PCA_variance.pdf')

fig, ax = plot_projection(result['PC1'], result['PC2'],
                          is_ref=result['labels'] == 'Confirmed',
                          is_candidate=result['labels'] == 'Candidate',
                          ref_label='Confirmed (Côté 2003)',   # any legend label
                          xlim=(-4, 4), ylim=(-1, 1),          # or coverage=0.95
                          filename='PC1vsPC2.pdf')
```

---

## Principal component equations

Every PCA or MLPCA run builds the equations of all the components used to build the auxiliary space, as combinations of the input variables. They form a table with two columns:

| dimension | equation |
|---|---|
| PC1 | `0.3423*(u-g) - 0.0833*(u-r) + 0.0329*(u-i) + ... - 0.0337` |
| PC2 | `-0.3100*(u-g) + 0.0116*(u-r) - 0.3751*(u-i) + ... - 0.0403` |
| PC3 | … |

The run prints the first two rows, with each equation cut to 20 characters:

```text
============================= Equations ==============================
Equations of the 4 principal components used, from the input variables.
First 2 of 4, equations cut to 20 characters:
  dimension  equation
  PC1        0.3423*(u-g) - 0.083...
  PC2        -0.3100*(u-g) + 0.01...
The equations were not saved: to save the full table as a .csv file, set save_equations=True (or give a name with equations_file='name.csv')
```

The last line appears only when the equations aren't saved. To save the full table as a CSV file:

```python
# saved as catalogue_PC_equations.csv (or <output name>_PC_equations.csv with output_catalogue)
prosecco.prosecco('catalogue.csv', values, save_equations=True)

# saved under a name of your choice
prosecco.prosecco('catalogue.csv', values, equations_file='results/PC_equations.csv')
```

Read it back with `pandas.read_csv`. The file uses the same `separator` as the catalogues.

PCA subtracts the mean of each variable before projecting. The equations include that step in the constant term at the end, so they can be applied directly to the input values, for example to place new objects in the same space. Each variable name is written in parentheses, so that names containing a minus sign, like `u-g`, stay readable.

A few details:

- **Which components.** The table has every component used in the selection: as many as `explained_variance` or `n_dims` chose.
- **MLPCA.** The file is called `<name>_MLPC_equations.csv`, the dimensions are `MLPC1`, `MLPC2`, …, and the equations apply to the de-noised values.
- **UMAP.** UMAP is non-linear, so it has no equations.
- **Rounding.** Coefficients are rounded to 4 decimals. Values computed from the equations can differ from the `PC1`/`PC2` output columns by about 0.001.
- **DataFrame input.** Give `output_catalogue` (the file name is then built from it) or `equations_file`.

---

## File names

When `prosecco` saves files, the names it builds all come from one base name, so the files of one run stay together:

- **With `output_catalogue`**, the base is the output catalogue's name. `output_catalogue='results/run1.csv'` gives:
  - `results/run1.csv`
  - `results/run1_cumulative_explained_variance.pdf`
  - `results/run1_PC1_vs_PC2.pdf`
  - `results/run1_PC_equations.csv`
- **Without it**, the base is the input catalogue's name: `catalogue.csv` gives `catalogue_output.csv`, `catalogue_cumulative_explained_variance.pdf`, and so on.

A name you give explicitly (`variance_plot_file`, `projection_plot_file` or `equations_file`) always wins, and the other files keep their default names:

```python
prosecco.prosecco('catalogue.csv', values,
                  output_catalogue='results/run1.csv',
                  projection_plot_file='figures/run1_projection.png',   # this one is renamed
                  save_plot=True, save_equations=True)                  # the rest follow run1
```

---

## Printed output

Each step of a run starts with a header line, so the steps are easy to tell apart:

```text
========================= PROSECCO settings ==========================
Dimensionality reduction method: PCA
Selection method: matching

================================ Data ================================
Input catalogue: catalogue.csv
600 objects, 58 of them in the reference sample (ref = 1)
10 value columns:
['u-g', 'u-r', 'u-i', 'u-z', 'g-r',
 'g-i', 'g-z', 'r-i', 'r-z', 'i-z']

=========================== Missing values ===========================
  0 missing values: 505 objects  [kept]
  4 missing values: 93 objects  [kept]
  7 missing values: 2 objects  [removed]
2 objects removed for having more than 4 missing values; 598 remain
...
```

The steps are: settings, data, missing values, auxiliary space, equations, selection, plots and output. `make_colors` and `make_color_errors` use the same style. Long lists, like the value columns, are printed five entries per line. `verbose=False` turns all of it off.

---

## Parameters

Only `input_catalogue`, `value_columns` and `error_columns` can be given by position. Every other parameter must be given by name.

### Input

| Parameter | Default | Description |
|---|---|---|
| `input_catalogue` | — | Path to a CSV file, or a pandas DataFrame. |
| `value_columns` | — | Columns with the measured values used to build the auxiliary space. |
| `error_columns` | `None` | Uncertainties of `value_columns`, in the same order. Required for MLPCA; optional for PCA and UMAP. |
| `ref_column` | `'ref'` | Column that flags the reference sample. |
| `ref_tag` | `1` | Value in `ref_column` that marks a confirmed GC. Any other value counts as untagged. |
| `separator` | `','` | CSV column separator, used for both reading and writing. |
| `na_flag` | `None` | Value that marks missing data in the CSV files, used for both reading and writing. |

### Missing values

| Parameter | Default | Description |
|---|---|---|
| `max_missing` | `None` | Most missing values allowed per object in `value_columns`. Objects with more are removed, and the remaining gaps are filled in with MissForest. With `0`, any object with a missing value is removed. With `None`, it's the number carried over from `make_colors` when the values are its colours, and otherwise 0. Objects with every value missing are always removed. |

> Imputation can be slow when there are many columns. It is usually better to impute the data before running PROSECCO.

### Auxiliary space

| Parameter | Default | Description |
|---|---|---|
| `method` | `'PCA'` | `'PCA'`, `'MLPCA'` or `'UMAP'`. |
| `explained_variance` | `None` (99%) | Target cumulative explained variance. `0.99` and `99` both mean 99%. UMAP has no explained variance of its own: the variance is computed with a PCA of the same values, and the number of PCs needed to reach it becomes the number of UMAP dimensions. The run prints a note saying so. |
| `n_dims` | `None` | Fixed number of dimensions, from 1 to `len(value_columns)`. Give either this or `explained_variance`, not both. With UMAP, this sets the number of dimensions directly, without depending on a PCA. |
| `n_neighbors` | `50` | UMAP only. Small values keep fine local detail. Large values keep the large-scale structure. |
| `min_dist` | `0.1` | UMAP only. Minimum distance between points in the embedding. |
| `metric_umap` | `'euclidean'` | UMAP only. Distance metric in the input space. |

### Selection

| Parameter | Default | Description |
|---|---|---|
| `selection` | `'matching'` | Selection method. Only statistical matching is available for now. |
| `method_matching` | `'nearest'` | Matching method, as in MatchIt. |
| `distance` | `'euclidean'` | Matching distance. `'euclidean'` is done inside PROSECCO and works only with `'nearest'`. Any other value (for example `'glm'`, `'logit'` or `'probit'`) is passed to `pymatchit` (the `pymatchit-causal` package). |
| `discard` | `'none'` | Common-support discarding, as in MatchIt. It is ignored with the euclidean distance. |
| `ratio` | `50` | Number of untagged objects matched to each reference object. |
| `replace` | `True` | If `True`, one untagged object can be matched to several reference objects. |
| `weight_cut` | `1` | Untagged objects with a weight above this value become candidates. |

**How the weights work with the default euclidean matching.** Each reference object takes its `ratio` nearest untagged objects. Each time an object is taken, it gains `1/ratio` of weight. The weights of the matched objects are then rescaled so that their average is 1. With `weight_cut=1`, the candidates are the objects taken more often than average. A larger `ratio` reaches further from each reference object, so the neighbourhoods overlap more.

### Output

| Parameter | Default | Description |
|---|---|---|
| `label_column` | `'labels'` | Name of the new label column. It must not already exist in the catalogue. |
| `label_ref_name` | `'Confirmed'` | Label for reference objects. |
| `label_result_name` | `'Candidate'` | Label for selected objects. |
| `save` | `False` | Write the result to a CSV file. The plots are saved separately, with `save_plot`. |
| `output_catalogue` | `None` | Output file name. Giving one also turns on `save`. If it is not given, the default is `<input>_output.csv`. When it is given, the default names of the plots and the equations file are built from it too (see [File names](#file-names)). |

### Plot

| Parameter | Default | Description |
|---|---|---|
| `show_plot` | `True` | Show both plots on screen. Set it to `False` to hide them. |
| `save_plot` | `False` | Save both plots to files. |
| `variance_plot_file` | `None` | Name of the variance plot file. Giving one also turns on `save_plot`. The default is `<catalogue_name>_cumulative_explained_variance.pdf`. |
| `projection_plot_file` | `None` | Name of the projection plot file. Giving one also turns on `save_plot`. The default is `<catalogue_name>_PC1_vs_PC2.pdf`, named after the dimensions plotted. |
| `projection_dims` | `(1, 2)` | The two dimensions shown in the projection plot. |
| `projection_coverage` | `0.9` | Fraction of the catalogue inside each axis of the projection plot, centred on the median. The axes are widened if needed so every candidate is inside. `None` shows every object. |
| `projection_xlim`, `projection_ylim` | `None` | Fixed axis limits for the projection plot, for example `(-4, 4)`. They are kept as given, even if some candidates fall outside. |

### Equations

| Parameter | Default | Description |
|---|---|---|
| `save_equations` | `False` | PCA and MLPCA only. Save the table of the equations of every component used, as a CSV file. The first two are always printed. |
| `equations_file` | `None` | Name of the equations file. Giving one also turns on `save_equations`. The default is `<name>_PC_equations.csv` (`_MLPC_equations.csv` for MLPCA), where `<name>` comes from `output_catalogue` or the input file. |

With a DataFrame as input, both plot file names must be given to save the plots.

### Run

| Parameter | Default | Description |
|---|---|---|
| `random_state` | `None` | Seed for UMAP and the matching. |
| `verbose` | `True` | Print progress messages. |

---

## Output

The function always returns a pandas DataFrame with:

- every column of the input catalogue, without the objects removed by `max_missing`;
- the coordinates in the auxiliary space: `PC1, PC2, …`, `MLPC1, …` or `UMAP1, …`;
- `n_missing`: the number of missing values of each object before imputation;
- `weights`: the selection weight;
- `labels` (or your `label_column`): `Confirmed`, `Candidate` or `No label`.

PROSECCO never overwrites a column. If any of these names already exists in the catalogue, it raises an error.

Files written, when asked for:

| File | When |
|---|---|
| `<input>_output.csv` or `output_catalogue` | `save=True` or `output_catalogue` given |
| `<catalogue_name>_cumulative_explained_variance.pdf` or `variance_plot_file` | `save_plot=True` or a plot file name given |
| `<catalogue_name>_PC1_vs_PC2.pdf` or `projection_plot_file` | `save_plot=True` or a plot file name given |
| `<name>_PC_equations.csv` or `equations_file` | `save_equations=True` or `equations_file` given (PCA and MLPCA) |

---

## Errors

| Exception | When |
|---|---|
| `ValueError` | Unknown `method` or `selection`; MLPCA without `error_columns`; value and error lists of different lengths; both `n_dims` and `explained_variance` given; `n_dims` out of range; euclidean distance with a matching method other than `'nearest'`; an output column that would overwrite an existing one; `save=True` for a DataFrame input with no `output_catalogue`, or `save_plot=True` / `save_equations=True` for it without `output_catalogue` or the file names; `projection_dims` that are not two different dimensions of the auxiliary space. |
| `KeyError` | A value, error or reference column is missing from the catalogue. |
| `TypeError` | An input, output, plot or equations file of the wrong type, or a keyword-only parameter given by position. |
| `RuntimeError` | MLPCA did not converge within `max_iter`. |
| `ImportError` | `umap-learn`, `missforest` or `pymatchit-causal` is needed but not installed. |

---

## Extending: adding a selection method

A selection method is a function that takes the projected coordinates `X`, the dimension names and the boolean array `is_ref`, plus its own settings, and returns one weight per object. To add one:

1. Write the function next to `_matching_selection`.
2. Add its name to the `selection` check at the start of `prosecco`.
3. Add a branch for it in the `SELECTION` step.

---

## Other functions

- `plot_cumulative_variance(variance_ratio, n_used=None, thresholds=(0.95, 0.99), chosen=None, chosen_label=None, xlabel='Principal Components', used_label=None, filename=None, show=True)`: plots the cumulative explained variance and returns `fig, ax`.
- `plot_projection(x, y, is_ref, is_candidate, xlabel='PC1', ylabel='PC2', ref_label='Confirmed', candidate_label='Candidates', sample_label='Catalogue Sources', coverage=0.9, xlim=None, ylim=None, filename=None, show=True, log=None)`: plots the sample, the candidates and the confirmed objects, and returns `fig, ax`.
- `make_colors(input_catalogue, magnitude_columns, max_missing=None, impute=True, separator=',', na_flag=None, verbose=True)`: removes the sources with more than `max_missing` missing magnitudes, imputes the remaining missing magnitudes with MissForest, builds every colour, adds them at the end of the catalogue, and returns the extended catalogue and the list of new colour names. See [Building colours from magnitudes](#building-colours-from-magnitudes).
- `make_color_errors(input_catalogue, magnitude_columns, error_columns, name_format='err_{color}', max_missing=None, separator=',', na_flag=None, verbose=True)`: builds the error of every colour, in the same order as `make_colors`, and returns the extended catalogue and the list of new column names. See [Building colour errors](#building-colour-errors).
- `pc_equations(pca, value_columns, dims=None, prefix='PC', decimals=4)`: returns the equations of the components of a fitted scikit-learn PCA (all of them, or those in `dims`) as a table with the columns `dimension` and `equation`.
- `MLPCA(X, Xsd, p, max_iter=1e5, log=print)`: maximum-likelihood PCA. It returns `U, S, V`, and `U @ S @ V` is the de-noised data. You can use it on its own.

---

## Changes in version 0.7

**New:**
- `make_colors` builds every colour from a set of magnitude columns. It first removes the sources with more than `max_missing` missing magnitudes, then imputes the remaining missing magnitudes with MissForest, so every colour of every source it keeps exists. A new `imputed_magnitudes` column lists what was filled in ([Building colours from magnitudes](#building-colours-from-magnitudes)).
- `make_color_errors` builds the error of every colour from the magnitude errors, in the same order as `make_colors` ([Building colour errors](#building-colour-errors)).
- When `output_catalogue` is given, the default names of the plots and the equations file are built from it, with only the suffixes changing ([File names](#file-names)). Names given explicitly still win.
- The equations of **all** the components used are saved as a CSV table with the columns `dimension` and `equation`. The first two are printed, cut to 20 characters ([Principal component equations](#principal-component-equations)).
- The printed output is split into steps, each starting with a header line, and long lists are printed five entries per line ([Printed output](#printed-output)). The missing-values step now also lists how many objects have 0, 1, 2, … missing values, and the run says when the output catalogue was not saved.

**Changed:**
- `prosecco`'s `max_missing` is now `None` by default. After `make_colors`, it keeps the same sources `make_colors` kept, with no setting needed. Otherwise it is 0, as before ([Without imputation](#without-imputation)).
- `prosecco` now always removes objects with every value missing, since there is nothing to impute them from.
- The equations file is now `<name>_PC_equations.csv` (a table) instead of `<name>_PC_equations.txt`, and it holds every component used, not only the two plotted ones.
- `pc_equations` now returns a table (a pandas DataFrame) instead of a list of lines, and by default covers every component.
- `pymatchit` comes from the `pymatchit-causal` package, now installed with PROSECCO. It is imported only when a distance other than `'euclidean'` is used.
- With a distance other than `'euclidean'`, the matching weights are now rescaled to an average of 1 over the matched objects, as the euclidean matching does. Before, pymatchit's weights stayed below 1, so the default `weight_cut=1` selected no candidates.

---

## Documentation

The documentation is at https://prosecco.readthedocs.io. It has this README as its home page and an API reference built from the docstrings. Read the Docs rebuilds it each time the repository changes.

To build it on your own computer:

```bash
pip install . -r docs/requirements.txt
sphinx-build -b html docs docs/_build/html
```

Then open `docs/_build/html/index.html`. Note that `docs/requirements.txt` lists only the packages needed to build the documentation (Sphinx and its extensions), not PROSECCO's dependencies.

---

## Repository layout

| File | Contents |
|---|---|
| `src/prosecco.py` | the code: the `prosecco` function, `make_colors` and `make_color_errors`, the plot and equation functions, and MLPCA |
| `pyproject.toml` | package information and dependencies, used by `pip install` |
| `README.md` | this file, also the home page of the documentation |
| `.readthedocs.yaml` | Read the Docs settings: installs the package and `docs/requirements.txt`, then builds `docs/` |
| `docs/conf.py` | Sphinx settings |
| `docs/index.rst` | home page of the documentation (includes this README) |
| `docs/api.rst` | API reference page, built from the docstrings |
| `docs/requirements.txt` | packages needed to build the documentation |

---

## Citing

If you use PROSECCO, please also cite the methods and software it relies on.

### Methods

Cite these according to the options used in your run:

- **MatchIt**, for the matching: Ho, D. E., Imai, K., King, G. & Stuart, E. A. (2011). MatchIt: Nonparametric Preprocessing for Parametric Causal Inference. *Journal of Statistical Software*, 42(8), 1–28. doi:10.18637/jss.v042.i08
- **pymatchit**, the Python port of MatchIt, when `distance` is not `'euclidean'`: Tünnermann, J. (2026). pymatchit: Propensity Score Matching and Causal Inference in Python (version 0.6.1). Zenodo. doi:10.5281/zenodo.17839522
- **MLPCA**, when `method='MLPCA'`: Wentzell, P. D., Andrews, D. T., Hamilton, D. C., Faber, K. & Kowalski, B. R. (1997). Maximum likelihood principal component analysis. *Journal of Chemometrics*, 11(4), 339–366. doi:10.1002/(SICI)1099-128X(199707)11:4<339::AID-CEM476>3.0.CO;2-L
- **UMAP**, when `method='UMAP'`:
  - McInnes, L., Healy, J. & Melville, J. (2018). UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction. arXiv:1802.03426
  - McInnes, L., Healy, J., Saul, N. & Großberger, L. (2018). UMAP: Uniform Manifold Approximation and Projection. *Journal of Open Source Software*, 3(29), 861. doi:10.21105/joss.00861
- **MissForest**, when missing values were imputed: Stekhoven, D. J. & Bühlmann, P. (2012). MissForest—non-parametric missing value imputation for mixed-type data. *Bioinformatics*, 28(1), 112–118. doi:10.1093/bioinformatics/btr597

### Software

Cite these for every run:

- **NumPy**: Harris, C. R. et al. (2020). Array programming with NumPy. *Nature*, 585, 357–362. doi:10.1038/s41586-020-2649-2
- **pandas**: McKinney, W. (2010). Data Structures for Statistical Computing in Python. *Proceedings of the 9th Python in Science Conference*, 56–61. doi:10.25080/Majora-92bf1922-00a
- **SciPy**: Virtanen, P. et al. (2020). SciPy 1.0: Fundamental Algorithms for Scientific Computing in Python. *Nature Methods*, 17, 261–272. doi:10.1038/s41592-019-0686-2
- **scikit-learn**: Pedregosa, F. et al. (2011). Scikit-learn: Machine Learning in Python. *Journal of Machine Learning Research*, 12, 2825–2830.
- **Matplotlib**: Hunter, J. D. (2007). Matplotlib: A 2D Graphics Environment. *Computing in Science & Engineering*, 9(3), 90–95. doi:10.1109/MCSE.2007.55
