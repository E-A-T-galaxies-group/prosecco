# PROSECCO

**PRO**jection and **SE**lection of **C**luster **C**andidates and **O**utliers — version 0.6

PROSECCO selects extragalactic globular cluster (GC) candidates from a multi-band photometry catalogue. It projects the catalogue values (magnitudes, colours, etc.) into an auxiliary space with PCA, MLPCA or UMAP. Then it picks the untagged objects that look like a reference sample of confirmed GCs in that space. The selection uses statistical matching, as in R's MatchIt.

**Authors:** Rafael S. de Souza, Nicholas Schweder-Souza and Pedro dos Santos-Lopes

---

## How it works

1. **Read the catalogue.** The input is a CSV file or a pandas DataFrame. It needs the value columns and a reference column (`ref` by default) where confirmed GCs are flagged with `1`.
2. **Handle missing values.** Objects with more than `max_missing` missing values are removed. The rest of the gaps are filled in with MissForest. If you give error columns, their gaps are filled in too.
3. **Build the auxiliary space** with one of these methods:
   - **PCA**: standard principal component analysis.
   - **MLPCA**: maximum-likelihood PCA. It uses the uncertainties to remove noise from the data, then runs a PCA on the cleaned data.
   - **UMAP**: a non-linear embedding.
4. **Choose the dimensions.** You can set a fixed number with `n_dims`. Otherwise PROSECCO uses the fewest components that reach `explained_variance` (99% by default). For UMAP, the number of dimensions is the number of principal components a PCA of the same data needs to reach that variance.
5. **Plot the variance.** PROSECCO shows a plot of the cumulative explained variance, with the number of dimensions used marked. You can hide it, and you can save it.
6. **Select.** Each untagged object is matched to the reference objects in the auxiliary space and gets a weight. Untagged objects with a weight above `weight_cut` are labelled as candidates.
7. **Output.** The function returns the catalogue with the new coordinates, the weights and the labels. It can also save the result as a CSV and the plot as a PDF.

---

## Installation

```bash
pip install prosecco
```

This also installs the required dependencies: numpy, pandas, scipy, scikit-learn, matplotlib and pymatchit.

**Optional**, needed only by some features

```bash
pip install umap-learn     # method='UMAP'
pip install missforest     # imputation, when the catalogue has missing values
```

---

## Quick start

```python
import prosecco

catalogue = prosecco.prosecco(
    'catalogue.csv',
    ['u-g', 'u-r', 'u-i', 'g-r', 'g-i', 'r-i'],
    save=True,                      # writes catalogue_output.csv
    save_plot=True,                 # writes catalogue_cumulative_explained_variance.pdf
)                                   # the plot is also shown on screen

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

## Cumulative explained variance plot

Every run shows a plot of the cumulative explained variance of the principal components, which shows how many dimensions the selection needs. The plot has:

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

By default the plot is shown and not saved. Three options change that:

- `show_plot=False` hides the plot.
- `save_plot=True` saves it as `<catalogue_name>_cumulative_explained_variance.pdf`, in the same folder as the input catalogue.
- `plot_file='name.pdf'` saves it under a name of your choice, which also turns on `save_plot`. The extension sets the format (`.pdf`, `.png`, …).

```python
# default: shown, not saved
prosecco.prosecco('catalogue.csv', values)

# hide it
prosecco.prosecco('catalogue.csv', values, show_plot=False)

# show it and save it as catalogue_cumulative_explained_variance.pdf
prosecco.prosecco('catalogue.csv', values, save_plot=True)

# save it under a name of your choice
prosecco.prosecco('catalogue.csv', values, plot_file='figures/PCA_variance.png')

# save it without showing it, e.g. in a batch script
prosecco.prosecco('catalogue.csv', values, save_plot=True, show_plot=False)
```

With a DataFrame as input there is no file name to build the default name from, so pass `plot_file` to save the plot. With `show_plot=False` and `save_plot=False`, no plot is made.

You can also draw the plot on its own from any explained variance ratios:

```python
from sklearn.decomposition import PCA
from prosecco import plot_cumulative_variance

pca = PCA().fit(X)
fig, ax = plot_cumulative_variance(pca.explained_variance_ratio_, n_used=9,
                                   filename='PCA_variance.pdf')
```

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
| `max_missing` | `0` | Most missing values allowed per object in `value_columns`. Objects with more are removed, and the remaining gaps are filled in with MissForest. With `0`, any object with a missing value is removed. |

> Imputation can be slow when there are many columns. It is usually better to impute the data before running PROSECCO.

### Auxiliary space

| Parameter | Default | Description |
|---|---|---|
| `method` | `'PCA'` | `'PCA'`, `'MLPCA'` or `'UMAP'`. |
| `explained_variance` | `None` (99%) | Target cumulative explained variance. `0.99` and `99` both mean 99%. |
| `n_dims` | `None` | Fixed number of dimensions, from 1 to `len(value_columns)`. Give either this or `explained_variance`, not both. |
| `n_neighbors` | `50` | UMAP only. Small values keep fine local detail. Large values keep the large-scale structure. |
| `min_dist` | `0.1` | UMAP only. Minimum distance between points in the embedding. |
| `metric_umap` | `'euclidean'` | UMAP only. Distance metric in the input space. |

### Selection

| Parameter | Default | Description |
|---|---|---|
| `selection` | `'matching'` | Selection method. Only statistical matching is available for now. |
| `method_matching` | `'nearest'` | Matching method, as in MatchIt. |
| `distance` | `'euclidean'` | Matching distance. `'euclidean'` is done inside PROSECCO and works only with `'nearest'`. Any other value (for example `'glm'`, `'logit'` or `'probit'`) is passed to `pymatchit`. |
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
| `save` | `False` | Write the result to a CSV file. The plot is saved separately, with `save_plot`. |
| `output_catalogue` | `None` | Output file name. Giving one also turns on `save`. If it is not given, the default is `<input>_output.csv`. |

### Plot

| Parameter | Default | Description |
|---|---|---|
| `show_plot` | `True` | Show the plot on screen. Set it to `False` to hide it. |
| `save_plot` | `False` | Save the plot to a file. |
| `plot_file` | `None` | Name of the plot file. Giving one also turns on `save_plot`. If it is not given, the default is `<catalogue_name>_cumulative_explained_variance.pdf`. With a DataFrame as input, it must be given to save the plot. |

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
| `<catalogue_name>_cumulative_explained_variance.pdf` or `plot_file` | `save_plot=True` or `plot_file` given |

---

## Errors

| Exception | When |
|---|---|
| `ValueError` | Unknown `method` or `selection`; MLPCA without `error_columns`; value and error lists of different lengths; both `n_dims` and `explained_variance` given; `n_dims` out of range; euclidean distance with a matching method other than `'nearest'`; an output column that would overwrite an existing one; `save=True` for a DataFrame input with no `output_catalogue`, or `save_plot=True` with no `plot_file`. |
| `KeyError` | A value, error or reference column is missing from the catalogue. |
| `TypeError` | An input, output or plot file of the wrong type, or a keyword-only parameter given by position. |
| `RuntimeError` | MLPCA did not converge within `max_iter`. |
| `ImportError` | `umap-learn` or `missforest` is needed but not installed. |

---

## Extending: adding a selection method

A selection method is a function that takes the projected coordinates `X`, the dimension names and the boolean array `is_ref`, plus its own settings, and returns one weight per object. To add one:

1. Write the function next to `_matching_selection`.
2. Add its name to the `selection` check at the start of `prosecco`.
3. Add a branch for it in the `SELECTION` step.

---

## Other functions

- `plot_cumulative_variance(variance_ratio, n_used=None, thresholds=(0.95, 0.99), chosen=None, chosen_label=None, xlabel='Principal Components', used_label=None, filename=None, show=True)`: plots the cumulative explained variance and returns `fig, ax`.
- `MLPCA(X, Xsd, p, max_iter=1e5, log=print)`: maximum-likelihood PCA. It returns `U, S, V`, and `U @ S @ V` is the de-noised data. You can use it on its own.

---

## Citing

If you use PROSECCO, please also cite the methods used in your run:

- **MatchIt**, for the matching: Ho, Imai, King & Stuart (2011), *Journal of Statistical Software*, 42(8).
- **MLPCA**, when `method='MLPCA'`: Wentzell et al. (1997), *Journal of Chemometrics*, 11, 339.
- **UMAP**, when `method='UMAP'`: McInnes, Healy & Melville (2018), arXiv:1802.03426.
- **MissForest**, when missing values were imputed: Stekhoven & Bühlmann (2012), *Bioinformatics*, 28(1), 112.
