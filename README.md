# PROSECCO

**PRO**jection and **SE**lection of **C**luster **C**andidates and **O**utliers — version 0.5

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
5. **Select.** Each untagged object is matched to the reference objects in the auxiliary space and gets a weight. Untagged objects with a weight above `weight_cut` are labelled as candidates.
6. **Output.** The function returns the catalogue with the new coordinates, the weights and the labels. It can also save the result as a CSV.

---

## Installation

PROSECCO is a single module, `gc_selection.py`. Put it in your project or on your `PYTHONPATH` and install the dependencies.

**Required**

```bash
pip install numpy pandas scipy scikit-learn pymatchit
```

**Optional**, needed only by some features

```bash
pip install umap-learn     # method='UMAP'
pip install missforest     # imputation, when the catalogue has missing values
```

---

## Quick start

```python
import gc_selection as gc

catalogue = gc.select_gc_candidates(
    'catalogue.csv',
    ['u-g', 'u-r', 'u-i', 'g-r', 'g-i', 'r-i'],
    save=True,                      # writes catalogue_output.csv
)

catalogue['labels'].value_counts()
```

### More examples

PCA with a chosen variance threshold, allowing up to 2 missing values per object:

```python
values = ['u-g', 'u-r', 'u-i', 'g-r', 'g-i', 'r-i']

catalogue = gc.select_gc_candidates('catalogue.csv', values,
                                    method='PCA',
                                    explained_variance=0.99,   # or n_dims=3
                                    max_missing=2,
                                    save=True)
```

MLPCA, which needs the uncertainties as the third argument:

```python
errors = ['err_u-g', 'err_u-r', 'err_u-i', 'err_g-r', 'err_g-i', 'err_r-i']

catalogue = gc.select_gc_candidates('catalogue.csv', values, errors, method='MLPCA')
```

UMAP with a fixed number of dimensions and a seed, so the results can be reproduced:

```python
catalogue = gc.select_gc_candidates('catalogue.csv', values,
                                    method='UMAP', n_dims=3,
                                    n_neighbors=50, min_dist=0.1,
                                    random_state=42)
```

A DataFrame already in memory (it is not modified). To save the result, you must give an output name:

```python
import pandas as pd

df = pd.read_csv('catalogue.csv')
result = gc.select_gc_candidates(df, values, output_catalogue='my_result.csv')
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

### Output and run

| Parameter | Default | Description |
|---|---|---|
| `label_column` | `'labels'` | Name of the new label column. It must not already exist in the catalogue. |
| `label_ref_name` | `'Confirmed'` | Label for reference objects. |
| `label_result_name` | `'Candidate'` | Label for selected objects. |
| `save` | `False` | Write the result to a CSV file. |
| `output_catalogue` | `None` | Output file name. Giving one also turns on `save`. If it is not given, the default is `<input>_output.csv`. |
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

---

## Errors

| Exception | When |
|---|---|
| `ValueError` | Unknown `method` or `selection`; MLPCA without `error_columns`; value and error lists of different lengths; both `n_dims` and `explained_variance` given; `n_dims` out of range; euclidean distance with a matching method other than `'nearest'`; an output column that would overwrite an existing one; `save=True` for a DataFrame input with no `output_catalogue`. |
| `KeyError` | A value, error or reference column is missing from the catalogue. |
| `TypeError` | An input or output of the wrong type, or a keyword-only parameter given by position. |
| `RuntimeError` | MLPCA did not converge within `max_iter`. |
| `ImportError` | `umap-learn` or `missforest` is needed but not installed. |

---

## Extending: adding a selection method

A selection method is a function that takes the projected coordinates `X`, the dimension names and the boolean array `is_ref`, plus its own settings, and returns one weight per object. To add one:

1. Write the function next to `_matching_selection`.
2. Add its name to the `selection` check at the start of `select_gc_candidates`.
3. Add a branch for it in the `SELECTION` step.

---

## Other functions

- `MLPCA(X, Xsd, p, max_iter=1e5, log=print)`: maximum-likelihood PCA. It returns `U, S, V`, and `U @ S @ V` is the de-noised data. You can use it on its own.

---

## Citing

If you use PROSECCO, please also cite the methods used in your run:

- **MatchIt**, for the matching: Ho, Imai, King & Stuart (2011), *Journal of Statistical Software*, 42(8).
- **MLPCA**, when `method='MLPCA'`: Wentzell et al. (1997), *Journal of Chemometrics*, 11, 339.
- **UMAP**, when `method='UMAP'`: McInnes, Healy & Melville (2018), arXiv:1802.03426.
- **MissForest**, when missing values were imputed: Stekhoven & Bühlmann (2012), *Bioinformatics*, 28(1), 112.
