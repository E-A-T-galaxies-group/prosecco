# PROSECCO

**PRO**jection and **SE**lection of globular **C**luster **C**andidates and **O**utliers — version 0.6

PROSECCO selects extragalactic globular cluster (GC) candidates from a multi-band photometry catalogue. It projects the catalogue values (magnitudes, colours, etc.) into an auxiliary space with PCA, MLPCA or UMAP. Then it picks the untagged objects that look like a reference sample of confirmed GCs in that space. The selection uses statistical matching, as in R's MatchIt.

**Authors:** Rafael S. de Souza, Nicholas Schweder-Souza and Pedro dos Santos-Lopes

**Documentation:** https://prosecco.readthedocs.io · **Source code:** https://github.com/E-A-T-galaxies-group/prosecco

---

## How it works

1. **Read the catalogue.** The input is a CSV file or a pandas DataFrame. It needs the value columns and a reference column (`ref` by default) where confirmed GCs are flagged with `1`.
2. **Handle missing values.** Objects with more than `max_missing` missing values are removed. The rest of the gaps are filled in with MissForest. If you give error columns, their gaps are filled in too.
3. **Build the auxiliary space** with one of these methods:
   - **PCA**: standard principal component analysis.
   - **MLPCA**: maximum-likelihood PCA. It uses the uncertainties to remove noise from the data, then runs a PCA on the cleaned data.
   - **UMAP**: a non-linear embedding.
4. **Choose the dimensions.** You can set a fixed number with `n_dims`. Otherwise PROSECCO uses the fewest components that reach `explained_variance` (99% by default). For UMAP, the number of dimensions is the number of principal components a PCA of the same data needs to reach that variance.
5. **Plot the variance.** PROSECCO plots the cumulative explained variance, with the number of dimensions used marked.
6. **Select.** Each untagged object is matched to the reference objects in the auxiliary space and gets a weight. Untagged objects with a weight above `weight_cut` are labelled as candidates.
7. **Plot the selection.** PROSECCO plots the sample, the candidates and the confirmed GCs in the first two dimensions. Both plots are shown by default, and you can hide or save them.
8. **Print the equations.** For PCA and MLPCA, PROSECCO prints the equations of PC1 and PC2 as combinations of the input variables, and can save them to a text file.
9. **Output.** The function returns the catalogue with the new coordinates, the weights and the labels. It can also save the result as a CSV, the plots as PDFs and the equations as a text file.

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
| `pymatchit` | matching with distances other than the default `'euclidean'`; not installed automatically (see below) |

To install them by name, use:

```bash
pip install numpy pandas scipy scikit-learn matplotlib umap-learn missforest lightgbm
```

**pymatchit** is only needed for matching distances other than the default `'euclidean'`, such as `distance='glm'`. It must be the Python port of R's MatchIt. The package called `pymatchit` on PyPI is an unrelated URL router, so `pip install pymatchit` does not provide it.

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
- `save_plot=True` saves both plots in the same folder as the input catalogue:
  - `<catalogue_name>_cumulative_explained_variance.pdf`
  - `<catalogue_name>_PC1_vs_PC2.pdf` (named after the dimensions plotted)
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

With a DataFrame as input, there is no file name to build the default names from, so you must pass both file names to save the plots. With `show_plot=False` and `save_plot=False`, no plots are made.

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

Every PCA or MLPCA run prints the equations that build the plotted components, PC1 and PC2 by default, from the input variables. It also says how many components the selection used:

```text
Printing the equations of the first two principal components of the 3 used, from the input variables:
  PC1: 0.4521*(u-g) - 0.3012*(g-r) + 0.2210*(r-i) + ... + 1.2345
  PC2: -0.1180*(u-g) + 0.6044*(g-r) - 0.0371*(r-i) + ... - 0.5512
The equations were not saved: to save them as a .txt file, set save_equations=True (or give a name with equations_file='name.txt')
```

The last line appears only when the equations aren't saved.

PCA subtracts the mean of each variable before projecting. The equations include that step in the constant term at the end, so they can be applied directly to the input values, for example to place new objects in the same space. Each variable name is written in parentheses, so that names containing a minus sign, like `u-g`, stay readable.

To save them to a text file, with one line per component:

```python
# saved as catalogue_PC_equations.txt
prosecco.prosecco('catalogue.csv', values, save_equations=True)

# saved under a name of your choice
prosecco.prosecco('catalogue.csv', values, equations_file='results/PC_equations.txt')
```

The file contains:

```text
PC1: 0.4521*(u-g) - 0.3012*(g-r) + 0.2210*(r-i) + ... + 1.2345
PC2: -0.1180*(u-g) + 0.6044*(g-r) - 0.0371*(r-i) + ... - 0.5512
```

A few details:

- **Which components.** The equations follow `projection_dims`, so `projection_dims=(1, 3)` gives PC1 and PC3.
- **MLPCA.** The file is called `<catalogue_name>_MLPC_equations.txt`, and the equations apply to the de-noised values.
- **UMAP.** UMAP is non-linear, so it has no equations.
- **Rounding.** Coefficients are rounded to 4 decimals. Values computed from the equations can differ from the `PC1`/`PC2` output columns by about 0.001.
- **DataFrame input.** There is no file name to build the default from, so pass `equations_file` to save the equations.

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
| `distance` | `'euclidean'` | Matching distance. `'euclidean'` is done inside PROSECCO and works only with `'nearest'`. Any other value (for example `'glm'`, `'logit'` or `'probit'`) is passed to `pymatchit`, which must be installed separately (see Installation). |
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
| `output_catalogue` | `None` | Output file name. Giving one also turns on `save`. If it is not given, the default is `<input>_output.csv`. |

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
| `save_equations` | `False` | PCA and MLPCA only. Save the equations of the plotted components to a text file. They are always printed. |
| `equations_file` | `None` | Name of the equations file. Giving one also turns on `save_equations`. The default is `<catalogue_name>_PC_equations.txt` (`_MLPC_equations.txt` for MLPCA). |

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
| `<catalogue_name>_PC_equations.txt` or `equations_file` | `save_equations=True` or `equations_file` given (PCA and MLPCA) |

---

## Errors

| Exception | When |
|---|---|
| `ValueError` | Unknown `method` or `selection`; MLPCA without `error_columns`; value and error lists of different lengths; both `n_dims` and `explained_variance` given; `n_dims` out of range; euclidean distance with a matching method other than `'nearest'`; an output column that would overwrite an existing one; `save=True` for a DataFrame input with no `output_catalogue`, or `save_plot=True` without both plot file names, or `save_equations=True` without `equations_file`; `projection_dims` that are not two different dimensions of the auxiliary space. |
| `KeyError` | A value, error or reference column is missing from the catalogue. |
| `TypeError` | An input, output, plot or equations file of the wrong type, or a keyword-only parameter given by position. |
| `RuntimeError` | MLPCA did not converge within `max_iter`. |
| `ImportError` | `umap-learn`, `missforest` or `pymatchit` is needed but not installed. |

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
- `pc_equations(pca, value_columns, dims=(1, 2), prefix='PC', decimals=4)`: writes the equations of the components of a fitted scikit-learn PCA as combinations of the input variables, and returns them as a list of lines.
- `MLPCA(X, Xsd, p, max_iter=1e5, log=print)`: maximum-likelihood PCA. It returns `U, S, V`, and `U @ S @ V` is the de-noised data. You can use it on its own.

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
| `prosecco.py` | the code: the `prosecco` function, the plot and equation functions, and MLPCA |
| `pyproject.toml` | package information and dependencies, used by `pip install` |
| `README.md` | this file, also the home page of the documentation |
| `.readthedocs.yaml` | Read the Docs settings: installs the package and `docs/requirements.txt`, then builds `docs/` |
| `docs/conf.py` | Sphinx settings |
| `docs/index.md` | home page of the documentation (includes this README) |
| `docs/api.rst` | API reference page, built from the docstrings |
| `docs/requirements.txt` | packages needed to build the documentation |

---

## Citing

If you use PROSECCO, please also cite the methods and software it relies on.

### Methods

Cite these according to the options used in your run:

- **MatchIt**, for the matching: Ho, D. E., Imai, K., King, G. & Stuart, E. A. (2011). MatchIt: Nonparametric Preprocessing for Parametric Causal Inference. *Journal of Statistical Software*, 42(8), 1–28. doi:10.18637/jss.v042.i08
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

<details>
<summary>BibTeX</summary>

```bibtex
@article{MatchIt2011,
  author  = {Ho, Daniel E. and Imai, Kosuke and King, Gary and Stuart, Elizabeth A.},
  title   = {{MatchIt}: Nonparametric Preprocessing for Parametric Causal Inference},
  journal = {Journal of Statistical Software},
  year    = {2011},
  volume  = {42},
  number  = {8},
  pages   = {1--28},
  doi     = {10.18637/jss.v042.i08}
}

@article{MLPCA1997,
  author  = {Wentzell, Peter D. and Andrews, Darren T. and Hamilton, David C. and Faber, Klaas and Kowalski, Bruce R.},
  title   = {Maximum likelihood principal component analysis},
  journal = {Journal of Chemometrics},
  year    = {1997},
  volume  = {11},
  number  = {4},
  pages   = {339--366},
  doi     = {10.1002/(SICI)1099-128X(199707)11:4<339::AID-CEM476>3.0.CO;2-L}
}

@article{UMAP2018arxiv,
  author  = {McInnes, Leland and Healy, John and Melville, James},
  title   = {{UMAP}: Uniform Manifold Approximation and Projection for Dimension Reduction},
  journal = {arXiv e-prints},
  year    = {2018},
  eprint  = {1802.03426},
  archivePrefix = {arXiv}
}

@article{UMAP2018joss,
  author  = {McInnes, Leland and Healy, John and Saul, Nathaniel and Gro{\ss}berger, Lukas},
  title   = {{UMAP}: Uniform Manifold Approximation and Projection},
  journal = {Journal of Open Source Software},
  year    = {2018},
  volume  = {3},
  number  = {29},
  pages   = {861},
  doi     = {10.21105/joss.00861}
}

@article{MissForest2012,
  author  = {Stekhoven, Daniel J. and B{\"u}hlmann, Peter},
  title   = {{MissForest}---non-parametric missing value imputation for mixed-type data},
  journal = {Bioinformatics},
  year    = {2012},
  volume  = {28},
  number  = {1},
  pages   = {112--118},
  doi     = {10.1093/bioinformatics/btr597}
}

@article{NumPy2020,
  author  = {Harris, Charles R. and others},
  title   = {Array programming with {NumPy}},
  journal = {Nature},
  year    = {2020},
  volume  = {585},
  pages   = {357--362},
  doi     = {10.1038/s41586-020-2649-2}
}

@inproceedings{pandas2010,
  author    = {McKinney, Wes},
  title     = {Data Structures for Statistical Computing in {Python}},
  booktitle = {Proceedings of the 9th Python in Science Conference},
  year      = {2010},
  pages     = {56--61},
  doi       = {10.25080/Majora-92bf1922-00a}
}

@article{SciPy2020,
  author  = {Virtanen, Pauli and others},
  title   = {{SciPy} 1.0: Fundamental Algorithms for Scientific Computing in {Python}},
  journal = {Nature Methods},
  year    = {2020},
  volume  = {17},
  pages   = {261--272},
  doi     = {10.1038/s41592-019-0686-2}
}

@article{scikit-learn2011,
  author  = {Pedregosa, Fabian and others},
  title   = {Scikit-learn: Machine Learning in {Python}},
  journal = {Journal of Machine Learning Research},
  year    = {2011},
  volume  = {12},
  pages   = {2825--2830}
}

@article{Matplotlib2007,
  author  = {Hunter, John D.},
  title   = {Matplotlib: A {2D} Graphics Environment},
  journal = {Computing in Science \& Engineering},
  year    = {2007},
  volume  = {9},
  number  = {3},
  pages   = {90--95},
  doi     = {10.1109/MCSE.2007.55}
}
```

</details>

The `pymatchit` and `missforest` Python packages implement the methods above. If their authors ask to be cited too, see their repositories.
