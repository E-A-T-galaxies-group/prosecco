'''
PROSECCO: PROjection and SElection of globular Cluster Candidates and Outliers.

The catalogue values are projected into an auxiliary space (PCA, MLPCA or UMAP) and the untagged
objects that resemble a reference sample of confirmed globular clusters are selected there
(statistical matching, as in R MatchIt).

Quick start
-----------
>>> import prosecco
>>> catalogue = prosecco.prosecco('catalogue.csv',
...                               ['u-g', 'u-r', 'u-i', 'g-r', 'g-i', 'r-i'],
...                               save=True,
...                               save_plot=True)

The catalogue needs the value columns and a reference column ('ref' by default) with 1 for the
confirmed globular clusters. See help(prosecco.prosecco) for every option.

Authors: Rafael S. de Souza, Nicholas Schweder-Souza and Pedro dos Santos-Lopes.
'''

import os
import io
import contextlib
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
import scipy.sparse.linalg as sp

from pymatchit import MatchIt

__version__ = '0.6'


def MLPCA(X, Xsd, p, max_iter=1e5, log=print):
    '''
    Parameters
    ----------
    X : numpy.ndarray, shape (n_objects, n_values)
        Measured values.
    Xsd : numpy.ndarray, shape (n_objects, n_values)
        Uncertainties of X.
    p : int
        Rank of the model (number of components kept).
    max_iter : int, default 1e5
        Maximum number of iterations.
    log : callable, default print
        Receives the progress messages (prosecco passes its own, which is silent
        with verbose=False).

    Returns
    -------
    U, S, V : numpy.ndarray
        Factors whose product U @ S @ V is the de-noised data.

    Raises
    ------
    RuntimeError
        If the iterations do not converge within `max_iter`.

    Notes
    -----
    Matrices keep the capital letters of the algorithm (X, U, S, V, Q, F).
    '''
    epsilon = 1e-10
    m = X.shape[0]
    n = X.shape[1]
    var_x = np.multiply(Xsd, Xsd)
    U, o, V = sp.svds(X, k=p)
    i = 0
    s_old = 0
    k = -1

    while (k < 0):
        i = i + 1
        log('Iteration', i)
        s_obj = 0
        X_fit = np.matrix(np.zeros((m, n)))

        for j in range(0, n):
            Q = np.diagflat(1 / var_x[:, j])
            #F = inv(U.T @ Q @ U)
            F = np.linalg.inv(np.matmul(np.matmul(U.T, Q), U))
            #X_fit[:, j] = U @ (F @ (U.T @ (Q @ X[:, j])))
            X_fit[:, j] = np.matmul(U, (np.matmul(F, (np.matmul(U.T, (np.matmul(Q, X[:, j]))))))).reshape((m, 1))
            dx = np.matrix(X[:, j] - X_fit[:, j])
            #s_obj = s_obj + dx.T @ Q @ dx
            s_obj = s_obj + np.matmul(np.matmul(dx.T, Q), dx)

        if i % 2 == 1:
            conv_calc = np.abs(s_old - s_obj) / s_obj
            if (conv_calc < epsilon).any():
                k = 0
            if i > max_iter:
                k = 1
                raise RuntimeError("MLPCA: max_iter exceeded")

        if k < 0:
            s_old = s_obj
            U, o, V = sp.svds(X_fit, k=p)
            V = V.T
            X = X.T
            var_x = var_x.T
            n = X.shape[1]
            U = V

    U, o, V = sp.svds(X_fit, k=p)
    # plain arrays, not np.matrix: scikit-learn (the PCA after MLPCA) refuses np.matrix
    S = np.diag(o)

    return U, S, V



def _n_components_for_variance(variance_ratio, explained_variance):
    '''number of principal components needed to reach the desired cumulative explained variance'''
    n = int(np.searchsorted(np.cumsum(variance_ratio), explained_variance) + 1)
    return min(n, len(variance_ratio))


def _choose_n_dims(variance_ratio, n_dims, explained_variance, prefix, log):
    '''
    number of dimensions used in the selection: `n_dims` when it is given, otherwise the fewest
    that reach `explained_variance`. Prints the variance of each dimension used, plus the next one.
    '''
    if n_dims is not None:
        n_used = n_dims
        log(f'{n_used} {prefix}s used (set with n_dims), reaching {np.sum(variance_ratio[:n_used]):.2%} '
            'of the explained variance:')
    else:
        n_used = _n_components_for_variance(variance_ratio, explained_variance)
        log(f'{n_used} {prefix}s reach {explained_variance*100:g}% of the explained variance:')
    _report_variance(variance_ratio, n_used, prefix, log)
    return n_used


def _report_variance(variance_ratio, n_used, prefix, log):
    '''prints the variance contribution of each dimension used, plus the first one left out'''
    cumulative = np.cumsum(variance_ratio)
    for i in range(min(n_used + 1, len(variance_ratio))):
        status = 'used' if i < n_used else 'not used'
        # '~' marks values that the 2-decimal rounding pushes to 0.00% or 100.00%
        approx_share = '~' if variance_ratio[i] < 0.01/100 else ''
        approx_cumulative = '~' if cumulative[i] > 1 - 0.01/100 else ''
        log(f'  {prefix}{i+1}: {approx_share}{variance_ratio[i]:.2%} of the variance '
            f'(cumulative {approx_cumulative}{cumulative[i]:.2%})  [{status}]')


def pc_equations(pca, value_columns, dims=(1, 2), prefix='PC', decimals=4):
    '''
    Equations of principal components as linear combinations of the input variables.

    scikit-learn's PCA subtracts the mean of each variable before projecting, so each component is
    ``PCk = sum_j c_kj * (x_j - mean_j)``. The means are folded into a constant term, so the
    equation can be applied directly to the input values:
    ``PCk = c_k1*(x_1) + c_k2*(x_2) + ... + constant``.

    Parameters
    ----------
    pca : sklearn.decomposition.PCA
        A fitted PCA.
    value_columns : list of str
        Names of the input variables, in the order the PCA was fitted with.
    dims : sequence of int, default (1, 2)
        Components to write (1 = the first component).
    prefix : str, default 'PC'
        Name of the components ('PC', 'MLPC', ...).
    decimals : int, default 4
        Number of decimals of the coefficients.

    Returns
    -------
    list of str
        One line per component, e.g. ``'PC1: 0.4521*(u-g) - 0.3012*(g-r) + 1.2345'``.
    '''
    lines = []
    for d in dims:
        coefficients = pca.components_[d - 1]
        constant = -float(np.dot(coefficients, pca.mean_))
        terms = []
        for k, (c, name) in enumerate(zip(coefficients, value_columns)):
            sign = '-' if c < 0 else '+'
            value = f'{abs(c):.{decimals}f}*({name})'
            terms.append(('-' + value if sign == '-' else value) if k == 0 else f' {sign} {value}')
        sign = '-' if constant < 0 else '+'
        terms.append(f' {sign} {abs(constant):.{decimals}f}')
        lines.append(f'{prefix}{d}: ' + ''.join(terms))
    return lines


# PLOTS

def plot_cumulative_variance(variance_ratio, n_used=None, thresholds=(0.95, 0.99),
                             chosen=None, chosen_label=None, xlabel='Principal Components', used_label=None,
                             filename=None, show=True):
    '''
    Plot the cumulative explained variance against the number of principal components.

    Parameters
    ----------
    variance_ratio : array-like
        Explained variance ratio of each component (e.g. PCA().explained_variance_ratio_).
    n_used : int or None, default None
        Number of components used; that point is marked with a red diamond.
    thresholds : sequence of float, default (0.95, 0.99)
        Cumulative variances drawn as grey horizontal reference lines (95% dash-dot,
        99% dashed, any other dotted).
    chosen : float or None, default None
        Cumulative variance of the run's own choice, drawn as a red dotted line (or, if it
        equals one of `thresholds`, added to that line's legend label).
    chosen_label : str or None, default None
        Legend label of the `chosen` line (default: its percentage).
    xlabel : str, default 'Principal Components'
        Label of the x axis.
    used_label : str or None, default None
        Legend label of the marked point (default: '<n_used> components used').
    filename : str or None, default None
        If given, the figure is saved there (the format follows the extension, e.g. .pdf or .png).
    show : bool, default True
        If True, the figure is shown with matplotlib.pyplot.show().

    Returns
    -------
    fig, ax : matplotlib Figure and Axes

    Raises
    ------
    ImportError
        If matplotlib is not installed.
    '''
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    variance_ratio = np.asarray(variance_ratio, dtype=float)
    cumulative = np.cumsum(variance_ratio)
    numbers = np.arange(1, len(variance_ratio) + 1)
    # reference lines, keyed by value (rounded so 0.99 and 99/100 count as the same line)
    lines = {round(float(t), 6): dict(label=f'{float(t)*100:g}%', color='grey') for t in thresholds}
    if chosen is not None:
        c = round(float(chosen), 6)
        label = chosen_label or f'{c*100:g}%'
        if c in lines:
            # same value as a reference line: one line, both meanings in its label
            lines[c]['label'] = label
        else:
            lines[c] = dict(label=label, color='r')
    thresholds = sorted(lines)

    # components shown: up to one past where the curve flattens (99.9%) and one past the ones used
    n_flat = int(np.searchsorted(cumulative, 0.999)) + 2
    n_show = min(len(variance_ratio), max(n_flat, (n_used or 0) + 1, 2))

    fig, ax = plt.subplots(figsize=(8, 6))

    ax.plot(numbers, cumulative, linestyle='-', color='k', linewidth=3, alpha=0.5)

    line_styles = {0.95: '-.', 0.99: '--'}
    for t in thresholds:
        ax.axhline(t, linestyle=line_styles.get(t, ':'), alpha=0.7,
                   color=lines[t]['color'], linewidth=2, label=lines[t]['label'])

    ax.scatter(numbers, cumulative, s=80, edgecolors='k', color='k', linewidths=1,
               marker='o', label='Cumulative Explained Variance')

    if n_used:
        ax.scatter(numbers[n_used - 1], cumulative[n_used - 1], s=100, edgecolors='k', color='r',
                   linewidths=1, marker='D', zorder=3,
                   label=used_label or f'{n_used} components used')

    ax.set_xlabel(xlabel, size=18)
    ax.set_ylabel('Cumulative Explained Variance', size=18)
    ax.tick_params(axis='both', which='both', direction='in', top=True, bottom=True,
                   left=True, right=True, labelsize=16, length=4, width=1)
    if n_show <= 20:
        ax.set_xticks(np.arange(1, n_show + 1))
    else:
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlim(0.9, n_show + 0.1)
    y_min = min([cumulative[0]] + thresholds) - 0.05
    ax.set_ylim(max(0, y_min), 1.02)
    ax.grid(alpha=0.2)
    ax.legend(fontsize=18, framealpha=1)
    fig.tight_layout()

    if filename is not None:
        fig.savefig(filename, dpi=300, bbox_inches='tight')
    if show:
        plt.show()

    return fig, ax


def _central_limits(values, coverage):
    '''
    axis limits centred on the median that contain `coverage` of the values: the half-width is
    the `coverage` quantile of the distances to the median, so isolated extreme values do not
    stretch the axis
    '''
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    median = np.median(values)
    half_width = np.quantile(np.abs(values - median), coverage)
    if half_width == 0:
        # (almost) every value is the same: fall back to the full range, or a unit window
        half_width = max(np.abs(values - median).max(), 0.5)
    return median - half_width, median + half_width


def _include_values(limits, values, margin=0.03):
    '''
    widens `limits` so that every one of `values` is inside, leaving a `margin` (fraction of the
    final width) on each side that had to be widened, so no value sits on the frame
    '''
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    low, high = limits
    if len(values) == 0:
        return low, high
    new_low, new_high = min(low, values.min()), max(high, values.max())
    pad = margin * (new_high - new_low)
    if new_low < low:
        new_low -= pad
    if new_high > high:
        new_high += pad
    return new_low, new_high


def plot_projection(x, y, is_ref, is_candidate, xlabel='PC1', ylabel='PC2',
                    ref_label='Confirmed', candidate_label='Candidates',
                    sample_label='Catalogue Sources', coverage=0.9, xlim=None, ylim=None,
                    filename=None, show=True, log=None):
    '''
    Plot the result of the projection and selection in two dimensions of the auxiliary space:
    the catalogue sources in silver, the selected candidates as red triangles and the confirmed
    (reference) objects as black stars.

    Parameters
    ----------
    x, y : array-like
        Coordinates of every object in the two dimensions plotted.
    is_ref : array-like of bool
        True for the confirmed (reference) objects.
    is_candidate : array-like of bool
        True for the selected candidates.
    xlabel, ylabel : str, default 'PC1', 'PC2'
        Axis labels.
    ref_label, candidate_label, sample_label : str
        Legend labels of the confirmed objects, the candidates and the whole catalogue.
    coverage : float or None, default 0.9
        Fraction of the catalogue inside each axis: the limits are centred on the median of the
        sample and reach the `coverage` quantile of the distances to it, so a few extreme values
        do not squeeze the rest of the sample. The limits are then widened, if needed, so that
        every candidate is inside. With None, every object is shown.
    xlim, ylim : (float, float) or None, default None
        Fixed axis limits; they replace the `coverage` limits of that axis and are kept as given,
        even if some candidates fall outside (their number is printed).
    filename : str or None, default None
        If given, the figure is saved there (the format follows the extension, e.g. .pdf or .png).
    show : bool, default True
        If True, the figure is shown with matplotlib.pyplot.show().
    log : callable or None, default None
        Receives a message with the number of candidates and confirmed objects outside the
        limits (prosecco passes its own).

    Returns
    -------
    fig, ax : matplotlib Figure and Axes
    '''
    import matplotlib.pyplot as plt

    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    is_ref, is_candidate = np.asarray(is_ref, dtype=bool), np.asarray(is_candidate, dtype=bool)

    if coverage is not None and coverage > 1:
        coverage = coverage / 100
    # automatic limits: the central `coverage` of the sample, widened when needed so that every
    # candidate is inside (fixed limits given with xlim/ylim are kept as they are)
    if xlim is None and coverage is not None:
        xlim = _include_values(_central_limits(x, coverage), x[is_candidate])
    if ylim is None and coverage is not None:
        ylim = _include_values(_central_limits(y, coverage), y[is_candidate])

    fig, ax = plt.subplots(figsize=(6, 6))

    # whole catalogue (rasterized: catalogues can have many objects, and the pdf stays light)
    ax.scatter(x, y, c='silver', alpha=0.5, s=5, rasterized=True, label=sample_label)

    ax.scatter(x[is_candidate], y[is_candidate], marker='^', c='firebrick', s=45,
               edgecolors='k', linewidths=0.1, label=candidate_label)

    ax.scatter(x[is_ref], y[is_ref], marker='*', c='k', s=100,
               edgecolors='silver', linewidths=0.3, label=ref_label)

    if xlim is not None:
        ax.set_xlim(*xlim)
    if ylim is not None:
        ax.set_ylim(*ylim)

    ax.set_xlabel(xlabel, size=15)
    ax.set_ylabel(ylabel, size=15)
    ax.tick_params(axis='both', which='both', direction='in', top=True, bottom=True,
                   left=True, right=True, labelsize=15, length=4, width=1)
    ax.legend(fontsize=15, loc='upper left')
    ax.grid(alpha=0.3)
    fig.tight_layout()

    if filename is not None:
        fig.savefig(filename, dpi=300, bbox_inches='tight')
    if show:
        plt.show()

    if log is not None and (xlim is not None or ylim is not None):
        inside = np.ones(len(x), dtype=bool)
        if xlim is not None:
            inside &= (x >= xlim[0]) & (x <= xlim[1])
        if ylim is not None:
            inside &= (y >= ylim[0]) & (y <= ylim[1])
        log(f'Projection plot limits: {xlabel} {ax.get_xlim()[0]:.3g} to {ax.get_xlim()[1]:.3g}, '
            f'{ylabel} {ax.get_ylim()[0]:.3g} to {ax.get_ylim()[1]:.3g}; outside them: '
            f'{(~inside).sum()} of {len(x)} objects, {(~inside & is_candidate).sum()} of '
            f'{is_candidate.sum()} candidates, {(~inside & is_ref).sum()} of {is_ref.sum()} confirmed')

    return fig, ax


def _euclidean_matching(X, treated, ratio, replace):
    '''
    nearest neighbour matching on the euclidean distance between objects, as R MatchIt does with
    distance="euclidean" (pymatchit has no such option). Returns MatchIt's ATT weights: 1 for matched
    treated objects; for controls, the sum of 1/ratio over every treated object they were matched to,
    rescaled so the control weights add up to the number of matched controls.
    '''
    treated_idx = np.flatnonzero(treated)
    control_idx = np.flatnonzero(~treated)
    weights = np.zeros(len(X))

    if replace:
        # with replacement every treated object simply takes its `ratio` nearest controls
        k = min(ratio, len(control_idx))
        nn = NearestNeighbors(n_neighbors=k).fit(X[control_idx])
        _, neighbours = nn.kneighbors(X[treated_idx])
        np.add.at(weights, control_idx[neighbours].ravel(), 1 / k)
        weights[treated_idx] = 1
    else:
        # without replacement, like MatchIt: one control per treated object (in data order)
        # per round, `ratio` rounds, each control used at most once
        available = np.ones(len(control_idx), dtype=bool)
        matches = [[] for _ in treated_idx]
        for _ in range(ratio):
            for j, t in enumerate(treated_idx):
                if not available.any():
                    break
                d = np.sum((X[control_idx] - X[t])**2, axis=1)
                d[~available] = np.inf
                best = int(np.argmin(d))
                available[best] = False
                matches[j].append(control_idx[best])
        for t, m in zip(treated_idx, matches):
            if m:
                weights[m] += 1 / len(m)
                weights[t] = 1

    controls = ~treated
    if weights[controls].sum() > 0:
        weights[controls] *= (weights[controls] > 0).sum() / weights[controls].sum()
    return weights


# SELECTION METHODS
# Each selection method is a function that takes the auxiliary space used for selection
# (X, one row per object), the names of its dimensions and the reference flags (is_ref),
# plus its own settings, and returns one weight per object (0 for objects it ignores).
# To add a method: write it here with that interface, add its name to the `selection` check
# at the start of prosecco and add a branch for it in its SELECTION step.


def _matching_selection(X, dim_names, is_ref, method_matching, distance, discard, ratio, replace,
                        random_state, verbose, log):
    '''statistical matching of the untagged objects to the reference sample (MatchIt-style weights)'''
    if distance == 'euclidean':
        log(f'Performing nearest neighbour matching on the euclidean distance (ratio={ratio}, replace={replace})')
        return _euclidean_matching(X, is_ref, ratio, replace)

    # the treatment column gets an internal name so it never clashes with the user's columns
    treat = '_is_ref'
    formula = f"{treat} ~ " + ' + '.join(dim_names)

    matching_data = pd.DataFrame(data=X, columns=dim_names)
    matching_data[treat] = is_ref.astype(int)

    # R MatchIt's old distance names ('logit', 'probit', ...) are a glm + link in pymatchit
    if distance in ('logit', 'probit', 'cloglog', 'cauchit'):
        distance_kwargs = dict(distance='glm', link=distance)
    else:
        distance_kwargs = dict(distance=distance)

    log('Performing matching via pymatchit')
    match_it = MatchIt(data=matching_data, method=method_matching, discard=discard,
                       replace=replace, ratio=ratio, random_state=random_state, **distance_kwargs)
    # pymatchit prints its own summary; it is hidden when verbose=False
    with contextlib.nullcontext() if verbose else contextlib.redirect_stdout(io.StringIO()):
        match_it.fit(formula)

    # one weight per row of matching_data (0 for unmatched units)
    return np.asarray(match_it.weights, dtype=float)


def prosecco(
        input_catalogue,
        value_columns,
        error_columns=None,
        *,
        # input catalogue
        ref_column='ref',
        ref_tag=1,
        separator=',',
        na_flag=None,
        # missing values
        max_missing=0,
        # auxiliary space (dimensionality reduction)
        method='PCA',
        explained_variance=None,
        n_dims=None,
        n_neighbors=50,
        min_dist=0.1,
        metric_umap='euclidean',
        # selection
        selection='matching',
        method_matching='nearest',
        distance='euclidean',
        discard='none',
        ratio=50,
        replace=True,
        weight_cut=1,
        # output
        label_column='labels',
        label_ref_name='Confirmed',
        label_result_name='Candidate',
        save=False,
        output_catalogue=None,
        # plot
        show_plot=True,
        save_plot=False,
        variance_plot_file=None,
        projection_plot_file=None,
        projection_dims=(1, 2),
        projection_coverage=0.9,
        projection_xlim=None,
        projection_ylim=None,
        # equations
        save_equations=False,
        equations_file=None,
        # run
        random_state=None,
        verbose=True):
    '''
    Select extragalactic globular cluster candidates from a multi-band photometry catalogue.

    The values are projected into an auxiliary space by dimensionality reduction (chosen with
    `method`), and a selection method (chosen with `selection`; for now statistical matching)
    picks the untagged objects that resemble the reference sample in that space.

    Only `input_catalogue`, `value_columns` and `error_columns` can be given by position; every
    other parameter must be given by name (e.g. method='UMAP').

    Parameters
    ----------
    input_catalogue : str or pandas.DataFrame
        Input catalogue: either the name and path of a csv file (read with pandas) or a DataFrame
        already in memory (it is not modified).
    value_columns : list of str
        Columns with the measured values (e.g. magnitudes/colours) used to build the auxiliary space.
    error_columns : list of str or None, default None
        Columns with the uncertainties of `value_columns`, in the same order. Required for MLPCA,
        which uses them; optional for PCA and UMAP, which do not. When given, they are checked and
        their missing values are imputed together with the values.

    ref_column : str, default 'ref'
        Column flagging the reference (training) sample.
    ref_tag : int, default 1
        Value of `ref_column` that marks the reference sample; every other value is treated as untagged.
    separator : str, default ','
        Column separator of the csv files, passed to pandas read_csv/to_csv.
    na_flag : scalar or None, default None
        Value used for missing data in the csv files: read as missing (pandas na_values) and written
        for missing cells when saving (pandas na_rep). Only used when the input is a file name.

    max_missing : int, default 0
        Maximum number of missing values allowed in `value_columns` for a single object.
        Objects with more are removed; for the others, missing values (and uncertainties, when
        `error_columns` is given) are imputed with MissForest. With 0, remove any object with a
        missing value.
        Note: Even though the code includes a data imputation tool, we recommend performing data
        imputation before running the code, as it may negatively impact the code's overall performance
        when dealing with a large number of columns.

    method : {'PCA', 'MLPCA', 'UMAP'}, default 'PCA'
        Dimensionality reduction tool.
    explained_variance : float or None, default None (99%)
        Desired cumulative explained variance of the auxiliary space (0.99 or 99 both mean 99%).
        It sets how many PCA/MLPCA components are used in the selection; for UMAP it sets the
        number of UMAP dimensions (taken as the number of PCs needed to reach it).
        This is one of the two ways to choose the number of dimensions; the other is `n_dims`.
        Give at most one of them: with neither, 99% of the explained variance is used.
    n_dims : int or None, default None
        Fixed number of dimensions used in the selection (the first `n_dims` PCs/MLPCs, or the
        number of UMAP dimensions), instead of choosing it with `explained_variance`. It must be
        between 1 and the number of `value_columns`. Give either `n_dims` or `explained_variance`,
        not both.
    n_neighbors : int, default 50
        UMAP only (ignored by PCA and MLPCA). Number of nearest objects, in the space of
        `value_columns`, that UMAP uses to learn the local structure around each object.
        Small values keep fine local detail but can break the map into separate clumps;
        large values keep the large-scale layout but blur small groups. It changes which
        objects end up close to the reference sample in the UMAP space, and so the candidates.
    min_dist : float, default 0.1
        UMAP only. Minimum distance between objects in the UMAP space.
    metric_umap : str, default 'euclidean'
        UMAP only. Distance used by UMAP in the space of `value_columns`.

    selection : {'matching'}, default 'matching'
        Selection method applied in the projected space. Each selection method gives one weight
        per object; this is the place where other methods will be added.
    method_matching : str, default 'nearest'
        selection='matching' only. Matching method, as in R MatchIt.
    distance : str, default 'euclidean'
        selection='matching' only. Distance used to match objects, as in R MatchIt.
        distance='euclidean' (nearest neighbour on the euclidean distance in the auxiliary space)
        is done by this module, since pymatchit does not offer it; any other distance is passed
        to pymatchit.MatchIt.
    discard : str, default 'none'
        selection='matching' only. Common-support discarding, as in R MatchIt.
        Ignored with distance='euclidean'.
    ratio : int, default 50
        selection='matching' only. Number of untagged objects matched to each reference object.
        With the default euclidean matching with replacement, each reference object takes its `ratio` nearest untagged
        objects in the auxiliary space, and an object can be taken by several reference objects.
        Each time an object is taken it gains 1/ratio of weight; the weights are then rescaled
        so that their average over the matched objects is 1, so with `weight_cut=1` the
        candidates are the objects taken more often than average. Larger values look further
        from each reference object, so the neighbourhoods overlap more.
    replace : bool, default True
        selection='matching' only. If True, an untagged object can be matched to several
        reference objects.
    weight_cut : float, default 1
        Untagged objects with a selection weight above this value are labelled `label_result_name`.

    label_column : str, default 'labels'
        Name of the output column with the labels. It must not already exist in the
        catalogue, so no column is overwritten.
    label_ref_name : str, default 'Confirmed'
        Name of the reference sample objects in the `label_column`.
    label_result_name : str, default 'Candidate'
        Name of the resulting sample objects in the `label_column`.
    save : bool, default False
        If True, the resulting catalogue is written to disk as a csv file (the plot is saved
        separately, with `save_plot`).
        The result is always returned as a DataFrame.
    output_catalogue : str or None, default None
        Name of the resulting catalogue (giving a name also turns `save` on). If None, the
        input file name with an '_output' suffix is used ('<catalogue_name>.csv' -> '<catalogue_name>_output.csv');
        when the input is a DataFrame there is no file name to derive it from, so `output_catalogue` must be given.

    show_plot : bool, default True
        If True, the plots are shown on screen (matplotlib.pyplot.show, once, at the end of the
        run); set it to False to hide them. With show_plot=False and save_plot=False no plot is
        made (and matplotlib is not needed). See Notes for what the plots show.
    save_plot : bool, default False
        If True, the plots are written to disk.
    variance_plot_file : str or None, default None
        Name of the cumulative explained variance plot file (giving a name also turns `save_plot`
        on); the format follows the extension (.pdf, .png, ...). If None, the input file name with
        a '_cumulative_explained_variance' suffix is used
        ('<catalogue_name>.csv' -> '<catalogue_name>_cumulative_explained_variance.pdf').
    projection_plot_file : str or None, default None
        Name of the projection plot file (giving a name also turns `save_plot` on). If None, the
        input file name with the two dimensions plotted is used
        ('<catalogue_name>.csv' -> '<catalogue_name>_PC1_vs_PC2.pdf', or MLPC/UMAP).
        When the input is a DataFrame there is no file name to derive the default names from, so
        both file names must be given to save the plots.
    projection_dims : tuple of two int, default (1, 2)
        Dimensions of the auxiliary space shown in the projection plot (1 = PC1/MLPC1/UMAP1).
        With a 1-dimensional UMAP space and the default, the projection plot is skipped.
    projection_coverage : float or None, default 0.9
        Fraction of the catalogue shown along each axis of the projection plot (0.9 or 90 both
        mean 90%): the limits are centred on the median of the sample and reach the 90% quantile
        of the distances to it, so a few objects with extreme values do not squeeze the rest of
        the sample into a corner. The limits are then widened, if needed, so that every
        candidate is inside. With None, every object is shown. The numbers of objects and
        confirmed objects left outside are printed.
    projection_xlim, projection_ylim : (float, float) or None, default None
        Fixed limits of the projection plot axes, e.g. (-4, 4); they replace the
        `projection_coverage` limits of that axis and are kept as given, even if some candidates
        fall outside (their number is printed).

    save_equations : bool, default False
        PCA and MLPCA only. Every run prints the equations of the two components shown in the
        projection plot (`projection_dims`, PC1 and PC2 by default) as linear combinations of
        the input variables, e.g. ``PC1: 0.4521*(u-g) - 0.3012*(g-r) + 1.2345``. If True, they
        are also written to a text file, one line per component. With MLPCA the equations apply
        to the de-noised values. UMAP is non-linear, so it has no equations.
    equations_file : str or None, default None
        Name of the equations file (giving a name also turns `save_equations` on). If None, the
        input file name with a '_PC_equations' suffix is used
        ('<catalogue_name>.csv' -> '<catalogue_name>_PC_equations.txt', or '_MLPC_equations.txt'
        for MLPCA); when the input is a DataFrame, `equations_file` must be given.

    random_state : int or None, default None
        Seed for UMAP and the matching, for reproducible results.
    verbose : bool, default True
        If True, progress messages are printed; if False, the function runs silently.

    Returns
    -------
    pandas.DataFrame
        Every column of the input catalogue (objects removed by `max_missing` are left out), plus:
        the coordinates in every new dimension ('PC1'..., 'MLPC1'... or 'UMAP1'...), 'n_missing'
        (missing values of each object before imputation), 'weights' (selection weight) and
        `label_column` (`label_ref_name`, `label_result_name` or 'No label').

    Raises
    ------
    ValueError
        If `method` or `selection` is unknown; if MLPCA is asked for without `error_columns`;
        if `value_columns` and `error_columns` have different lengths; if both `n_dims` and
        `explained_variance` are given, or `n_dims` is not between 1 and the number of
        `value_columns`; if distance='euclidean' is used with a `method_matching` other than
        'nearest'; if a column created by the function already exists in the catalogue; or if
        `save` is True for a DataFrame input without `output_catalogue`, or `save_plot` is
        True for it without both plot file names, or `save_equations` is True for it without
        `equations_file`; if `projection_dims` is not two different
        positive integers within the dimensions of the auxiliary space.
    KeyError
        If `value_columns`, `error_columns` or `ref_column` are not in the catalogue.
    TypeError
        If `input_catalogue` is neither a file name nor a DataFrame, or `output_catalogue` or
        a plot or equations file is not a file name; or if a parameter after `error_columns` is given by position.
    RuntimeError
        If MLPCA does not converge.
    ImportError
        If an optional package is needed and missing: umap-learn (method='UMAP'), missforest
        (missing values to impute) or matplotlib (show_plot or save_plot True).

    Notes
    -----
    Every run makes two plots:

    - the cumulative explained variance of the principal components, with grey reference lines
      at 95% and 99% and the number of dimensions used marked in red. A red dotted line shows
      the run's own choice: the `explained_variance` given, when it is not 95% or 99%; or, with
      `n_dims`, the variance those dimensions reach, rounded to an integer percentage (when that
      is 95% or 99%, the existing line's label says so instead). With MLPCA the components are
      those of the de-noised data; with UMAP they are the PCs of the values (whose number sets
      the UMAP dimensions).
    - the projection and selection: two dimensions of the auxiliary space (`projection_dims`),
      with the catalogue sources in silver, the candidates as red triangles and the confirmed
      objects as black stars, zoomed on the central 90% of the sample (`projection_coverage`) and widened
      so that every candidate is inside.

    Please cite the methods used in a run (see the module docstring, ``help(prosecco)``):
    MatchIt for the matching, plus the paper of the dimensionality reduction (MLPCA or UMAP)
    and of MissForest when imputation was used.

    Examples
    --------
    >>> import prosecco
    >>> values = ['u-g', 'u-r', 'u-i', 'g-r', 'g-i', 'r-i']
    >>> catalogue = prosecco.prosecco('catalogue.csv', values,
    ...                               method='PCA',
    ...                               explained_variance=0.99,   # or n_dims=3
    ...                               max_missing=2,
    ...                               save=True,                 # writes catalogue_output.csv
    ...                               save_plot=True)            # writes catalogue_cumulative_explained_variance.pdf
    >>> catalogue['labels'].value_counts()

    MLPCA also needs the uncertainties, given as the third argument:

    >>> errors = ['err_u-g', 'err_u-r', 'err_u-i', 'err_g-r', 'err_g-i', 'err_r-i']
    >>> catalogue = prosecco.prosecco('catalogue.csv', values, errors, method='MLPCA')
    '''
    log = print if verbose else (lambda *args, **kwargs: None)

    # NUMBER OF DIMENSIONS: either fixed (n_dims) or from the explained variance (default 99%)
    if n_dims is not None and explained_variance is not None:
        raise ValueError("give either n_dims (fixed number of dimensions) or explained_variance "
                         "(number of dimensions from the variance threshold), not both")
    if n_dims is not None:
        if isinstance(n_dims, bool) or not isinstance(n_dims, (int, np.integer)) or n_dims < 1:
            raise ValueError(f"n_dims must be a positive integer, not {n_dims!r}")
        if n_dims > len(value_columns):
            raise ValueError(f"n_dims={n_dims} is larger than the number of value_columns "
                             f"({len(value_columns)}), the most dimensions available")
        n_dims = int(n_dims)
    else:
        if explained_variance is None:
            explained_variance = 0.99
        if explained_variance > 1:
            explained_variance = explained_variance / 100

    # methods that need the uncertainties of the values
    methods_with_errors = ('MLPCA',)

    if method not in ('PCA', 'MLPCA', 'UMAP'):
        raise ValueError(f"Unknown dimensionality reduction method '{method}': use 'PCA', 'MLPCA' or 'UMAP'")
    else:
        log(f'Dimensionality reduction method chosen: {method}')

    if method in methods_with_errors and not error_columns:
        raise ValueError(f"method='{method}' uses the uncertainties of the values: "
                         "pass error_columns=[...] with one error column per value column")

    if selection not in ('matching',):
        raise ValueError(f"Unknown selection method '{selection}': use 'matching'")
    else:
        log(f'Selection method chosen: {selection}')

    # IMPORT DATA
    if isinstance(input_catalogue, pd.DataFrame):
        data = input_catalogue.reset_index(drop=True)
    elif isinstance(input_catalogue, (str, os.PathLike)):
        log('Importing data')
        data = pd.read_csv(input_catalogue, sep=separator, na_values=na_flag)
    else:
        raise TypeError(f"input_catalogue must be a file name or a pandas DataFrame, not {type(input_catalogue).__name__}")

    # output file names, resolved before the computation so a bad setting fails right away
    if output_catalogue is not None:
        if not isinstance(output_catalogue, (str, os.PathLike)):
            raise TypeError(f"output_catalogue must be a file name or None, not {type(output_catalogue).__name__}")
        save = True
    elif save:
        if isinstance(input_catalogue, pd.DataFrame):
            raise ValueError("the input is a DataFrame, so there is no file name to derive the output "
                             "name from: pass output_catalogue='name.csv'")
        root, ext = os.path.splitext(os.fspath(input_catalogue))
        output_catalogue = f'{root}_output{ext or ".csv"}'

    # dimensions of the projection plot
    if (not isinstance(projection_dims, (tuple, list)) or len(projection_dims) != 2
            or any(isinstance(d, bool) or not isinstance(d, (int, np.integer)) or d < 1
                   for d in projection_dims)
            or projection_dims[0] == projection_dims[1]):
        raise ValueError(f"projection_dims must be two different positive integers, like (1, 2), "
                         f"not {projection_dims!r}")
    projection_dims = (int(projection_dims[0]), int(projection_dims[1]))
    dim_prefix = {'PCA': 'PC', 'MLPCA': 'MLPC', 'UMAP': 'UMAP'}[method]

    # plot file names: giving one turns save_plot on; the others are derived from the input name
    for name, value in (('variance_plot_file', variance_plot_file),
                        ('projection_plot_file', projection_plot_file)):
        if value is not None:
            if not isinstance(value, (str, os.PathLike)):
                raise TypeError(f"{name} must be a file name or None, not {type(value).__name__}")
            save_plot = True
    if save_plot and (variance_plot_file is None or projection_plot_file is None):
        if isinstance(input_catalogue, pd.DataFrame):
            raise ValueError("the input is a DataFrame, so there is no file name to derive the plot "
                             "names from: pass variance_plot_file='name.pdf' and "
                             "projection_plot_file='name.pdf'")
        root = os.path.splitext(os.fspath(input_catalogue))[0]
        if variance_plot_file is None:
            variance_plot_file = f'{root}_cumulative_explained_variance.pdf'
        if projection_plot_file is None:
            i, j = projection_dims
            projection_plot_file = f'{root}_{dim_prefix}{i}_vs_{dim_prefix}{j}.pdf'

    # equations file name: giving one turns save_equations on; the default comes from the input name
    if equations_file is not None:
        if not isinstance(equations_file, (str, os.PathLike)):
            raise TypeError(f"equations_file must be a file name or None, not {type(equations_file).__name__}")
        save_equations = True
    elif save_equations:
        if isinstance(input_catalogue, pd.DataFrame):
            raise ValueError("the input is a DataFrame, so there is no file name to derive the equations "
                             "file name from: pass equations_file='name.txt'")
        root = os.path.splitext(os.fspath(input_catalogue))[0]
        equations_file = f'{root}_{dim_prefix}_equations.txt'

    value_columns = list(value_columns)
    error_columns = [] if error_columns is None else list(error_columns)
    if error_columns and len(value_columns) != len(error_columns):
        raise ValueError(f"value_columns ({len(value_columns)}) and error_columns ({len(error_columns)}) "
                         "must have the same length, one uncertainty per value")
    missing_columns = [c for c in value_columns + error_columns + [ref_column] if c not in data.columns]
    if missing_columns:
        raise KeyError(f"columns not found in the catalogue: {missing_columns}")

    if selection == 'matching' and distance == 'euclidean' and method_matching != 'nearest':
        raise ValueError("distance='euclidean' is only available with method_matching='nearest'")

    # the new columns must not overwrite any column
    if label_column in ('n_missing', 'weights'):
        raise ValueError(f"label_column '{label_column}' is a column created by this function: choose another name")
    clashes = [c for c in ['n_missing', 'weights', label_column] if c in data.columns]
    if clashes:
        raise ValueError(f"the columns {clashes} already exist in the catalogue and would be overwritten: "
                         "rename them in the catalogue or choose another label_column")

    # MISSING VALUES
    # objects with more than max_missing missing values in the value columns are cut
    n_missing = data[value_columns].isna().sum(axis=1)
    n_cut = int((n_missing > max_missing).sum())
    data = data[n_missing <= max_missing].reset_index(drop=True)
    data['n_missing'] = n_missing[n_missing <= max_missing].to_numpy()
    log(f'{n_cut} objects removed for having more than {max_missing} missing values; {len(data)} remain')

    # the remaining missing values (and uncertainties, when given) are imputed with MissForest
    impute_columns = value_columns + error_columns
    impute_data = data[impute_columns]
    imputed_data = impute_data
    if impute_data.isna().to_numpy().any():
        from missforest.missforest import MissForest

        log(f'Imputing missing values of {int(impute_data.isna().any(axis=1).sum())} objects with MissForest')
        imputer = MissForest()
        imputed_array = imputer.fit_transform(impute_data)
        imputed_data = pd.DataFrame(imputed_array, columns=impute_columns)

    X_values = imputed_data[value_columns].to_numpy()
    X_errors = imputed_data[error_columns].to_numpy() if error_columns else None

    # AUXILIARY SPACE
    # creating the auxiliary space using dimensionality reduction:
    variance_ratio = None
    if method == 'MLPCA':
        # Data de-noising using maximum likelihood PCA:
        log('Computing MLPCs')
        U, S, V = MLPCA(X=X_values, Xsd=X_errors, p=len(value_columns)-1, log=log)
        clean_data = np.asarray(U @ S @ V)

        # Principal component analysis
        pca = PCA()
        projected = pca.fit_transform(clean_data)
        variance_ratio = pca.explained_variance_ratio_

        n_dims_used = _choose_n_dims(variance_ratio, n_dims, explained_variance, 'MLPC', log)

        dim_names = [f'MLPC{i+1}' for i in range(projected.shape[1])]
        plot_xlabel = 'ML Principal Components'
        plot_used_label = f'{n_dims_used} ML Principal Components'

    elif method == 'PCA':
        # Principal component analysis
        log('Computing PCs')
        pca = PCA()
        projected = pca.fit_transform(X_values)
        variance_ratio = pca.explained_variance_ratio_

        n_dims_used = _choose_n_dims(variance_ratio, n_dims, explained_variance, 'PC', log)

        dim_names = [f'PC{i+1}' for i in range(projected.shape[1])]
        plot_xlabel = 'Principal Components'
        plot_used_label = f'{n_dims_used} Principal Components'

    elif method == 'UMAP':
        import umap

        if n_dims is not None:
            n_dims_used = n_dims
            log(f'{n_dims_used} UMAP dimensions used (set with n_dims)')
        else:
            # UMAP has no explained variance: its number of dimensions is taken from a PCA of the same data
            log(f'UMAP has no explained variance: the {explained_variance*100:g}% explained variance is '
                'computed with a PCA of the same values, and the number of PCs needed to reach it '
                'is used as the number of UMAP dimensions.')
            variance_ratio = PCA().fit(X_values).explained_variance_ratio_
            n_dims_used = _choose_n_dims(variance_ratio, None, explained_variance, 'PC', log)
            log(f'To set the number of UMAP dimensions directly, without depending on the PCA, use '
                f'n_dims instead (n_dims={n_dims_used} gives the same {n_dims_used} dimensions as this run).')

        log(f'Computing {n_dims_used}-dimensional UMAP space')
        umap_model = umap.UMAP(n_neighbors=n_neighbors, min_dist=min_dist, n_components=n_dims_used,
                               metric=metric_umap, random_state=random_state).fit(X_values)
        projected = umap_model.embedding_

        dim_names = [f'UMAP{i+1}' for i in range(projected.shape[1])]
        plot_xlabel = 'Principal Components'
        plot_used_label = f'{n_dims_used} PCs = {n_dims_used} UMAP dimensions'

    # the new dimensions must not overwrite any column either
    if label_column in dim_names:
        raise ValueError(f"label_column '{label_column}' is a column created by this function: choose another name")
    clashes = [c for c in dim_names if c in data.columns]
    if clashes:
        raise ValueError(f"the columns {clashes} already exist in the catalogue and would be overwritten: "
                         "rename them in the catalogue")

    # EQUATIONS
    # the components shown in the projection plot, as linear combinations of the input variables
    if method in ('PCA', 'MLPCA'):
        if max(projection_dims) > pca.components_.shape[0]:
            raise ValueError(f"projection_dims={projection_dims} asks for dimension {max(projection_dims)}, "
                             f"but the auxiliary space has {pca.components_.shape[0]}")
        equations = pc_equations(pca, value_columns, dims=projection_dims, prefix=dim_prefix)
        kind = 'ML principal components' if method == 'MLPCA' else 'principal components'
        if projection_dims == (1, 2):
            which = f'the first two {kind} of the {n_dims_used} used'
        else:
            which = (f'{dim_prefix}{projection_dims[0]} and {dim_prefix}{projection_dims[1]}, '
                     f'of the {n_dims_used} {kind} used')
        note = ', applied to the de-noised values' if method == 'MLPCA' else ''
        log(f'Printing the equations of {which}, from the input variables{note}:')
        for line in equations:
            log(f'  {line}')
        if save_equations:
            log(f'Writing the equations to {equations_file}')
            with open(equations_file, 'w') as f:
                f.write('\n'.join(equations) + '\n')
        else:
            log("The equations were not saved: to save them as a .txt file, set save_equations=True "
                "(or give a name with equations_file='name.txt')")
        log('')
    elif save_equations:
        log('UMAP is non-linear, so its dimensions have no equations: no equations file written')

    # VARIANCE PLOT
    # cumulative explained variance of the principal components, with the dimensions used marked
    # (shown at the end of the run, together with the projection plot)
    if show_plot or save_plot:
        if variance_ratio is None:
            # UMAP with n_dims: the PCA is only needed for the plot
            variance_ratio = PCA().fit(X_values).explained_variance_ratio_
        # the run's own choice, in red: the explained_variance asked for (when it is not 95% or
        # 99%, which are always drawn), or the variance that n_dims reaches, rounded to an integer %
        if n_dims is not None:
            reached = int(round(np.sum(variance_ratio[:n_dims]) * 100))
            chosen, chosen_label = reached / 100, f'{reached}% (n_dims = {n_dims})'
        elif round(explained_variance, 6) not in (0.95, 0.99):
            chosen, chosen_label = explained_variance, f'{explained_variance*100:g}% (chosen)'
        else:
            chosen, chosen_label = None, None
        if save_plot:
            log(f'Writing the cumulative explained variance plot to {variance_plot_file}')
        variance_fig, _ = plot_cumulative_variance(
            variance_ratio, n_used=n_dims_used, thresholds=(0.95, 0.99),
            chosen=chosen, chosen_label=chosen_label,
            xlabel=plot_xlabel, used_label=plot_used_label,
            filename=variance_plot_file if save_plot else None, show=False)


    # SELECTION
    # every selection method receives the auxiliary space used for selection and the reference
    # flags, and returns one weight per object; untagged objects with weight > weight_cut are selected
    is_ref = (data[ref_column] == ref_tag).to_numpy()
    X_selection = projected[:, :n_dims_used]

    if selection == 'matching':
        weights = _matching_selection(X_selection, dim_names[:n_dims_used], is_ref,
                                      method_matching, distance, discard, ratio, replace,
                                      random_state, verbose, log)

    is_candidate = ~is_ref & (weights > weight_cut)
    labels = np.select([is_ref, is_candidate], [label_ref_name, label_result_name], default='No label')

    log(f'\n{is_candidate.sum()} candidates were selected!\n')

    # PROJECTION PLOT
    # two dimensions of the auxiliary space: whole sample, candidates and confirmed objects
    if show_plot or save_plot:
        import matplotlib.pyplot as plt

        i, j = projection_dims
        projection_fig = None
        if max(i, j) > projected.shape[1]:
            if projected.shape[1] < 2 and projection_dims == (1, 2):
                log('The auxiliary space has a single dimension: no projection plot')
                if save_plot:
                    projection_plot_file = None
            else:
                raise ValueError(f"projection_dims={projection_dims} asks for dimension {max(i, j)}, "
                                 f"but the auxiliary space has {projected.shape[1]}")
        else:
            if save_plot:
                log(f'Writing the projection plot to {projection_plot_file}')
            projection_fig, _ = plot_projection(
                projected[:, i - 1], projected[:, j - 1], is_ref, is_candidate,
                xlabel=dim_names[i - 1], ylabel=dim_names[j - 1],
                ref_label=label_ref_name,
                # 'Candidate' -> 'Candidates' in the legend
                candidate_label=label_result_name if label_result_name.endswith('s') else label_result_name + 's',
                coverage=projection_coverage, xlim=projection_xlim, ylim=projection_ylim,
                filename=projection_plot_file if save_plot else None, show=False, log=log)

        if not save_plot:
            log("The plots were not saved: to save them as .pdf files, set save_plot=True "
                "(or give names with variance_plot_file='name.pdf' and projection_plot_file='name.pdf')")

        if show_plot:
            plt.show()
        else:
            # saved only: free the figures so repeated runs do not pile up open figures
            plt.close(variance_fig)
            if projection_fig is not None:
                plt.close(projection_fig)


    # OUTPUT
    result = data.copy()
    # add columns with coordinates of the objects in the new dimensions to the original dataset
    result[dim_names] = projected

    # add matching informations
    result['weights'] = weights
    result[label_column] = labels

    if save:
        log(f'Writing output to {output_catalogue}')
        result.to_csv(output_catalogue, sep=separator, na_rep='' if na_flag is None else na_flag, index=False)

    log('Finished!')
    return result
