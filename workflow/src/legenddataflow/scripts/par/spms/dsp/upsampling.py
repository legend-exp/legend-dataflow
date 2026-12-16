"""
Phase-resolved template construction for SiPM pulses.

The DAQ samples at times unrelated to the pulse arrival, so a set of 1 pe
waveforms has a uniform spread of sub-sample phases. Placing every waveform
on a grid ``upsample_factor`` times finer than the DAQ sampling and taking
medians gives a template on that fine grid without interpolation.

Two methods place the waveforms on the fine grid:

- ``bins``: an ordering by a pairwise comparison of the rising edges splits
  the waveforms into ``upsample_factor`` equal groups. Each waveform is then
  reassigned to the phase of the provisional template that fits it best.
  This assumes that the sub-sample offsets span exactly one sample.
- ``offsets`` (equivalent-time sampling): every waveform gets its own integer
  offset on the fine grid, first from its 50 % crossing time, then from a
  chi2 scan against the provisional template. The template is the median per
  fine bin. Misalignment by whole samples is absorbed.

In both, the chi2 also serves as a purity cut.
"""

from __future__ import annotations

import numpy as np
from lgdo.types import WaveformTable

RISE_WINDOW = (2, 1)
RISE_LEVEL = 0.1
MIN_BIN_ENTRIES = 5
MAX_NEGATIVE_STEPS = 0.2
MIN_RISE_STEPS = 8
OFFSET_SEARCH = 2
EDGE_LEVEL = 0.5
PEAK_WINDOW = 3
MAX_OFFSET = 3
OUTLIER_SIGMAS = 5


def compute_comparison_matrix(wfs: np.ndarray, wf_range=None) -> np.ndarray:
    """
    Antisymmetric pairwise comparison matrix used to order waveforms by phase.

    Entry ``(i, j)`` is ``sign_ij * ||wf_i - wf_j||^2``, where ``sign_ij`` is
    +1 if ``sum(wf_i - wf_j) <= 0`` over ``wf_range`` and -1 otherwise. On the
    rising edge an earlier waveform has larger values, hence a negative row sum,
    and is sorted last by :func:`reorder_waveforms_by_similarity`. The diagonal
    is zero.

    Parameters
    ----------
    wfs : numpy.ndarray
        Waveforms, ``(n_waveforms, n_samples)``.
    wf_range : list of int, optional
        ``[start, stop]`` sample range of the comparison, normally the rising
        edge of the pulse.

    Returns
    -------
    numpy.ndarray
        ``(n_waveforms, n_waveforms)`` comparison matrix.
    """
    if wf_range is not None:
        wfs = wfs[:, wf_range[0] : wf_range[1]]
    wfs = np.asarray(wfs, dtype="float64")

    sums = wfs.sum(axis=1)
    sign = np.where(sums[:, None] - sums[None, :] <= 0, 1.0, -1.0)

    sq_norm = np.einsum("ij,ij->i", wfs, wfs)
    magnitude = sq_norm[:, None] + sq_norm[None, :] - 2 * (wfs @ wfs.T)
    np.maximum(magnitude, 0, out=magnitude)

    matrix = sign * magnitude
    np.fill_diagonal(matrix, 0)
    return matrix


def reorder_waveforms_by_similarity(
    wf_tab: WaveformTable, mask: np.ndarray, wf_range=None
):
    """
    Order the masked waveforms by falling comparison-matrix row sum.

    Parameters
    ----------
    wf_tab : lgdo.types.WaveformTable
        Waveforms.
    mask : numpy.ndarray
        Bool mask of the waveforms ordered.
    wf_range : list of int, optional
        Sample range of the comparison, see :func:`compute_comparison_matrix`.

    Returns
    -------
    reordered_wf_tab : lgdo.types.WaveformTable
        The masked waveforms in the new order.
    reordered_matrix : numpy.ndarray
        Comparison matrix in the new order.
    sorted_row_sums : numpy.ndarray
        Row sums in the new order.
    sorted_indices : numpy.ndarray
        Indices into the original table, in the new order.
    """
    wfs = wf_tab.values.nda[mask]
    matrix = compute_comparison_matrix(wfs, wf_range=wf_range)

    row_sums = np.sum(matrix, axis=1)
    sorted_indices = np.argsort(row_sums)[::-1]

    reordered_wf_tab = WaveformTable(
        values=wfs[sorted_indices],
        dt=wf_tab.dt[0],
        dt_units="ns",
        t0=wf_tab.t0[0],
        t0_units="ns",
    )

    return (
        reordered_wf_tab,
        matrix[sorted_indices][:, sorted_indices],
        row_sums[sorted_indices],
        np.where(mask)[0][sorted_indices],
    )


def rise_range(wfs: np.ndarray) -> list[int]:
    """
    Sample range of the rising edge of the median waveform.

    It runs from ``RISE_WINDOW[0]`` samples before the rise start (the first
    sample after the last one below ``RISE_LEVEL`` of the maximum) to
    ``RISE_WINDOW[1]`` samples after the maximum, so slow and fast pulses are
    both covered.

    Parameters
    ----------
    wfs : numpy.ndarray
        Waveforms, ``(n, samples)``.

    Returns
    -------
    list of int
        ``[start, stop]`` sample range.
    """
    med = np.nanpercentile(wfs, 50, axis=0)
    imax = int(np.nanargmax(med))
    below = np.where(med[:imax] < RISE_LEVEL * med[imax])[0]
    start = int(below[-1]) + 1 if len(below) else max(imax - RISE_WINDOW[0], 0)
    return [max(start - RISE_WINDOW[0], 0), imax + RISE_WINDOW[1]]


def initial_phase_bins(wfs: np.ndarray, upsample_factor: int, wf_range=None):
    """
    Phase bin of every waveform from the rising-edge comparison ordering.

    The waveforms are ordered by falling comparison-matrix row sum and split
    into ``upsample_factor`` groups of equal size.

    Parameters
    ----------
    wfs : numpy.ndarray
        Waveforms, ``(n, samples)``.
    upsample_factor : int
        Number of phase bins.
    wf_range : list of int, optional
        Sample range of the comparison; :func:`rise_range` if not given.

    Returns
    -------
    numpy.ndarray
        Phase bin of every waveform.
    """
    if wf_range is None:
        wf_range = rise_range(wfs)
    matrix = compute_comparison_matrix(wfs, wf_range=wf_range)
    order = np.argsort(matrix.sum(axis=1))[::-1]
    bins = np.empty(len(wfs), dtype=int)
    for n, group in enumerate(np.array_split(order, upsample_factor)):
        bins[group] = n
    return bins


def interleave_bins(
    wfs: np.ndarray, bins: np.ndarray, upsample_factor: int, previous=None
):
    """
    Upsampled template from the medians of the phase bins.

    Bin ``n`` is placed at fine-grid phase ``n``: sample
    ``k * upsample_factor + n`` of the template is the median of the bin-``n``
    waveforms at sample ``k``.

    Parameters
    ----------
    wfs : numpy.ndarray
        Waveforms, ``(n, samples)``.
    bins : numpy.ndarray
        Phase bin of every waveform.
    upsample_factor : int
        Number of phase bins.
    previous : numpy.ndarray, optional
        Earlier template. Bins with fewer than ``MIN_BIN_ENTRIES`` waveforms keep
        its values, or the median of all waveforms if not given.

    Returns
    -------
    template : numpy.ndarray
        Template of length ``samples * upsample_factor``.
    avgs : numpy.ndarray
        Bin medians, ``(samples, upsample_factor)``.
    """
    wf_len = wfs.shape[1]
    template = np.zeros(wf_len * upsample_factor)
    avgs = np.zeros((wf_len, upsample_factor))
    fallback = np.nanpercentile(wfs, 50, axis=0)
    for n in range(upsample_factor):
        members = wfs[bins == n]
        if len(members) >= MIN_BIN_ENTRIES:
            avg = np.nanpercentile(members, 50, axis=0)
        elif previous is not None:
            avg = previous[n::upsample_factor][:wf_len]
        else:
            avg = fallback
        avgs[:, n] = avg
        template[n::upsample_factor] = avg
    return template, avgs


def assign_phase_bins(wfs: np.ndarray, template: np.ndarray, upsample_factor: int):
    """
    Assign every waveform to the template phase that fits it best.

    For each phase ``n`` the template is decimated to the raw grid, the
    amplitude is fitted by least squares and the chi2 is computed. The phase
    with the smallest chi2 is assigned.

    Parameters
    ----------
    wfs : numpy.ndarray
        Waveforms, ``(n, samples)``.
    template : numpy.ndarray
        Upsampled template.
    upsample_factor : int
        Number of phase bins.

    Returns
    -------
    bins : numpy.ndarray
        Phase bin of every waveform.
    amplitudes : numpy.ndarray
        Fitted amplitude of every waveform.
    chi2 : numpy.ndarray
        Chi2 of every waveform.
    """
    wf_len = wfs.shape[1]
    n_wf = len(wfs)
    chi2 = np.full((n_wf, upsample_factor), np.inf)
    amps = np.zeros((n_wf, upsample_factor))
    for n in range(upsample_factor):
        t = template[n::upsample_factor][:wf_len]
        norm = np.dot(t, t)
        if norm <= 0:
            continue
        a = wfs @ t / norm
        residual = wfs - a[:, None] * t[None, :]
        chi2[:, n] = np.einsum("ij,ij->i", residual, residual)
        amps[:, n] = a
    bins = np.argmin(chi2, axis=1)
    idx = np.arange(n_wf)
    return bins, amps[idx, bins], chi2[idx, bins]


def upsampled_template_waveform(wfs_in: WaveformTable, upsample_factor: int = 4):
    """
    Upsampled template from waveforms that are already sorted by phase.

    The waveforms are split into ``upsample_factor`` groups of equal size and
    interleaved with :func:`interleave_bins`.

    Parameters
    ----------
    wfs_in : lgdo.types.WaveformTable
        Waveforms, sorted by phase.
    upsample_factor : int, optional
        Number of phase bins.

    Returns
    -------
    template : numpy.ndarray
        Template of length ``samples * upsample_factor``.
    avgs : numpy.ndarray
        Group medians, ``(samples, upsample_factor)``.

    Raises
    ------
    ValueError
        If ``upsample_factor`` is not a positive integer.
    """
    if not isinstance(upsample_factor, int) or upsample_factor < 1:
        msg = "Upsample factor must be a positive integer"
        raise ValueError(msg)
    wfs = wfs_in.values.nda
    bins = np.empty(len(wfs), dtype=int)
    for n, group in enumerate(np.array_split(np.arange(len(wfs)), upsample_factor)):
        bins[group] = n
    return interleave_bins(wfs, bins, upsample_factor)


def edge_times(wfs: np.ndarray, level: float = EDGE_LEVEL):
    """
    Time at which the rising edge of each waveform crosses ``level`` of its peak.

    The peak is taken within ``PEAK_WINDOW`` samples of the median peak position
    of the cluster, and the crossing is searched backwards from it, so pile-up
    pulses elsewhere in the window are ignored.

    Parameters
    ----------
    wfs : numpy.ndarray
        Baseline-subtracted waveforms, ``(n, samples)``.
    level : float, optional
        Fraction of the peak.

    Returns
    -------
    times : numpy.ndarray
        Crossing times in raw samples, interpolated linearly between samples.
    peaks : numpy.ndarray
        Peak heights.
    """
    centre = int(np.median(np.argmax(wfs, axis=1)))
    lo = max(centre - PEAK_WINDOW, 0)
    hi = min(centre + PEAK_WINDOW + 1, wfs.shape[1])
    t = np.full(len(wfs), float(centre))
    peaks = np.zeros(len(wfs))
    for i, x in enumerate(wfs):
        imax = lo + int(np.argmax(x[lo:hi]))
        peaks[i] = x[imax]
        below = np.nonzero(x[:imax] < level * x[imax])[0]
        if x[imax] <= 0 or len(below) == 0:
            t[i] = imax
            continue
        k = int(below[-1])
        t[i] = k + (level * x[imax] - x[k]) / (x[k + 1] - x[k])
    return t, peaks


def place_on_fine_grid(
    wfs: np.ndarray, offsets: np.ndarray, upsample_factor: int
) -> np.ndarray:
    """
    Median template with sample ``k`` of waveform ``i`` at fine index ``k * U + offsets[i]``.

    Parameters
    ----------
    wfs : numpy.ndarray
        Amplitude-normalised waveforms, ``(n, samples)``.
    offsets : numpy.ndarray
        Integer fine-grid offset of every waveform.
    upsample_factor : int
        Fine samples per raw sample, ``U``.

    Returns
    -------
    numpy.ndarray
        Template of length ``samples * U``. Bins with fewer than
        ``MIN_BIN_ENTRIES`` entries are interpolated from their neighbours.
    """
    n_len = wfs.shape[1] * upsample_factor
    idx = np.arange(wfs.shape[1])[None, :] * upsample_factor + offsets[:, None]
    ok = (idx >= 0) & (idx < n_len) & np.isfinite(wfs)
    vals, fine = wfs[ok], idx[ok]
    order = np.argsort(fine, kind="stable")
    vals, fine = vals[order], fine[order]
    edges = np.searchsorted(fine, np.arange(n_len + 1))
    template = np.full(n_len, np.nan)
    for b in range(n_len):
        if edges[b + 1] - edges[b] >= MIN_BIN_ENTRIES:
            template[b] = np.median(vals[edges[b] : edges[b + 1]])
    good = np.isfinite(template)
    if not good.any():
        return np.zeros(n_len)
    return np.interp(np.arange(n_len), np.nonzero(good)[0], template[good])


def fit_fine_offsets(
    wfs: np.ndarray,
    template: np.ndarray,
    offsets: np.ndarray,
    upsample_factor: int,
    search: int,
):
    """
    Best fine offset of every waveform within ``search`` fine samples of its current one.

    Parameters
    ----------
    wfs : numpy.ndarray
        Waveforms, ``(n, samples)``.
    template : numpy.ndarray
        Fine-grid template.
    offsets : numpy.ndarray
        Current integer fine offsets.
    upsample_factor : int
        Fine samples per raw sample.
    search : int
        Fine samples scanned on either side.

    Returns
    -------
    offsets : numpy.ndarray
        Best offsets.
    amplitudes : numpy.ndarray
        Least-squares amplitudes of the best fits.
    chi2 : numpy.ndarray
        Chi2 of the best fits.
    """
    n_len = len(template)
    k = np.arange(wfs.shape[1])[None, :] * upsample_factor
    ss = np.einsum("ij,ij->i", wfs, wfs)
    best_chi = np.full(len(wfs), np.inf)
    best_off = offsets.copy()
    best_amp = np.zeros(len(wfs))
    for d in range(-search, search + 1):
        model = template[np.clip(k + (offsets + d)[:, None], 0, n_len - 1)]
        mm = np.einsum("ij,ij->i", model, model)
        wm = np.einsum("ij,ij->i", wfs, model)
        with np.errstate(divide="ignore", invalid="ignore"):
            chi = ss - wm * wm / mm
        better = (chi < best_chi) & (wm > 0) & (mm > 0)
        best_chi[better] = chi[better]
        best_off[better] = offsets[better] + d
        best_amp[better] = wm[better] / mm[better]
    return best_off, best_amp, best_chi


def smooth_over_sample(template: np.ndarray, upsample_factor: int) -> np.ndarray:
    """
    Running mean of ``template`` over one raw sample.

    Parameters
    ----------
    template : numpy.ndarray
        Fine-grid template.
    upsample_factor : int
        Fine samples per raw sample, the length of the running mean.

    Returns
    -------
    numpy.ndarray
        Smoothed template, same length.
    """
    uf = upsample_factor
    padded = np.pad(template, (uf // 2, uf - 1 - uf // 2), mode="edge")
    return np.convolve(padded, np.ones(uf) / uf, mode="valid")


def negative_step_fraction(template: np.ndarray, wfs: np.ndarray, upsample_factor: int):
    """
    Fraction of downward fine steps on the rising edge of the template.

    Parameters
    ----------
    template : numpy.ndarray
        Fine-grid template.
    wfs : numpy.ndarray
        Amplitude-normalised waveforms, used to find the rising edge.
    upsample_factor : int
        Fine samples per raw sample.

    Returns
    -------
    float
        Fraction of the fine steps that go down; nan if the rise spans
        ``MIN_RISE_STEPS`` fine samples or fewer.
    """
    lo, hi = rise_range(wfs)
    fine = template[lo * upsample_factor : hi * upsample_factor]
    if len(fine) == 0:
        return float("nan")
    rise = fine[: int(np.argmax(fine)) + 1]
    below = np.where(rise < RISE_LEVEL * rise[-1])[0]
    rise = rise[int(below[-1]) + 1 :] if len(below) else rise
    if len(rise) <= MIN_RISE_STEPS:
        return float("nan")
    return float(np.mean(np.diff(rise) < 0))


def build_templates_offsets(
    wfs: np.ndarray,
    upsample_factor: int = 4,
    n_iterations: int = 3,
    core_fraction: float = 0.9,
):
    """
    Fine-grid template by equivalent-time sampling with one offset per waveform.

    Parameters
    ----------
    wfs : numpy.ndarray
        Baseline-subtracted waveforms of one cluster, ``(n, samples)``.
    upsample_factor : int, optional
        Fine samples per raw sample.
    n_iterations : int, optional
        Number of offset refinement passes.
    core_fraction : float, optional
        Fraction of the waveforms, by best chi2, kept for the template.

    Returns
    -------
    template : numpy.ndarray
        Template of length ``samples * upsample_factor``.
    info : dict
        ``offsets``, phase ``bins``, ``amplitudes``, ``chi2``, ``kept`` mask and
        ``template``.

    Notes
    -----
    Each pass fits the offsets against the template smoothed over one raw
    sample, so that they measure timing only and no phase bin attracts
    waveforms by its own shape. Offsets are scanned ``OFFSET_SEARCH`` raw
    samples on either side, re-centred on their first median so the template
    stays in place, and kept within ``MAX_OFFSET`` raw samples of it. A waveform
    is kept if its chi2 is below two cuts: the ``core_fraction`` quantile, and
    the median plus ``OUTLIER_SIGMAS`` standard deviations. The standard
    deviation is estimated from the median absolute deviation. The second cut
    is needed because pile-up can exceed ``1 - core_fraction`` of a cluster.
    """
    uf = upsample_factor
    t0, peaks = edge_times(wfs)
    max_off = MAX_OFFSET * uf
    offsets = np.clip(np.rint((np.median(t0) - t0) * uf).astype(int), -max_off, max_off)
    ref = int(np.median(offsets))
    amps = np.clip(peaks, 1e-9, None)
    kept = np.ones(len(wfs), dtype=bool)
    chi2 = np.zeros(len(wfs))
    template = place_on_fine_grid(wfs / amps[:, None], offsets, uf)
    for _ in range(n_iterations):
        offsets, amps, chi2 = fit_fine_offsets(
            wfs, smooth_over_sample(template, uf), offsets, uf, OFFSET_SEARCH * uf
        )
        offsets -= int(np.median(offsets)) - ref
        offsets = np.clip(offsets, ref - max_off, ref + max_off)
        ok = amps > 0
        med = np.median(chi2[ok])
        spread = 1.4826 * np.median(np.abs(chi2[ok] - med))
        cut = min(
            np.percentile(chi2[ok], 100 * core_fraction), med + OUTLIER_SIGMAS * spread
        )
        kept = ok & (chi2 <= cut)
        template = place_on_fine_grid(wfs[kept] / amps[kept, None], offsets[kept], uf)
    amps = np.where(amps > 0, amps, 1.0)
    info = {
        "offsets": offsets,
        "bins": np.mod(offsets, uf),
        "amplitudes": amps,
        "chi2": chi2,
        "kept": kept,
        "template": template,
    }
    return template, info


def build_templates(
    group,
    proc,
    param: str,
    upsample_factor: int = 4,
    phase_sort_range=None,
    sort_param: str = "wf_sum_norm",
    n_iterations: int = 2,
    core_fraction: float = 0.9,
    method: str = "offsets",
):
    """
    Build the upsampled template of one cluster of waveforms.

    Parameters
    ----------
    group : array_like
        Indices into ``proc`` of the waveforms in the cluster.
    proc : lgdo.types.Table
        DSP output with the windowed, normalised waveforms.
    param : str
        Waveform field the template is built from.
    upsample_factor : int, optional
        Number of phase bins (fine samples per DAQ sample).
    phase_sort_range : list of int, optional
        Sample range of the first ordering (``bins`` only); ``None`` uses
        :func:`rise_range`, the rising edge of the median ``sort_param``
        waveform.
    sort_param : str, optional
        Waveform field of the first ordering (``bins`` only).
    n_iterations : int, optional
        Number of chi2-based phase passes; ``method="offsets"`` runs one pass
        more.
    core_fraction : float, optional
        Fraction of the waveforms, by best chi2 against the provisional
        template, kept for the final template.
    method : str, optional
        ``"offsets"`` (equivalent-time sampling, :func:`build_templates_offsets`)
        or ``"bins"`` (phase bins).

    Returns
    -------
    template : numpy.ndarray
        Template of length ``n_samples * upsample_factor``.
    info : dict
        Phase ``bins``, fitted ``amplitudes``, ``chi2`` and ``kept`` mask of the
        waveforms (in the order of ``group``), the ``rise_range``,
        ``phase_resolved`` and ``negative_steps``.

    Raises
    ------
    ValueError
        For an unknown ``method``.

    Notes
    -----
    With ``method="bins"``, slow pulses, whose phase is poorly constrained, can
    land in the wrong phase bins, which gives a sawtooth on the fine grid. If
    more than ``MAX_NEGATIVE_STEPS`` of the fine steps on the rising edge go
    down, the template is not phase-resolved, and the plain median repeated
    ``upsample_factor`` times is used instead. Rises of ``MIN_RISE_STEPS`` fine
    samples or fewer skip this test.
    """
    group = np.asarray(group)
    wfs = np.asarray(proc[param].values.nda[group], dtype="float64")
    if method == "offsets":
        template, info = build_templates_offsets(
            wfs, upsample_factor, n_iterations + 1, core_fraction
        )
        kept, amps = info["kept"], info["amplitudes"]
        neg = negative_step_fraction(
            template, wfs[kept] / amps[kept, None], upsample_factor
        )
        info.update(
            rise_range=rise_range(wfs[kept] / amps[kept, None]),
            phase_resolved=True,
            negative_steps=neg,
        )
        return template, info
    if method != "bins":
        msg = f"unknown template method {method!r}"
        raise ValueError(msg)
    sort_wfs = np.asarray(proc[sort_param].values.nda[group], dtype="float64")

    wf_range = (
        rise_range(sort_wfs) if phase_sort_range is None else list(phase_sort_range)
    )
    bins = initial_phase_bins(sort_wfs, upsample_factor, wf_range)
    template, _ = interleave_bins(wfs, bins, upsample_factor)

    kept = np.ones(len(group), dtype=bool)
    amps = np.ones(len(group))
    chi2 = np.zeros(len(group))
    for _ in range(n_iterations):
        bins, amps, chi2 = assign_phase_bins(wfs, template, upsample_factor)
        kept = chi2 <= np.percentile(chi2, 100 * core_fraction)
        template, _ = interleave_bins(
            wfs[kept] / amps[kept, None], bins[kept], upsample_factor, previous=template
        )

    lo, hi = rise_range(wfs[kept] / amps[kept, None])
    fine = template[lo * upsample_factor : hi * upsample_factor]
    rise = fine[: int(np.argmax(fine)) + 1]
    below = np.where(rise < RISE_LEVEL * rise[-1])[0]
    rise = rise[int(below[-1]) + 1 :] if len(below) else rise
    if len(rise) > MIN_RISE_STEPS:
        neg_fraction = float(np.mean(np.diff(rise) < 0))
    else:
        neg_fraction = 0.0
    phase_resolved = neg_fraction < MAX_NEGATIVE_STEPS
    if not phase_resolved:
        template = np.repeat(
            np.nanpercentile(wfs[kept] / amps[kept, None], 50, axis=0), upsample_factor
        )
        bins, amps, chi2 = assign_phase_bins(wfs, template, upsample_factor)
        kept = chi2 <= np.percentile(chi2, 100 * core_fraction)

    info = {
        "bins": bins,
        "amplitudes": amps,
        "chi2": chi2,
        "kept": kept,
        "rise_range": wf_range,
        "phase_resolved": bool(phase_resolved),
        "negative_steps": neg_fraction,
    }
    return template, info
