"""
Build the SiPM pulse templates of one channel for the template-fit DSP.

Isolated 1 pe waveforms are selected from phy data, with the test-pulser
events left out through the TCM. They are grouped into pulse-shape clusters
(one per SiPM sharing the DAQ channel), aligned in sub-sample phase and
combined into upsampled templates. The Toeplitz design matrices used by
``initial_nnls_fit`` and ``downselect_template`` are computed here. The fit
threshold is then set from noise-only waveforms, and the DPLMS kernels and
hypercurrent parameters of the two extra amplitudes are optimised. If one of
these fails, the failure is recorded in the results: the templates stay
valid and the DSP uses its default for that amplitude.

All tunable numbers are in :data:`DEFAULT_SETTINGS`. They can be overridden
in the ``settings`` file of the ``par_dsp_spms_templates`` entry of the
dataflow config, which the Snakemake rule ``build_pars_dsp_spms_templates``
reads.
"""

from __future__ import annotations

import argparse
import copy
import itertools
import pickle as pkl
import warnings
from pathlib import Path

import awkward as ak
import lh5
import numpy as np
from dbetto import Props
from legenddataflowscripts.utils import build_log, convert_dict_np_to_float
from lgdo.types import Array, Struct
from matplotlib import pyplot as plt
from pygama.pargen.dsp_optimize import run_one_dsp
from pygama.pargen.pz_correct import dpz_model_fit
from scipy.linalg import toeplitz
from sklearn.cluster import KMeans
from sklearn.mixture import GaussianMixture

from ..pulser import file_key, pulser_rows, read_filelist
from ..thresholds import MIN_THRESHOLD_ENTRIES, threshold_from_spectrum
from . import dplms, hcopt
from .plots import make_plots
from .upsampling import build_templates

PULSE_EDGE_FRACTION = 0.05
PZ_FIT_SHIFTS = (1, 5, 10, 20)
PZ_TAU1_FRAC, PZ_TAU2_FRAC = 0.1, 0.3

DEFAULT_SETTINGS = {
    "n_events": 3000,
    "min_candidates": 200,
    "single_pulse_threshold": None,
    "single_pulse_fraction": 0.5,
    "noise_max_sigmas": 8.0,
    "amplitude_smooth_bins": 3,
    "amplitude_peak_fraction": 0.03,
    "amplitude_window": [0.6, 2.5],
    "single_pe_window": [0.6, 1.5],
    "noise_fraction": 0.4,
    "min_wf_min": -50,
    "max_undershoot_ratio": 0.4,
    "amplitude_files": 3,
    "position_bins": 2048,
    "position_excess": 5.0,
    "position_neighbours": 10,
    "include_locked_positions": False,
    "amplitude_valley_depth": 0.3,
    "amplitude_peak_main_fraction": 0.5,
    "cut_params": [],
    "cut_percentiles": [5, 95],
    "cluster_param": "wf_sum_norm",
    "template_param": "wf_window_blsub",
    "sort_param": "wf_norm",
    "max_clusters": 4,
    "min_cluster_fraction": 0.05,
    "pz_tau_lim": 500,
    "upsample_factor": 4,
    "phase_sort_range": None,
    "template_order": "gain",
    "phase_iterations": 2,
    "core_fraction": 0.9,
    "phase_method": "offsets",
    "wf_template_length": 100,
    "wf_fit_samples_past_max": 21,
    "tail_handover_samples": None,
    "nnls_section_length": 512,
    "min_template_usage": 0.1,
    "gain_split": True,
    "gain_split_min_ratio": 0.15,
    "gain_split_min_sigma": 2.0,
    "gain_split_major_tolerance": 0.08,
    "gain_split_major_weight": 0.55,
    "gain_split_low_only": False,
    "seed_fraction": 0.5,
    "gain_prior_weight": 3.0,
    "gain_prior_sigma": 0.15,
    "n_threshold_wfs": 1000,
    "noise_lim_pe": 0.1,
    "threshold_bin_width": 0.02,
    "threshold_safety_factor": 0.9,
    "threshold_rise_factor": 5.0,
    "threshold_plateau_range": [0.4, 0.8],
    "threshold_limits_sigma": [3, 30],
    "threshold_default_sigma": 5,
    "threshold_limits": [0.1, 1.0],
    "threshold_default": 0.3,
    "dplms_enabled": True,
    "dplms_domain": "current",
    "dplms_reference": "data",
    "dplms_length": 40,
    "dplms_pre_samples": 6,
    "dplms_min_tail_samples": 8,
    "dplms_noise_segment": 512,
    "dplms_max_noise_segments": 4000,
    "dplms_noise_max_sigma": 6.0,
    "dplms_flat_top": 2,
    "dplms_grid": {
        "nm": [0.1, 1, 10, 100],
        "pl": [0, 0.1, 1],
        "ft": [0, 1],
        "za": [0, 10],
    },
    "dplms_isolation": 100,
    "dplms_min_candidates": 100,
    "dplms_min_template_count": 30,
    "hc_enabled": True,
    "hc_fom": "width",
    "hc_grid": {
        "gauss_width": [1, 1.5, 2, 3, 4],
        "current_width": [1, 2, 3, 4],
        "search_window": [4, 6, 8, 10],
    },
    "hc_isolation": 230,
    "hc_noise_isolation": 40,
    "hc_noise_energy_window": [0, 0.6],
    "hc_noise_quantile": 0.99,
    "hc_min_candidates": 100,
    "hc_min_template_count": 30,
    "hc_min_noise_fits": 200,
    "hc_linearity_window": [3, 30],
    "hc_linearity_isolation": 60,
    "hc_linearity_n_wfs": 1000,
    "pulser_table": "ch1027201/raw",
    "pulser_field": "daqenergy",
    "pulser_min": 30000,
    "hc_linearity_tolerance": 0.05,
    "hc_min_linearity_candidates": 50,
}


class TemplateBuildError(RuntimeError):
    """
    Raised when a channel lacks the data quality to build templates.
    """


def build_toeplitz_matrix(template, n_rows: int, clip_negative: bool = False):
    """
    Lower-triangular Toeplitz (convolution) matrix of ``template``.

    Column ``j`` holds ``template`` shifted down by ``j`` rows, so
    ``matrix @ x`` is the convolution of a sparse amplitude vector ``x`` with
    the template.

    Parameters
    ----------
    template : array_like
        Pulse template; cut to ``n_rows`` if longer.
    n_rows : int
        Number of rows and columns.
    clip_negative : bool, optional
        Set negative template values to zero.

    Returns
    -------
    numpy.ndarray
        ``(n_rows, n_rows)`` float32 matrix.
    """
    template = np.asarray(template, dtype="float64")
    if clip_negative:
        template = np.clip(template, 0, None)
    col = np.zeros(n_rows)
    n = min(len(template), n_rows)
    col[:n] = template[:n]
    return toeplitz(col, np.zeros(n_rows)).astype("float32")


def n_valid_columns(matrix) -> int:
    """
    Number of leading columns with at least two positive entries.

    Parameters
    ----------
    matrix : numpy.ndarray
        Design matrix.

    Returns
    -------
    int
        Index of the first column with fewer than two positive entries, or the
        number of columns.
    """
    for col in range(matrix.shape[1]):
        if np.count_nonzero(matrix[:, col] > 0) < 2:
            return col
    return matrix.shape[1]


def estimate_pulse_threshold(peak, fraction: float) -> float:
    """
    Pulse-counting threshold on ``energy_curr`` from the data.

    Parameters
    ----------
    peak : array_like
        Largest current amplitude of each 1 pe event; its median is the 1 pe
        current amplitude.
    fraction : float
        Fraction of the 1 pe current amplitude used as threshold.

    Returns
    -------
    float
        Threshold on ``energy_curr``.

    Raises
    ------
    TemplateBuildError
        If fewer than ``MIN_THRESHOLD_ENTRIES`` positive values are given.
    """
    peak = np.asarray(peak, dtype=float)
    peak = peak[np.isfinite(peak) & (peak > 0)]
    if len(peak) < MIN_THRESHOLD_ENTRIES:
        msg = "too few current pulses to estimate the pulse-counting threshold"
        raise TemplateBuildError(msg)
    return float(fraction * np.median(peak))


def clean_traces(out, settings):
    """
    Mask of events without a large negative excursion.

    An event passes if its ``wf_min`` is above ``min_wf_min``. Pulse-free traces
    pass this cut; the 1 pe amplitude estimate uses them as its reference.

    Parameters
    ----------
    out : lgdo.types.Table
        DSP output with ``wf_min``.
    settings : dict
        Template settings.

    Returns
    -------
    numpy.ndarray
        Bool mask, one entry per event.
    """
    wf_min = np.asarray(out.wf_min.nda, dtype=float)
    return np.isfinite(wf_min) & (wf_min > settings["min_wf_min"])


def locked_positions(out, settings, pulses):
    """
    Mask of events whose maximum sits in a spike of the position spectrum.

    The ``tp_max`` values of the ``pulses`` events are histogrammed in
    ``position_bins`` bins. A bin with more than ``position_excess`` times the
    median of its ``position_neighbours`` neighbours on either side is vetoed.
    Pickup locked to the trigger falls into one or two bins. Coincident
    scintillation light spreads over many bins and dark pulses are uniform, so
    both are kept.

    Parameters
    ----------
    out : lgdo.types.Table
        DSP output with ``wf_max`` and, if available, ``tp_max``.
    settings : dict
        Template settings.
    pulses : numpy.ndarray
        Bool mask of the events above the noise region.

    Returns
    -------
    numpy.ndarray
        Bool mask, one entry per event. All false if ``tp_max`` is missing or
        fewer than ``MIN_THRESHOLD_ENTRIES`` pulses are given.
    """
    n = len(out.wf_max.nda)
    if not hasattr(out, "tp_max") or np.count_nonzero(pulses) < MIN_THRESHOLD_ENTRIES:
        return np.zeros(n, dtype=bool)
    pos = np.asarray(out.tp_max.nda, dtype=float)
    ok = np.isfinite(pos)
    edges = np.linspace(
        np.nanmin(pos[ok]), np.nanmax(pos[ok]), settings["position_bins"] + 1
    )
    counts, _ = np.histogram(pos[pulses & ok], bins=edges)
    k = settings["position_neighbours"]
    hot = np.zeros(len(counts), dtype=bool)
    for j in np.where(counts > settings["position_excess"])[0]:
        neighbours = np.concatenate(
            [counts[max(j - k, 0) : j], counts[j + 1 : j + 1 + k]]
        )
        if counts[j] > settings["position_excess"] * max(
            float(np.median(neighbours)), 1.0
        ):
            hot[j] = True
    if not hot.any():
        return np.zeros(n, dtype=bool)
    idx = np.clip(np.searchsorted(edges, pos, side="right") - 1, 0, len(counts) - 1)
    return ok & hot[idx]


class _Fields:
    """
    Concatenated fields of several DSP output tables, read as ``.name.nda``.

    Parameters
    ----------
    outs : list
        DSP output tables.
    names : sequence of str
        Fields to concatenate; a field missing from any table is left out.
    """

    def __init__(self, outs, names):
        for name in names:
            if all(hasattr(o, name) for o in outs):
                nda = np.concatenate([np.asarray(getattr(o, name).nda) for o in outs])
                setattr(self, name, Array(nda))


def concat_outputs(outs):
    """
    Pool the selection outputs of several files.

    Parameters
    ----------
    outs : list
        DSP output tables.

    Returns
    -------
    _Fields
        ``wf_max``, ``wf_min``, ``wf_fwhm`` and ``tp_max`` of all tables,
        concatenated.
    """
    return _Fields(outs, ("wf_max", "wf_min", "wf_fwhm", "tp_max"))


def estimate_1pe_amplitude(out, settings, mask=None) -> float:
    """
    1 pe amplitude from the ``wf_max`` spectrum of all events.

    The spectrum has a peak of pulse-free traces at a few noise sigma, a
    minimum, then the 1 pe peak and the multi-pe pulses above. Events locked to
    a trace position (:func:`locked_positions`) are left out. Bins are one noise
    sigma wide and the histogram is smoothed over ``amplitude_smooth_bins``
    bins.

    The noise peak is the tallest bin below ``noise_max_sigmas`` noise sigma.
    The smoothed spectrum above it is split into populations at valleys deeper
    than ``amplitude_valley_depth`` (:func:`amplitude_populations`). Populations
    whose peak is below ``amplitude_peak_fraction`` of the noise peak are
    ignored. The 1 pe amplitude is the peak of the lowest population with at
    least ``amplitude_peak_main_fraction`` of the events of the largest one, so
    neither a small bump below the 1 pe peak nor a large multi-pe population is
    taken.

    Parameters
    ----------
    out : lgdo.types.Table
        DSP output with ``wf_max``, ``wf_min``, ``wf_fwhm`` and ``tp_max``.
    settings : dict
        Template settings.
    mask : numpy.ndarray, optional
        Events used, normally those that pass the undershoot cuts, so that fast
        spikes do not form a false first peak. Default: :func:`clean_traces`,
        since the overshoot after a large negative excursion looks like a small
        pulse.

    Returns
    -------
    float
        1 pe amplitude in ADC.

    Raises
    ------
    TemplateBuildError
        If there are too few events, no noise estimate or no 1 pe peak.
    """
    amp = np.asarray(out.wf_max.nda, dtype=float)
    keep = np.isfinite(amp) & (amp > 0)
    if mask is None:
        mask = clean_traces(out, settings)
    if mask is not None:
        keep &= np.asarray(mask, dtype=bool)
    noise = float(np.nanmedian(out.wf_fwhm.nda)) / 2.355
    boundary = settings["noise_max_sigmas"] * noise
    keep &= ~locked_positions(out, settings, keep & (amp > boundary))
    amp = amp[keep]
    if len(amp) < MIN_THRESHOLD_ENTRIES or not noise > 0:
        msg = "too few events or no noise estimate for the 1 pe amplitude"
        raise TemplateBuildError(msg)
    width = max(noise, 1e-3)
    hi = np.percentile(amp, 99)
    edges = np.arange(0, hi + width, width)
    counts, _ = np.histogram(amp, bins=edges)
    smooth = settings["amplitude_smooth_bins"]
    sm = np.convolve(counts, np.ones(smooth) / smooth, mode="same")
    centers = 0.5 * (edges[1:] + edges[:-1])

    below = centers < boundary
    i_noise = int(np.argmax(sm * below)) if below.any() else 0
    level = settings["amplitude_peak_fraction"] * sm[i_noise]
    start = int(np.searchsorted(centers, boundary))
    populations = amplitude_populations(
        counts, sm, start, settings["amplitude_valley_depth"]
    )
    populations = [p for p in populations if sm[p[0]] >= level]
    if len(populations) == 0:
        msg = "no 1 pe peak found in the amplitude spectrum"
        raise TemplateBuildError(msg)
    largest = max(p[1] for p in populations)
    for peak, integral in populations:
        if integral >= settings["amplitude_peak_main_fraction"] * largest:
            return float(centers[peak])
    msg = "no 1 pe peak found in the amplitude spectrum"
    raise TemplateBuildError(msg)


def amplitude_populations(counts, smooth, start, valley_depth):
    """
    Populations of a spectrum above bin ``start``.

    Local maxima of ``smooth`` are merged with their neighbour, shallowest
    valley first, while the valley between them is shallower than
    ``valley_depth`` times the lower of the two peaks. A 1 pe peak made of
    several SiPM gains thus stays one population.

    Parameters
    ----------
    counts : numpy.ndarray
        Histogram counts.
    smooth : numpy.ndarray
        Smoothed counts.
    start : int
        First bin searched.
    valley_depth : float
        Relative valley depth that separates two populations.

    Returns
    -------
    list of tuple
        ``(peak bin, events)`` per population, in amplitude order. The events are
        the ``counts`` between the minima that bound the population.
    """
    n = len(smooth)
    peaks = [
        j
        for j in range(max(start, 1), n - 1)
        if smooth[j] >= smooth[j - 1] and smooth[j] > smooth[j + 1] and smooth[j] > 0
    ]
    if len(peaks) == 0:
        return []
    while len(peaks) > 1:
        depths = []
        for a, b in itertools.pairwise(peaks):
            valley = smooth[a : b + 1].min()
            depths.append(1 - valley / min(smooth[a], smooth[b]))
        k = int(np.argmin(depths))
        if depths[k] >= valley_depth:
            break
        a, b = peaks[k], peaks[k + 1]
        peaks[k : k + 2] = [a if smooth[a] >= smooth[b] else b]
    bounds = [start]
    for a, b in itertools.pairwise(peaks):
        bounds.append(a + int(np.argmin(smooth[a : b + 1])))
    bounds.append(n)
    return [
        (int(p), int(counts[lo:hi].sum()))
        for p, lo, hi in zip(peaks, bounds[:-1], bounds[1:], strict=True)
    ]


def get_candidate_wfs(
    files, table_name, settings, dsp_config, log, selection_config=None, tcm_files=None
):
    """
    Select isolated 1 pe waveforms, a noise-only sample and a big-pulse sample.

    The files are processed in turn with ``selection_config``. The 1 pe
    amplitude is estimated on the first ``amplitude_files`` files pooled
    (:func:`estimate_1pe_amplitude`).

    The pulse-counting threshold is ``single_pulse_fraction`` of the median 1 pe
    current amplitude of the events in ``single_pe_window``, unless
    ``single_pulse_threshold`` is set. Small pulses rarely trigger the extremum
    finder: with too few current pulses there, the events in
    ``amplitude_window`` are used, and failing that the threshold is 0.

    - A candidate has exactly one current pulse above that threshold, an
      amplitude inside ``amplitude_window`` times the 1 pe amplitude (wide
      enough for a higher-gain SiPM on the same channel) and no large
      undershoot.
    - Events below ``noise_fraction`` times the 1 pe amplitude form the
      noise-only sample for the fit threshold.
    - Events inside ``hc_linearity_window`` times the 1 pe amplitude form the
      big-pulse sample for the hypercurrent linearity check.

    Reading stops once there are more than ``n_events`` candidates.

    Parameters
    ----------
    files : list of str
        Raw files.
    table_name : str
        Raw table of the channel.
    settings : dict
        Template settings.
    dsp_config : dict
        Template DSP chain.
    log : logging.Logger
        Logger.
    selection_config : dict, optional
        Reduced DSP chain giving ``wf_max``, ``wf_min``, ``wf_fwhm``, ``tp_max``
        and ``energy_curr``; ``dsp_config`` if not given.
    tcm_files : list of str, optional
        TCM files. If given, pulser events
        (:func:`~legenddataflow.scripts.par.spms.pulser.pulser_rows`, with the
        pulser table read from ``files``) are left out of every sample: some
        SiPMs pick up the pulser as a pulse of fixed shape and amplitude.

    Returns
    -------
    final_ids : numpy.ndarray
        Row indices of the candidates over all files read.
    n_files : int
        Number of files read.
    threshold : float
        Pulse-counting threshold on ``energy_curr``.
    amplitude : float
        1 pe amplitude in ADC.
    noise_ids : numpy.ndarray
        Row indices of the noise-only events.
    big_ids : numpy.ndarray
        Row indices of the big-pulse events.
    """
    sto = lh5.LH5Store()
    current_index = 0
    final_ids = np.array([], dtype=int)
    noise_ids = np.array([], dtype=int)
    big_ids = np.array([], dtype=int)
    big_lo, big_hi = settings["hc_linearity_window"]
    n_files = 0
    threshold = settings["single_pulse_threshold"]
    amplitude = None
    buffered = []
    for i, file in enumerate(files):
        msg = f"reading file {i}: {Path(file).name}"
        log.debug(msg)
        file_length = sto.read_n_rows(table_name, file)
        wfs = lh5.read(table_name, file)
        out = run_one_dsp(wfs, selection_config or dsp_config)
        keep = np.ones(file_length, dtype=bool)
        if tcm_files:
            keep = ~pulser_rows(table_name, [file], tcm_files, [file], settings)
            msg = f"left out {np.count_nonzero(~keep)} pulser events"
            log.debug(msg)
        buffered.append((i, file_length, out, keep))
        if amplitude is None:
            if len(buffered) < settings["amplitude_files"] and i < len(files) - 1:
                continue
            pooled = concat_outputs([b[2] for b in buffered])
            pooled_keep = np.concatenate([b[3] for b in buffered])
            amplitude = estimate_1pe_amplitude(
                pooled, settings, mask=clean_traces(pooled, settings) & pooled_keep
            )
            msg = (
                f"1 pe amplitude (first peak of wf_max, {len(buffered)} files): "
                f"{amplitude:.3g} ADC"
            )
            log.debug(msg)
        if threshold is None:
            lo1, hi1 = settings["single_pe_window"]
            narrow = np.concatenate(
                [
                    (b[2].wf_max.nda > lo1 * amplitude)
                    & (b[2].wf_max.nda < hi1 * amplitude)
                    & b[3]
                    for b in buffered
                ]
            )
            one_pe = np.concatenate(
                [
                    (b[2].wf_max.nda > settings["amplitude_window"][0] * amplitude)
                    & (b[2].wf_max.nda < settings["amplitude_window"][1] * amplitude)
                    & b[3]
                    for b in buffered
                ]
            )
            peak = np.concatenate(
                [
                    np.asarray(
                        ak.fill_none(ak.max(b[2].energy_curr.view_as("ak"), axis=1), 0),
                        dtype=float,
                    )
                    for b in buffered
                ]
            )
            try:
                threshold = estimate_pulse_threshold(
                    peak[narrow], settings["single_pulse_fraction"]
                )
            except TemplateBuildError:
                try:
                    threshold = estimate_pulse_threshold(
                        peak[one_pe], settings["single_pulse_fraction"]
                    )
                except TemplateBuildError:
                    threshold = 0.0
                msg = "few current pulses in the 1 pe window; threshold fallback"
                log.warning(msg)
            msg = f"pulse-counting threshold on energy_curr: {threshold:.3g}"
            log.debug(msg)
        lo, hi = settings["amplitude_window"]
        for j, length, o, kept in buffered:
            one_pe = (o.wf_max.nda > lo * amplitude) & (o.wf_max.nda < hi * amplitude)
            one_pe &= kept
            locked = (
                np.zeros(len(one_pe), dtype=bool)
                if settings["include_locked_positions"]
                else locked_positions(o, settings, one_pe)
            )
            quality = (
                clean_traces(o, settings)
                & (-o.wf_min.nda / o.wf_max.nda < settings["max_undershoot_ratio"])
                & ~locked
            )
            n_pulses = ak.sum(o.energy_curr.view_as("ak") > threshold, axis=1)
            singles = np.where((n_pulses == 1) & one_pe & quality)[0]
            final_ids = np.concatenate([final_ids, singles + current_index])
            quiet = np.where(
                (o.wf_max.nda < settings["noise_fraction"] * amplitude)
                & clean_traces(o, settings)
                & kept
            )[0]
            noise_ids = np.concatenate([noise_ids, quiet + current_index])
            big = np.where(
                (o.wf_max.nda > big_lo * amplitude)
                & (o.wf_max.nda < big_hi * amplitude)
                & clean_traces(o, settings)
                & (-o.wf_min.nda / o.wf_max.nda < settings["max_undershoot_ratio"])
                & kept
            )[0]
            big_ids = np.concatenate([big_ids, big + current_index])
            current_index += length
            n_files = j + 1
        buffered = []
        msg = f"{len(final_ids)} candidate and {len(noise_ids)} noise-only events found"
        log.debug(msg)
        if len(final_ids) > settings["n_events"]:
            break
    return final_ids, n_files, threshold, amplitude, noise_ids, big_ids


def filter_wfs(proc, settings, log):
    """
    Mask of the candidate waveforms that pass the quality cuts.

    These are percentile cuts on every parameter in ``cut_params``, and the
    ``min_wf_min`` and ``max_undershoot_ratio`` undershoot cuts.

    Parameters
    ----------
    proc : lgdo.types.Table
        DSP output of the candidates.
    settings : dict
        Template settings.
    log : logging.Logger
        Logger.

    Returns
    -------
    numpy.ndarray
        Bool mask, one entry per candidate.
    """
    lo_pct, hi_pct = settings["cut_percentiles"]
    wf_mask = np.ones(len(proc), dtype=bool)
    for p in settings["cut_params"]:
        vals = proc[p].nda
        wf_mask &= (
            (vals > np.nanpercentile(vals, lo_pct))
            & (vals < np.nanpercentile(vals, hi_pct))
            & ~np.isnan(vals)
        )
        msg = f"{np.count_nonzero(np.isnan(vals))} wfs nan for {p} cut"
        log.debug(msg)
        msg = f"{np.count_nonzero(wf_mask)} wfs after {p} cut"
        log.debug(msg)

    return (
        wf_mask
        & (proc.wf_min.nda > settings["min_wf_min"])
        & (-proc.wf_min.nda / proc.wf_max.nda < settings["max_undershoot_ratio"])
    )


def fit_pz(template, settings, tau_lim=None):
    """
    Fit a double-exponential tail to ``template``.

    The fit start moves away from the maximum through :data:`PZ_FIT_SHIFTS`
    until the fit converges. If all shifts fail, the fit is repeated with the
    decay constants bounded by ``pz_tau_lim``.

    Parameters
    ----------
    template : numpy.ndarray
        Waveform template, cut after the pulse end.
    settings : dict
        Template settings.
    tau_lim : float, optional
        Upper bound of the decay constants; none on the first pass.

    Returns
    -------
    tuple
        ``(tau1, tau2, frac, idx_shift)``: the time constants in samples of
        ``template``, the weight of the ``tau2`` term and the fit start used.

    Raises
    ------
    TemplateBuildError
        If the bounded fit fails too.

    Notes
    -----
    ``PZ_FIT_SHIFTS`` are in samples after the maximum; a shift that leaves a
    tail too short for ``dpz_model_fit`` counts as failed. ``PZ_TAU1_FRAC`` and
    ``PZ_TAU2_FRAC`` are the fractions of the tail used for the start values of
    tau1 and tau2.
    """
    tau1 = tau2 = frac = np.nan
    for shift in PZ_FIT_SHIFTS:
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                tau1, tau2, frac, _ = dpz_model_fit(
                    template,
                    PZ_TAU1_FRAC,
                    PZ_TAU2_FRAC,
                    shift,
                    0,
                    simplex=True,
                    tau_lim=tau_lim,
                )
            if np.isnan(tau1) and not np.isnan(tau2) and not np.isnan(frac):
                tau1, tau2, frac, _ = dpz_model_fit(
                    template,
                    PZ_TAU1_FRAC,
                    PZ_TAU2_FRAC,
                    shift,
                    0,
                    simplex=True,
                    tau_lim=1e8,
                )
        except ValueError:
            tau1 = tau2 = frac = np.nan
            continue
        if not (np.isnan(tau1) or np.isnan(tau2) or np.isnan(frac)):
            return tau1, tau2, frac, shift

    if tau_lim is None:
        return fit_pz(template, settings, tau_lim=settings["pz_tau_lim"])
    msg = f"dpz tail fit failed: tau1={tau1}, tau2={tau2}, frac={frac}"
    raise TemplateBuildError(msg)


def single_exponential_tail(template):
    """
    Single-exponential tail from a straight-line fit to the log of the tail.

    Used when the double-exponential fit fails.

    Parameters
    ----------
    template : numpy.ndarray
        Waveform template, cut after the pulse end.

    Returns
    -------
    tuple
        ``(tau, tau, 0.5, idx_shift)``, in the format of :func:`fit_pz`.

    Raises
    ------
    TemplateBuildError
        If the tail is too short or does not decay.
    """
    template = np.asarray(template, dtype=float)
    imax = int(np.nanargmax(template))
    shift = PZ_FIT_SHIFTS[0]
    tail = template[imax + shift :]
    positive = tail > 0.05 * template[imax]
    ts = np.arange(len(tail))[positive]
    if len(ts) < 5:
        msg = "tail too short for an exponential fit"
        raise TemplateBuildError(msg)
    slope, _ = np.polyfit(ts, np.log(tail[positive]), 1)
    if slope >= 0:
        msg = "tail does not decay"
        raise TemplateBuildError(msg)
    tau = float(-1 / slope)
    return tau, tau, 0.5, shift


def pulse_end(template) -> int | None:
    """
    First sample after the maximum below ``PULSE_EDGE_FRACTION`` of it.

    Parameters
    ----------
    template : numpy.ndarray
        Waveform template.

    Returns
    -------
    int or None
        Sample index, or None if the template never drops that low.
    """
    level = np.nanmax(template) * PULSE_EDGE_FRACTION
    imax = np.nanargmax(template)
    below = np.where(template[imax:] < level)[0]
    return None if len(below) == 0 else imax + below[0]


def kmeans_grouping(proc, idx, k, settings):
    """
    KMeans grouping of the waveforms ``idx`` into ``k`` clusters.

    Parameters
    ----------
    proc : lgdo.types.Table
        DSP output of the candidates.
    idx : numpy.ndarray
        Indices into ``proc`` of the waveforms grouped.
    k : int
        Number of clusters.
    settings : dict
        Template settings: ``cluster_param`` is clustered, and clusters smaller
        than ``min_cluster_fraction`` are dropped.

    Returns
    -------
    groups : list of numpy.ndarray
        Indices into ``proc``, one array per kept cluster.
    labels : numpy.ndarray
        Cluster of every waveform in ``idx``, -1 for dropped clusters.
    """
    data = proc[settings["cluster_param"]].values.nda
    kmeans = KMeans(n_clusters=k, random_state=42, n_init=10)
    labels = kmeans.fit_predict(data[idx])
    kept = [
        lab
        for lab in range(k)
        if (labels == lab).sum() >= settings["min_cluster_fraction"] * len(idx)
    ]
    groups = [idx[labels == lab] for lab in kept]
    relabelled = np.full(len(idx), -1)
    for new, lab in enumerate(kept):
        relabelled[labels == lab] = new
    return groups, relabelled


def grouping_for_k(proc, wf_mask, k, settings):
    """
    Grouping and mask for exactly ``k`` KMeans clusters, small ones dropped.

    Parameters
    ----------
    proc : lgdo.types.Table
        DSP output of the candidates.
    wf_mask : numpy.ndarray
        Bool mask of the waveforms grouped.
    k : int
        Number of clusters.
    settings : dict
        Template settings.

    Returns
    -------
    groups : list of numpy.ndarray
        Indices into ``proc``, one array per kept cluster.
    mask : numpy.ndarray
        Bool mask of the waveforms in a kept cluster.
    """
    idx = np.where(wf_mask)[0]
    groups, _ = kmeans_grouping(proc, idx, k, settings)
    mask = np.zeros(len(wf_mask), dtype=bool)
    mask[np.concatenate(groups)] = True
    return groups, mask


def cluster_waveforms(proc, wf_mask, settings, log):
    """
    Group the candidate waveforms into pulse-shape clusters.

    KMeans is run on ``cluster_param`` for k = 1 up to ``max_clusters``. The
    scan stops at the first k with a cluster smaller than
    ``min_cluster_fraction`` and keeps the k before it. The pulse shapes form a
    continuum, so the templates act as a basis and their number is capped rather
    than inferred.

    Parameters
    ----------
    proc : lgdo.types.Table
        DSP output of the candidates.
    wf_mask : numpy.ndarray
        Bool mask of the waveforms grouped.
    settings : dict
        Template settings.
    log : logging.Logger
        Logger.

    Returns
    -------
    groups : list of numpy.ndarray
        Indices into ``proc``, one array per cluster.
    mask : numpy.ndarray
        Bool mask of the waveforms in a cluster.
    scan : list of dict
        One entry per k tried: cluster sizes, number of dropped waveforms and
        whether it was chosen.
    """
    idx = np.where(wf_mask)[0]
    scan, groupings = [], {}
    for k in range(1, settings["max_clusters"] + 1):
        groups, labels = kmeans_grouping(proc, idx, k, settings)
        entry = {
            "k": k,
            "populations": [len(g) for g in groups],
            "dropped": int(np.count_nonzero(labels < 0)),
        }
        scan.append(entry)
        msg = f"k={k}: cluster sizes {entry['populations']}, dropped {entry['dropped']}"
        log.debug(msg)
        if len(groups) < k:
            break
        groupings[k] = groups
    chosen = max(groupings)
    for e in scan:
        e["chosen"] = e["k"] == chosen
    msg = f"number of templates: {chosen} (max_clusters {settings['max_clusters']})"
    log.debug(msg)
    groups = groupings[chosen]
    mask = np.zeros(len(wf_mask), dtype=bool)
    mask[np.concatenate(groups)] = True
    return groups, mask, scan


def gain_split_groups(proc, grouping, amplitude_scale, settings, log):
    """
    Split shape groups whose 1 pe amplitude distribution has two peaks.

    Two SiPMs of different gain on one channel give the same shape at two
    amplitudes, which the area-normalised clustering cannot see. For every
    group, Gaussian mixtures with one and with two components (shared width, so
    a broad single peak is not halved) are fitted to
    ``log(wf_max / amplitude_scale)`` of the members inside
    ``single_pe_window``. The group is split when

    - the two-component model has the lower BIC (Bayesian information
      criterion);
    - the means are further apart than ``gain_split_min_ratio`` and than
      ``gain_split_min_sigma`` widths;
    - the major component is within ``gain_split_major_tolerance`` of the
      channel 1 pe amplitude and holds at least ``gain_split_major_weight`` of
      the members;
    - with ``gain_split_low_only``, the minor component lies below the major
      one;
    - both parts hold at least ``min_cluster_fraction`` of all candidates.

    Every member, also outside the window (2 pe pulses), joins the component
    whose integer multiple of the gain is closest in log space.

    Parameters
    ----------
    proc : lgdo.types.Table
        DSP output of the candidates.
    grouping : list of numpy.ndarray
        Indices into ``proc``, one array per shape group.
    amplitude_scale : float
        Channel 1 pe amplitude in ADC.
    settings : dict
        Template settings; ``gain_split: false`` turns the split off.
    log : logging.Logger
        Logger.

    Returns
    -------
    groups : list of numpy.ndarray
        New grouping, higher-gain part of a split first.
    scales : list of float or None
        1 pe amplitude (ADC) of every group, None where the channel value
        applies.
    records : list of dict
        Split test of every group.
    """
    scales = [None] * len(grouping)
    if not settings["gain_split"]:
        return grouping, scales, []
    n_all = sum(len(g) for g in grouping)
    min_n = max(settings["min_cluster_fraction"] * n_all, 2)
    lo, hi = settings["single_pe_window"]
    amp = np.asarray(proc.wf_max.nda, dtype=float)
    out_groups, out_scales, records = [], [], []
    for gi, group in enumerate(grouping):
        ratio = amp[group] / amplitude_scale
        inside = (ratio > lo) & (ratio < hi) & np.isfinite(ratio)
        x = np.log(ratio[inside]).reshape(-1, 1)
        record = {
            "group": gi,
            "n": len(group),
            "n_window": int(inside.sum()),
            "split": False,
        }
        if len(x) < 2 * min_n:
            out_groups.append(group)
            out_scales.append(None)
            records.append(record)
            continue
        g1 = GaussianMixture(1, random_state=0).fit(x)
        g2 = GaussianMixture(2, covariance_type="tied", random_state=0, n_init=5).fit(x)
        means = g2.means_[:, 0]
        sds = np.sqrt(np.repeat(g2.covariances_[0, 0], 2))
        weights = g2.weights_
        order = np.argsort(means)
        sep = float(means[order[1]] - means[order[0]])
        major = int(np.argmax(weights))
        record.update(
            bic_1=float(g1.bic(x)),
            bic_2=float(g2.bic(x)),
            gains=[float(np.exp(m)) for m in means[order]],
            widths=[float(sd) for sd in sds[order]],
            weights=[float(w) for w in weights[order]],
            separation_sigma=float(sep / max(np.min(sds), 1e-9)),
        )
        minor_low = means[1 - major] < means[major]
        ok = (
            g2.bic(x) < g1.bic(x)
            and sep > settings["gain_split_min_ratio"]
            and sep > settings["gain_split_min_sigma"] * np.min(sds)
            and abs(means[major]) < settings["gain_split_major_tolerance"]
            and weights[major] >= settings["gain_split_major_weight"]
            and (minor_low or not settings["gain_split_low_only"])
        )
        parts = None
        if ok:
            gains = np.exp(means)
            dist = np.empty((len(group), 2))
            for k in range(2):
                mult = np.maximum(np.rint(ratio / gains[k]), 1.0)
                dist[:, k] = np.abs(np.log(ratio / (mult * gains[k]))) / max(
                    sds[k], 1e-9
                )
            dist[~np.isfinite(dist)] = np.inf
            labels = np.argmin(dist, axis=1)
            parts = [group[labels == k] for k in order[::-1]]
            if min(len(pt) for pt in parts) < min_n:
                record["reason"] = "small part"
                parts = None
        elif not g2.bic(x) < g1.bic(x):
            record["reason"] = "bic"
        elif not (
            sep > settings["gain_split_min_ratio"]
            and sep > settings["gain_split_min_sigma"] * np.min(sds)
        ):
            record["reason"] = "separation"
        elif settings["gain_split_low_only"] and not minor_low:
            record["reason"] = "minor component above the main peak"
        else:
            record["reason"] = "major component off the 1 pe amplitude or too small"
        if parts is None:
            out_groups.append(group)
            out_scales.append(None)
        else:
            record["split"] = True
            record["fractions"] = [float(len(pt) / len(group)) for pt in parts]
            out_groups.extend(parts)
            out_scales.extend(
                float(amplitude_scale * g) for g in np.exp(means[order[::-1]])
            )
            msg = (
                f"group {gi} split by gain: {record['gains'][::-1]} x 1 pe, "
                f"fractions {np.round(record['fractions'], 2).tolist()}"
            )
            log.info(msg)
        records.append(record)
    return out_groups, out_scales, records


def build_channel_templates(
    proc, grouping, wf_mask, settings, amplitude_scale=None, group_scales=None
):
    """
    Build the upsampled waveform and current templates of every cluster.

    A template whose double-exponential tail fit fails gets a single-exponential
    tail (:func:`single_exponential_tail`) instead of failing the channel. All
    templates are cut to a common window. They are numbered by falling gain
    (gain adjustment times template amplitude, ``template_order: gain``) or by
    falling slow decay constant (``tau``), so that the numbering is comparable
    between runs.

    Parameters
    ----------
    proc : lgdo.types.Table
        DSP output of the candidates.
    grouping : list of numpy.ndarray
        Indices into ``proc``, one array per cluster.
    wf_mask : numpy.ndarray
        Bool mask of the selected candidates.
    settings : dict
        Template settings.
    amplitude_scale : float, optional
        1 pe amplitude the templates are scaled to: the 1 pe peak of the
        amplitude spectrum, so that 2 pe pulses inside ``amplitude_window`` do
        not shift the scale. Default: median amplitude of the candidates.
    group_scales : list of float or None, optional
        Own 1 pe amplitude of every cluster after a gain split, None where
        ``amplitude_scale`` applies.

    Returns
    -------
    dict
        One list entry per template, in template order: ``curr_templates``,
        ``wf_templates``, ``dpzs``, ``handovers`` (tail hand-over lengths),
        ``gain_adjustments``, ``template_scales``, ``template_chi2`` and
        ``phase_info``. Also ``amplitude_scale``, ``order`` (cluster index of
        every template) and ``fallback_tails``.

    Raises
    ------
    TemplateBuildError
        If the pulse edges of a current template are not found.
    """
    uf = settings["upsample_factor"]
    maxs = (
        float(amplitude_scale)
        if amplitude_scale is not None
        else float(np.percentile(proc.wf_max.nda[wf_mask], 50))
    )
    if group_scales is None:
        group_scales = [None] * len(grouping)

    wf_templates, curr_templates, dpzs, handovers, gain_adjustments = [], [], [], [], []
    template_chi2 = []
    phase_infos = []
    fallback_tails = []
    t0, end = np.inf, -np.inf
    scales = []
    for group, scale in zip(grouping, group_scales, strict=True):
        maxs_g = maxs if scale is None else float(scale)
        scales.append(maxs_g)
        wf_template, info = build_templates(
            group,
            proc,
            settings["template_param"],
            upsample_factor=uf,
            phase_sort_range=settings["phase_sort_range"],
            sort_param=settings["sort_param"],
            n_iterations=settings["phase_iterations"],
            core_fraction=settings["core_fraction"],
            method=settings["phase_method"],
        )
        wf_template = np.array(wf_template, dtype="float64")
        template_chi2.append(float(np.mean(info["chi2"][info["kept"]])))
        phase_infos.append(info)
        curr_template = wf_template[uf:] - wf_template[:-uf]

        wf_max = np.nanmax(wf_template)
        curr_max = np.nanmax(curr_template)
        imax = np.nanargmax(curr_template)
        before = np.where(curr_template[:imax] < curr_max * PULSE_EDGE_FRACTION)[0]
        after = np.where(curr_template[imax:] < curr_max * PULSE_EDGE_FRACTION)[0]
        if len(before) == 0 or len(after) == 0:
            msg = "could not find the pulse edges in the current template"
            raise TemplateBuildError(msg)
        new_t0 = max(before[-1] - uf, 0)
        new_end = imax + after[0] + 3 * uf
        t0, end = min(t0, new_t0), max(end, new_end)

        curr_template[:new_t0] = 0
        curr_template[new_end:] = 0
        wf_template[:new_t0] = 0

        wf_end = pulse_end(wf_template)
        try:
            tau1, tau2, frac, shift = fit_pz(wf_template[:wf_end], settings)
        except TemplateBuildError as e:
            tau1, tau2, frac, shift = single_exponential_tail(wf_template[:wf_end])
            fallback_tails.append(f"template {len(dpzs)}: {e}")

        curr_templates.append(curr_template * maxs_g / wf_max)
        wf_templates.append(wf_template * maxs_g / wf_max)
        dpzs.append((tau1, tau2, frac))
        handover = settings["tail_handover_samples"]
        handovers.append(shift if handover is None else int(handover))
        gain_adjustments.append(
            np.percentile(proc.wf_max.nda[group], 50) / np.amax(wf_templates[-1])
        )

    for i in range(len(curr_templates)):
        c = curr_templates[i][t0 : end + 1]
        c[:uf] = np.nanmean(c[:uf])
        curr_templates[i] = c
        wf_templates[i] = wf_templates[i][t0 : t0 + settings["wf_template_length"]]

    if settings["template_order"] == "tau":
        key = [-max(d[0], d[1]) for d in dpzs]
    else:
        key = [-g * sc for g, sc in zip(gain_adjustments, scales, strict=True)]
    order = np.argsort(key, kind="stable")

    return {
        "curr_templates": [curr_templates[i] for i in order],
        "wf_templates": [wf_templates[i] for i in order],
        "dpzs": [dpzs[i] for i in order],
        "handovers": [handovers[i] for i in order],
        "gain_adjustments": [gain_adjustments[i] for i in order],
        "amplitude_scale": float(maxs),
        "template_scales": [float(scales[i]) for i in order],
        "template_chi2": [template_chi2[i] for i in order],
        "phase_info": [phase_infos[i] for i in order],
        "order": [int(i) for i in order],
        "fallback_tails": fallback_tails,
    }


def build_matrices(templates, settings, log):
    """
    Compute the design matrices used by the DSP processors.

    Stage 1 (``initial_nnls_fit``) uses one current template on the raw
    sampling grid, from the template with the highest gain. Stage 2
    (``downselect_template``) uses one matrix per template on the upsampled
    grid, with the rows decimated back to raw samples.

    Parameters
    ----------
    templates : dict
        Output of :func:`build_channel_templates`.
    settings : dict
        Template settings.
    log : logging.Logger
        Logger.

    Returns
    -------
    dict
        Arrays written to the template lh5 file.

    Raises
    ------
    TemplateBuildError
        If a design matrix has no valid column.

    Notes
    -----
    The waveform matrices are built from each waveform template cut
    ``wf_fit_samples_past_max`` upsampled samples after its maximum. They keep
    the rows 0, ``upsample_factor``, 2 ``upsample_factor``, ... below
    ``n // upsample_factor + 1 + wf_fit_samples_past_max`` upsampled samples,
    with ``n`` the length of the shortest waveform template (at most
    ``wf_template_length``); with the defaults these are 12 raw rows. If no
    column is valid there (slow pulses still at the baseline), the limit is
    raised to the latest template maximum plus ``wf_fit_samples_past_max``. This
    is a fallback only, as a wider window delays the amplitude refit in
    ``downselect_template``. The waveform templates are then set to nan past the
    hand-over point, where the analytic tail takes over.
    """
    uf = settings["upsample_factor"]
    curr_templates = templates["curr_templates"]
    wf_templates = [np.array(w) for w in templates["wf_templates"]]
    first = int(
        np.argmax(
            [
                g * np.nanmax(w)
                for g, w in zip(
                    templates["gain_adjustments"], wf_templates, strict=True
                )
            ]
        )
    )

    first_curr = np.clip(curr_templates[first][::uf], 0, None)
    a_matrix = build_toeplitz_matrix(
        first_curr,
        settings["nnls_section_length"] + len(curr_templates[0]) + 2,
        clip_negative=True,
    )
    n_cols = n_valid_columns(a_matrix)
    if n_cols == 0:
        msg = "stage-1 design matrix has no valid column"
        raise TemplateBuildError(msg)
    a_matrix = a_matrix[:n_cols, :n_cols]
    ata = a_matrix.T @ a_matrix

    length = (max(len(c) for c in curr_templates) + uf) // uf + 3
    curr_matrices = [
        build_toeplitz_matrix(c, length * uf)[::uf, :] for c in curr_templates
    ]

    past_max = settings["wf_fit_samples_past_max"]
    length = (min(len(w) for w in wf_templates) + uf) // uf + past_max

    def wf_matrix_set(n_up):
        """
        Waveform design matrices of all templates for ``n_up`` upsampled rows.

        Parameters
        ----------
        n_up : int
            Upsampled rows kept before decimation.

        Returns
        -------
        list of numpy.ndarray
            One matrix per template, with the rows 0, ``uf``, 2 ``uf``, ... below
            ``n_up``.
        """
        return [
            build_toeplitz_matrix(w[: np.argmax(w) + past_max], n_up * uf)[
                np.arange(0, n_up, uf), :
            ]
            for w in wf_templates
        ]

    wf_matrices = wf_matrix_set(length)
    n_cols = min(n_valid_columns(w) for w in wf_matrices)
    if n_cols == 0:
        length = max(int(np.argmax(w)) for w in wf_templates) + past_max
        msg = f"no valid design-matrix column in the default window, extending to {length} samples"
        log.warning(msg)
        wf_matrices = wf_matrix_set(length)
        n_cols = min(n_valid_columns(w) for w in wf_matrices)
        if n_cols == 0:
            msg = "waveform design matrices have no valid column"
            raise TemplateBuildError(msg)
    wf_matrices = [w[:, :n_cols] for w in wf_matrices]
    curr_matrices = [c[:, :n_cols] for c in curr_matrices]

    for w, handover in zip(wf_templates, templates["handovers"], strict=True):
        w[np.argmax(w) + handover :] = np.nan
        w[w < 0] = 0

    first_wf = wf_templates[first]
    first_wf = first_wf[~np.isnan(first_wf)][::uf]
    first_dpz = np.array(templates["dpzs"][first], dtype="float32")
    first_dpz[:2] /= uf

    log.debug("matrices built")
    return {
        "curr_templates": np.array(curr_templates, dtype="float32"),
        "wf_templates": np.array(wf_templates, dtype="float32"),
        "dpzs": np.array(templates["dpzs"], dtype="float32"),
        "first_curr_template": first_curr.astype("float32"),
        "first_wf_template": first_wf.astype("float32"),
        "first_dpz": first_dpz,
        "a_matrix": a_matrix,
        "a_squared": ata.astype("float32"),
        "wf_matrices": np.array(wf_matrices, dtype="float32"),
        "curr_matrices": np.array(curr_matrices, dtype="float32"),
        "squared_curr_matrices": np.array(
            [c.T @ c for c in curr_matrices], dtype="float32"
        ),
        "squared_wf_matrices": np.array(
            [w.T @ w for w in wf_matrices], dtype="float32"
        ),
    }


def fitter_db_entries(settings):
    """
    Scalar fit parameters of the DSP database (``db.templates.*``).

    Parameters
    ----------
    settings : dict
        Template settings.

    Returns
    -------
    dict
        ``seed_fraction`` and ``gain_prior`` (weight, sigma).
    """
    return {
        "seed_fraction": float(settings["seed_fraction"]),
        "gain_prior": np.array(
            [settings["gain_prior_weight"], settings["gain_prior_sigma"]],
            dtype="float32",
        ),
    }


def write_template_file(arrays, template_output, channel):
    """
    Write the template arrays to lh5.

    Parameters
    ----------
    arrays : dict
        Arrays of :func:`build_matrices`.
    template_output : str
        Output lh5 file, overwritten.
    channel : str
        Channel name, the top group of the file.

    Returns
    -------
    dict
        DSP database entries that load every array with ``loadlh5``.
    """
    Path(template_output).parent.mkdir(parents=True, exist_ok=True)
    lh5.write(
        Struct({"templates": {k: Array(v) for k, v in arrays.items()}}),
        channel,
        template_output,
        wo_mode="overwrite_file",
    )
    return {
        "templates": {
            field: f"loadlh5('{template_output}', '{channel}/templates/{field}')"
            for field in arrays
        }
    }


def fit_energies(out):
    """
    Fit energies and template numbers of a DSP output, flattened.

    The output buffers have a fixed size, so the values are read through
    awkward.

    Parameters
    ----------
    out : lgdo.types.Table
        DSP output with ``energy`` and ``template_no``.

    Returns
    -------
    energies : numpy.ndarray
        Fitted amplitudes.
    template_no : numpy.ndarray
        Template number of every pulse, from 1.
    """
    energies = np.asarray(ak.flatten(out.energy.view_as("ak")), dtype=float)
    template_no = np.asarray(ak.flatten(out.template_no.view_as("ak")), dtype=int)
    return energies, template_no


def fit_pulses(out):
    """
    All fitted pulses of a DSP output, with their event index.

    Parameters
    ----------
    out : lgdo.types.Table
        DSP output with ``energy``, ``t0`` and ``template_no``.

    Returns
    -------
    dict
        Flat arrays ``energy``, ``t0``, ``template_no`` and ``event``.
    """
    energy = out.energy.view_as("ak")
    return {
        "energy": np.asarray(ak.flatten(energy), dtype=float),
        "t0": np.asarray(ak.flatten(out.t0.view_as("ak")), dtype=float),
        "template_no": np.asarray(ak.flatten(out.template_no.view_as("ak")), dtype=int),
        "event": np.repeat(np.arange(len(energy)), np.asarray(ak.num(energy))),
    }


def usage_counts(template_no, energies, n_templates, window):
    """
    Number of pulses assigned to every template inside an amplitude window.

    Parameters
    ----------
    template_no : array_like
        Template number of every pulse, from 1.
    energies : array_like
        Fitted amplitude of every pulse.
    n_templates : int
        Number of templates.
    window : sequence of float
        ``(low, high)`` amplitude window.

    Returns
    -------
    numpy.ndarray
        Pulse count per template.
    """
    tn = np.asarray(template_no, dtype=int)
    e = np.asarray(energies, dtype=float)
    sel = (e >= window[0]) & (e <= window[1]) & (tn >= 1) & (tn <= n_templates)
    return np.bincount(tn[sel], minlength=n_templates + 1)[1:]


def select_by_usage(counts, settings):
    """
    Usage fraction of every template, and the template to remove.

    Parameters
    ----------
    counts : array_like
        Pulse count per template.
    settings : dict
        Template settings; ``min_template_usage`` is the smallest usage kept.

    Returns
    -------
    usage : numpy.ndarray
        Fraction of the pulses per template.
    drop : int or None
        Index of the least used template if its usage is below
        ``min_template_usage``, else None.
    """
    counts = np.asarray(counts, dtype=float)
    total = counts.sum()
    usage = counts / total if total > 0 else np.zeros_like(counts)
    min_usage = settings["min_template_usage"]
    if len(counts) < 2 or total == 0 or not min_usage:
        return usage, None
    i = int(np.argmin(usage))
    return usage, (i if usage[i] < min_usage else None)


def check_template_usage(
    proc,
    grouping,
    wf_mask,
    templates,
    arrays,
    settings,
    log,
    fit=None,
    amplitude_scale=None,
    group_scales=None,
):
    """
    Refit the candidates with the finished templates and drop unused ones.

    The least used template (fraction of the pulses inside ``single_pe_window``
    below ``min_template_usage``) is removed, the templates are rebuilt and the
    check is repeated.

    Parameters
    ----------
    proc : lgdo.types.Table
        DSP output of the candidates.
    grouping : list of numpy.ndarray
        Indices into ``proc``, one array per template.
    wf_mask : numpy.ndarray
        Bool mask of the selected candidates.
    templates : dict
        Output of :func:`build_channel_templates`.
    arrays : dict
        Output of :func:`build_matrices`.
    settings : dict
        Template settings.
    log : logging.Logger
        Logger.
    fit : callable, optional
        ``fit(arrays)`` returns the flattened fit energies and template numbers
        of the candidates. No check without it.
    amplitude_scale : float, optional
        Channel 1 pe amplitude, passed to :func:`build_channel_templates`.
    group_scales : list of float or None, optional
        Own 1 pe amplitude of every template after a gain split.

    Returns
    -------
    grouping : list of numpy.ndarray
        Final grouping.
    templates : dict
        Final templates.
    arrays : dict
        Final design matrices.
    info : dict
        Usage per template, removed templates and the last fit.
    """
    info = {
        "n_before": len(grouping),
        "usage": None,
        "removed": [],
        "energies": None,
        "template_no": None,
    }
    if group_scales is None:
        group_scales = [None] * len(grouping)
    if settings["min_template_usage"] is None or fit is None:
        return grouping, templates, arrays, info

    for _ in range(len(grouping)):
        energies, template_no = fit(arrays)
        counts = usage_counts(
            template_no, energies, len(grouping), settings["single_pe_window"]
        )
        usage, drop = select_by_usage(counts, settings)
        info.update(
            usage=[float(u) for u in usage], energies=energies, template_no=template_no
        )
        msg = f"template usage on {counts.sum()} candidate pulses: {np.round(usage, 3)}"
        log.debug(msg)
        if drop is None:
            break
        msg = (
            f"template {drop} used by {100 * usage[drop]:.1f} % of the candidate "
            f"pulses (< {100 * settings['min_template_usage']:.0f} %), removed"
        )
        log.info(msg)
        info["removed"].append(
            {
                "template": drop,
                "usage": float(usage[drop]),
                "n_selected": len(grouping[drop]),
            }
        )
        grouping = [g for i, g in enumerate(grouping) if i != drop]
        group_scales = [g for i, g in enumerate(group_scales) if i != drop]
        templates = build_channel_templates(
            proc,
            grouping,
            wf_mask,
            settings,
            amplitude_scale=amplitude_scale,
            group_scales=group_scales,
        )
        grouping = [grouping[i] for i in templates["order"]]
        group_scales = [group_scales[i] for i in templates["order"]]
        arrays = build_matrices(templates, settings, log)
    return grouping, templates, arrays, info


def threshold_limits(settings, noise_sigma=None):
    """
    Floor, ceiling and fallback of the fit threshold, in 1 pe units.

    Parameters
    ----------
    settings : dict
        Template settings.
    noise_sigma : float, optional
        Noise of the fitted amplitude in 1 pe units: the noise per sample
        (baseline FWHM / 2.355 of the candidates) divided by the 1 pe amplitude
        and by the norm of the unit-amplitude template.

    Returns
    -------
    tuple of float
        ``(low, high, default)``. With ``noise_sigma`` these are
        ``threshold_limits_sigma`` and ``threshold_default_sigma`` times the
        noise, kept inside the absolute ``threshold_limits``. Without it, the
        absolute ``threshold_limits`` and ``threshold_default`` are used.
    """
    abs_lo, abs_hi = settings["threshold_limits"]
    if noise_sigma is None or not np.isfinite(noise_sigma) or noise_sigma <= 0:
        return abs_lo, abs_hi, settings["threshold_default"]
    n_lo, n_hi = settings["threshold_limits_sigma"]
    lo = min(max(n_lo * noise_sigma, abs_lo), abs_hi)
    hi = max(min(n_hi * noise_sigma, abs_hi), lo)
    default = min(max(settings["threshold_default_sigma"] * noise_sigma, lo), hi)
    return float(lo), float(hi), float(default)


def find_threshold(energies, settings, log, noise_sigma=None):
    """
    Place the fit threshold on the noise edge of the noise-only fit spectrum.

    The spectrum has a steeply falling noise edge at low energy and a plateau of
    dark pulses above it. The threshold is the energy where the edge has dropped
    to ``threshold_rise_factor`` times the plateau, scaled by
    ``threshold_safety_factor`` and kept inside the limits of
    :func:`threshold_limits`. The rule is shared with the hit tier, see
    :func:`~legenddataflow.scripts.par.spms.thresholds.threshold_from_spectrum`.

    Parameters
    ----------
    energies : array_like
        Amplitudes fitted on noise-only waveforms with a low provisional
        threshold.
    settings : dict
        Template settings.
    log : logging.Logger
        Logger.
    noise_sigma : float, optional
        Noise of the fitted amplitude in 1 pe units, see
        :func:`threshold_limits`.

    Returns
    -------
    threshold : float
        Fit threshold in 1 pe units.
    valley : float
        Energy in 1 pe units (bin centre) of the minimum of the counts between
        the noise edge and the 1 pe peak, as a cross-check; nan if no 1 pe peak
        is found or there are too few values.
    limits : tuple of float
        ``(low, high)`` limits used.
    """
    lo, hi, default = threshold_limits(settings, noise_sigma)
    msg = f"threshold limits {lo:.3f} to {hi:.3f}, fallback {default:.3f}"
    log.debug(msg)
    res = threshold_from_spectrum(
        energies,
        start=settings["noise_lim_pe"],
        stop=1.5,
        bin_width=settings["threshold_bin_width"],
        plateau_range=settings["threshold_plateau_range"],
        rise_factor=settings["threshold_rise_factor"],
        safety_factor=settings["threshold_safety_factor"],
        limits=(lo, hi),
        default=default,
        peak_min=0.6,
        log=log,
    )
    return res["threshold"], float(res["valley"]), (lo, hi)


def tier_safe(obj):
    """
    Make the ``results`` block safe for the DSP tier.

    The DSP tier turns every list in the par file into a float array before it
    passes the file to dspeed. Lists of dicts therefore become dicts keyed
    ``item_<i>``, and lists of strings one ``"; "``-joined string. Numeric lists
    and scalars are returned unchanged.

    Parameters
    ----------
    obj : object
        Nested dicts, lists and scalars.

    Returns
    -------
    object
        ``obj`` with only numbers, numeric lists, strings and dicts.
    """
    if isinstance(obj, dict):
        return {k: tier_safe(v) for k, v in obj.items()}
    if isinstance(obj, list | tuple):
        items = list(obj)
        if any(isinstance(v, dict) for v in items):
            return {f"item_{i}": tier_safe(v) for i, v in enumerate(items)}
        if any(isinstance(v, str) for v in items):
            return "; ".join(str(v) for v in items)
        return [tier_safe(v) for v in items]
    return obj


def load_settings(config, channel):
    """
    Default settings updated by the template config and the channel overrides.

    Parameters
    ----------
    config : dict
        Template config; may hold ``channel_overrides`` keyed by channel name.
    channel : str
        Channel name.

    Returns
    -------
    settings : dict
        Settings of the channel.
    overrides : dict
        Overrides applied to this channel.

    Raises
    ------
    KeyError
        For a key the template step does not know, so that a typo is not
        ignored.
    """
    config = dict(config)
    overrides = config.pop("channel_overrides", None) or {}
    channel_overrides = dict(overrides.get(channel, {}))
    for where, keys in [("config", config)] + [
        (f"channel_overrides.{ch}", o) for ch, o in overrides.items()
    ]:
        unknown = sorted(set(keys) - set(DEFAULT_SETTINGS))
        if unknown:
            msg = f"unknown template settings in {where}: {unknown}"
            raise KeyError(msg)
    settings = copy.deepcopy(DEFAULT_SETTINGS)
    settings.update(config)
    settings.update(channel_overrides)
    return settings, channel_overrides


def write_null_pars(args, reason, log):
    """
    Write placeholder outputs, so that the DSP uses its processor defaults.

    Parameters
    ----------
    args : argparse.Namespace
        Command-line arguments with ``channel``, ``template_output``,
        ``par_output`` and ``plot_path``.
    reason : str
        Why no templates were built, written to the results.
    log : logging.Logger
        Logger.
    """
    msg = f"writing null pars for {args.channel}: {reason}"
    log.warning(msg)
    Path(args.template_output).parent.mkdir(parents=True, exist_ok=True)
    lh5.write(
        Struct({"templates": {"valid": Array(np.zeros(1, dtype="int8"))}}),
        args.channel,
        args.template_output,
        wo_mode="overwrite_file",
    )
    Path(args.par_output).parent.mkdir(parents=True, exist_ok=True)
    Props.write_to(
        args.par_output,
        {
            "templates": {"threshold": DEFAULT_SETTINGS["threshold_default"]},
            "results": {"valid": False, "reason": reason},
        },
    )
    if args.plot_path:
        Path(args.plot_path).parent.mkdir(parents=True, exist_ok=True)
        with Path(args.plot_path).open("wb") as f:
            pkl.dump({"templates": {}}, f, protocol=pkl.HIGHEST_PROTOCOL)


def par_spms_dsp_templates():
    """
    Build the SiPM templates of one channel from one phy run.

    Command-line entry point ``par-spms-dsp-templates``. With ``--tcm-files``,
    raw files without a TCM file and the pulser events are left out. It writes
    the template lh5 file (``--template-output``), the DSP par file
    (``--par-output``: database entries and a ``results`` block) and the plots
    (``--plot-path``, optional). If the channel lacks the data to build
    templates, placeholder outputs are written instead (:func:`write_null_pars`).
    """
    argparser = argparse.ArgumentParser()
    argparser.add_argument("--raw-files", help="files", nargs="*", type=str)
    argparser.add_argument(
        "--tcm-files", help="TCM files: pulser events are left out", nargs="*"
    )
    argparser.add_argument(
        "--processing-chain",
        help="path to dataflow config files",
        required=True,
        nargs="*",
    )
    argparser.add_argument(
        "--selection-chain",
        help="reduced processing chain for the candidate scan (optional)",
        required=False,
        nargs="*",
    )
    argparser.add_argument(
        "--template-config",
        help="path to dataflow config files",
        required=True,
        nargs="*",
    )
    argparser.add_argument("--log", help="log file name")
    argparser.add_argument("--log-config", help="log config file")

    argparser.add_argument("--table-name", help="table name", type=str, required=True)
    argparser.add_argument("--channel", help="channel", type=str, required=True)

    argparser.add_argument("--plot-path", help="plot_path", type=str, required=False)
    argparser.add_argument("--template-output", help="output file")
    argparser.add_argument("--par-output", help="output file")
    args = argparser.parse_args()

    files = read_filelist(args.raw_files)
    tcm_files = read_filelist(args.tcm_files) if args.tcm_files else None

    log = build_log(args.log_config, args.log)

    if tcm_files:
        tcm_keys = {file_key(f) for f in tcm_files}
        n_raw = len(files)
        files = [f for f in files if file_key(f) in tcm_keys]
        msg = f"left out {n_raw - len(files)} of {n_raw} raw files without a TCM file"
        log.info(msg)

    dsp_config = Props.read_from(args.processing_chain)
    selection_config = (
        Props.read_from(args.selection_chain) if args.selection_chain else None
    )
    settings, channel_overrides = load_settings(
        Props.read_from(args.template_config), args.channel
    )

    try:
        final_ids, n_files, pulse_threshold, amplitude_1pe, noise_ids, big_ids = (
            get_candidate_wfs(
                files,
                args.table_name,
                settings,
                dsp_config,
                log,
                selection_config,
                tcm_files=tcm_files,
            )
        )
        msg = f"{len(final_ids)} candidates from {n_files} files"
        log.debug(msg)
        if len(final_ids) < settings["min_candidates"]:
            msg = f"only {len(final_ids)} candidate waveforms"
            raise TemplateBuildError(msg)

        wfs = lh5.read(args.table_name, files[:n_files], idx=final_ids)
        proc = run_one_dsp(wfs, dsp_config)

        wf_mask = filter_wfs(proc, settings, log)
        msg = f"{np.count_nonzero(wf_mask)} wfs after cuts"
        log.debug(msg)
        if np.count_nonzero(wf_mask) < settings["min_candidates"]:
            msg = f"only {np.count_nonzero(wf_mask)} waveforms after cuts"
            raise TemplateBuildError(msg)

        grouping, wf_mask, k_scan = cluster_waveforms(proc, wf_mask, settings, log)
        msg = f"{len(grouping)} waveform templates extracted"
        log.debug(msg)
        grouping, group_scales, gain_splits = gain_split_groups(
            proc, grouping, amplitude_1pe, settings, log
        )

        templates = build_channel_templates(
            proc,
            grouping,
            wf_mask,
            settings,
            amplitude_scale=amplitude_1pe,
            group_scales=group_scales,
        )
        grouping = [grouping[i] for i in templates["order"]]
        group_scales = [group_scales[i] for i in templates["order"]]
        log.debug("templates built, building matrices")
        log.debug(templates["dpzs"])
        arrays = build_matrices(templates, settings, log)

        last_fit = {}

        def refit_candidates(current_arrays):
            """
            Fit the candidate waveforms with the given templates.

            The fit threshold is ``noise_lim_pe``. The fitted pulses are kept for the
            DPLMS and hypercurrent optimisation.

            Parameters
            ----------
            current_arrays : dict
                Arrays of :func:`build_matrices`, written to the template file.

            Returns
            -------
            energies : numpy.ndarray
                Fitted amplitudes.
            template_no : numpy.ndarray
                Template number of every pulse, from 1.
            """
            db = write_template_file(current_arrays, args.template_output, args.channel)
            db["templates"]["threshold"] = settings["noise_lim_pe"]
            db["templates"].update(fitter_db_entries(settings))
            out = run_one_dsp(wfs, dsp_config, db_dict=db)
            last_fit["pulses"] = fit_pulses(out)
            return fit_energies(out)

        big_ids = big_ids[: settings["hc_linearity_n_wfs"]]
        big_wfs = (
            lh5.read(args.table_name, files[:n_files], idx=big_ids)
            if len(big_ids) > 0
            else None
        )

        grouping, templates, arrays, usage_info = check_template_usage(
            proc,
            grouping,
            wf_mask,
            templates,
            arrays,
            settings,
            log,
            fit=refit_candidates,
            amplitude_scale=amplitude_1pe,
            group_scales=group_scales,
        )
    except TemplateBuildError as e:
        write_null_pars(args, str(e), log)
        return

    out_dict = write_template_file(arrays, args.template_output, args.channel)
    out_dict["templates"]["gain_adjustments"] = [
        float(g) for g in templates["gain_adjustments"]
    ]
    out_dict["templates"]["threshold"] = settings["noise_lim_pe"]
    out_dict["templates"].update(fitter_db_entries(settings))

    noise_ids = noise_ids[: settings["n_threshold_wfs"]]
    noise_wfs = lh5.read(args.table_name, files[:n_files], idx=noise_ids)
    out = run_one_dsp(noise_wfs, dsp_config, db_dict=out_dict)
    noise_energies = np.asarray(ak.flatten(out.energy.view_as("ak")), dtype=float)
    first = np.asarray(arrays["first_wf_template"], dtype=float)
    template_norm = float(
        np.sqrt(np.nansum((first / templates["amplitude_scale"]) ** 2))
    )
    noise_sigma = float(
        np.nanmedian(proc.wf_fwhm.nda[wf_mask])
        / 2.355
        / templates["amplitude_scale"]
        / max(template_norm, 1.0)
    )
    threshold, valley, limits = find_threshold(
        noise_energies, settings, log, noise_sigma=noise_sigma
    )
    out_dict["templates"]["threshold"] = threshold

    dplms_info = {"valid": False, "reason": "disabled"}
    models = None
    if settings["dplms_enabled"] or settings["hc_enabled"]:
        if "pulses" not in last_fit:
            refit_candidates(arrays)
        models = dplms.template_models(
            arrays["wf_templates"], arrays["dpzs"], settings["upsample_factor"]
        )
    if settings["dplms_enabled"]:
        try:
            length = dplms.kernel_length(models, settings)
            nmat, _ = dplms.build_noise_matrix(
                out.wf_blsub.values.nda, length, settings
            )
            res = dplms.optimise_dplms(
                models,
                nmat,
                proc.wf_blsub.values.nda,
                last_fit["pulses"],
                arrays["dpzs"],
                settings["upsample_factor"],
                settings,
                log,
            )
            dplms_info = res["results"]
            if res["arrays"]:
                arrays.update(res["arrays"])
                db = write_template_file(arrays, args.template_output, args.channel)
                for key in res["arrays"]:
                    out_dict["templates"][key] = db["templates"][key]
        except (dplms.DplmsError, np.linalg.LinAlgError, ValueError) as e:
            msg = f"dplms kernels not built: {e}"
            log.warning(msg)
            dplms_info = {"valid": False, "reason": str(e)}

    hc_info = {"valid": False, "reason": "disabled"}
    if settings["hc_enabled"]:
        try:
            big_wf, big_pulses = None, None
            if big_wfs is not None:
                big_out = run_one_dsp(big_wfs, dsp_config, db_dict=out_dict)
                big_wf, big_pulses = big_out.wf_blsub.values.nda, fit_pulses(big_out)
            res = hcopt.optimise_hc(
                models,
                proc.wf_blsub.values.nda,
                last_fit["pulses"],
                out.wf_blsub.values.nda,
                fit_pulses(out),
                settings["upsample_factor"],
                settings,
                log,
                big_wf_blsub=big_wf,
                big_pulses=big_pulses,
            )
            hc_info = res["results"]
            if res["hc"] is not None:
                out_dict["hc"] = res["hc"]
        except (hcopt.HcOptError, ValueError) as e:
            msg = f"hypercurrent parameters not optimised: {e}"
            log.warning(msg)
            hc_info = {"valid": False, "reason": str(e)}

    n_total = sum(len(group) for group in grouping)
    out_dict["results"] = {
        "valid": True,
        "pulse_threshold": pulse_threshold,
        "amplitude_1pe": amplitude_1pe,
        "n_noise_wfs": len(noise_ids),
        "n_candidates": len(final_ids),
        "n_selected": int(n_total),
        "n_templates": len(grouping),
        "template_numbers": [len(group) for group in grouping],
        "template_percent": [100 * len(group) / n_total for group in grouping],
        "dpzs": [list(map(float, d)) for d in templates["dpzs"]],
        "tail_handover_samples": templates["handovers"],
        "template_chi2": templates["template_chi2"],
        "fallback_tails": templates["fallback_tails"],
        "template_phase_resolved": [
            bool(i["phase_resolved"]) for i in templates["phase_info"]
        ],
        "phase_method": settings["phase_method"],
        "template_negative_steps": [
            float(i["negative_steps"]) for i in templates["phase_info"]
        ],
        "template_scales": templates["template_scales"],
        "gain_splits": gain_splits,
        "channel_overrides": channel_overrides,
        "template_usage": usage_info["usage"],
        "removed_templates": usage_info["removed"],
        "n_templates_before_usage_check": usage_info["n_before"],
        "threshold_valley": valley,
        "noise_sigma_pe": noise_sigma,
        "threshold_sigma": threshold / noise_sigma if noise_sigma > 0 else None,
        "threshold_limits": list(limits),
        "k_clusters": next(e["k"] for e in k_scan if e["chosen"]),
        "k_scan": k_scan,
    }

    out_dict["results"]["dplms"] = dplms_info
    out_dict["results"]["hc"] = hc_info
    out_dict["results"] = tier_safe(out_dict["results"])
    out_dict["templates"]["gain_prior"] = [
        float(v) for v in out_dict["templates"]["gain_prior"]
    ]
    Path(args.par_output).parent.mkdir(parents=True, exist_ok=True)
    Props.write_to(args.par_output, convert_dict_np_to_float(out_dict))

    if args.plot_path:
        figures = make_plots(
            amplitude_1pe,
            proc,
            grouping,
            templates,
            arrays,
            out_dict["results"],
            k_scan,
            noise_energies,
            threshold,
            valley,
            limits,
            pulse_threshold,
            settings,
            usage_info=usage_info,
        )
        Path(args.plot_path).parent.mkdir(parents=True, exist_ok=True)
        with Path(args.plot_path).open("wb") as f:
            pkl.dump({"templates": figures}, f, protocol=pkl.HIGHEST_PROTOCOL)
        for fig in figures.values():
            plt.close(fig)
