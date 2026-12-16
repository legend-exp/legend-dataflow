"""
DPLMS amplitude kernels for the SiPM template fit.

DPLMS (digital penalized least mean squares) is an optimal linear filter.
The template fit gives the pulse times and the template of every pulse; the
amplitude is then read with a linear filter applied to a short window at the
pulse start. The filter is the DPLMS solution of pygama's germanium code
(:func:`pygama.pargen.dplms_ge_dict.filter_synthesis`) for the template
pulse shape and the noise of the channel. Its penalty weights are chosen per
channel on isolated 1 pe pulses.
"""

from __future__ import annotations

import itertools

import numpy as np
from pygama.pargen.dplms_ge_dict import filter_synthesis, noise_matrix, signal_matrices

from .sipms_fit import HC_MODEL_SAMPLES, _decimated_model, _pulse_start_and_phase

MAX_LENGTH = 80
DOMAINS = {"waveform": 0, "current": 1}


def to_current(x):
    """
    First difference along the last axis, as ``wf_simple_curr`` of the SiPM chain.

    Parameters
    ----------
    x : array_like
        Waveforms.

    Returns
    -------
    numpy.ndarray
        Current, one sample shorter along the last axis.
    """
    x = np.asarray(x, dtype=float)
    return x[..., 1:] - x[..., :-1]


class DplmsError(RuntimeError):
    """
    Raised when no DPLMS kernel can be built for a channel.
    """


def template_models(wf_templates, dpzs, upsample, n_out=HC_MODEL_SAMPLES):
    """
    Unit-amplitude pulse models on the raw grid, one per sub-sample phase.

    Built with the same arithmetic the DSP uses to subtract neighbouring pulses
    (:func:`~.sipms_fit._decimated_model`).

    Parameters
    ----------
    wf_templates : array_like
        Upsampled waveform templates, ``nan`` past the hand-over.
    dpzs : array_like
        ``(tau1, tau2, frac)`` per template, in upsampled samples.
    upsample : int
        Upsampling factor of the templates.
    n_out : int, optional
        Number of raw samples per model.

    Returns
    -------
    numpy.ndarray
        Models, ``(n_templates, upsample, n_out)``.
    """
    wf = np.asarray(wf_templates, dtype=float)
    dpz = np.asarray(dpzs, dtype=float)
    n_t = wf.shape[0]
    decay_len = n_out * upsample
    ts = np.arange(decay_len)
    tmpl_len = np.array([int(np.sum(~np.isnan(w))) for w in wf])
    buf = np.empty(int(tmpl_len.max()) + decay_len)
    models = np.zeros((n_t, upsample, n_out))
    for j in range(n_t):
        decay = dpz[j, 2] * np.exp(-ts / dpz[j, 1]) + (1 - dpz[j, 2]) * np.exp(
            -ts / dpz[j, 0]
        )
        for p in range(upsample):
            models[j, p] = _decimated_model(
                buf, wf[j], int(tmpl_len[j]), decay, 1.0, 0.0, p, upsample, n_out
            )
    return models


def kernel_length(models, settings):
    """
    Kernel length in raw samples: ``dplms_length``, raised for slow templates.

    Parameters
    ----------
    models : numpy.ndarray
        Output of :func:`template_models`.
    settings : dict
        Template settings.

    Returns
    -------
    int
        Kernel length, at most ``MAX_LENGTH``.

    Raises
    ------
    DplmsError
        If the length or ``dplms_flat_top`` is odd.
    """
    length = int(settings["dplms_length"])
    pre = int(settings["dplms_pre_samples"])
    rise = int(np.max(np.argmax(models, axis=2)))
    needed = pre + rise + int(settings["dplms_min_tail_samples"])
    if needed > length:
        length = min(needed + needed % 2, MAX_LENGTH)
    if length % 2 or int(settings["dplms_flat_top"]) % 2:
        msg = "dplms_length and dplms_flat_top must be even"
        raise DplmsError(msg)
    return length


def noise_segments(wf_blsub, segment, max_segments, max_sigma):
    """
    Baseline segments of the noise-only traces for the noise covariance.

    The traces are cut into pieces of ``segment`` samples that do not overlap,
    and the mean of each piece is subtracted. Pieces whose largest excursion is
    above ``max_sigma`` times the median rms are dropped (leftover dark pulses).

    Parameters
    ----------
    wf_blsub : array_like
        Baseline-subtracted noise-only traces, ``(n, samples)``.
    segment : int
        Segment length in samples.
    max_segments : int
        Largest number of segments kept.
    max_sigma : float
        Largest excursion kept, in units of the median rms.

    Returns
    -------
    numpy.ndarray
        Segments, ``(n_segments, segment)``.

    Raises
    ------
    DplmsError
        If the traces are shorter than ``segment`` or fewer than 10 clean
        segments are left.
    """
    w = np.asarray(wf_blsub, dtype=float)
    n, size = w.shape
    k = size // segment
    if k == 0:
        msg = f"traces shorter than the noise segment ({size} < {segment})"
        raise DplmsError(msg)
    seg = w[:, : k * segment].reshape(n * k, segment)
    seg = seg - seg.mean(axis=1, keepdims=True)
    rms = float(np.median(seg.std(axis=1)))
    keep = np.abs(seg).max(axis=1) < max_sigma * rms
    seg = seg[keep]
    if len(seg) > max_segments:
        seg = seg[np.linspace(0, len(seg) - 1, max_segments).astype(int)]
    if len(seg) < 10:
        msg = "too few clean noise segments"
        raise DplmsError(msg)
    return seg


def build_noise_matrix(wf_blsub, length, settings):
    """
    Noise covariance matrix, averaged along its diagonals, and its mean variance.

    Parameters
    ----------
    wf_blsub : array_like
        Baseline-subtracted noise-only traces, ``(n, samples)``.
    length : int
        Kernel length in samples.
    settings : dict
        Template settings.

    Returns
    -------
    nmat : numpy.ndarray
        ``(length, length)`` covariance, of the current if ``dplms_domain`` is
        ``current``.
    var : float
        Mean of its diagonal.

    Raises
    ------
    DplmsError
        If the variance is not positive.
    """
    seg = noise_segments(
        wf_blsub,
        int(settings["dplms_noise_segment"]),
        int(settings["dplms_max_noise_segments"]),
        float(settings["dplms_noise_max_sigma"]),
    )
    if settings.get("dplms_domain", "current") == "current":
        seg = to_current(seg)
    nmat = noise_matrix(seg, length)
    var = float(np.mean(np.diag(nmat)))
    if not np.isfinite(var) or var <= 0:
        msg = "noise covariance is not positive"
        raise DplmsError(msg)
    return nmat, var


def design_size(length):
    """
    Row length passed to ``signal_matrices``, with a flat region in front.

    Parameters
    ----------
    length : int
        Kernel length in samples.

    Returns
    -------
    int
        Row length, at least 256.
    """
    return max(256, 4 * length)


def reference_row(model, length, pre, size):
    """
    Row of ``size`` samples with the model starting ``pre`` samples into the window.

    Parameters
    ----------
    model : numpy.ndarray
        Unit-amplitude pulse model.
    length : int
        Kernel length in samples.
    pre : int
        Samples of the window before the pulse start.
    size : int
        Row length, see :func:`design_size`.

    Returns
    -------
    numpy.ndarray
        Row with the model placed in it.
    """
    row = np.zeros(size)
    s0 = size // 2 - length // 2 + pre
    n = min(len(model), size - s0)
    row[s0 : s0 + n] = model[:n]
    return row


def kernel_terms(model, length, pre, decay_const, ff):
    """
    Reference, penalty matrices and unit response window of one template model.

    Parameters
    ----------
    model : numpy.ndarray
        Unit-amplitude pulse model.
    length : int
        Kernel length in samples.
    pre : int
        Samples of the window before the pulse start.
    decay_const : float
        Decay constant passed to ``signal_matrices``, per raw sample.
    ff : int
        Flat-top length passed to ``signal_matrices``.

    Returns
    -------
    dict
        ``ref``, ``rmat``, ``pmat``, ``fmat``, the ``unit`` window of the model
        and the row ``size``.
    """
    size = design_size(length)
    row = reference_row(model, length, pre, size)
    ref, rmat, pmat, fmat = signal_matrices(row[None, :], length, decay_const, ff)
    flo = size // 2 - length // 2
    return {
        "ref": ref,
        "rmat": rmat,
        "pmat": pmat,
        "fmat": fmat,
        "unit": row[flo : flo + length],
        "size": size,
    }


def synthesise_kernel(terms, nmat_n, weights, length):
    """
    DPLMS kernel scaled to a response of 1 on the template model.

    Parameters
    ----------
    terms : dict
        Output of :func:`kernel_terms` or :func:`kernel_terms_from_rows`.
    nmat_n : numpy.ndarray
        Noise covariance divided by its mean variance.
    weights : dict
        Penalty weights ``nm``, ``za``, ``pl`` and ``ft``.
    length : int
        Kernel length in samples.

    Returns
    -------
    numpy.ndarray or None
        Kernel, or None if the synthesis fails or the response is not positive.
    """
    try:
        x, _, _ = filter_synthesis(
            terms["ref"],
            weights["nm"] * nmat_n,
            terms["rmat"],
            weights["za"],
            weights["pl"] * terms["pmat"],
            weights["ft"] * terms["fmat"],
            length,
            terms["size"],
            flip=False,
        )
    except np.linalg.LinAlgError:
        return None
    x = np.asarray(x, dtype=float)
    unit = float(np.dot(x, terms["unit"]))
    if not np.isfinite(unit) or unit <= 0 or not np.all(np.isfinite(x)):
        return None
    return x / unit


def design_rows(wf_blsub, cand, length, pre, size, current):
    """
    Candidate traces in the row layout of ``signal_matrices``.

    Every row has ``size`` samples, with the fitted pulse start at
    ``size // 2 - length // 2 + pre``.

    Parameters
    ----------
    wf_blsub : array_like
        Baseline-subtracted traces, ``(n, samples)``.
    cand : dict
        Output of :func:`isolated_candidates`.
    length : int
        Kernel length in samples.
    pre : int
        Samples of the window before the pulse start.
    size : int
        Row length, see :func:`design_size`.
    current : bool
        Return first differences.

    Returns
    -------
    rows : numpy.ndarray
        One row per candidate that fits inside its trace.
    ok : numpy.ndarray
        Bool mask of these candidates.
    """
    n = size + 1 if current else size
    s0 = size // 2 - length // 2 + pre
    wf = np.asarray(wf_blsub, dtype=float)
    first = cand["start"] - s0
    ok = (first >= 0) & (first + n <= wf.shape[1])
    idx = first[ok][:, None] + np.arange(n)[None, :]
    rows = wf[cand["event"][ok][:, None], idx]
    return (to_current(rows) if current else rows), ok


def kernel_terms_from_rows(rows, energies, length, decay_const, ff):
    """
    Design terms from aligned real pulses, with their mean as the reference.

    ``signal_matrices`` also builds the flat-top matrix from the pulse-to-pulse
    spread of the rows, so the ``ft`` penalty then acts on the real shape
    spread.

    Parameters
    ----------
    rows : numpy.ndarray
        Output of :func:`design_rows` for one template and phase.
    energies : numpy.ndarray
        Fitted amplitudes of these pulses.
    length : int
        Kernel length in samples.
    decay_const : float
        Decay constant passed to ``signal_matrices``, per raw sample.
    ff : int
        Flat-top length passed to ``signal_matrices``.

    Returns
    -------
    dict
        As :func:`kernel_terms`; the ``unit`` window is the mean row divided by
        the mean fitted amplitude, in template units.
    """
    size = rows.shape[1]
    lo = size // 2 - 100
    rows = rows - np.mean(rows[:, :lo], axis=1, keepdims=True)
    ref, rmat, pmat, fmat = signal_matrices(rows, length, decay_const, ff)
    flo = size // 2 - length // 2
    unit = np.mean(rows, axis=0)[flo : flo + length] / float(np.mean(energies))
    return {
        "ref": ref,
        "rmat": rmat,
        "pmat": pmat,
        "fmat": fmat,
        "unit": unit,
        "size": size,
    }


def prepare_terms(
    kernel_models,
    dpzs,
    upsample,
    length,
    pre,
    ff,
    cand=None,
    wf_blsub=None,
    current=False,
    min_count=0,
    reference="template",
):
    """
    Design terms of every template and phase, from the model or from real pulses.

    Parameters
    ----------
    kernel_models : numpy.ndarray
        Pulse models ``(n_templates, upsample, n_out)``, as current if the
        kernels act on the current.
    dpzs : array_like
        ``(tau1, tau2, frac)`` per template, in upsampled samples.
    upsample : int
        Upsampling factor of the templates.
    length : int
        Kernel length in samples.
    pre : int
        Samples of the window before the pulse start.
    ff : int
        Flat-top length passed to ``signal_matrices``.
    cand : dict, optional
        Output of :func:`isolated_candidates`.
    wf_blsub : array_like, optional
        Baseline-subtracted traces of the candidates.
    current : bool, optional
        The kernels act on the current.
    min_count : int, optional
        Smallest number of real pulses that replaces the model.
    reference : str, optional
        ``"data"``: the pulses of ``cand`` with this template and phase replace
        the model where at least ``min_count`` of them fit in their traces;
        ``"template"``: always the model.

    Returns
    -------
    terms : list of list of dict
        Terms per template and phase.
    counts : list of list of int
        Number of real pulses used, 0 where the model is used.
    """
    n_t, n_p, _ = kernel_models.shape
    dpz = np.asarray(dpzs, dtype=float)
    terms, counts = [], []
    size = design_size(length)
    rows = ok = None
    if reference == "data" and cand is not None:
        rows, ok = design_rows(wf_blsub, cand, length, pre, size, current)
    for j in range(n_t):
        decay_const = upsample / max(dpz[j, 0], dpz[j, 1])
        row_terms, row_counts = [], []
        for p in range(n_p):
            sel = None
            if rows is not None:
                sel = (cand["template"][ok] == j) & (cand["phase"][ok] == p)
            if sel is not None and int(sel.sum()) >= max(min_count, 2):
                row_terms.append(
                    kernel_terms_from_rows(
                        rows[sel], cand["energy"][ok][sel], length, decay_const, ff
                    )
                )
                row_counts.append(int(sel.sum()))
            else:
                row_terms.append(
                    kernel_terms(kernel_models[j, p], length, pre, decay_const, ff)
                )
                row_counts.append(0)
        terms.append(row_terms)
        counts.append(row_counts)
    return terms, counts


def build_kernels_from_terms(terms, nmat_n, weights, length):
    """
    Kernels of every template and phase.

    Parameters
    ----------
    terms : list of list of dict
        Output of :func:`prepare_terms`.
    nmat_n : numpy.ndarray
        Noise covariance divided by its mean variance.
    weights : dict
        Penalty weights ``nm``, ``za``, ``pl`` and ``ft``.
    length : int
        Kernel length in samples.

    Returns
    -------
    kernels : numpy.ndarray
        ``(n_templates, upsample, length)``, zero where the synthesis failed.
    valid : numpy.ndarray
        Bool mask ``(n_templates, upsample)`` of the kernels built.
    """
    n_t, n_p = len(terms), len(terms[0])
    kernels = np.zeros((n_t, n_p, length))
    valid = np.zeros((n_t, n_p), dtype=bool)
    for j in range(n_t):
        for p in range(n_p):
            k = synthesise_kernel(terms[j][p], nmat_n, weights, length)
            if k is not None:
                kernels[j, p] = k
                valid[j, p] = True
    return kernels, valid


def build_kernels(models, nmat_n, dpzs, upsample, weights, length, pre, ff):
    """
    Kernels from the template models, see :func:`build_kernels_from_terms`.

    Parameters
    ----------
    models : numpy.ndarray
        Output of :func:`template_models`.
    nmat_n : numpy.ndarray
        Noise covariance divided by its mean variance.
    dpzs : array_like
        ``(tau1, tau2, frac)`` per template, in upsampled samples.
    upsample : int
        Upsampling factor of the templates.
    weights : dict
        Penalty weights ``nm``, ``za``, ``pl`` and ``ft``.
    length : int
        Kernel length in samples.
    pre : int
        Samples of the window before the pulse start.
    ff : int
        Flat-top length passed to ``signal_matrices``.

    Returns
    -------
    kernels : numpy.ndarray
        ``(n_templates, upsample, length)``.
    valid : numpy.ndarray
        Bool mask ``(n_templates, upsample)`` of the kernels built.
    """
    terms, _ = prepare_terms(models, dpzs, upsample, length, pre, ff)
    return build_kernels_from_terms(terms, nmat_n, weights, length)


def isolated_candidates(pulses, wf_len, n_templates, length, pre, upsample, settings):
    """
    Isolated 1 pe pulses of the candidate refit, with their window position.

    A pulse is kept if its amplitude is inside ``single_pe_window``, the next
    pulse of the event on either side is more than ``dplms_isolation`` samples
    away, and its window fits inside the trace.

    Parameters
    ----------
    pulses : dict
        Flat arrays ``energy``, ``t0``, ``template_no`` and ``event``.
    wf_len : int
        Trace length in samples.
    n_templates : int
        Number of templates.
    length : int
        Window length in samples.
    pre : int
        Samples of the window before the pulse start.
    upsample : int
        Upsampling factor of the templates.
    settings : dict
        Template settings.

    Returns
    -------
    dict
        Arrays ``event``, ``start``, ``phase``, ``template`` (from 0) and
        ``energy``.
    """
    energy = np.asarray(pulses["energy"], dtype=float)
    t0 = np.asarray(pulses["t0"], dtype=float)
    tmpl = np.asarray(pulses["template_no"], dtype=int) - 1
    event = np.asarray(pulses["event"], dtype=int)
    order = np.lexsort((t0, event))
    energy, t0, tmpl, event = energy[order], t0[order], tmpl[order], event[order]
    gap = np.full(len(t0), np.inf)
    same_prev = np.zeros(len(t0), dtype=bool)
    same_prev[1:] = event[1:] == event[:-1]
    d = np.diff(t0)
    gap[1:] = np.where(same_prev[1:], d, np.inf)
    gap[:-1] = np.minimum(gap[:-1], np.where(same_prev[1:], d, np.inf))
    lo, hi = settings["single_pe_window"]
    start = np.array([_pulse_start_and_phase(t, upsample)[0] for t in t0], dtype=int)
    phase = np.array([_pulse_start_and_phase(t, upsample)[1] for t in t0], dtype=int)
    sel = (
        (energy >= lo)
        & (energy <= hi)
        & (tmpl >= 0)
        & (tmpl < n_templates)
        & (gap > settings["dplms_isolation"])
        & (start - pre >= 0)
        & (start - pre + length <= wf_len)
    )
    return {
        "event": event[sel],
        "start": start[sel],
        "phase": phase[sel],
        "template": tmpl[sel],
        "energy": energy[sel],
    }


def pickoff_windows(wf_blsub, cand, length, pre, current=False):
    """
    Window of every candidate, starting ``pre`` samples before the pulse.

    Parameters
    ----------
    wf_blsub : array_like
        Baseline-subtracted traces, ``(n, samples)``.
    cand : dict
        Output of :func:`isolated_candidates`.
    length : int
        Window length in samples.
    pre : int
        Samples of the window before the pulse start.
    current : bool, optional
        Return first differences.

    Returns
    -------
    numpy.ndarray
        Windows, ``(n_cand, length)``.
    """
    n = length + 1 if current else length
    idx = (cand["start"] - pre)[:, None] + np.arange(n)[None, :]
    win = np.asarray(wf_blsub, dtype=float)[cand["event"][:, None], idx]
    return to_current(win) if current else win


def pickoff_amplitudes(windows, cand, kernels):
    """
    Kernel response of every candidate window.

    Parameters
    ----------
    windows : numpy.ndarray
        Output of :func:`pickoff_windows`.
    cand : dict
        Output of :func:`isolated_candidates`.
    kernels : numpy.ndarray
        ``(n_templates, upsample, length)`` kernels.

    Returns
    -------
    numpy.ndarray
        Amplitude of every candidate, in template units.
    """
    k = kernels[cand["template"], cand["phase"]]
    return np.einsum("ij,ij->i", windows, k)


def amplitude_fom(amps, templates, n_templates, min_count):
    """
    Relative width of the 1 pe amplitude, per template and weighted by counts.

    The width of a template is ``(q84 - q16) / 2 / median`` of its amplitudes.

    Parameters
    ----------
    amps : numpy.ndarray
        Amplitude of every candidate.
    templates : numpy.ndarray
        Template of every candidate, from 0.
    n_templates : int
        Number of templates.
    min_count : int
        Templates with fewer candidates are left out.

    Returns
    -------
    fom : float
        Count-weighted mean width; nan if no template has enough candidates.
    per : list of dict
        ``count``, ``median`` and ``width`` per template.
    """
    total, weight = 0.0, 0
    per = []
    for j in range(n_templates):
        a = amps[(templates == j) & np.isfinite(amps)]
        if len(a) < min_count:
            per.append({"count": len(a), "median": np.nan, "width": np.nan})
            continue
        q16, q50, q84 = np.percentile(a, [16, 50, 84])
        width = 0.5 * (q84 - q16) / q50 if q50 > 0 else np.nan
        per.append({"count": len(a), "median": float(q50), "width": float(width)})
        if np.isfinite(width):
            total += len(a) * width
            weight += len(a)
    return (total / weight if weight else np.nan), per


def optimise_dplms(models, nmat, wf_blsub, pulses, dpzs, upsample, settings, log):
    """
    Scan the penalty weights on a grid and keep the kernels of the best point.

    The figure of merit is the 1 pe width of :func:`amplitude_fom` on the
    isolated candidates, so the smallest width wins.

    Parameters
    ----------
    models : numpy.ndarray
        Output of :func:`template_models`.
    nmat : numpy.ndarray
        Noise covariance, see :func:`build_noise_matrix`.
    wf_blsub : array_like
        Baseline-subtracted candidate traces.
    pulses : dict
        Fitted pulses of the candidates: flat ``energy``, ``t0``,
        ``template_no`` and ``event``.
    dpzs : array_like
        ``(tau1, tau2, frac)`` per template, in upsampled samples.
    upsample : int
        Upsampling factor of the templates.
    settings : dict
        Template settings; ``dplms_grid`` holds the weights scanned.
    log : logging.Logger
        Logger.

    Returns
    -------
    dict
        ``arrays``: the DSP database arrays ``dplms_kernels``,
        ``dplms_pickoff``, ``dplms_domain`` and ``dplms_noise_matrix``, empty
        with too few candidates or no valid kernel set; ``results``: the scan
        and the chosen weights.

    Raises
    ------
    DplmsError
        For an unknown ``dplms_domain`` or ``dplms_reference``.
    """
    length = kernel_length(models, settings)
    pre = int(settings["dplms_pre_samples"])
    ff = int(settings["dplms_flat_top"])
    domain = settings.get("dplms_domain", "current")
    if domain not in DOMAINS:
        msg = f"unknown dplms_domain {domain!r}"
        raise DplmsError(msg)
    current = domain == "current"
    kernel_models = to_current(models) if current else models
    n_t = models.shape[0]
    nmat_n = nmat / float(np.mean(np.diag(nmat)))
    wf_len = np.asarray(wf_blsub).shape[1] - (1 if current else 0)
    cand = isolated_candidates(pulses, wf_len, n_t, length, pre, upsample, settings)
    n_iso = len(cand["energy"])
    per_template = [int(np.sum(cand["template"] == j)) for j in range(n_t)]
    results = {
        "valid": False,
        "domain": domain,
        "length": length,
        "pre_samples": pre,
        "ff": ff,
        "noise_variance": float(np.mean(np.diag(nmat))),
        "n_isolated": int(n_iso),
        "n_isolated_per_template": per_template,
    }
    if n_iso < settings["dplms_min_candidates"]:
        results["reason"] = f"only {n_iso} isolated 1 pe candidates"
        return {"arrays": {}, "results": results}
    windows = pickoff_windows(wf_blsub, cand, length, pre, current=current)
    min_count = int(settings["dplms_min_template_count"])
    fit_fom, fit_per = amplitude_fom(cand["energy"], cand["template"], n_t, min_count)
    reference = settings.get("dplms_reference", "data")
    if reference not in ("template", "data"):
        msg = f"unknown dplms_reference {reference!r}"
        raise DplmsError(msg)
    terms, ref_counts = prepare_terms(
        kernel_models,
        dpzs,
        upsample,
        length,
        pre,
        ff,
        cand=cand,
        wf_blsub=wf_blsub,
        current=current,
        min_count=min_count,
        reference=reference,
    )
    results["reference"] = reference
    results["reference_pulses"] = ref_counts

    grid = settings["dplms_grid"]
    names = list(grid)
    best = None
    scan = []
    for values in itertools.product(*(grid[n] for n in names)):
        weights = dict(zip(names, values, strict=True))
        kernels, valid = build_kernels_from_terms(terms, nmat_n, weights, length)
        if not valid.all():
            scan.append({**weights, "fom": np.nan})
            continue
        amps = pickoff_amplitudes(windows, cand, kernels)
        fom, per = amplitude_fom(amps, cand["template"], n_t, min_count)
        scan.append({**weights, "fom": float(fom)})
        if np.isfinite(fom) and (best is None or fom < best["fom"]):
            best = {
                "fom": float(fom),
                "weights": weights,
                "kernels": kernels,
                "per": per,
                "valid": valid,
            }
    results["grid"] = scan
    results["fit_fom"] = float(fit_fom)
    results["fit_width_1pe"] = [p["width"] for p in fit_per]
    if best is None:
        results["reason"] = "no grid point gave a valid kernel set"
        return {"arrays": {}, "results": results}
    msg = (
        f"dplms: L={length}, weights {best['weights']}, 1 pe width {best['fom']:.3f} "
        f"(template fit {fit_fom:.3f}) on {n_iso} isolated pulses"
    )
    log.debug(msg)
    results.update(
        valid=True,
        weights=best["weights"],
        fom=best["fom"],
        width_1pe=[p["width"] for p in best["per"]],
        median_1pe=[p["median"] for p in best["per"]],
        kernel_valid=[[bool(v) for v in row] for row in best["valid"]],
        kernel_area=[float(np.sum(best["kernels"][j, 0])) for j in range(n_t)],
    )
    arrays = {
        "dplms_kernels": best["kernels"].astype("float32"),
        "dplms_pickoff": np.full(n_t, -pre, dtype="float32"),
        "dplms_domain": np.array([DOMAINS[domain]], dtype="float32"),
        "dplms_noise_matrix": nmat.astype("float32"),
    }
    return {"arrays": arrays, "results": results}
