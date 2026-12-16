"""
Optimisation of the hypercurrent amplitude parameters of one channel.

:func:`~.sipms_fit.hypercurrent_amplitude` reads the maximum of a
Gaussian-smoothed current in a window after every fitted pulse. Its three
parameters (Gaussian width, current width, search window) are scanned on a
grid here, on the isolated 1 pe candidates of the template step, with a
numpy version of the processor's pick-off. The best set is written to the
DSP database as ``hc.gauss_width``, ``hc.current_width`` and
``hc.search_window``.
"""

from __future__ import annotations

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from .dplms import amplitude_fom, isolated_candidates, pickoff_windows
from .sipms_fit import HC_TRUNCATE


class HcOptError(RuntimeError):
    """
    Raised when the hypercurrent parameters cannot be optimised.
    """


def gaussian_weights(sigma):
    """
    Normalised Gaussian kernel and its radius, as the processor computes them.

    Parameters
    ----------
    sigma : float
        Gaussian sigma in samples.

    Returns
    -------
    weights : numpy.ndarray
        Kernel of ``2 * radius + 1`` samples.
    radius : int
        Kernel radius in samples.
    """
    sigma = float(np.float32(sigma))
    lw = int(HC_TRUNCATE * sigma + 0.5)
    k = np.arange(-lw, lw + 1, dtype=float)
    w = np.exp(-0.5 * k * k / (sigma * sigma))
    return w / w.sum(), lw


def smoothed_current(windows, sigma, curr_width):
    """
    Gaussian smoothing with clamped edges, then a difference, row by row.

    The numpy version of :func:`~.sipms_fit._smoothed_current`.

    Parameters
    ----------
    windows : array_like
        Waveform windows, ``(n, samples)``.
    sigma : float
        Gaussian sigma in samples.
    curr_width : int
        Difference width in samples.

    Returns
    -------
    numpy.ndarray
        Current, ``(n, samples - curr_width)``.
    """
    w, lw = gaussian_weights(sigma)
    x = np.pad(np.asarray(windows, dtype=float), ((0, 0), (lw, lw)), mode="edge")
    smooth = sliding_window_view(x, 2 * lw + 1, axis=1) @ w
    cw = int(curr_width)
    return (smooth[:, cw:] - smooth[:, :-cw]) / cw


def pickoff_max(current, pre, search_window):
    """
    Maximum of the current over ``[pre, pre + search_window]``, both included.

    Parameters
    ----------
    current : numpy.ndarray
        Current windows, ``(n, samples)``.
    pre : int
        First sample searched.
    search_window : int
        Number of samples searched after ``pre``.

    Returns
    -------
    numpy.ndarray
        Maximum of every window.
    """
    hi = min(pre + int(search_window) + 1, current.shape[1])
    return current[:, pre:hi].max(axis=1)


def window_geometry(grid):
    """
    Window start offset and length that cover every grid point.

    Parameters
    ----------
    grid : dict
        ``gauss_width``, ``current_width`` and ``search_window`` values scanned.

    Returns
    -------
    pre : int
        Samples of the window before the pulse start.
    length : int
        Window length in samples.
    """
    lw_max = int(HC_TRUNCATE * float(np.float32(max(grid["gauss_width"]))) + 0.5)
    w_max = int(max(grid["current_width"]))
    sw_max = int(max(grid["search_window"]))
    pre = lw_max + w_max + 2
    return pre, pre + sw_max + w_max + lw_max + 2


def unit_pickoffs(models, sigma, curr_width, search_window):
    """
    Pick-off of every unit-amplitude template at phase 0, the processor's scale.

    Parameters
    ----------
    models : numpy.ndarray
        Output of :func:`~.dplms.template_models`.
    sigma : float
        Gaussian sigma in samples.
    curr_width : int
        Difference width in samples.
    search_window : int
        Search window in samples.

    Returns
    -------
    numpy.ndarray
        Scale per template; nan where it is not positive.
    """
    _, lw = gaussian_weights(sigma)
    pad = lw + int(curr_width) + 2
    rows = np.zeros((models.shape[0], pad + models.shape[2]))
    rows[:, pad:] = models[:, 0]
    cur = smoothed_current(rows, sigma, curr_width)
    unit = pickoff_max(cur, pad, search_window)
    unit[unit <= 0] = np.nan
    return unit


def hc_amplitudes(current, cand, pre, search_window, unit):
    """
    Pick-off amplitude of every candidate, in template units.

    Parameters
    ----------
    current : numpy.ndarray
        Output of :func:`smoothed_current` for the candidate windows.
    cand : dict
        Output of :func:`~.dplms.isolated_candidates`.
    pre : int
        Samples of the window before the pulse start.
    search_window : int
        Search window in samples.
    unit : numpy.ndarray
        Output of :func:`unit_pickoffs`.

    Returns
    -------
    numpy.ndarray
        Amplitudes; nan where the processor would use the template amplitude
        instead.
    """
    amp = pickoff_max(current, pre, search_window)
    amp = np.where(amp > 0, amp, np.nan)
    return amp / unit[cand["template"]]


def hc_candidates(
    pulses,
    wf_len,
    n_templates,
    length,
    pre,
    upsample,
    settings,
    energy_window,
    isolation,
):
    """
    Isolated pulses of the refit inside ``energy_window``.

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
    energy_window : sequence of float
        ``(low, high)`` amplitude window, in template units.
    isolation : int
        Smallest distance to the next pulse of the event, in samples.

    Returns
    -------
    dict
        As :func:`~.dplms.isolated_candidates`.
    """
    s = dict(settings, single_pe_window=list(energy_window), dplms_isolation=isolation)
    return isolated_candidates(pulses, wf_len, n_templates, length, pre, upsample, s)


def separation_fom(amps_1pe, templates, amps_noise, n_templates, min_count, quantile):
    """
    Distance of the 1 pe population from the noise population (larger is better).

    Per template, ``(q16 of the 1 pe amplitudes - noise quantile) / median``,
    weighted by counts over the templates.

    Parameters
    ----------
    amps_1pe : numpy.ndarray
        Amplitudes of the 1 pe candidates.
    templates : numpy.ndarray
        Template of every candidate, from 0.
    amps_noise : numpy.ndarray
        Amplitudes of the pulses fitted on noise-only waveforms.
    n_templates : int
        Number of templates.
    min_count : int
        Templates with fewer candidates are left out.
    quantile : float
        Quantile of the noise amplitudes.

    Returns
    -------
    fom : float
        Count-weighted separation; nan without noise amplitudes.
    per : list of float
        Separation per template.
    """
    noise = amps_noise[np.isfinite(amps_noise)]
    if len(noise) == 0:
        return np.nan, []
    q_noise = float(np.percentile(noise, 100 * quantile))
    total, weight, per = 0.0, 0, []
    for j in range(n_templates):
        a = amps_1pe[(templates == j) & np.isfinite(amps_1pe)]
        if len(a) < min_count:
            per.append(np.nan)
            continue
        q16, q50 = np.percentile(a, [16, 50])
        sep = (q16 - q_noise) / q50 if q50 > 0 else np.nan
        per.append(float(sep))
        if np.isfinite(sep):
            total += len(a) * sep
            weight += len(a)
    return (total / weight if weight else np.nan), per


def optimise_hc(
    models,
    wf_blsub,
    pulses,
    noise_wf_blsub,
    noise_pulses,
    upsample,
    settings,
    log,
    big_wf_blsub=None,
    big_pulses=None,
):
    """
    Scan the hypercurrent parameters on a grid and keep the best point.

    The figure of merit (``hc_fom``) is the 1 pe width (``width``) or the
    separation from the noise fits (``separation``). Without a usable noise
    sample, ``separation`` falls back to the width.

    The linearity of a grid point is the median ratio of hypercurrent to fit
    amplitude of the big pulses, divided by that of the 1 pe candidates, since
    the hit tier scales the hypercurrent amplitude to its own 1 pe peak. Points
    off 1 by more than ``hc_linearity_tolerance`` are skipped. If none is left,
    the most linear point is taken.

    Parameters
    ----------
    models : numpy.ndarray
        Output of :func:`~.dplms.template_models`.
    wf_blsub : array_like
        Baseline-subtracted candidate traces.
    pulses : dict
        Fitted pulses of the candidates.
    noise_wf_blsub : array_like
        Baseline-subtracted noise-only traces.
    noise_pulses : dict
        Fitted pulses of the noise-only traces.
    upsample : int
        Upsampling factor of the templates.
    settings : dict
        Template settings; ``hc_grid`` holds the values scanned.
    log : logging.Logger
        Logger.
    big_wf_blsub : array_like, optional
        Big-pulse traces for the linearity check; the candidates if not given.
    big_pulses : dict, optional
        Fitted pulses of the big-pulse traces.

    Returns
    -------
    dict
        ``hc``: ``gauss_width``, ``current_width`` and ``search_window`` of the
        best point, or None; ``results``: the scan and the choice.

    Raises
    ------
    HcOptError
        For an unknown ``hc_fom``.
    """
    if big_wf_blsub is None or big_pulses is None:
        big_wf_blsub, big_pulses = wf_blsub, pulses
    grid = settings["hc_grid"]
    fom_name = settings["hc_fom"]
    if fom_name not in ("width", "separation"):
        msg = f"unknown hc_fom {fom_name!r}"
        raise HcOptError(msg)
    pre, length = window_geometry(grid)
    n_t = models.shape[0]
    wf_len = np.asarray(wf_blsub).shape[1]
    cand = hc_candidates(
        pulses,
        wf_len,
        n_t,
        length,
        pre,
        upsample,
        settings,
        settings["single_pe_window"],
        settings["hc_isolation"],
    )
    n_iso = len(cand["energy"])
    min_count = int(settings["hc_min_template_count"])
    results = {
        "valid": False,
        "fom_name": fom_name,
        "pre_samples": pre,
        "window_length": length,
        "n_isolated": int(n_iso),
        "n_isolated_per_template": [
            int(np.sum(cand["template"] == j)) for j in range(n_t)
        ],
    }
    if n_iso < settings["hc_min_candidates"]:
        results["reason"] = f"only {n_iso} isolated 1 pe candidates"
        return {"hc": None, "results": results}
    windows = pickoff_windows(wf_blsub, cand, length, pre)
    noise = hc_candidates(
        noise_pulses,
        np.asarray(noise_wf_blsub).shape[1],
        n_t,
        length,
        pre,
        upsample,
        settings,
        settings["hc_noise_energy_window"],
        settings["hc_noise_isolation"],
    )
    n_noise = len(noise["energy"])
    results["n_noise_fits"] = int(n_noise)
    use_noise = n_noise >= settings["hc_min_noise_fits"]
    noise_windows = (
        pickoff_windows(noise_wf_blsub, noise, length, pre) if use_noise else None
    )
    big = hc_candidates(
        big_pulses,
        np.asarray(big_wf_blsub).shape[1],
        n_t,
        length,
        pre,
        upsample,
        settings,
        settings["hc_linearity_window"],
        settings["hc_linearity_isolation"],
    )
    n_big = len(big["energy"])
    results["n_linearity"] = int(n_big)
    use_big = n_big >= settings["hc_min_linearity_candidates"]
    big_windows = pickoff_windows(big_wf_blsub, big, length, pre) if use_big else None
    tol = float(settings["hc_linearity_tolerance"])
    fit_width, fit_per = amplitude_fom(cand["energy"], cand["template"], n_t, min_count)
    results["fit_width_1pe"] = [p["width"] for p in fit_per]
    results["fit_fom_width"] = float(fit_width)
    if use_noise:
        fit_sep, _ = separation_fom(
            cand["energy"],
            cand["template"],
            noise["energy"],
            n_t,
            min_count,
            settings["hc_noise_quantile"],
        )
        results["fit_separation"] = float(fit_sep)

    scan, best = [], None
    for sigma in grid["gauss_width"]:
        for cw in grid["current_width"]:
            cur = smoothed_current(windows, sigma, cw)
            cur_noise = (
                smoothed_current(noise_windows, sigma, cw) if use_noise else None
            )
            cur_big = smoothed_current(big_windows, sigma, cw) if use_big else None
            for sw in grid["search_window"]:
                unit = unit_pickoffs(models, sigma, cw, sw)
                amps = hc_amplitudes(cur, cand, pre, sw, unit)
                width, per = amplitude_fom(amps, cand["template"], n_t, min_count)
                sep, per_sep = (np.nan, [])
                if use_noise:
                    sep, per_sep = separation_fom(
                        amps,
                        cand["template"],
                        hc_amplitudes(cur_noise, noise, pre, sw, unit),
                        n_t,
                        min_count,
                        settings["hc_noise_quantile"],
                    )
                lin, lin_raw = np.nan, np.nan
                if use_big:
                    ratio = hc_amplitudes(cur_big, big, pre, sw, unit) / big["energy"]
                    one_pe = amps / cand["energy"]
                    if np.isfinite(ratio).any() and np.isfinite(one_pe).any():
                        lin_raw = float(np.nanmedian(ratio))
                        lin = lin_raw / float(np.nanmedian(one_pe))
                point = {
                    "gauss_width": float(sigma),
                    "current_width": int(cw),
                    "search_window": int(sw),
                    "width": float(width),
                    "separation": float(sep),
                    "linearity": float(lin),
                    "linearity_raw": float(lin_raw),
                    "n_fallback": int(np.sum(~np.isfinite(amps))),
                }
                scan.append(point)
                score = -width if fom_name == "width" else sep
                if use_big and not (np.isfinite(lin) and abs(lin - 1.0) <= tol):
                    continue
                if np.isfinite(score) and (best is None or score > best["score"]):
                    best = {
                        "score": float(score),
                        "point": point,
                        "per": per,
                        "per_sep": per_sep,
                    }
    results["grid"] = scan
    results["linearity_constrained"] = "strict" if use_big else "none"
    if best is None and use_big:
        results["linearity_constrained"] = "relaxed"
        finite = [q for q in scan if np.isfinite(q["linearity"])]
        if finite:
            point = min(finite, key=lambda q: abs(q["linearity"] - 1.0))
            best = {
                "score": -point["width"],
                "point": point,
                "per": None,
                "per_sep": [],
            }
            log.warning(
                "no hypercurrent grid point within the linearity tolerance; "
                "using the most linear one %s",
                point,
            )
    fom_used = fom_name
    if best is None and fom_name == "separation":
        fom_used = "width"
        finite = [q for q in scan if np.isfinite(q["width"])]
        if finite:
            point = min(finite, key=lambda q: q["width"])
            best = {
                "score": -point["width"],
                "point": point,
                "per": None,
                "per_sep": [],
            }
    if best is None:
        results["reason"] = "no grid point gave a finite figure of merit"
        return {"hc": None, "results": results}
    p = best["point"]
    results.update(
        valid=True,
        fom_used=fom_used,
        fom=float(p["width"] if fom_used == "width" else p["separation"]),
        gauss_width=p["gauss_width"],
        current_width=p["current_width"],
        search_window=p["search_window"],
        width_1pe=[q["width"] for q in best["per"]] if best["per"] else [],
        median_1pe=[q["median"] for q in best["per"]] if best["per"] else [],
        separation_1pe=[float(x) for x in best["per_sep"]],
        separation=p["separation"],
        linearity=p["linearity"],
    )
    legacy = [
        q
        for q in scan
        if (q["gauss_width"], q["current_width"], q["search_window"]) == (2.0, 2, 6)
    ]
    if legacy:
        results["legacy"] = {
            "linearity": legacy[0]["linearity"],
            "width": legacy[0]["width"],
            "separation": legacy[0]["separation"],
        }
    msg = (
        f"hypercurrent: sigma {p['gauss_width']}, width {p['current_width']}, window "
        f"{p['search_window']}; 1 pe width {p['width']:.3f} (fit {fit_width:.3f}), separation {p['separation']:.3f}"
    )
    log.debug(msg)
    return {
        "hc": {
            "gauss_width": float(p["gauss_width"]),
            "current_width": int(p["current_width"]),
            "search_window": int(p["search_window"]),
        },
        "results": results,
    }
