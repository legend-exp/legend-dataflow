"""
Photoelectron calibration of the template-fit SiPM amplitudes.

The amplitude from the template fit is in units of the template
normalisation, which differs between the SiPMs sharing a DAQ channel. One
linear calibration per template comes from the positions of the 1 pe and
2 pe peaks of isolated pulses, so that
``energy_in_pe = energy * a<t> + b<t>`` for pulses assigned to template
``t``.

Each amplitude field in ``energy_fields`` gets the hit operations
``energy_in_pe_<suffix>`` and ``is_valid_hit_<suffix>``, with suffix ``fit``
for ``energy``, ``hc`` for ``energy_hc`` and ``dplms`` for ``energy_dplms``.
``energy_in_pe`` and ``is_valid_hit`` repeat those of the first field
(``energy_hc`` by default).

The DSP fit threshold is kept low, so that the noise edge stays visible.
Where that edge is visible in the isolated-pulse spectrum of a template, a
threshold per template is placed in the valley between the edge and the
1 pe peak (``threshold_mode: valley``, the default) or on the edge with the
rule of the DSP step (``threshold_mode: edge``). Both use
:func:`~legenddataflow.scripts.par.spms.thresholds.threshold_from_spectrum`.
The hit operation ``is_valid_hit`` flags the pulses above it, in pe.

Test-pulser events are left out when TCM and pulser files are given: some
SiPMs pick up the pulser as a short pulse of fixed amplitude (different for
each SiPM), which would bias the threshold.
"""

from __future__ import annotations

import argparse
import copy
import pickle as pkl
from pathlib import Path

import awkward as ak
import matplotlib as mpl

mpl.use("Agg")
import lh5
import numpy as np
from dbetto import Props
from legenddataflowscripts.utils import build_log, convert_dict_np_to_float
from lgdo.types import Table, VectorOfVectors
from matplotlib import pyplot as plt
from pygama.math.histogram import get_i_local_maxima

from ..pulser import pulser_rows, read_filelist
from ..thresholds import threshold_from_spectrum

PEAK_TOP_ITERATIONS = 3
PEAK_TOP_MIN_BINS = 5

DEFAULT_SETTINGS = {
    "separation_threshold": 200,
    "n_sigma": 25,
    "tol": 0.2,
    "hist_range": [0, 10],
    "nbins": 500,
    "rough_range": [0.7, 1.3],
    "rough_nbins": 20,
    "n_to_fit": 20,
    "max_pe_peaks": 9,
    "max_peak_sigma": 0.6,
    "min_events": 500,
    "template_peak_tolerance": 1.0,
    "max_template_resolution": 0.25,
    "threshold_mode": "valley",
    "threshold_valley_smooth_bins": 3,
    "threshold_bin_width": 0.02,
    "threshold_rise_factor": 5.0,
    "threshold_plateau_range": [0.4, 0.8],
    "threshold_safety_factor": 0.9,
    "threshold_max_sigma": 3,
    "energy_fields": ["energy_hc", "energy_dplms", "energy"],
    "pulser_table": "ch1027201/raw",
    "pulser_field": "daqenergy",
    "pulser_min": 30000,
}


def field_suffix(field: str) -> str:
    """
    Operation suffix of an amplitude field.

    Parameters
    ----------
    field : str
        Amplitude field of the DSP tier.

    Returns
    -------
    str
        ``fit`` for ``energy``, else the field name without ``energy_``
        (``energy_hc`` gives ``hc``).
    """
    return "fit" if field == "energy" else field.removeprefix("energy_")


class CalibrationError(RuntimeError):
    """
    Raised when the pe peaks of a template cannot be calibrated.
    """


def create_isolation_mask(t0, threshold: float) -> ak.Array:
    """
    Mask of the pulses whose neighbours on both sides are more than ``threshold`` away.

    Parameters
    ----------
    t0 : array_like
        Jagged array of pulse start times per event, in samples.
    threshold : float
        Smallest distance to the neighbouring pulses, in samples.

    Returns
    -------
    awkward.Array
        Jagged bool mask, same layout as ``t0``.
    """
    t0 = ak.Array(t0)
    diffs = t0[:, 1:] - t0[:, :-1]
    edge = ak.full_like(t0[:, :1], np.inf)
    left_gap = ak.concatenate([edge, diffs], axis=1)
    right_gap = ak.concatenate([diffs, edge], axis=1)
    return (left_gap > threshold) & (right_gap > threshold)


def peak_top(counts, bins, guess, search, n_bins):
    """
    Mode, width and height of the peak near ``guess``, from its top.

    A Gaussian fit to the peak top, solved as a linear least-squares fit of a
    parabola to the log counts. The fit uses ``n_bins`` bins around the maximum
    and is re-centred on the fitted mode ``PEAK_TOP_ITERATIONS`` times.

    Parameters
    ----------
    counts : numpy.ndarray
        Histogram counts.
    bins : numpy.ndarray
        Bin edges.
    guess : float
        Approximate peak position.
    search : float
        Half-width of the range around ``guess`` searched for the maximum.
    n_bins : int
        Number of bins in the fit window.

    Returns
    -------
    tuple of float or None
        ``(mu, sigma, height)``, or None if the top is not peak-shaped.
    """
    x = 0.5 * (bins[1:] + bins[:-1])
    smooth = np.convolve(counts, np.ones(3) / 3, mode="same")
    near = np.where(np.abs(x - guess) <= search)[0]
    if len(near) == 0 or smooth[near].max() <= 0:
        return None
    centre = float(x[near[np.argmax(smooth[near])]])
    half = n_bins // 2
    mu = sigma = height = None
    for _ in range(PEAK_TOP_ITERATIONS):
        i = int(np.clip(np.searchsorted(x, centre), half, len(x) - half))
        sel = np.arange(i - half, i + half)
        sel = sel[counts[sel] > 0]
        if len(sel) < PEAK_TOP_MIN_BINS:
            return None
        c2, c1, c0 = np.polyfit(x[sel], np.log(counts[sel]), 2, w=np.sqrt(counts[sel]))
        if c2 >= 0:
            return None
        mu, sigma = -c1 / (2 * c2), np.sqrt(-1 / (2 * c2))
        height = float(np.exp(c0 - c1 * c1 / (4 * c2)))
        if abs(mu - guess) > search:
            return None
        centre = mu
    return float(mu), float(sigma), height


def simple_calibration(energies, log, settings) -> dict:
    """
    Linear pe calibration from the 1 pe and 2 pe peaks of ``energies``.

    The 1 pe peak is found in ``rough_range`` (template units) to set a rough
    scale, and the spectrum is histogrammed in rough pe units. Local maxima
    within ``tol`` of integer pe values are fitted with Gaussian tops
    (:func:`peak_top`) over ``n_to_fit`` bins. A fitted top is kept if it lies
    within ``tol`` of its local maximum and its sigma is below
    ``max_peak_sigma`` (rough pe units). The distance to the local maximum is
    used, not to the integer, because the 2 pe peak sits off 2.0 if the
    response has an offset. The calibration comes from the 1 pe to 2 pe
    spacing, or from the 1 pe position alone if the 2 pe peak is missing.

    Parameters
    ----------
    energies : array_like
        Amplitudes of the isolated pulses of one template, in template units.
    log : logging.Logger
        Logger.
    settings : dict
        Calibration settings.

    Returns
    -------
    dict
        ``valid`` (true); ``slope`` and ``offset``
        (``energy_in_pe = energy * slope + offset``); ``method`` (``1pe-2pe``
        or ``1pe``); ``n_events``, the number of pulses; ``peaks``, ``mu`` and
        ``sigma`` of each fitted peak, in template units; ``rejected_peaks``,
        ``mu``, ``sigma`` and ``height`` of each rejected peak, in rough pe
        units, or ``"fit failed"``; ``resolution_1pe``, sigma/mu of the 1 pe
        peak; and the histogram for the plots.

    Raises
    ------
    CalibrationError
        With fewer than ``min_events`` pulses, if no valid 1 pe peak is found,
        or if the 2 pe peak lies below the 1 pe peak.
    """
    energies = np.asarray(energies)
    energies = energies[np.isfinite(energies)]
    if len(energies) < settings["min_events"]:
        msg = f"only {len(energies)} isolated pulses"
        raise CalibrationError(msg)

    counts, bins = np.histogram(
        energies, bins=settings["rough_nbins"], range=settings["rough_range"]
    )
    if counts.max() == 0:
        msg = f"no pulses in the rough 1 pe range {settings['rough_range']}"
        raise CalibrationError(msg)
    rough_scale = bins[np.argmax(counts)]
    roughcal = energies / rough_scale

    n, be = np.histogram(roughcal, range=settings["hist_range"], bins=settings["nbins"])
    imaxes = get_i_local_maxima(n, settings["n_sigma"])
    if len(imaxes) == 0:
        msg = "no significant peaks found"
        raise CalibrationError(msg)

    peaks_pe = np.arange(1, settings["max_pe_peaks"] + 1)
    best_matches = np.unique(imaxes[[np.argmin(abs(p - be[imaxes])) for p in peaks_pe]])
    close = np.array(
        [abs(peaks_pe - be[i]).min() < settings["tol"] for i in best_matches]
    )
    peak_idx = best_matches[close]
    if len(peak_idx) == 0:
        msg = "no peaks close to integer pe values"
        raise CalibrationError(msg)
    peak_pe = np.rint(be[peak_idx]).astype(int)
    msg = f"peak candidates (rough pe): {dict(zip(peak_pe, np.round(be[peak_idx], 3), strict=True))}"
    log.debug(msg)

    pt_pars = [
        peak_top(n, be, c, settings["tol"], settings["n_to_fit"]) for c in be[peak_idx]
    ]

    peaks = {}
    rejected = {}
    for pe, candidate, pars in zip(peak_pe, be[peak_idx], pt_pars, strict=True):
        if pars is None:
            rejected[int(pe)] = "fit failed"
            continue
        mu, sigma, height = (float(p) for p in pars[:3])
        valid = (
            np.isfinite(mu)
            and np.isfinite(sigma)
            and sigma > 0
            and height > 0
            and abs(mu - candidate) < settings["tol"]
            and sigma < settings["max_peak_sigma"]
        )
        if valid and int(pe) not in peaks:
            peaks[int(pe)] = {"mu": mu * rough_scale, "sigma": sigma * rough_scale}
        elif not valid:
            rejected[int(pe)] = {"mu": mu, "sigma": sigma, "height": height}
    if 1 not in peaks:
        msg = "1 pe peak-top fit failed"
        raise CalibrationError(msg)

    if 2 in peaks:
        gain = peaks[2]["mu"] - peaks[1]["mu"]
        if gain <= 0:
            msg = "2 pe peak below 1 pe peak"
            raise CalibrationError(msg)
        slope = 1 / gain
        offset = 1 - peaks[1]["mu"] * slope
        method = "1pe-2pe"
    else:
        slope = 1 / peaks[1]["mu"]
        offset = 0.0
        method = "1pe"

    return {
        "valid": True,
        "slope": float(slope),
        "offset": float(offset),
        "method": method,
        "n_events": len(energies),
        "peaks": peaks,
        "rejected_peaks": rejected,
        "resolution_1pe": float(peaks[1]["sigma"] / peaks[1]["mu"]),
        "_plot": {"hist": n, "bins": be, "rough_scale": rough_scale},
    }


def find_hit_threshold(energies, dsp_threshold, peak1, settings, log) -> dict:
    """
    Threshold of one template on the noise edge of its isolated-pulse spectrum.

    In ``valley`` mode the threshold is ``threshold_safety_factor`` times the
    valley between the noise edge and the 1 pe peak. In ``edge`` mode it comes
    from the edge rule of the DSP step
    (:func:`~legenddataflow.scripts.par.spms.thresholds.threshold_from_spectrum`).
    Both are kept between the DSP threshold and
    ``mu - threshold_max_sigma * sigma``. If no valley is found, the edge rule
    is used. If the noise edge is not visible (its first bins do not exceed the
    rise level), the DSP threshold is kept.

    Parameters
    ----------
    energies : array_like
        Amplitudes of the isolated pulses of one template, in template units.
        The histogram starts at ``dsp_threshold``.
    dsp_threshold : float
        DSP fit threshold, in template units.
    peak1 : dict
        Fitted 1 pe peak, ``mu`` and ``sigma``.
    settings : dict
        Calibration settings.
    log : logging.Logger
        Logger.

    Returns
    -------
    dict
        ``threshold`` (template units), ``threshold_mode``, ``rethresholded``
        (false if the DSP threshold is kept), the valley, edge and plateau of the
        spectrum, and the ``threshold_limits``.

    Raises
    ------
    ValueError
        For an unknown ``threshold_mode``.
    """
    mu, sigma = peak1["mu"], peak1["sigma"]
    width = settings["threshold_bin_width"]
    lo_p, hi_p = (f * mu for f in settings["threshold_plateau_range"])
    lo_p = max(lo_p, dsp_threshold + 3 * width)
    hi = max(mu - settings["threshold_max_sigma"] * sigma, dsp_threshold)
    res = threshold_from_spectrum(
        energies,
        start=dsp_threshold,
        stop=1.5 * mu,
        bin_width=width,
        plateau_range=(lo_p, hi_p),
        rise_factor=settings["threshold_rise_factor"],
        safety_factor=settings["threshold_safety_factor"],
        limits=(dsp_threshold, hi),
        default=dsp_threshold,
        peak_min=0.6 * mu,
        valley_smooth_bins=settings["threshold_valley_smooth_bins"],
        log=log,
    )
    mode = settings["threshold_mode"]
    if mode not in ("valley", "edge"):
        msg = f"unknown threshold_mode {mode!r}"
        raise ValueError(msg)
    threshold = float(res["threshold"])
    if mode == "valley":
        if np.isfinite(res["valley"]):
            threshold = round(settings["threshold_safety_factor"] * res["valley"], 2)
            threshold = float(min(max(threshold, dsp_threshold), hi))
        else:
            log.warning("no valley found, using the edge rule")
            mode = "edge"
    rethresholded = bool(res["edge_visible"]) and threshold > dsp_threshold
    if not rethresholded:
        threshold = float(dsp_threshold)
    return {
        "threshold": threshold,
        "threshold_mode": mode,
        "rethresholded": rethresholded,
        "noise_edge_visible": bool(res["edge_visible"]),
        "threshold_valley": float(res["valley"]),
        "threshold_edge": float(res["edge"]),
        "threshold_plateau": float(res["plateau"]),
        "threshold_limits": [float(dsp_threshold), float(hi)],
        "_plot_threshold": res["hist"],
    }


def calibrate_spm_channel(
    energy,
    template_no,
    t0,
    log,
    settings,
    plot_data=None,
    field="energy",
    dsp_threshold=None,
):
    """
    Calibrate every template of a channel and set its hit threshold.

    Templates whose calibration fails get the mean slope of the calibrated
    templates, with zero offset, and are flagged ``valid: false``. They take the
    mean hit threshold (in pe) of the calibrated templates, at least the DSP
    threshold: the DSP threshold alone would let their noise through. A template
    also counts as failed if its 1 pe peak is wider than
    ``max_template_resolution`` (sigma/mu) or is off the 1 pe peak of all
    templates pooled by more than ``template_peak_tolerance`` (relative). It has
    then found a sub-population rather than a pe peak.

    Parameters
    ----------
    energy : lgdo.types.VectorOfVectors
        Amplitude of every fitted pulse, in template units.
    template_no : lgdo.types.VectorOfVectors
        Template number of every pulse, from 1.
    t0 : lgdo.types.VectorOfVectors
        Start time of every pulse, in samples.
    log : logging.Logger
        Logger.
    settings : dict
        Calibration settings.
    plot_data : dict, optional
        Filled with the histograms and calibrated energies for
        :func:`make_plots`.
    field : str, optional
        Amplitude field calibrated; it names the hit operations, see
        :func:`field_suffix`.
    dsp_threshold : float, optional
        DSP fit threshold in template units. Default: the lowest fitted
        amplitude. Only the template-fit ``energy`` has this hard lower edge, so
        the other amplitude fields take its value.

    Returns
    -------
    hit_dict : dict
        Hit operations ``energy_in_pe_<suffix>`` and ``is_valid_hit_<suffix>``.
    results : dict
        One entry per template, plus ``pooled_peak``, ``dsp_threshold`` and
        ``energy_min``.

    Raises
    ------
    CalibrationError
        If there are no fitted pulses or no template can be calibrated.
    """
    mask = create_isolation_mask(t0.view_as("ak"), settings["separation_threshold"])
    log.debug("calculated isolation mask")

    energy_ak = energy.view_as("ak")
    template_ak = template_no.view_as("ak")
    flat_energy = np.asarray(ak.flatten(energy_ak), dtype=float)
    flat_energy = flat_energy[np.isfinite(flat_energy)]
    if len(flat_energy) == 0:
        msg = "no fitted pulses"
        raise CalibrationError(msg)
    energy_min = float(flat_energy.min())
    if dsp_threshold is None:
        dsp_threshold = round(energy_min, 2)
    msg = f"lowest fitted energy {energy_min:.4f}, DSP threshold {dsp_threshold}"
    log.debug(msg)

    results = {}
    for template in np.unique(np.asarray(ak.flatten(template_ak))):
        t = int(template)
        msg = f"calibrating template {t}"
        log.debug(msg)
        selected = np.array(ak.flatten(energy_ak[(template_ak == t) & mask]))
        try:
            out = simple_calibration(selected, log, settings)
            msg = f"template {t}: slope {out['slope']:.4g}, offset {out['offset']:.4g}"
            log.debug(msg)
            out.update(
                find_hit_threshold(
                    selected, dsp_threshold, out["peaks"][1], settings, log
                )
            )
            msg = (
                f"template {t}: threshold {out['threshold']} "
                f"({'re-thresholded' if out['rethresholded'] else 'DSP threshold kept'})"
            )
            log.debug(msg)
        except CalibrationError as e:
            msg = f"calibration of template {t} failed: {e}"
            log.warning(msg)
            out = {"valid": False, "reason": str(e), "n_events": len(selected)}
        if plot_data is not None and "_plot" in out:
            plot_data[f"template_{t}"] = out["_plot"]
            plot_data[f"template_{t}"]["threshold_hist"] = out.get("_plot_threshold")
        out.pop("_plot", None)
        out.pop("_plot_threshold", None)
        results[f"template_{t}"] = out

    templates = {int(k.split("_")[1]): v for k, v in results.items()}
    valid = {t: v for t, v in templates.items() if v["valid"]}
    if len(valid) == 0:
        msg = "no template could be calibrated"
        raise CalibrationError(msg)

    pooled = None
    try:
        pooled = simple_calibration(
            np.array(ak.flatten(energy_ak[mask])), log, settings
        )
        pooled.pop("_plot", None)
    except CalibrationError as e:
        msg = f"pooled calibration failed: {e}"
        log.warning(msg)
    if pooled is not None:
        mu_pooled = pooled["peaks"][1]["mu"]
        for t, out in valid.items():
            mu = out["peaks"][1]["mu"]
            off = abs(mu / mu_pooled - 1)
            if off > settings["template_peak_tolerance"] or (
                out["resolution_1pe"] > settings["max_template_resolution"]
            ):
                msg = (
                    f"template {t}: 1 pe peak {mu:.3f} vs pooled {mu_pooled:.3f} "
                    f"(sigma/mu {out['resolution_1pe']:.2f}): not a pe peak, "
                    "calibration counted as failed"
                )
                log.warning(msg)
                out["own_slope"], out["own_offset"] = out["slope"], out["offset"]
                out["valid"] = False
                out["reason"] = "1 pe peak too wide or off the pooled peak"
                out["pooled_peak"] = float(mu_pooled)
    results["pooled_peak"] = float(pooled["peaks"][1]["mu"]) if pooled else None
    valid = {t: v for t, v in templates.items() if v["valid"]}
    if len(valid) == 0:
        msg = "no template could be calibrated"
        raise CalibrationError(msg)
    fallback_slope = float(np.mean([v["slope"] for v in valid.values()]))
    fallback_thr_pe = float(
        np.mean([v["threshold"] * v["slope"] + v["offset"] for v in valid.values()])
    )

    npe_terms, valid_terms = [], []
    npe_pars, thr_pars = {}, {}
    for t, out in templates.items():
        if out["valid"]:
            slope, offset = out["slope"], out["offset"]
        else:
            slope, offset = fallback_slope, 0.0
            out["slope"], out["offset"], out["method"] = slope, offset, "fallback_mean"
            out["threshold"] = max(float(dsp_threshold), fallback_thr_pe / slope)
            out["threshold_mode"] = settings["threshold_mode"]
            out["rethresholded"] = False
            out["threshold_reason"] = (
                "calibration fallback: mean of the calibrated templates"
            )
        out["threshold_pe"] = float(out["threshold"] * slope + offset)
        out["dsp_threshold_pe"] = float(dsp_threshold * slope + offset)
        npe_terms.append(f"ak.where(template_no=={t}, {field}*a{t}+b{t}, 0)")
        npe_pars[f"a{t}"] = slope
        npe_pars[f"b{t}"] = offset
        valid_terms.append(f"ak.where(template_no=={t}, c{t}, 0)")
        thr_pars[f"c{t}"] = out["threshold_pe"]

    results["dsp_threshold"] = float(dsp_threshold)
    results["energy_min"] = energy_min
    suffix = "_" + field_suffix(field)
    hit_dict = {
        f"energy_in_pe{suffix}": {
            "expression": " + ".join(npe_terms),
            "parameters": npe_pars,
        },
        f"is_valid_hit{suffix}": {
            "expression": f"energy_in_pe{suffix} > (" + " + ".join(valid_terms) + ")",
            "parameters": thr_pars,
        },
    }
    if plot_data is not None:
        npe = ak.zeros_like(energy_ak)
        for t in templates:
            npe = npe + ak.where(
                template_ak == t, energy_ak * npe_pars[f"a{t}"] + npe_pars[f"b{t}"], 0
            )
        plot_data["energy_in_pe"] = np.asarray(ak.flatten(npe[mask]))
        plot_data["energy_in_pe_template"] = np.asarray(ak.flatten(template_ak[mask]))
    return hit_dict, results


def make_plots(plot_data, results, settings):
    """
    Pe spectra per template with peak fits and thresholds, and the calibrated spectra.

    Parameters
    ----------
    plot_data : dict
        Filled by :func:`calibrate_spm_channel`.
    results : dict
        Results of :func:`calibrate_spm_channel`.
    settings : dict
        Calibration settings.

    Returns
    -------
    dict
        ``{name: Figure}``.
    """
    figures = {}
    names = [n for n in results if n.startswith("template_")]
    for name in names:
        r = results[name]
        pd = plot_data.get(name)
        if pd is None:
            continue
        fig, ax = plt.subplots(figsize=(6, 4))
        n, be = pd["hist"], pd["bins"]
        ax.step(be[:-1], n, where="post", color="k")
        for pe, pk in r.get("peaks", {}).items():
            mu = pk["mu"] / pd["rough_scale"]
            ax.axvline(
                mu, color="C2", ls="--", label=f"{pe} pe fit ({r.get('method')})"
            )
        for pe, rej in r.get("rejected_peaks", {}).items():
            if isinstance(rej, dict):
                ax.axvline(rej["mu"], color="C3", ls=":", label=f"{pe} pe rejected")
        scale = pd["rough_scale"]
        dsp_thr = results.get("dsp_threshold")
        if dsp_thr is not None:
            ax.axvline(
                dsp_thr / scale, color="C0", ls="-.", label=f"DSP threshold {dsp_thr}"
            )
        if r.get("rethresholded"):
            ax.axvline(
                r["threshold"] / scale,
                color="C1",
                ls="--",
                label=f"hit threshold {r['threshold']} ({r['threshold_pe']:.2f} pe)",
            )
            if np.isfinite(r.get("threshold_valley", np.nan)):
                ax.axvline(
                    r["threshold_valley"] / scale, color="C1", ls=":", label="valley"
                )
        ax.set_xlabel("energy (rough pe units)")
        ax.set_ylabel("isolated pulses")
        ax.set_yscale("log")
        ax.set_xlim(*settings["hist_range"])
        status = "valid" if r.get("valid") else f"invalid: {r.get('reason', '')}"
        ax.set_title(f"{name}: {r.get('n_events', 0)} pulses, {status}")
        ax.legend(fontsize=7)
        fig.tight_layout()
        figures[name] = fig

        hist = pd.get("threshold_hist")
        if hist is not None and dsp_thr is not None:
            counts, edges = hist
            fig, ax = plt.subplots(figsize=(6, 4))
            ax.step(edges[:-1], counts, where="post", color="k")
            ax.axvline(dsp_thr, color="C0", ls="-.", label=f"DSP threshold {dsp_thr}")
            lims = r.get("threshold_limits")
            if lims is not None:
                ax.axvspan(
                    lims[0], lims[1], color="C2", alpha=0.1, label="allowed range"
                )
            if r.get("rethresholded"):
                ax.axvline(
                    r["threshold"],
                    color="C1",
                    ls="--",
                    label=f"hit threshold {r['threshold']} ({r.get('threshold_mode')})",
                )
            if np.isfinite(r.get("threshold_valley", np.nan)):
                ax.axvline(r["threshold_valley"], color="C1", ls=":", label="valley")
            level = r.get("threshold_plateau", 0.0) * settings["threshold_rise_factor"]
            ax.axhline(
                max(level, settings["threshold_rise_factor"]),
                color="C3",
                ls=":",
                label="rise level",
            )
            ax.set_xlabel("energy (template units)")
            ax.set_ylabel("isolated pulses")
            ax.set_yscale("log")
            status = (
                f"re-thresholded ({r.get('threshold_mode')})"
                if r.get("rethresholded")
                else "DSP threshold kept"
            )
            ax.set_title(f"{name}: noise edge, {status}")
            ax.legend(fontsize=7)
            fig.tight_layout()
            figures[f"{name}_threshold"] = fig

    if "energy_in_pe" in plot_data:
        fig, ax = plt.subplots(figsize=(7, 4))
        npe, tn = plot_data["energy_in_pe"], plot_data["energy_in_pe_template"]
        bins = np.linspace(0, 5, 251)
        for i, name in enumerate(names):
            t = int(name.split("_")[1])
            ax.hist(npe[tn == t], bins=bins, histtype="step", color=f"C{i}", label=name)
            thr = results[name].get("threshold_pe")
            if thr is not None:
                ax.axvline(
                    thr,
                    color=f"C{i}",
                    ls="--" if results[name].get("rethresholded") else ":",
                    label=f"{name} threshold {thr:.2f} pe",
                )
        ax.hist(
            npe, bins=bins, histtype="step", color="k", lw=1.5, label="all templates"
        )
        ax.set_xlabel("calibrated npe (isolated pulses)")
        ax.set_ylabel("pulses")
        ax.set_yscale("log")
        ax.set_title("calibrated spectra")
        ax.legend(fontsize=7)
        fig.tight_layout()
        figures["energy_in_pe"] = fig
    return figures


def par_spms_hit_calibration():
    """
    Calibrate the template-fit amplitudes of one SiPM channel in pe.

    Command-line entry point ``par-spms-hit-calibration``. It reads the DSP
    files of one phy run and, with ``--tcm-files`` and ``--pulser-files``,
    leaves out the pulser events. Every field in ``energy_fields`` is
    calibrated with :func:`calibrate_spm_channel`. The par file holds the hit
    operations, with ``energy_in_pe`` and ``is_valid_hit`` as aliases of those
    of the first field, and the results. If the first field cannot be
    calibrated, no hit operations are written.
    """
    argparser = argparse.ArgumentParser()
    argparser.add_argument("--dsp-files", help="files", nargs="*", type=str)
    argparser.add_argument(
        "--tcm-files", help="TCM files: pulser events are left out", nargs="*"
    )
    argparser.add_argument(
        "--pulser-files",
        help="files with the pulser table (raw tier by default), required with --tcm-files",
        nargs="*",
    )
    argparser.add_argument(
        "--cal-config",
        help="path to dataflow config files",
        required=True,
        nargs="*",
    )
    argparser.add_argument("--log", help="log file name")
    argparser.add_argument("--log-config", help="log config file")

    argparser.add_argument("--table-name", help="table name", type=str, required=True)
    argparser.add_argument("--channel", help="channel", type=str, required=True)

    argparser.add_argument("--par-output", help="output file")
    argparser.add_argument("--plot-path", help="plot output file", required=False)
    args = argparser.parse_args()
    if args.tcm_files and not args.pulser_files:
        argparser.error("--pulser-files is required with --tcm-files")

    files = read_filelist(args.dsp_files)

    log = build_log(args.log_config, args.log)

    settings = copy.deepcopy(DEFAULT_SETTINGS)
    settings.update(Props.read_from(args.cal_config))

    fields = list(settings["energy_fields"])
    primary = field_suffix(fields[0])
    dsp = lh5.read(
        args.table_name,
        files,
        field_mask=[*dict.fromkeys([*fields, "energy"]), "t0", "template_no"],
    )
    n_pulser = 0
    if args.tcm_files:
        puls = pulser_rows(
            args.table_name,
            files,
            read_filelist(args.tcm_files),
            read_filelist(args.pulser_files),
            settings,
        )
        n_pulser = int(puls.sum())
        dsp = Table(
            col_dict={k: VectorOfVectors(dsp[k].view_as("ak")[~puls]) for k in dsp}
        )
        msg = f"left out {n_pulser} pulser events of {len(puls)}"
        log.info(msg)

    plot_data = {} if args.plot_path else None
    figures = {}
    try:
        flat = np.asarray(ak.flatten(dsp.energy.view_as("ak")), dtype=float)
        flat = flat[np.isfinite(flat)]
        if len(flat) == 0:
            msg = "no fitted pulses"
            raise CalibrationError(msg)
        dsp_threshold = round(float(flat.min()), 2)
        hit_dict, results = (
            {},
            {
                "primary": primary,
                "dsp_threshold": dsp_threshold,
                "pulser_events_removed": n_pulser,
            },
        )
        for field in fields:
            suffix = field_suffix(field)
            try:
                ops, res = calibrate_spm_channel(
                    dsp[field],
                    dsp.template_no,
                    dsp.t0,
                    log,
                    settings,
                    plot_data=plot_data if suffix == primary else None,
                    field=field,
                    dsp_threshold=dsp_threshold,
                )
                hit_dict.update(ops)
                results[suffix] = res
            except CalibrationError as e:
                if suffix == primary:
                    raise
                msg = f"calibration of {field} failed: {e}"
                log.warning(msg)
                results[suffix] = {"valid": False, "reason": str(e)}
        hit_dict["energy_in_pe"] = {
            "expression": f"energy_in_pe_{primary}",
            "parameters": {},
        }
        hit_dict["is_valid_hit"] = {
            "expression": f"is_valid_hit_{primary}",
            "parameters": {},
        }
        out = {"pars": {"operations": hit_dict}, "results": results}
        if plot_data is not None:
            figures = make_plots(plot_data, results[primary], settings)
    except CalibrationError as e:
        msg = f"writing null pars for {args.channel}: {e}"
        log.warning(msg)
        out = {
            "pars": {"operations": {}},
            "results": {"valid": False, "reason": str(e)},
        }

    Path(args.par_output).parent.mkdir(parents=True, exist_ok=True)
    Props.write_to(args.par_output, convert_dict_np_to_float(out))

    if args.plot_path:
        Path(args.plot_path).parent.mkdir(parents=True, exist_ok=True)
        with Path(args.plot_path).open("wb") as f:
            pkl.dump({"calibration": figures}, f, protocol=pkl.HIGHEST_PROTOCOL)
        for fig in figures.values():
            plt.close(fig)
