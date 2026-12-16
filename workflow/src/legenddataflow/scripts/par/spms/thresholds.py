"""
Fit threshold on a SiPM amplitude spectrum, shared by the DSP and hit steps.

The DSP template step applies the rule to the amplitudes fitted on
noise-only waveforms, the hit calibration step to the isolated pulses of
every template. In both cases the spectrum has a steeply falling noise edge
at low energy and a plateau of dark pulses above it. The threshold is placed
where the edge has dropped to a multiple of the plateau level.
"""

from __future__ import annotations

import numpy as np

MIN_THRESHOLD_ENTRIES = 50


def threshold_from_spectrum(
    energies,
    *,
    start: float,
    stop: float,
    bin_width: float,
    plateau_range,
    rise_factor: float,
    safety_factor: float,
    limits,
    default: float,
    log,
    peak_min: float | None = None,
    valley_smooth_bins: int = 1,
    min_entries: int = MIN_THRESHOLD_ENTRIES,
) -> dict:
    """
    Place a threshold on the noise edge of ``energies``.

    The spectrum is histogrammed from ``start`` to ``stop`` in steps of
    ``bin_width``. The plateau is the median count inside ``plateau_range``. The
    edge position is the first bin, counted from the highest of the first three
    bins, where the counts drop to ``rise_factor`` times the plateau (at least
    ``rise_factor`` counts). The threshold is ``safety_factor`` times the edge
    position, rounded to two decimals and kept inside ``limits``.

    Parameters
    ----------
    energies : array_like
        Amplitudes; values that are not finite are ignored.
    start, stop : float
        Histogram range.
    bin_width : float
        Bin width.
    plateau_range : sequence of float
        ``(low, high)`` range of the plateau.
    rise_factor : float
        Edge level as a multiple of the plateau.
    safety_factor : float
        Threshold as a multiple of the edge.
    limits : sequence of float
        ``(low, high)`` range the threshold is kept in.
    default : float
        Threshold used when the edge never drops that far or there are too few
        values.
    log : logging.Logger
        Logger.
    peak_min : float, optional
        Lowest energy at which the 1 pe peak is searched for the valley;
        ``start`` if not given.
    valley_smooth_bins : int, optional
        Width in bins of the moving average applied before the valley search.
    min_entries : int, optional
        ``default`` is used with this many values or fewer.

    Returns
    -------
    dict
        ``threshold``; ``valley``, the energy (bin centre) of the minimum of
        the smoothed counts between the highest of the first three bins and the
        1 pe peak, nan if no 1 pe peak is found or there are too few values;
        ``edge``, the edge position; ``plateau``; ``level``, the edge level in
        counts; ``edge_visible``, true if the highest of the first three bins is
        above ``level``; ``clamped``, true if the threshold was moved into
        ``limits``; ``limits``; and ``hist``, the counts and bin edges.
    """
    lo, hi = float(limits[0]), float(limits[1])
    result = {
        "threshold": float(default),
        "valley": np.nan,
        "edge": np.nan,
        "plateau": 0.0,
        "level": np.nan,
        "edge_visible": False,
        "clamped": False,
        "limits": (lo, hi),
        "hist": None,
    }
    energies = np.asarray(energies, dtype=float)
    energies = energies[np.isfinite(energies)]
    if len(energies) <= min_entries:
        msg = f"only {len(energies)} fit results, using default threshold"
        log.warning(msg)
        return result

    counts, bins = np.histogram(
        energies, bins=np.arange(start, stop + bin_width, bin_width)
    )
    result["hist"] = (counts, bins)
    centers = 0.5 * (bins[1:] + bins[:-1])
    lo_p, hi_p = plateau_range
    plateau_bins = (centers >= lo_p) & (centers <= hi_p)
    plateau = float(np.median(counts[plateau_bins])) if plateau_bins.any() else 0.0
    level = rise_factor * max(plateau, 1.0)

    i_peak = int(np.argmax(counts[:3]))
    below = np.where(counts[i_peak:] <= level)[0]
    edge = float(bins[i_peak + below[0]]) if len(below) else np.nan

    search_min = start if peak_min is None else peak_min
    smooth = counts.astype(float)
    if valley_smooth_bins > 1:
        kernel = np.ones(valley_smooth_bins) / valley_smooth_bins
        smooth = np.convolve(counts, kernel, mode="same")
    i_1pe = i_peak + int(np.argmax(smooth[i_peak:] * (centers[i_peak:] > search_min)))
    valley = (
        float(centers[i_peak + int(np.argmin(smooth[i_peak : i_1pe + 1]))])
        if i_1pe > i_peak
        else np.nan
    )
    msg = (
        f"noise edge peak at {centers[i_peak]:.2f}, plateau {plateau:.1f} counts, "
        f"edge reaches {level:.1f} counts at {edge:.3f}, valley {valley:.3f}"
    )
    log.debug(msg)
    result.update(
        valley=float(valley),
        edge=edge,
        plateau=plateau,
        level=float(level),
        edge_visible=bool(counts[i_peak] > level),
    )

    threshold = round(float(safety_factor * edge), 2)
    if np.isnan(threshold):
        msg = "could not find a threshold valley, using default"
        log.warning(msg)
        threshold = float(default)
    elif not lo <= threshold <= hi:
        msg = f"threshold {threshold} outside [{lo:.3f}, {hi:.3f}], clamping"
        log.warning(msg)
        threshold = float(min(max(threshold, lo), hi))
        result["clamped"] = True
    msg = f"threshold is {threshold} (valley at {valley})"
    log.debug(msg)
    result["threshold"] = threshold
    return result
