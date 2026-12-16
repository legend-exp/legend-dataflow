"""
Diagnostic figures of the SiPM template step.

Every function returns a :class:`matplotlib.figure.Figure`. :func:`make_plots`
collects them in a dict that the par script pickles to ``--plot-path`` in the
dataflow layout, ``{"templates": {name: Figure}}``. ``TAIL_SAMPLES`` is the
number of raw samples of analytic tail drawn after each waveform template.
"""

from __future__ import annotations

import matplotlib as mpl

mpl.use("Agg")

import awkward as ak
import matplotlib.pyplot as plt
import numpy as np

from .upsampling import interleave_bins, rise_range

N_EXAMPLE_WFS = 20
TAIL_SAMPLES = 300


def plot_candidates(amplitude_1pe, proc, settings, pulse_threshold):
    """
    Candidate amplitudes with the 1 pe window, and the current amplitudes.

    Parameters
    ----------
    amplitude_1pe : float
        1 pe amplitude in ADC.
    proc : lgdo.types.Table
        DSP output of the candidates.
    settings : dict
        Template settings.
    pulse_threshold : float
        Pulse-counting threshold on ``energy_curr``.

    Returns
    -------
    matplotlib.figure.Figure
        Figure.
    """
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    ax = axes[0]
    amp = np.asarray(proc.wf_max.nda, dtype=float)
    amp = amp[np.isfinite(amp)]
    lo, hi = settings["amplitude_window"]
    if len(amp):
        ax.hist(
            amp,
            bins=100,
            range=(0, hi * amplitude_1pe * 1.3),
            histtype="step",
            color="k",
        )
    ax.axvline(
        amplitude_1pe,
        color="C3",
        ls="--",
        label=f"1 pe amplitude {amplitude_1pe:.1f} ADC",
    )
    ax.axvspan(
        lo * amplitude_1pe,
        hi * amplitude_1pe,
        color="C2",
        alpha=0.2,
        label="accepted window",
    )
    ax.set_xlabel("candidate amplitude wf_max (ADC)")
    ax.set_ylabel("candidates")
    ax.set_title("candidate amplitudes")
    ax.legend(fontsize=8)

    ax = axes[1]
    peak = np.asarray(
        ak.fill_none(ak.max(proc.energy_curr.view_as("ak"), axis=1), 0), dtype=float
    )
    peak = peak[np.isfinite(peak)]
    if len(peak):
        ax.hist(
            peak,
            bins=100,
            range=(0, np.percentile(peak, 99.5)),
            histtype="step",
            color="k",
        )
    ax.axvline(
        pulse_threshold,
        color="C3",
        ls="--",
        label=f"pulse threshold {pulse_threshold:.3g}",
    )
    ax.set_xlabel("max energy_curr of candidate")
    ax.set_ylabel("candidates")
    ax.set_title("pulse-counting threshold")
    ax.legend(fontsize=8)
    fig.tight_layout()
    return fig


def plot_k_scan(k_scan, settings):
    """
    Cluster sizes against the number of clusters, with the smallest size allowed.

    Parameters
    ----------
    k_scan : list of dict
        Scan of :func:`~.template.cluster_waveforms`.
    settings : dict
        Template settings.

    Returns
    -------
    matplotlib.figure.Figure
        Figure.
    """
    fig, ax = plt.subplots(figsize=(6, 4))
    for e in k_scan:
        total = sum(e["populations"]) + e["dropped"]
        frac = np.array(e["populations"]) / total
        ax.scatter([e["k"]] * len(frac), frac, color="C0", s=18)
        if e["dropped"]:
            ax.scatter(e["k"], e["dropped"] / total, color="C3", marker="x", s=30)
        if e["chosen"]:
            ax.axvline(e["k"], color="C1", ls="--", label=f"chosen: k = {e['k']}")
    ax.axhline(
        settings["min_cluster_fraction"],
        color="k",
        ls=":",
        label="smallest cluster allowed",
    )
    ax.set_xlabel("number of clusters k")
    ax.set_ylabel("cluster fraction of candidates (x: dropped)")
    ax.set_title(f"cluster scan (max_clusters {settings['max_clusters']})")
    ax.legend(fontsize=8)
    fig.tight_layout()
    return fig


def _tail(template, dpz, n_raw, uf):
    """
    Analytic double-exponential tail that continues ``template``.

    Parameters
    ----------
    template : numpy.ndarray
        Upsampled waveform template up to the hand-over.
    dpz : sequence of float
        ``(tau1, tau2, frac)`` in upsampled samples.
    n_raw : int
        Tail length in raw samples.
    uf : int
        Upsampling factor.

    Returns
    -------
    numpy.ndarray
        Tail, ``n_raw * uf`` upsampled samples.
    """
    tau1, tau2, frac = dpz
    ts = np.arange(1, n_raw * uf + 1)
    return template[-1] * (frac * np.exp(-ts / tau2) + (1 - frac) * np.exp(-ts / tau1))


def plot_templates(templates, arrays, results, settings):
    """
    Waveform templates with their analytic tails, and the current templates.

    Parameters
    ----------
    templates : dict
        Output of :func:`~.template.build_channel_templates`.
    arrays : dict
        Output of :func:`~.template.build_matrices`.
    results : dict
        ``results`` block of the par file.
    settings : dict
        Template settings.

    Returns
    -------
    matplotlib.figure.Figure
        Figure.
    """
    uf = settings["upsample_factor"]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2))
    n_total = sum(results["template_numbers"])
    for j, wf_template in enumerate(arrays["wf_templates"]):
        w = np.asarray(wf_template, dtype=float)
        w = w[~np.isnan(w)]
        tail = _tail(w, templates["dpzs"][j], TAIL_SAMPLES, uf)
        full = np.concatenate([w, tail])
        x = np.arange(len(full)) / uf
        tau1, tau2, frac = templates["dpzs"][j]
        label = (
            f"template {j + 1}: {100 * results['template_numbers'][j] / n_total:.0f} %, "
            f"gain {templates['gain_adjustments'][j]:.2f}, "
            f"tau {tau1 / uf:.0f}/{tau2 / uf:.0f} f {frac:.2f}"
        )
        axes[0].plot(x, full, label=label, lw=1.2)
        c = np.asarray(arrays["curr_templates"][j], dtype=float)
        axes[1].plot(np.arange(len(c)) / uf, c, lw=1.2, label=f"template {j + 1}")
    axes[0].set_xlabel("raw samples")
    axes[0].set_ylabel("ADC (normalised to the median 1 pe amplitude)")
    axes[0].set_title("waveform templates with analytic tails")
    axes[0].legend(fontsize=7)
    axes[1].set_xlabel("raw samples")
    axes[1].set_ylabel("ADC / sample")
    axes[1].set_title("current templates")
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    return fig


def phase_medians(wfs, info, uf):
    """
    Template per phase on the raw grid, for either template method.

    Parameters
    ----------
    wfs : numpy.ndarray
        Waveforms of one cluster, ``(n, samples)``.
    info : dict
        Phase info of :func:`~.upsampling.build_templates`.
    uf : int
        Upsampling factor.

    Returns
    -------
    numpy.ndarray
        ``(samples, uf)`` array.
    """
    if "template" in info:
        return np.asarray(info["template"]).reshape(-1, uf)
    kept = info["kept"]
    _, avgs = interleave_bins(
        wfs[kept] / info["amplitudes"][kept, None], info["bins"][kept], uf
    )
    return avgs


def plot_phase_bins(proc, grouping, templates, settings):
    """
    Per template: phase-bin medians on the rising edge, and bin populations.

    Parameters
    ----------
    proc : lgdo.types.Table
        DSP output of the candidates.
    grouping : list of numpy.ndarray
        Indices into ``proc``, one array per template.
    templates : dict
        Output of :func:`~.template.build_channel_templates`.
    settings : dict
        Template settings.

    Returns
    -------
    matplotlib.figure.Figure
        Figure.
    """
    uf = settings["upsample_factor"]
    n = len(grouping)
    fig, axes = plt.subplots(2, n, figsize=(4.5 * n, 7), squeeze=False)
    for j, group in enumerate(grouping):
        info = templates["phase_info"][j]
        wfs = np.asarray(
            proc[settings["template_param"]].values.nda[group], dtype=float
        )
        kept = info["kept"]
        avgs = phase_medians(wfs, info, uf)
        lo, hi = rise_range(wfs)
        x = np.arange(max(lo - 3, 0), min(hi + 12, wfs.shape[1]))
        ax = axes[0, j]
        for b in range(uf):
            ax.plot(x, avgs[x, b], "o-", ms=3, lw=1, label=f"phase bin {b}")
        ax.set_title(f"template {j + 1}: phase-bin medians")
        ax.set_xlabel("raw sample in window")
        ax.legend(fontsize=7)
        ax = axes[1, j]
        counts = np.bincount(info["bins"][kept], minlength=uf)
        ax.bar(np.arange(uf), counts, color="C0")
        ax.set_xlabel("phase bin")
        ax.set_ylabel("waveforms")
        ax.set_title(f"bin populations (kept {kept.sum()} of {len(kept)})")
    fig.tight_layout()
    return fig


def plot_template_fits(proc, grouping, templates, settings):
    """
    Per template: chi2 of the members, and example members on the template.

    Parameters
    ----------
    proc : lgdo.types.Table
        DSP output of the candidates.
    grouping : list of numpy.ndarray
        Indices into ``proc``, one array per template.
    templates : dict
        Output of :func:`~.template.build_channel_templates`.
    settings : dict
        Template settings.

    Returns
    -------
    matplotlib.figure.Figure
        Figure.
    """
    uf = settings["upsample_factor"]
    n = len(grouping)
    fig, axes = plt.subplots(2, n, figsize=(4.5 * n, 7), squeeze=False)
    rng = np.random.default_rng(0)
    for j, group in enumerate(grouping):
        info = templates["phase_info"][j]
        chi2 = info["chi2"]
        ax = axes[0, j]
        hi = np.nanpercentile(chi2, 99)
        ax.hist(chi2, bins=60, range=(0, hi), histtype="step", color="k")
        ax.axvline(
            np.percentile(chi2, 100 * settings["core_fraction"]),
            color="C3",
            ls="--",
            label="core cut",
        )
        ax.set_xlabel("chi2 against template")
        ax.set_ylabel("waveforms")
        ax.set_title(f"template {j + 1}: member chi2")
        ax.legend(fontsize=8)

        ax = axes[1, j]
        wfs = np.asarray(
            proc[settings["template_param"]].values.nda[group], dtype=float
        )
        avgs = phase_medians(wfs, info, uf)
        lo, hi = rise_range(wfs)
        x = np.arange(max(lo - 5, 0), min(hi + 40, wfs.shape[1]))
        picks = rng.choice(
            np.where(info["kept"])[0],
            size=min(N_EXAMPLE_WFS, info["kept"].sum()),
            replace=False,
        )
        for i in picks:
            ax.plot(
                x, wfs[i, x] / info["amplitudes"][i], color="C0", alpha=0.25, lw=0.8
            )
        for b in range(uf):
            ax.plot(x, avgs[x, b], color="k", lw=1.2, alpha=0.8)
        ax.set_xlabel("raw sample in window")
        ax.set_ylabel("ADC (amplitude-normalised)")
        ax.set_title(f"{len(picks)} members (blue) vs template phases (black)")
    fig.tight_layout()
    return fig


def plot_threshold(energies, threshold, valley, limits, settings):
    """
    Fit energies on noise-only waveforms, with the valley and the threshold.

    Parameters
    ----------
    energies : array_like
        Amplitudes fitted on noise-only waveforms.
    threshold : float
        Fit threshold.
    valley : float
        Valley between the noise edge and the 1 pe peak.
    limits : tuple of float
        ``(low, high)`` limits of the threshold.
    settings : dict
        Template settings.

    Returns
    -------
    matplotlib.figure.Figure
        Figure.
    """
    fig, ax = plt.subplots(figsize=(6, 4))
    e = np.asarray(energies, dtype=float)
    if len(e):
        ax.hist(
            e,
            bins=np.arange(0, 2, settings["threshold_bin_width"]),
            histtype="step",
            color="k",
        )
    ax.axvline(threshold, color="C3", ls="--", label=f"threshold {threshold:.2f}")
    if np.isfinite(valley):
        ax.axvline(valley, color="C1", ls=":", label=f"valley {valley:.2f}")
    ax.axvspan(*limits, color="C2", alpha=0.1, label="allowed range (noise scaled)")
    ax.set_xlabel("fit energy on noise-only waveforms (template units)")
    ax.set_ylabel("pulses")
    ax.set_yscale("log")
    ax.set_title(f"threshold from {len(e)} noise fits")
    ax.legend(fontsize=8)
    fig.tight_layout()
    return fig


def plot_template_usage(usage_info, settings):
    """
    Fit energies of the candidate refit, stacked per template.

    Shows the template every candidate pulse is assigned to with the finished
    templates, the 1 pe window the usage is counted in, and the templates
    removed by the usage check.

    Parameters
    ----------
    usage_info : dict
        Info of :func:`~.template.check_template_usage`.
    settings : dict
        Template settings.

    Returns
    -------
    matplotlib.figure.Figure
        Figure.
    """
    fig, ax = plt.subplots(figsize=(6, 4))
    energies = usage_info.get("energies")
    template_no = usage_info.get("template_no")
    usage = usage_info.get("usage") or []
    window = settings["single_pe_window"]
    if energies is not None and len(usage):
        e = np.asarray(energies, dtype=float)
        tn = np.asarray(template_no, dtype=int)
        bins = np.arange(0, 3, settings["threshold_bin_width"])
        ax.hist(
            [e[tn == i + 1] for i in range(len(usage))],
            bins=bins,
            stacked=True,
            label=[f"template {i}: {100 * u:.1f} %" for i, u in enumerate(usage)],
        )
        ax.set_yscale("log")
    ax.axvspan(*window, color="C2", alpha=0.1, label="single pe window")
    if settings["min_template_usage"]:
        ax.plot(
            [],
            [],
            " ",
            label=f"minimum usage {100 * settings['min_template_usage']:.0f} %",
        )
    for r in usage_info.get("removed", []):
        ax.plot(
            [],
            [],
            " ",
            label=f"removed template {r['template']} ({100 * r['usage']:.1f} %)",
        )
    ax.set_xlabel("fit energy of the candidate pulses (template units)")
    ax.set_ylabel("pulses")
    n_before = usage_info.get("n_before")
    ax.set_title(f"template usage: {n_before} templates before the check")
    ax.legend(fontsize=8)
    fig.tight_layout()
    return fig


def make_plots(
    amplitude_1pe,
    proc,
    grouping,
    templates,
    arrays,
    results,
    k_scan,
    noise_energies,
    threshold,
    valley,
    limits,
    pulse_threshold,
    settings,
    usage_info=None,
):
    """
    All figures of the template step.

    Parameters
    ----------
    amplitude_1pe : float
        1 pe amplitude in ADC.
    proc : lgdo.types.Table
        DSP output of the candidates.
    grouping : list of numpy.ndarray
        Indices into ``proc``, one array per template.
    templates : dict
        Output of :func:`~.template.build_channel_templates`.
    arrays : dict
        Output of :func:`~.template.build_matrices`.
    results : dict
        ``results`` block of the par file.
    k_scan : list of dict
        Scan of :func:`~.template.cluster_waveforms`.
    noise_energies : array_like
        Amplitudes fitted on noise-only waveforms.
    threshold : float
        Fit threshold.
    valley : float
        Valley between the noise edge and the 1 pe peak.
    limits : tuple of float
        ``(low, high)`` limits of the threshold.
    pulse_threshold : float
        Pulse-counting threshold on ``energy_curr``.
    settings : dict
        Template settings.
    usage_info : dict, optional
        Info of :func:`~.template.check_template_usage`.

    Returns
    -------
    dict
        ``{name: Figure}``.
    """
    figures = {
        "candidates": plot_candidates(amplitude_1pe, proc, settings, pulse_threshold),
        "k_scan": plot_k_scan(k_scan, settings),
        "templates": plot_templates(templates, arrays, results, settings),
        "phase_bins": plot_phase_bins(proc, grouping, templates, settings),
        "template_fits": plot_template_fits(proc, grouping, templates, settings),
        "threshold": plot_threshold(
            noise_energies, threshold, valley, limits, settings
        ),
    }
    if usage_info is not None:
        figures["template_usage"] = plot_template_usage(usage_info, settings)
    return figures
