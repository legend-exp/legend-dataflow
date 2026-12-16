"""Tests of the SiPM template-building helpers on synthetic waveforms.

``IMAX`` is the raw sample of the pulse start in the window.
"""

from __future__ import annotations

import logging
import sys

import numpy as np
import pytest
import yaml
from pygama.pargen.dplms_ge_dict import noise_matrix

from legenddataflow.scripts.par.spms.dsp import dplms as D
from legenddataflow.scripts.par.spms.dsp import hcopt as H
from legenddataflow.scripts.par.spms.dsp import template as T
from legenddataflow.scripts.par.spms.dsp import upsampling as U
from legenddataflow.scripts.par.spms.dsp.template import (
    DEFAULT_SETTINGS,
    TemplateBuildError,
    build_channel_templates,
    build_matrices,
    build_toeplitz_matrix,
    check_template_usage,
    cluster_waveforms,
    estimate_1pe_amplitude,
    fit_pz,
    gain_split_groups,
    grouping_for_k,
    load_settings,
    n_valid_columns,
    select_by_usage,
    tier_safe,
    usage_counts,
)

UPS = 4
WF_LEN = 120
IMAX = 40


def pulse(t):
    """Fast-rising, double-exponential 1 pe pulse in raw samples."""
    tt = np.maximum(t, 0)
    out = (1 - np.exp(-tt / 0.7)) * (0.7 * np.exp(-tt / 15) + 0.3 * np.exp(-tt / 90))
    out[t < 0] = 0
    return out / out.max()


def make_set(n=800, noise=0.03, seed=2):
    rng = np.random.default_rng(seed)
    t = np.arange(WF_LEN, dtype=float)
    phases = rng.uniform(0, 1, n)
    amps = rng.normal(1.0, 0.1, n)
    wfs = np.array([a * pulse(t - IMAX - p) for a, p in zip(amps, phases, strict=True)])
    wfs += rng.normal(0, noise, wfs.shape)
    return wfs, phases


def fidelity(template):
    """Alignment- and scale-invariant RMS deviation from the true pulse on the 4x grid."""
    true = pulse(np.arange(0, 60, 1 / UPS) - 5)
    imax_t = np.nanargmax(template)
    imax_s = np.argmax(true)
    lo, hi = 12, 40
    seg_t = template[imax_t - lo : imax_t + hi]
    x = np.arange(len(true))
    best = np.inf
    for shift in np.arange(-3, 3.01, 0.05):
        seg_s = np.interp(np.arange(imax_s - lo, imax_s + hi) + shift, x, true)
        a = np.dot(seg_t, seg_s) / np.dot(seg_s, seg_s)
        best = min(best, np.sqrt(np.mean((seg_t - a * seg_s) ** 2)) / a)
    return best


def test_phase_bins_resolve_the_rising_edge():
    """The phase bins agree with the true phases up to a global shift, well
    above the chance level of 0.25, and the phase-resolved template beats a
    plain median on the raw grid."""
    wfs, phases = make_set()
    truth_bins = (phases * UPS).astype(int)

    bins0 = U.initial_phase_bins(wfs, UPS, U.rise_range(wfs))
    template, _ = U.interleave_bins(wfs, bins0, UPS)
    bins, amps, chi2 = U.assign_phase_bins(wfs, template, UPS)

    purity = max(np.mean(((bins + s) % UPS) == truth_bins) for s in range(UPS))
    assert purity > 0.4
    assert np.all(np.isfinite(chi2))
    assert abs(np.median(amps) - 1) < 0.1

    kept = chi2 <= np.percentile(chi2, 90)
    refined, _ = U.interleave_bins(wfs[kept] / amps[kept, None], bins[kept], UPS)
    plain = np.repeat(np.median(wfs, axis=0), UPS)
    assert fidelity(refined) < 0.85 * fidelity(plain)


def test_random_bins_do_not_upsample():
    """Randomly assigned phase bins are equivalent to no upsampling."""
    wfs, _ = make_set()
    rng = np.random.default_rng(0)
    template, _ = U.interleave_bins(wfs, rng.integers(0, UPS, len(wfs)), UPS)
    plain = np.repeat(np.median(wfs, axis=0), UPS)
    assert abs(fidelity(template) - fidelity(plain)) < 0.3 * fidelity(plain)


def test_toeplitz_matrix():
    t = np.array([0.0, 1.0, 0.5, 0.25, -0.1])
    m = build_toeplitz_matrix(t, 8, clip_negative=True)
    assert m.shape == (8, 8)
    assert np.allclose(m[:, 0][:5], np.clip(t, 0, None))
    assert np.allclose(m[3:, 3][:5], np.clip(t, 0, None))
    assert np.all(m[np.triu_indices(8, 1)] == 0)
    x = np.zeros(8)
    x[2] = 2.0
    assert np.allclose(m @ x, 2 * np.concatenate([[0, 0], np.clip(t, 0, None), [0]]))
    assert n_valid_columns(m) == 6


class _Field:
    def __init__(self, nda):
        self.values = type("V", (), {})()
        self.values.nda = nda


class _Proc(dict):
    """Minimal stand-in for the DSP output table used by cluster_waveforms."""

    def __init__(self, wfs):
        super().__init__()
        self["wf_window_blsub"] = _Field(wfs)
        self["wf_norm"] = _Field(wfs / wfs.max(axis=1, keepdims=True))
        self["wf_sum_norm"] = _Field(wfs / wfs.sum(axis=1, keepdims=True))

    def __len__(self):
        return len(self["wf_window_blsub"].values.nda)


def _make_shapes_set(shapes, n_per_shape=600, noise=0.03, seed=5):
    """Waveforms of several double-exponential shapes at random phases and gains."""
    rng = np.random.default_rng(seed)
    t = np.arange(300, dtype=float)
    wfs = []
    for rise, tau1, tau2, frac, gain in shapes:
        for _ in range(n_per_shape):
            tt = np.maximum(t - 100 - rng.uniform(0, 1), 0)
            p = (1 - np.exp(-tt / rise)) * (
                (1 - frac) * np.exp(-tt / tau1) + frac * np.exp(-tt / tau2)
            )
            p[t < 100] = 0
            wfs.append(gain * rng.normal(1, 0.1) * p / p.max())
    wfs = np.array(wfs) + rng.normal(0, noise, (len(wfs), len(t)))
    return wfs, logging.getLogger("test")


def _k_settings(max_clusters):
    s = dict(DEFAULT_SETTINGS)
    s.update({"max_clusters": max_clusters, "min_cluster_fraction": 0.05})
    return s


def test_k_scan_separates_two_shapes_up_to_the_cap():
    """Two pulse shapes give two clusters with one shape each; the first half
    of the waveforms has the first shape."""
    wfs, log = _make_shapes_set([(0.6, 12, 60, 0.3, 1.0), (2.5, 30, 150, 0.4, 0.85)])
    grouping, mask, scan = cluster_waveforms(
        _Proc(wfs), np.ones(len(wfs), dtype=bool), _k_settings(2), log
    )
    assert len(grouping) == 2
    assert [e["chosen"] for e in scan] == [False, True]
    assert sum(len(g) for g in grouping) == mask.sum() == len(wfs)
    half = len(wfs) // 2
    assert sorted((g < half).all() or (g >= half).all() for g in grouping) == [
        True,
        True,
    ]


def test_k_scan_stops_at_a_small_cluster():
    """3 % of a very different shape forms its own cluster at k = 2 and stops
    the scan."""
    wfs, log = _make_shapes_set([(0.6, 12, 60, 0.3, 1.0)], n_per_shape=600)
    odd, _ = _make_shapes_set([(4.0, 80, 400, 0.6, 1.0)], n_per_shape=18)
    wfs = np.concatenate([wfs, odd])
    grouping, _, scan = cluster_waveforms(
        _Proc(wfs), np.ones(len(wfs), dtype=bool), _k_settings(4), log
    )
    assert len(grouping) == 1
    assert scan[1]["dropped"] == 18
    assert scan[0]["chosen"]
    assert len(scan) == 2


def test_select_by_usage():
    """A rarely used template is dropped, but never a single template and
    never with the check disabled. Only pulses inside the window and with a
    valid template number count."""
    settings = {"min_template_usage": 0.1}
    usage, drop = select_by_usage([900, 50, 800], settings)
    assert drop == 1
    assert np.isclose(usage[1], 50 / 1750)
    assert select_by_usage([500, 500], settings)[1] is None
    assert select_by_usage([10], settings)[1] is None
    assert select_by_usage([900, 5], {"min_template_usage": 0})[1] is None
    counts = usage_counts(
        template_no=[1, 1, 2, 2, 0, 3],
        energies=[1.0, 0.2, 1.1, 2.0, 1.0, 1.0],
        n_templates=2,
        window=[0.6, 1.5],
    )
    assert counts.tolist() == [1, 1]


def test_usage_check_drops_unused_template():
    """A template the fit hardly uses is removed, and the surviving group is
    the one that was used."""
    wfs, log = _make_shapes_set([(0.6, 12, 60, 0.3, 1.0), (2.5, 30, 150, 0.4, 0.85)])
    proc = _Proc(wfs)
    proc.wf_max = type("A", (), {"nda": wfs.max(axis=1)})()
    proc.wf_fwhm = type("A", (), {"nda": np.full(len(wfs), 0.07)})()
    settings = _k_settings(4)
    mask = np.ones(len(wfs), dtype=bool)
    grouping, m = grouping_for_k(proc, mask, 2, settings)
    templates = build_channel_templates(
        proc, grouping, m, settings, amplitude_scale=1.0
    )
    grouping = [grouping[i] for i in templates["order"]]
    arrays = build_matrices(templates, settings, log)
    assert len(grouping) == 2

    calls = []

    def fake_fit(current_arrays):
        """Hand 3 % of the pulses to template 2 while two templates exist,
        and all of them to template 1 afterwards."""
        n_templates = len(current_arrays["curr_templates"])
        calls.append(n_templates)
        tn = np.ones(1000, dtype=int)
        if n_templates == 2:
            tn[:30] = 2
        return np.ones(1000), tn

    grouping2, templates2, arrays2, info = check_template_usage(
        proc,
        grouping,
        m,
        templates,
        arrays,
        settings,
        log,
        fit=fake_fit,
        amplitude_scale=1.0,
    )
    assert calls == [2, 1]
    assert len(grouping2) == 1
    assert len(arrays2["curr_templates"]) == 1
    assert len(templates2["dpzs"]) == 1
    assert info["n_before"] == 2
    assert info["removed"] == [
        {"template": 1, "usage": 0.03, "n_selected": len(grouping[1])}
    ]
    assert info["usage"] == [1.0]
    assert set(grouping2[0]) == set(grouping[0])


def _slow_template_set(shift):
    """Two templates on the 4x grid whose maximum sits ``shift`` raw samples in."""
    t = np.arange(0, 25, 1 / UPS)
    wfs = []
    for rise in (3.0, 4.0):
        w = (1 - np.exp(-np.maximum(t - shift, 0) / rise)) * np.exp(
            -np.maximum(t - shift, 0) / 300
        )
        w[t < shift] = 0
        wfs.append(50 * w / w.max())
    currs = [w[UPS:] - w[:-UPS] for w in wfs]
    return {
        "wf_templates": wfs,
        "curr_templates": currs,
        "gain_adjustments": [1.0, 0.9],
        "handovers": [1, 1],
        "dpzs": [(300.0, 20.0, 0.9), (300.0, 20.0, 0.9)],
    }


def test_build_matrices_slow_rise():
    """Templates whose maximum lies late in the window keep valid columns.
    The default window is kept for the fast pulse and only extended when it
    holds no valid column."""
    log = logging.getLogger("test")
    fast = build_matrices(_slow_template_set(2), DEFAULT_SETTINGS, log)
    slow = build_matrices(_slow_template_set(18), DEFAULT_SETTINGS, log)
    for arrays in (fast, slow):
        assert arrays["wf_matrices"].shape[2] > 0
        assert arrays["curr_matrices"].shape[2] == arrays["wf_matrices"].shape[2]
    assert fast["wf_matrices"].shape[1] == 12
    rows = slow["wf_matrices"].shape[1]
    assert rows * UPS > 18 * UPS + DEFAULT_SETTINGS["wf_fit_samples_past_max"]


def test_build_matrices_without_stage1_column_raises():
    """A current template with one positive raw sample cannot seed stage 1."""
    templates = _slow_template_set(2)
    spike = np.zeros_like(templates["curr_templates"][0])
    spike[8 * UPS] = 1.0
    templates["curr_templates"] = [spike, spike]
    try:
        build_matrices(templates, DEFAULT_SETTINGS, logging.getLogger("test"))
    except TemplateBuildError:
        pass
    else:
        msg = "expected TemplateBuildError"
        raise AssertionError(msg)


def test_fit_pz_short_tail_raises_template_error():
    """A template ending right after its maximum fails cleanly."""
    template = np.concatenate([np.zeros(5), np.linspace(0, 1, 20), [0.99]])
    try:
        fit_pz(template, DEFAULT_SETTINGS)
    except TemplateBuildError:
        pass
    else:
        msg = "expected TemplateBuildError"
        raise AssertionError(msg)


class _Out:
    """Minimal stand-in for the selection-chain output (``.field.nda``)."""

    def __init__(self, **fields):
        for name, nda in fields.items():
            setattr(self, name, type("F", (), {"nda": np.asarray(nda)})())


def test_estimate_1pe_amplitude_ignores_trigger_locked_bump():
    """A bump of trigger-locked pickup at 8 sigma must not be taken as the 1 pe
    peak. Without pulse positions the bump is still rejected, as a population
    smaller than half the 1 pe one."""
    rng = np.random.default_rng(7)
    sigma = 3.4
    noise = rng.normal(4 * sigma, 1.0 * sigma, 5000)
    pickup = rng.normal(8.5 * sigma, 0.8 * sigma, 300)
    one_pe = rng.normal(18 * sigma, 2.0 * sigma, 400)
    two_pe = rng.normal(36 * sigma, 3.0 * sigma, 50)
    wf_max = np.concatenate([noise, pickup, one_pe, two_pe])
    tp_max = np.concatenate(
        [
            rng.uniform(0, 8192, 5000),
            rng.normal(3080, 1, 300),
            rng.uniform(0, 8192, 450),
        ]
    )
    out = _Out(
        wf_max=wf_max,
        wf_min=np.full(len(wf_max), -10.0),
        wf_fwhm=np.full(len(wf_max), 2.355 * sigma),
        tp_max=tp_max,
    )
    est = estimate_1pe_amplitude(out, DEFAULT_SETTINGS)
    assert abs(est - 18 * sigma) < 2 * sigma
    out_nopos = _Out(wf_max=wf_max, wf_min=out.wf_min.nda, wf_fwhm=out.wf_fwhm.nda)
    est = estimate_1pe_amplitude(out_nopos, DEFAULT_SETTINGS)
    assert abs(est - 18 * sigma) < 2 * sigma


def test_estimate_1pe_amplitude_split_peak_beats_two_pe():
    """A 1 pe peak split by three SiPM gains wins over a large 2 pe population."""
    rng = np.random.default_rng(8)
    sigma = 3.4
    parts = [rng.normal(4 * sigma, 1.0 * sigma, 5000)]
    for gain in (16.5, 18.5, 20.5):
        parts.append(rng.normal(gain * sigma, 0.7 * sigma, 430))
    parts.append(rng.normal(37 * sigma, 2.5 * sigma, 1000))
    wf_max = np.concatenate(parts)
    out = _Out(
        wf_max=wf_max,
        wf_min=np.full(len(wf_max), -10.0),
        wf_fwhm=np.full(len(wf_max), 2.355 * sigma),
    )
    est = estimate_1pe_amplitude(out, DEFAULT_SETTINGS)
    assert 15 * sigma < est < 22 * sigma


def test_tier_safe_results():
    """The results block must survive the tier step's list-to-array conversion."""
    results = {
        "valid": True,
        "template_numbers": [361, 1103],
        "dpzs": [[331.6, 235.9, 0.3], [1.0, 2.0, 0.5]],
        "fallback_tails": ["template 2: dpz tail fit failed"],
        "removed_templates": [{"template": 0, "usage": 0.03}],
        "k_scan": [
            {"k": 1, "populations": [2000], "dropped": 0, "chosen": True},
            {"k": 2, "populations": [1500], "dropped": 60, "chosen": False},
        ],
    }
    safe = tier_safe(results)

    def check(obj):
        if isinstance(obj, dict):
            for v in obj.values():
                check(v)
        elif isinstance(obj, list):
            np.array(obj, dtype="float32")

    check(safe)
    assert safe["template_numbers"] == [361, 1103]
    assert safe["fallback_tails"] == "template 2: dpz tail fit failed"
    assert safe["removed_templates"]["item_0"]["usage"] == 0.03
    assert safe["k_scan"]["item_0"]["populations"] == [2000]
    assert safe["k_scan"]["item_1"]["dropped"] == 60


def _dplms_settings(**over):
    s = dict(DEFAULT_SETTINGS)
    s.update(over)
    return s


def test_dplms_white_noise_kernel_is_matched_filter():
    """White noise and no penalties: the DPLMS kernel is the matched filter."""
    rng = np.random.default_rng(7)
    arrays = build_matrices(
        _slow_template_set(2), DEFAULT_SETTINGS, logging.getLogger("t")
    )
    models = D.template_models(arrays["wf_templates"], arrays["dpzs"], UPS)
    length, pre = 40, 6
    nmat = noise_matrix(rng.normal(0, 2.0, (600, 256)), length)
    nmat_n = nmat / np.mean(np.diag(nmat))
    terms = D.kernel_terms(models[0, 0], length, pre, 0.0, 2)
    k = D.synthesise_kernel(
        terms, nmat_n, {"nm": 1.0, "pl": 0.0, "ft": 0.0, "za": 0.0}, length
    )
    unit = terms["unit"]
    cosine = np.dot(k, unit) / np.linalg.norm(k) / np.linalg.norm(unit)
    assert cosine > 0.99
    assert abs(np.dot(k, unit) - 1.0) < 1e-6
    k_za = D.synthesise_kernel(
        terms, nmat_n, {"nm": 1.0, "pl": 0.0, "ft": 0.0, "za": 10.0}, length
    )
    assert abs(k_za.sum()) < 0.05 * np.abs(k_za).sum()
    assert abs(np.dot(k_za, unit) - 1.0) < 1e-6


def test_dplms_optimise_writes_normalised_kernels():
    """The grid scan returns kernels of the right shape that respond 1 to their
    model. The pulse t0 values are those that ``_pulse_start_and_phase`` maps
    back to the true start and phase."""
    rng = np.random.default_rng(8)
    settings = _dplms_settings(
        dplms_grid={"nm": [1, 10], "pl": [0], "ft": [0, 1], "za": [10]},
        dplms_domain="waveform",
    )
    arrays = build_matrices(_slow_template_set(2), settings, logging.getLogger("t"))
    models = D.template_models(arrays["wf_templates"], arrays["dpzs"], UPS)
    length = D.kernel_length(models, settings)
    pre = settings["dplms_pre_samples"]
    n_ev, wf_len = 600, 1024
    noise = rng.normal(0, 1.5, (n_ev, wf_len))
    nmat, var = D.build_noise_matrix(noise[:200], length, settings)
    assert abs(var - 1.5**2) < 0.4
    wfs = noise.copy()
    starts = rng.integers(200, 700, n_ev)
    phases = rng.integers(0, UPS, n_ev)
    tmpl = rng.integers(0, 2, n_ev)
    amps = rng.normal(1.0, 0.05, n_ev)
    for i in range(n_ev):
        m = models[tmpl[i], phases[i]]
        wfs[i, starts[i] : starts[i] + len(m)] += amps[i] * m
    t0 = starts + ((UPS - phases) % UPS) / UPS - (phases != 0)
    pulses = {
        "energy": amps,
        "t0": t0,
        "template_no": tmpl + 1,
        "event": np.arange(n_ev),
    }
    res = D.optimise_dplms(
        models, nmat, wfs, pulses, arrays["dpzs"], UPS, settings, logging.getLogger("t")
    )
    assert res["results"]["valid"]
    kernels = res["arrays"]["dplms_kernels"]
    assert kernels.shape == (2, UPS, length)
    assert kernels.dtype == np.float32
    assert np.all(res["arrays"]["dplms_pickoff"] == -pre)
    assert res["arrays"]["dplms_domain"][0] == 0
    for j in range(2):
        for p in range(UPS):
            window = models[j, p][: length - pre]
            resp = np.dot(kernels[j, p, pre:], window)
            assert abs(resp - 1.0) < 2e-3
    w = res["results"]["weights"]
    assert w["nm"] in (1, 10)
    assert res["results"]["fom"] < 0.2
    check = tier_safe(res["results"])
    assert isinstance(check["grid"], dict)


def test_dplms_length_is_raised_for_slow_templates():
    arrays = build_matrices(
        _slow_template_set(18), DEFAULT_SETTINGS, logging.getLogger("t")
    )
    models = D.template_models(arrays["wf_templates"], arrays["dpzs"], UPS)
    settings = _dplms_settings(dplms_length=20)
    length = D.kernel_length(models, settings)
    assert length > 20
    assert length % 2 == 0
    assert length <= D.MAX_LENGTH


def test_dplms_current_domain_kernels():
    """Current-domain kernels respond 1 to the differenced model and are written with domain 1."""
    rng = np.random.default_rng(9)
    settings = _dplms_settings(
        dplms_grid={"nm": [1], "pl": [0], "ft": [0], "za": [0]}, dplms_domain="current"
    )
    arrays = build_matrices(_slow_template_set(2), settings, logging.getLogger("t"))
    models = D.template_models(arrays["wf_templates"], arrays["dpzs"], UPS)
    length = D.kernel_length(models, settings)
    pre = settings["dplms_pre_samples"]
    n_ev, wf_len = 400, 1024
    wfs = rng.normal(0, 1.5, (n_ev, wf_len))
    nmat, _ = D.build_noise_matrix(wfs[:200], length, settings)
    starts = rng.integers(200, 700, n_ev)
    for i in range(n_ev):
        m = models[i % 2, 0]
        wfs[i, starts[i] : starts[i] + len(m)] += m
    pulses = {
        "energy": np.ones(n_ev),
        "t0": starts.astype(float),
        "template_no": np.arange(n_ev) % 2 + 1,
        "event": np.arange(n_ev),
    }
    res = D.optimise_dplms(
        models, nmat, wfs, pulses, arrays["dpzs"], UPS, settings, logging.getLogger("t")
    )
    assert res["results"]["valid"]
    assert res["arrays"]["dplms_domain"][0] == 1
    k = res["arrays"]["dplms_kernels"]
    for j in range(2):
        cur = D.to_current(models[j, 0])[: length - pre]
        assert abs(np.dot(k[j, 0, pre:], cur) - 1.0) < 2e-3
    assert res["results"]["fom"] < 0.2


def test_dplms_data_reference_uses_real_pulses():
    """With enough candidates the design uses their mean; the kernel is
    unit-normalised on it. The synthetic pulses rise faster than the template
    model and all start on integer samples, so phase 0 holds them all and the
    other phases fall back to the model."""
    rng = np.random.default_rng(12)
    settings = _dplms_settings(
        dplms_grid={"nm": [1], "pl": [0], "ft": [0, 1], "za": [0]},
        dplms_domain="current",
        dplms_reference="data",
        dplms_min_template_count=20,
    )
    arrays = build_matrices(_slow_template_set(2), settings, logging.getLogger("t"))
    models = D.template_models(arrays["wf_templates"], arrays["dpzs"], UPS)
    length = D.kernel_length(models, settings)
    n_ev, wf_len = 600, 1024
    wfs = rng.normal(0, 1.5, (n_ev, wf_len))
    nmat, _ = D.build_noise_matrix(wfs[:200], length, settings)
    fast = np.array([np.roll(models[j, 0], -2) for j in range(2)])
    starts = rng.integers(300, 700, n_ev)
    tmpl = np.arange(n_ev) % 2
    for i in range(n_ev):
        m = fast[tmpl[i]]
        wfs[i, starts[i] : starts[i] + len(m)] += m
    pulses = {
        "energy": np.ones(n_ev),
        "t0": starts.astype(float),
        "template_no": tmpl + 1,
        "event": np.arange(n_ev),
    }
    res = D.optimise_dplms(
        models, nmat, wfs, pulses, arrays["dpzs"], UPS, settings, logging.getLogger("t")
    )
    assert res["results"]["valid"]
    assert res["results"]["reference"] == "data"
    counts = np.array(res["results"]["reference_pulses"])
    assert counts[:, 0].min() >= 20
    assert (counts[:, 1:] == 0).all()
    assert res["results"]["fom"] < 0.15
    assert all(abs(m - 1.0) < 0.1 for m in res["results"]["median_1pe"])


def _hc_synthetic(rng, models, n_ev=600, wf_len=1500):
    """Pulses, noise traces and noise pulses for the hypercurrent tuning;
    every fifth pulse is a big one for the linearity check."""
    wfs = rng.normal(0, 1.5, (n_ev, wf_len))
    starts = rng.integers(300, 1000, n_ev)
    tmpl = np.arange(n_ev) % 2
    amps = rng.normal(1.0, 0.05, n_ev)
    amps[::5] = rng.uniform(4, 20, len(amps[::5]))
    for i in range(n_ev):
        m = models[tmpl[i], 0]
        wfs[i, starts[i] : starts[i] + len(m)] += amps[i] * m
    pulses = {
        "energy": amps,
        "t0": starts.astype(float),
        "template_no": tmpl + 1,
        "event": np.arange(n_ev),
    }
    noise = rng.normal(0, 1.5, (300, wf_len))
    n_noise = 400
    noise_pulses = {
        "energy": rng.uniform(0.1, 0.3, n_noise),
        "t0": rng.integers(300, 1000, n_noise).astype(float),
        "template_no": rng.integers(1, 3, n_noise),
        "event": rng.integers(0, 300, n_noise),
    }
    return wfs, pulses, noise, noise_pulses


def _hc_models(settings):
    arrays = build_matrices(_slow_template_set(2), settings, logging.getLogger("t"))
    return D.template_models(arrays["wf_templates"], arrays["dpzs"], UPS)


def test_hc_optimise_picks_grid_point():
    """The hypercurrent grid scan picks a valid grid point under the width and
    the separation figure of merit. An explicit big-pulse sample gives the
    same selection."""
    rng = np.random.default_rng(71)
    settings = _dplms_settings(
        hc_grid={
            "gauss_width": [1, 2],
            "current_width": [1, 2],
            "search_window": [4, 8],
        },
        hc_min_noise_fits=100,
        hc_min_template_count=20,
    )
    models = _hc_models(settings)
    wfs, pulses, noise, noise_pulses = _hc_synthetic(rng, models)
    log = logging.getLogger("t")
    res = H.optimise_hc(models, wfs, pulses, noise, noise_pulses, UPS, settings, log)
    r = res["results"]
    assert r["valid"]
    hc = res["hc"]
    assert isinstance(hc["gauss_width"], float)
    assert isinstance(hc["current_width"], int)
    assert isinstance(hc["search_window"], int)
    assert hc["gauss_width"] in (1.0, 2.0)
    assert len(r["grid"]) == 8
    assert all(np.isfinite(g["width"]) for g in r["grid"])
    assert all(np.isfinite(g["separation"]) for g in r["grid"])
    assert r["fom_used"] == "width"
    assert r["fom"] < 0.2
    assert r["n_linearity"] >= 50
    assert r["linearity_constrained"] == "strict"
    assert all(abs(g["linearity"] - 1.0) < 0.05 for g in r["grid"])
    assert all(np.isfinite(g["linearity_raw"]) for g in r["grid"])
    assert abs(r["linearity"] - 1.0) < 0.05
    res_b = H.optimise_hc(
        models,
        wfs,
        pulses,
        noise,
        noise_pulses,
        UPS,
        settings,
        log,
        big_wf_blsub=wfs,
        big_pulses=pulses,
    )
    assert res_b["hc"] == hc
    assert res_b["results"]["n_linearity"] == r["n_linearity"]
    assert r["separation"] > 0
    assert min(r["width_1pe"]) > 0
    safe = tier_safe(r)
    yaml.safe_dump(safe)
    yaml.safe_dump(hc)
    sep = dict(settings, hc_fom="separation")
    res2 = H.optimise_hc(models, wfs, pulses, noise, noise_pulses, UPS, sep, log)
    best = max(res2["results"]["grid"], key=lambda g: g["separation"])
    assert res2["results"]["fom_used"] == "separation"
    chosen = res2["hc"]
    assert (best["gauss_width"], best["current_width"], best["search_window"]) == (
        chosen["gauss_width"],
        chosen["current_width"],
        chosen["search_window"],
    )


def test_hc_optimise_without_big_pulses_is_unconstrained():
    rng = np.random.default_rng(73)
    settings = _dplms_settings(
        hc_grid={"gauss_width": [1, 2], "current_width": [2], "search_window": [4]},
        hc_linearity_window=[300, 400],
        hc_min_template_count=20,
    )
    models = _hc_models(settings)
    wfs, pulses, noise, noise_pulses = _hc_synthetic(rng, models)
    log = logging.getLogger("t")
    res = H.optimise_hc(models, wfs, pulses, noise, noise_pulses, UPS, settings, log)
    r = res["results"]
    assert r["valid"]
    assert r["n_linearity"] == 0
    assert r["linearity_constrained"] == "none"
    assert all(np.isnan(g["linearity"]) for g in r["grid"])
    assert np.isnan(r["linearity"])


def test_hc_optimise_relaxes_when_nothing_is_linear():
    rng = np.random.default_rng(74)
    settings = _dplms_settings(
        hc_grid={"gauss_width": [1, 2], "current_width": [2], "search_window": [4]},
        hc_linearity_tolerance=0.0,
        hc_min_template_count=20,
    )
    models = _hc_models(settings)
    wfs, pulses, noise, noise_pulses = _hc_synthetic(rng, models)
    log = logging.getLogger("t")
    res = H.optimise_hc(models, wfs, pulses, noise, noise_pulses, UPS, settings, log)
    r = res["results"]
    assert r["valid"]
    assert r["linearity_constrained"] == "relaxed"
    best = min(r["grid"], key=lambda g: abs(g["linearity"] - 1.0))
    assert res["hc"]["gauss_width"] == best["gauss_width"]


def test_hc_optimise_too_few_candidates():
    rng = np.random.default_rng(72)
    settings = _dplms_settings(hc_min_candidates=10000)
    models = _hc_models(settings)
    wfs, pulses, noise, noise_pulses = _hc_synthetic(rng, models, n_ev=200)
    log = logging.getLogger("t")
    res = H.optimise_hc(models, wfs, pulses, noise, noise_pulses, UPS, settings, log)
    assert res["hc"] is None
    assert not res["results"]["valid"]
    assert "isolated" in res["results"]["reason"]


def _gain_set(gains, n_per_gain):
    shapes = [(0.6, 12, 60, 0.3, g) for g in gains]
    log = logging.getLogger("test")
    rng = np.random.default_rng(9)
    t = np.arange(300, dtype=float)
    out = []
    for (rise, tau1, tau2, frac, gain), n in zip(shapes, n_per_gain, strict=True):
        for _ in range(n):
            tt = np.maximum(t - 100 - rng.uniform(0, 1), 0)
            p = (1 - np.exp(-tt / rise)) * (
                (1 - frac) * np.exp(-tt / tau1) + frac * np.exp(-tt / tau2)
            )
            p[t < 100] = 0
            out.append(gain * rng.normal(1, 0.08) * p / p.max())
    wfs = np.array(out) + rng.normal(0, 0.03, (len(out), len(t)))
    proc = _Proc(wfs)
    proc.wf_max = type("A", (), {"nda": wfs.max(axis=1)})()
    return proc, wfs, log


def test_gain_split_two_gains():
    """Pulses of gains 1 and 0.72 split into two groups with the right gain
    scales, and the low-gain group holds the low-gain waveforms."""
    proc, wfs, log = _gain_set([1.0, 0.72], [700, 300])
    grouping = [np.arange(len(wfs))]
    groups, scales, records = gain_split_groups(
        proc, grouping, 1.0, DEFAULT_SETTINGS, log
    )
    assert len(groups) == 2
    assert records[0]["split"]
    assert np.allclose(scales, [1.0, 0.72], atol=0.05), scales
    fractions = [len(g) / len(wfs) for g in groups]
    assert abs(fractions[0] - 0.7) < 0.06, fractions
    assert np.mean(groups[1] >= 700) > 0.9
    settings = dict(DEFAULT_SETTINGS)
    templates = build_channel_templates(
        proc,
        groups,
        np.ones(len(wfs), dtype=bool),
        settings,
        amplitude_scale=1.0,
        group_scales=scales,
    )
    amps = [float(np.nanmax(w)) for w in templates["wf_templates"]]
    assert np.allclose(amps, [1.0, 0.72], atol=0.05), amps
    assert np.allclose(templates["template_scales"], [1.0, 0.72], atol=0.05)
    assert templates["order"] == [0, 1]


def test_gain_split_single_gain_is_kept():
    proc, wfs, log = _gain_set([1.0], [900])
    grouping = [np.arange(len(wfs))]
    groups, scales, records = gain_split_groups(
        proc, grouping, 1.0, DEFAULT_SETTINGS, log
    )
    assert len(groups) == 1
    assert scales == [None]
    assert not records[0]["split"]
    disabled = dict(DEFAULT_SETTINGS, gain_split=False)
    assert gain_split_groups(proc, grouping, 1.0, disabled, log)[2] == []


def test_gain_split_rejects_halving_a_broad_peak():
    """A single population twice as wide as usual must not be split into halves."""
    rng = np.random.default_rng(10)
    t = np.arange(300, dtype=float)
    out = []
    for _ in range(900):
        tt = np.maximum(t - 100 - rng.uniform(0, 1), 0)
        p = (1 - np.exp(-tt / 0.6)) * (0.7 * np.exp(-tt / 12) + 0.3 * np.exp(-tt / 60))
        p[t < 100] = 0
        out.append(rng.normal(1, 0.2) * p / p.max())
    wfs = np.array(out) + rng.normal(0, 0.03, (len(out), len(t)))
    proc = _Proc(wfs)
    proc.wf_max = type("A", (), {"nda": wfs.max(axis=1)})()
    groups, scales, records = gain_split_groups(
        proc, [np.arange(len(wfs))], 1.0, DEFAULT_SETTINGS, logging.getLogger("t")
    )
    assert len(groups) == 1, records
    assert scales == [None]


def test_gain_split_low_only_rejects_high_gain_component():
    proc, wfs, log = _gain_set([1.0, 1.4], [800, 200])
    grouping = [np.arange(len(wfs))]
    low_only = dict(DEFAULT_SETTINGS, gain_split_low_only=True)
    groups, _scales, records = gain_split_groups(proc, grouping, 1.0, low_only, log)
    assert len(groups) == 1
    assert records[0]["reason"] == "minor component above the main peak"
    allow = dict(DEFAULT_SETTINGS, gain_split_low_only=False)
    groups2, scales2, _ = gain_split_groups(proc, grouping, 1.0, allow, log)
    assert len(groups2) == 2
    assert np.allclose(scales2, [1.4, 1.0], atol=0.06), scales2


def test_load_settings_applies_overrides_and_rejects_typos():
    config = {"gain_split": True, "channel_overrides": {"S001": {"gain_split": False}}}
    settings, applied = load_settings(config, "S001")
    assert settings["gain_split"] is False
    assert applied == {"gain_split": False}
    settings, applied = load_settings(config, "S002")
    assert settings["gain_split"] is True
    assert applied == {}
    for bad in (
        {"gain_spilt": True},
        {"channel_overrides": {"S001": {"seed_frac": 1}}},
    ):
        try:
            load_settings(bad, "S001")
        except KeyError:
            continue
        msg = f"typo not caught: {bad}"
        raise AssertionError(msg)


def _chain_like_set(rise, n=800, seed=1):
    """Pulses whose sub-sample offsets spread over 1.7 samples, as the chain's window does."""
    rng = np.random.default_rng(seed)
    t = np.arange(120, dtype=float)

    def shape(x):
        xx = np.maximum(x, 0)
        out = (1 - np.exp(-xx / rise)) * (
            0.7 * np.exp(-xx / 15) + 0.3 * np.exp(-xx / 90)
        )
        out[x < 0] = 0
        return out

    peak = shape(np.arange(0, 60, 0.01)).max()
    off = rng.uniform(0, 1.7, n)
    amp = rng.normal(1, 0.1, n)
    wfs = (
        np.array([a * shape(t - 40 - o) for a, o in zip(amp, off, strict=True)]) / peak
    )
    wfs += rng.normal(0, 1 / 15, wfs.shape)
    return wfs, shape, peak


def test_offsets_method_resolves_chain_like_phases():
    """The offsets method rebuilds the pulse shape on the fine grid, and the
    fractional phases of the fitted offsets cover all fine bins."""
    for rise in (1.0, 3.0):
        wfs, shape, peak = _chain_like_set(rise)
        template, info = U.build_templates(
            np.arange(len(wfs)),
            _Proc(wfs),
            "wf_window_blsub",
            UPS,
            sort_param="wf_norm",
            method="offsets",
        )
        assert info["phase_resolved"]
        assert not info["negative_steps"] > 0.15
        fine_t = np.arange(len(template)) / UPS
        rms = np.inf
        for s in np.arange(38.5, 42.5, 1 / (4 * UPS)):
            truth = shape(fine_t - s) / peak
            a = template @ truth / (truth @ truth)
            rms = min(rms, float(np.sqrt(np.mean((template / a - truth) ** 2))))
        assert rms < 0.01, (rise, rms)
        counts = np.bincount(info["bins"][info["kept"]], minlength=UPS)
        assert counts.min() > 0.5 * counts.mean(), counts


def test_offsets_method_ignores_pile_up():
    """A quarter of the waveforms carry a second pulse, either earlier, or
    larger and later; the template still matches the true pulse shape."""
    wfs, shape, peak = _chain_like_set(1.0)
    rng = np.random.default_rng(2)
    t = np.arange(wfs.shape[1], dtype=float)
    n_pile = len(wfs) // 4
    for i in range(n_pile):
        when = 40 - rng.uniform(8, 30) if i % 2 else 40 + rng.uniform(10, 40)
        wfs[i] += (1 if i % 2 else 2) * shape(t - when) / peak
    template, _ = U.build_templates(
        np.arange(len(wfs)),
        _Proc(wfs),
        "wf_window_blsub",
        UPS,
        sort_param="wf_norm",
        method="offsets",
    )
    fine_t = np.arange(len(template)) / UPS
    rms = np.inf
    for s in np.arange(38.5, 42.5, 1 / (4 * UPS)):
        truth = shape(fine_t - s) / peak
        a = template @ truth / (truth @ truth)
        rms = min(rms, float(np.sqrt(np.mean((template / a - truth) ** 2))))
    assert rms < 0.02, rms


class StopAfterFileSelection(Exception):
    pass


def run_templates_entry_point(tmp_path, monkeypatch, raw_files, tcm_files=None):
    """Run ``par_spms_dsp_templates`` up to the candidate scan; return its inputs."""
    seen = {}

    def record_and_stop(files, *_, tcm_files):
        seen.update(files=files, tcm_files=tcm_files)
        raise StopAfterFileSelection

    monkeypatch.setattr(T, "get_candidate_wfs", record_and_stop)
    monkeypatch.setattr(T, "build_log", lambda *_: logging.getLogger("t"))
    config = tmp_path / "config.yaml"
    config.write_text("{}\n")
    raw_list = tmp_path / "raw.filelist"
    raw_list.write_text("\n".join(raw_files) + "\n")
    argv = [
        "par_spms_dsp_templates",
        "--raw-files",
        str(raw_list),
        "--processing-chain",
        str(config),
        "--template-config",
        str(config),
        "--table-name",
        "ch1052802/raw",
        "--channel",
        "S050",
    ]
    if tcm_files is not None:
        tcm_list = tmp_path / "tcm.filelist"
        tcm_list.write_text("\n".join(tcm_files) + "\n")
        argv += ["--tcm-files", str(tcm_list)]
    monkeypatch.setattr(sys, "argv", argv)
    with pytest.raises(StopAfterFileSelection):
        T.par_spms_dsp_templates()
    return seen


def test_templates_leave_out_raw_files_without_a_tcm_file(tmp_path, monkeypatch):
    keys = [f"l200-p04-r000-phy-20230415T{h:02d}3517Z" for h in (3, 4, 5, 6)]
    raw = [f"/raw/{k}-tier_raw.lh5" for k in keys]
    tcm = [f"/tcm/{k}-tier_tcm.lh5" for k in (keys[3], keys[2], keys[0])]
    seen = run_templates_entry_point(tmp_path, monkeypatch, raw, tcm)
    assert seen["files"] == [raw[0], raw[2], raw[3]]
    assert seen["tcm_files"] == sorted(tcm)
    seen = run_templates_entry_point(tmp_path, monkeypatch, raw)
    assert seen["files"] == raw
    assert seen["tcm_files"] is None
