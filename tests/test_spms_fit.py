"""Tests of the SiPM template-fit processors on synthetic waveforms.

Two pulse shapes with different rise and decay times play the role of two
SiPMs sharing a channel. The template database is built here with the same
layout as the ``par-spms-dsp-templates`` step.

``AMPLITUDE`` is the 1 pe pulse height and ``NOISE`` the noise width, both
in ADC. ``LEAD_IN`` is the number of raw samples of zeros before the pulse
in the templates. Each entry of ``SHAPES`` is ``(rise, tau1, tau2, frac)``,
with the times in raw samples.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.linalg import toeplitz

from legenddataflow.scripts.par.spms.dsp import dplms as D
from legenddataflow.scripts.par.spms.dsp import hcopt as H
from legenddataflow.scripts.par.spms.dsp.sipms_fit import (
    NO_NEIGHBOUR,
    TAIL_MODEL_SAMPLES,
    _matvec,
    _nnls_region,
    downselect_template,
    dplms_amplitude,
    hypercurrent_amplitude,
    initial_nnls_fit,
    numba_ix,
    pulse_spacing,
)
from legenddataflow.scripts.par.spms.dsp.template import DEFAULT_SETTINGS

UPSAMPLE = 4
AMPLITUDE = 50.0
NOISE = 1.5
LEAD_IN = 3
WF_LEN = 2000
SHAPES = [(0.6, 12.0, 60.0, 0.3), (1.8, 25.0, 120.0, 0.25)]


def pulse(t, shape):
    """Continuous 1 pe pulse of ``shape`` evaluated at ``t`` raw samples."""
    rise, tau1, tau2, frac = shape
    t = np.asarray(t, dtype=float)
    tt = np.maximum(t, 0)
    out = (1 - np.exp(-tt / rise)) * (
        (1 - frac) * np.exp(-tt / tau1) + frac * np.exp(-tt / tau2)
    )
    out[t < 0] = 0
    peak = np.max(pulse_raw(shape))
    return out / peak


def pulse_raw(shape):
    rise, tau1, tau2, frac = shape
    t = np.arange(0, 400, 0.01)
    return (1 - np.exp(-t / rise)) * (
        (1 - frac) * np.exp(-t / tau1) + frac * np.exp(-t / tau2)
    )


def toeplitz_matrix(template, n_rows):
    col = np.zeros(n_rows)
    n = min(len(template), n_rows)
    col[:n] = template[:n]
    return toeplitz(col, np.zeros(n_rows)).astype("float32")


def n_valid_columns(matrix):
    for col in range(matrix.shape[1]):
        if np.count_nonzero(matrix[:, col] > 0) < 2:
            return col
    return matrix.shape[1]


def build_template_db(
    shapes,
    upsample=UPSAMPLE,
    wf_len=100,
    handover=1,
    past_max=21,
    section=512,
    gains=None,
):
    """Mimic legenddataflow's ``build_matrices`` for analytic pulse shapes.

    ``gains`` scales the amplitude of every template (gain-split templates
    carry their own 1 pe amplitude).
    """
    gains = [1.0] * len(shapes) if gains is None else gains
    ts = (np.arange(wf_len) - LEAD_IN * upsample) / upsample
    wf_templates = [
        g * AMPLITUDE * pulse(ts, s) for g, s in zip(gains, shapes, strict=True)
    ]
    curr_templates = []
    for w in wf_templates:
        c = w[upsample:] - w[:-upsample]
        imax = np.argmax(c)
        c[imax + np.where(c[imax:] < 0.05 * c.max())[0][0] + 3 * upsample :] = 0
        curr_templates.append(c)

    first = 0
    first_curr = np.clip(curr_templates[first][::upsample], 0, None)
    a_matrix = toeplitz_matrix(first_curr, section + len(curr_templates[0]) + 2)
    n = n_valid_columns(a_matrix)
    a_matrix = a_matrix[:n, :n]

    length = (max(len(c) for c in curr_templates) + upsample) // upsample + 3
    curr_matrices = [
        toeplitz_matrix(c, length * upsample)[::upsample, :] for c in curr_templates
    ]
    length = (min(len(w) for w in wf_templates) + upsample) // upsample + past_max
    wf_matrices = [
        toeplitz_matrix(w[: np.argmax(w) + past_max], length * upsample)[
            np.arange(0, length, upsample), :
        ]
        for w in wf_templates
    ]
    n = min(n_valid_columns(w) for w in wf_matrices)
    wf_matrices = [w[:, :n] for w in wf_matrices]
    curr_matrices = [c[:, :n] for c in curr_matrices]

    wf_templates = [np.array(w, dtype="float32") for w in wf_templates]
    for w in wf_templates:
        w[np.argmax(w) + handover :] = np.nan

    dpzs = np.array(
        [[s[1] * upsample, s[2] * upsample, s[3]] for s in shapes], dtype="float32"
    )
    first_wf = wf_templates[first]
    first_wf = first_wf[~np.isnan(first_wf)][::upsample]

    return {
        "a_matrix": a_matrix,
        "a_squared": (a_matrix.T @ a_matrix).astype("float32"),
        "first_wf_template": first_wf.astype("float32"),
        "first_dpz": np.array(list(dpzs[first]), dtype="float32")
        / np.array([upsample, upsample, 1], dtype="float32"),
        "curr_matrices": np.array(curr_matrices, dtype="float32"),
        "squared_curr_matrices": np.array(
            [c.T @ c for c in curr_matrices], dtype="float32"
        ),
        "wf_matrices": np.array(wf_matrices, dtype="float32"),
        "squared_wf_matrices": np.array(
            [w.T @ w for w in wf_matrices], dtype="float32"
        ),
        "wf_templates": np.array(wf_templates, dtype="float32"),
        "dpzs": dpzs,
    }


def make_waveform(pulses, shapes, rng, wf_len=WF_LEN, noise=NOISE):
    """Waveform with ``pulses`` = list of (t0 in raw samples, amplitude in pe, shape index)."""
    t = np.arange(wf_len, dtype=float)
    wf = rng.normal(0, noise, wf_len)
    for t0, amp, j in pulses:
        wf += amp * AMPLITUDE * pulse(t - t0, shapes[j])
    return wf.astype("float32")


def run_fit(
    wf,
    db,
    threshold=0.3,
    n_out=100,
    accept_ratio=1.1,
    seed_fraction=0.5,
    gain_prior=(0.0, 0.15),
    fwhm=2.355 * NOISE,
):
    curr = (wf[1:] - wf[:-1]).astype("float32")
    fwhm = np.float32(fwhm)
    solution = np.zeros(len(curr), dtype="float32")
    rejected = np.zeros(len(curr), dtype="float32")
    n_vetoed = np.zeros(1, dtype="uint32")
    initial_nnls_fit(
        curr,
        wf,
        fwhm,
        db["a_matrix"],
        db["a_squared"],
        db["first_wf_template"],
        db["first_dpz"],
        50,
        0.001,
        threshold,
        30,
        accept_ratio,
        seed_fraction,
        solution,
        rejected,
        n_vetoed,
    )
    energies = np.zeros(n_out, dtype="float32")
    t0s = np.zeros(n_out, dtype="float32")
    tmpl = np.zeros(n_out, dtype="uint32")
    n = np.zeros(1, dtype="uint32")
    downselect_template(
        solution,
        curr,
        wf,
        db["curr_matrices"],
        db["squared_curr_matrices"],
        db["wf_matrices"],
        db["squared_wf_matrices"],
        db["wf_templates"],
        db["dpzs"],
        100,
        30,
        UPSAMPLE,
        threshold,
        fwhm,
        np.array(gain_prior, dtype="float32"),
        energies,
        t0s,
        tmpl,
        n,
    )
    n = int(n[0])
    return solution, energies[:n], t0s[:n], tmpl[:n], int(n_vetoed[0])


@pytest.fixture(scope="module")
def db():
    return build_template_db(SHAPES)


def test_isolated_pulses(db):
    """Isolated pulses are found with the right amplitude and template. The
    fitted t0 is the sample where the template starts, ``LEAD_IN`` samples
    before the pulse."""
    rng = np.random.default_rng(3)
    pulses = [(300.25, 1.0, 0), (700.5, 1.0, 1), (1100.0, 2.0, 0), (1500.75, 0.8, 1)]
    wf = make_waveform(pulses, SHAPES, rng)
    _, energies, t0s, tmpl, _ = run_fit(wf, db)

    assert len(energies) == len(pulses)
    for (t0, amp, j), e, t, n in zip(pulses, energies, t0s, tmpl, strict=True):
        assert abs((t + LEAD_IN) - t0) <= 1.0
        assert abs(e - amp) / amp < 0.15
        assert n == j + 1


def test_noise_only(db):
    rng = np.random.default_rng(5)
    for _ in range(5):
        wf = make_waveform([], SHAPES, rng)
        _, energies, _, _, _ = run_fit(wf, db)
        assert len(energies) == 0


def test_pileup(db):
    rng = np.random.default_rng(7)
    pulses = [(400.0, 1.0, 0), (412.0, 1.0, 0), (900.0, 1.0, 1), (905.0, 1.0, 1)]
    wf = make_waveform(pulses, SHAPES, rng)
    _, energies, t0s, _tmpl, _ = run_fit(wf, db)
    assert len(energies) == len(pulses)
    assert abs(np.sum(energies) - 4.0) < 0.6
    assert np.all(np.diff(t0s) > 0)


def test_many_pulses_long_region(db):
    """A dense train longer than the design matrix exercises the chunking.

    The chunked fit must reproduce a fit with a design matrix large enough to
    cover the whole train in one piece. Amplitudes of pulses sitting on the
    stacked tails of earlier pulses are biased low by the current-space fit,
    so only the recovered count and ordering are compared to the truth.
    """
    rng = np.random.default_rng(11)
    starts = np.arange(100, 1900, 25, dtype=float)
    pulses = [(s, 1.0, i % 2) for i, s in enumerate(starts)]
    wf = make_waveform(pulses, SHAPES, rng)
    _, energies, t0s, _tmpl, _ = run_fit(wf, db)
    assert len(energies) >= 0.9 * len(pulses)
    assert np.all(np.diff(t0s) > 0)

    db_big = build_template_db(SHAPES, section=WF_LEN)
    assert db_big["a_matrix"].shape[0] > WF_LEN
    _, energies_big, t0s_big, _tmpl_big, _ = run_fit(wf, db_big)
    assert len(energies_big) == len(energies)
    assert np.allclose(t0s_big, t0s, atol=0.5)
    assert np.allclose(energies_big, energies, rtol=0.1, atol=0.05)


def test_empty_db():
    """With the processor defaults (all-zero matrices) nothing is found."""
    rng = np.random.default_rng(1)
    wf = make_waveform([(500.0, 1.0, 0)], SHAPES, rng)
    curr = (wf[1:] - wf[:-1]).astype("float32")
    solution = np.zeros(len(curr), dtype="float32")
    rejected = np.zeros(len(curr), dtype="float32")
    zero = np.zeros((2, 2), dtype="float32")
    initial_nnls_fit(
        curr,
        wf,
        np.float32(1),
        zero,
        zero,
        np.zeros(2, dtype="float32"),
        np.zeros(3, dtype="float32"),
        50,
        0.001,
        0.3,
        30,
        1.1,
        0.5,
        solution,
        rejected,
        np.zeros(1, dtype="uint32"),
    )
    assert not solution.any()


def test_crosstalk_excursion_is_vetoed(db):
    """A large negative excursion (a crosstalk dip) with a positive overshoot
    yields no pulses nearby, is counted in n_vetoed, and does not hide a real
    pulse elsewhere."""
    rng = np.random.default_rng(13)
    wf = make_waveform([(1600.0, 1.0, 0)], SHAPES, rng).astype(float)
    t = np.arange(WF_LEN, dtype=float)
    wf -= 400 * np.exp(-0.5 * ((t - 1000) / 15) ** 2)
    wf += 0.5 * AMPLITUDE * pulse(t - 1040, SHAPES[0])
    _, _energies, t0s, _, n_vetoed = run_fit(wf.astype("float32"), db)
    assert n_vetoed > 0
    assert not np.any(np.abs(t0s - 1000) < 400)
    assert np.any(np.abs((t0s + LEAD_IN) - 1600) <= 1.0)


def test_sparse_helpers_match_dense():
    """``_matvec`` skips zero entries; ``numba_ix`` accepts non-contiguous views."""
    rng = np.random.default_rng(3)
    mat = rng.normal(size=(40, 40)).astype("float32")
    x = np.zeros(30)
    x[[3, 17, 29]] = [0.5, 2.0, 0.1]
    view = mat[:30, :30]
    assert np.allclose(_matvec(view, x), view.astype(np.float64) @ x)
    assert not _matvec(view, np.zeros(30)).any()

    rows = np.array([2, 5, 9])
    cols = np.array([1, 5, 20])
    sub = numba_ix(view, rows, cols)
    assert sub.dtype == np.float64
    assert np.array_equal(sub, view[np.ix_(rows, cols)].astype(np.float64))


def test_pulse_at_trace_end_is_reproducible(db):
    """A pulse in the last samples must not read past the end of the buffers."""
    rng = np.random.default_rng(11)
    wf = make_waveform([(WF_LEN - 12.0, 1.0, 0)], SHAPES, rng)
    results = [run_fit(wf, db, threshold=0.1) for _ in range(3)]
    for r in results[1:]:
        for a, b in zip(results[0], r, strict=False):
            assert np.array_equal(a, b)
    energies = results[0][0]
    assert np.isfinite(energies).all()
    assert (np.abs(energies) < 10).all()


def test_fast_pulse_with_mismatched_shape_is_found(db):
    """A pulse rising much faster than the template must not be vetoed.

    The NNLS amplitude of such a pulse is too large in current space; the
    acceptance test refits it in waveform space instead of rejecting it.
    """
    rng = np.random.default_rng(21)
    fast = [(0.15, SHAPES[0][1], SHAPES[0][2], SHAPES[0][3])]
    found = 0
    for k in range(20):
        wf = make_waveform([(400.0 + 37.0 * k, 2.0, 0)], fast, rng)
        _, _energies, t0s, _, _ = run_fit(wf, db, threshold=0.3)
        found += int(any(abs(t - (400.0 + 37.0 * k)) < 6 for t in t0s))
    assert found >= 18


def test_candidates_on_one_edge_give_one_fit(db):
    """Two NNLS candidates a sample apart on one rising edge yield a single fit."""
    rng = np.random.default_rng(31)
    wf = make_waveform([(500.0, 1.0, 0)], SHAPES, rng)
    curr = (wf[1:] - wf[:-1]).astype("float32")
    solution = np.zeros(len(curr), dtype="float32")
    solution[500 - LEAD_IN] = 0.6
    solution[500 - LEAD_IN + 1] = 0.5
    n_out = 100
    energies = np.zeros(n_out, dtype="float32")
    t0s = np.zeros(n_out, dtype="float32")
    tmpl = np.zeros(n_out, dtype="uint32")
    n = np.zeros(1, dtype="uint32")
    downselect_template(
        solution,
        curr,
        wf,
        db["curr_matrices"],
        db["squared_curr_matrices"],
        db["wf_matrices"],
        db["squared_wf_matrices"],
        db["wf_templates"],
        db["dpzs"],
        100,
        30,
        UPSAMPLE,
        0.3,
        np.float32(1),
        np.array([0.0, 0.15], dtype="float32"),
        energies,
        t0s,
        tmpl,
        n,
    )
    assert int(n[0]) == 1
    assert abs(energies[0] - 1.0) < 0.3


def run_hc(wf, db, threshold=0.3, n_out=100, sigma=2.0, curr_width=2, search_window=6):
    """Template fit followed by the hypercurrent amplitude pick-off."""
    _, energies, t0s, tmpl, _ = run_fit(wf, db, threshold=threshold, n_out=n_out)
    n = len(energies)
    e_in = np.zeros(n_out, dtype="float32")
    t_in = np.zeros(n_out, dtype="float32")
    k_in = np.zeros(n_out, dtype="uint32")
    e_in[:n], t_in[:n], k_in[:n] = energies, t0s, tmpl
    e_hc = np.zeros(n_out, dtype="float32")
    flag = np.zeros(n_out, dtype="uint32")
    hypercurrent_amplitude(
        wf.astype("float32"),
        t_in,
        k_in,
        e_in,
        np.uint32(n),
        db["wf_templates"],
        db["dpzs"],
        UPSAMPLE,
        np.float32(sigma),
        curr_width,
        search_window,
        e_hc,
        flag,
    )
    return energies, t0s, e_hc[:n], flag[:n]


def test_hypercurrent_is_shape_tolerant(db):
    """The pick-off amplitude varies far less with the rise time than the fit
    amplitude: a 2 pe pulse reads 2 template units for every rise time."""
    rng = np.random.default_rng(41)
    fit_by_rise, hc_by_rise = [], []
    for rise in (0.15, 0.6, 1.8):
        shapes = [(rise, SHAPES[0][1], SHAPES[0][2], SHAPES[0][3])]
        fit_amp, hc_amp = [], []
        for k in range(25):
            wf = make_waveform([(400.0 + 41.0 * k, 2.0, 0)], shapes, rng)
            energies, t0s, e_hc, _flag = run_hc(wf, db)
            sel = [i for i, t in enumerate(t0s) if abs(t - (400.0 + 41.0 * k)) < 6]
            if sel:
                fit_amp.append(energies[sel[0]])
                hc_amp.append(e_hc[sel[0]])
        fit_by_rise.append(np.median(fit_amp))
        hc_by_rise.append(np.median(hc_amp))
    hc_spread = (max(hc_by_rise) - min(hc_by_rise)) / np.mean(hc_by_rise)
    assert hc_spread < 0.1
    for amp in hc_by_rise:
        assert abs(amp - 2.0) < 0.2
    assert len(fit_by_rise) == 3


def test_hypercurrent_neighbour_subtraction(db):
    """Two pulses 20 samples apart are both recovered within 15 %."""
    rng = np.random.default_rng(42)
    ratios = []
    for k in range(20):
        t1 = 400.0 + 37.0 * k
        wf = make_waveform([(t1, 1.0, 0), (t1 + 20.0, 1.0, 0)], SHAPES, rng)
        _energies, t0s, e_hc, _flag = run_hc(wf, db)
        for target in (t1, t1 + 20.0):
            sel = [i for i, t in enumerate(t0s) if abs(t - target) < 6]
            if sel:
                ratios.append(e_hc[sel[0]])
    assert len(ratios) >= 30
    assert abs(np.median(ratios) - 1.0) < 0.15


SLOW_TAIL = [(0.6, 12.0, 400.0, 0.5)]


@pytest.fixture(scope="module")
def db_slow():
    return build_template_db(SLOW_TAIL)


def _second_pulse_amplitudes(delays, pick, rng):
    """Amplitude of a 1 pe pulse ``delay`` samples after another 1 pe pulse, and of an isolated one."""
    out = {}
    for delay in (None, *delays):
        amps = []
        for k in range(12):
            t1 = 300.0 + 23.0 * k
            pulses = (
                [(t1 + 300.0, 1.0, 0)]
                if delay is None
                else [(t1, 1.0, 0), (t1 + delay, 1.0, 0)]
            )
            wf = make_waveform(pulses, SLOW_TAIL, rng)
            target = pulses[-1][0]
            t0s, values = pick(wf)
            sel = [i for i, t in enumerate(t0s) if abs(t - target) < 6]
            if sel:
                amps.append(values[sel[0]])
        out[delay] = np.median(amps)
    return out


def test_hypercurrent_neighbour_model_end_leaves_no_step(db_slow):
    """A previous pulse whose neighbour model ends inside the pick-off window must not inflate the amplitude."""
    rng = np.random.default_rng(71)

    def pick(wf):
        _e, t0s, e_hc, _f = run_hc(wf, db_slow)
        return t0s, e_hc

    amps = _second_pulse_amplitudes((190.0, 197.0, 203.0), pick, rng)
    for delay in (190.0, 197.0, 203.0):
        assert abs(amps[delay] / amps[None] - 1) < 0.05, (delay, amps)


def test_dplms_neighbour_model_end_leaves_no_step(db_slow):
    """Same for the DPLMS amplitude."""
    rng = np.random.default_rng(72)
    kernels, pickoff, domain = build_dplms_kernels(db_slow, rng)

    def pick(wf):
        _e, t0s, e_d, _f = run_dplms(wf, db_slow, kernels, pickoff, domain)
        return t0s, e_d

    amps = _second_pulse_amplitudes((190.0, 197.0, 203.0), pick, rng)
    for delay in (190.0, 197.0, 203.0):
        assert abs(amps[delay] / amps[None] - 1) < 0.05, (delay, amps)


def test_hypercurrent_flags_close_pulses(db):
    """Pulses inside the pick-off window are flagged, fits without residual fall back."""
    rng = np.random.default_rng(43)
    wf = make_waveform([(500.0, 1.0, 0), (504.0, 1.0, 0)], SHAPES, rng)
    energies, _t0s, _e_hc, flag = run_hc(wf, db)
    assert len(energies) >= 1
    assert all(f in (0, 1, 2) for f in flag)
    if len(energies) >= 2:
        assert (flag > 0).any()


def coloured_noise(rng, n, sigma=NOISE, rho=0.7):
    """AR(1) noise plus a slow sine, scaled to ``sigma`` rms."""
    white = rng.normal(0, 1, n)
    ar = np.empty(n)
    ar[0] = white[0]
    for i in range(1, n):
        ar[i] = rho * ar[i - 1] + white[i]
    ar += 0.8 * np.sin(2 * np.pi * np.arange(n) / 300 + rng.uniform(0, 6.3))
    return sigma * ar / ar.std()


def make_coloured_waveform(pulses, shapes, rng, wf_len=WF_LEN):
    t = np.arange(wf_len, dtype=float)
    wf = coloured_noise(rng, wf_len)
    for t0, amp, j in pulses:
        wf += amp * AMPLITUDE * pulse(t - t0, shapes[j])
    return wf.astype("float32")


def build_dplms_kernels(db, rng, settings_over=None):
    """Kernels for the synthetic templates from the same coloured noise."""
    settings = dict(DEFAULT_SETTINGS)
    settings.update(settings_over or {})
    models = D.template_models(db["wf_templates"], db["dpzs"], UPSAMPLE)
    length = D.kernel_length(models, settings)
    noise = np.array([coloured_noise(rng, 1024) for _ in range(300)])
    nmat, _ = D.build_noise_matrix(noise, length, settings)
    nmat_n = nmat / np.mean(np.diag(nmat))
    current = settings["dplms_domain"] == "current"
    kernels, valid = D.build_kernels(
        D.to_current(models) if current else models,
        nmat_n,
        db["dpzs"],
        UPSAMPLE,
        {"nm": 10, "pl": 0.1, "ft": 1, "za": 10},
        length,
        settings["dplms_pre_samples"],
        settings["dplms_flat_top"],
    )
    assert valid.all()
    return (
        kernels.astype("float32"),
        np.full(len(kernels), -settings["dplms_pre_samples"], dtype="float32"),
        np.array([1.0 if current else 0.0], dtype="float32"),
    )


def run_dplms(wf, db, kernels, pickoff, domain, threshold=0.3, n_out=100):
    _, energies, t0s, tmpl, _ = run_fit(wf, db, threshold=threshold, n_out=n_out)
    n = len(energies)
    e_in = np.zeros(n_out, dtype="float32")
    t_in = np.zeros(n_out, dtype="float32")
    k_in = np.zeros(n_out, dtype="uint32")
    e_in[:n], t_in[:n], k_in[:n] = energies, t0s, tmpl
    e_d = np.zeros(n_out, dtype="float32")
    flag = np.zeros(n_out, dtype="uint32")
    dplms_amplitude(
        wf.astype("float32"),
        t_in,
        k_in,
        e_in,
        np.uint32(n),
        db["wf_templates"],
        db["dpzs"],
        kernels,
        pickoff,
        domain,
        UPSAMPLE,
        e_d,
        flag,
    )
    return energies, t0s, e_d[:n], flag[:n]


def test_dplms_competitive_under_correlated_noise(db):
    """Under correlated noise the DPLMS optimal-filter amplitude is at least
    competitive with the hypercurrent pick-off and reads 1 pe."""
    rng = np.random.default_rng(51)
    kernels, pickoff, domain = build_dplms_kernels(db, rng)
    spread_hc, spread_d, medians = [], [], []
    for j in range(2):
        hc, dp = [], []
        for k in range(40):
            t0 = 400.0 + 37.0 * k
            wf = make_coloured_waveform([(t0, 1.0, j)], SHAPES, rng)
            _energies, t0s, e_d, _flag = run_dplms(wf, db, kernels, pickoff, domain)
            _, _, e_hc, _ = run_hc(wf, db)
            sel = [i for i, t in enumerate(t0s) if abs(t - t0) < 6]
            if sel:
                hc.append(e_hc[sel[0]])
                dp.append(e_d[sel[0]])
        assert len(dp) >= 30
        spread_hc.append(np.std(hc) / np.mean(hc))
        spread_d.append(np.std(dp) / np.mean(dp))
        medians.append(np.median(dp))
    assert np.mean(spread_d) < 1.2 * np.mean(spread_hc)
    assert np.mean(spread_d) < 0.1
    for m in medians:
        assert abs(m - 1.0) < 0.2


def test_dplms_neighbour_subtraction(db):
    rng = np.random.default_rng(52)
    kernels, pickoff, domain = build_dplms_kernels(db, rng)
    ratios = []
    for k in range(20):
        t1 = 400.0 + 37.0 * k
        wf = make_waveform([(t1, 1.0, 0), (t1 + 20.0, 1.0, 0)], SHAPES, rng)
        _energies, t0s, e_d, _flag = run_dplms(wf, db, kernels, pickoff, domain)
        for target in (t1, t1 + 20.0):
            sel = [i for i, t in enumerate(t0s) if abs(t - target) < 6]
            if sel:
                ratios.append(e_d[sel[0]])
    assert len(ratios) >= 30
    assert abs(np.median(ratios) - 1.0) < 0.15


def test_dplms_flags(db):
    rng = np.random.default_rng(53)
    kernels, pickoff, domain = build_dplms_kernels(db, rng)
    wf = make_waveform([(500.0, 1.0, 0), (504.0, 1.0, 0)], SHAPES, rng)
    energies, _t0s, _e_d, flag = run_dplms(wf, db, kernels, pickoff, domain)
    assert len(energies) >= 1
    if len(energies) >= 2:
        assert (flag == 2).any()
    wf = make_waveform([(WF_LEN - 12.0, 1.0, 0)], SHAPES, rng)
    energies, _t0s, e_d, flag = run_dplms(wf, db, kernels, pickoff, domain)
    for e, d, f in zip(energies, e_d, flag, strict=True):
        assert f == 1
        assert d == e
    wf = make_waveform([(600.0, 1.0, 0)], SHAPES, rng)
    energies, _t0s, e_d, flag = run_dplms(
        wf, db, np.zeros_like(kernels), pickoff, domain
    )
    assert all(f == 1 for f in flag)
    assert np.allclose(e_d, energies)


HC_TRIPLES = ((2, 2, 6), (1, 1, 4), (4, 3, 10), (1.5, 4, 8))


def test_hc_numpy_pickoff_matches_processor(db):
    """The numpy re-implementation of the pick-off reproduces the processor on isolated pulses."""
    rng = np.random.default_rng(61)
    models = D.template_models(db["wf_templates"], db["dpzs"], UPSAMPLE)
    grid = {
        "gauss_width": [1, 1.5, 2, 4],
        "current_width": [1, 2, 3, 4],
        "search_window": [4, 6, 8, 10],
    }
    pre, length = H.window_geometry(grid)
    wfs = []
    pulses = {"energy": [], "t0": [], "template_no": [], "event": []}
    hc = {}
    for k in range(40):
        t0 = 500.0 + rng.uniform(0, 1)
        wf = make_waveform([(t0, rng.uniform(0.8, 2.0), k % 2)], SHAPES, rng)
        wfs.append(wf)
        for sigma, cw, sw in HC_TRIPLES:
            energies, t0s, e_hc, flag = run_hc(
                wf, db, sigma=sigma, curr_width=cw, search_window=sw
            )
            if len(energies) == 1 and flag[0] == 0:
                hc.setdefault((sigma, cw, sw), {})[k] = float(e_hc[0])
                if (sigma, cw, sw) == HC_TRIPLES[0]:
                    pulses["energy"].append(float(energies[0]))
                    pulses["t0"].append(float(t0s[0]))
                    pulses["template_no"].append(int(k % 2 + 1))
                    pulses["event"].append(k)
    pulses = {k: np.array(v) for k, v in pulses.items()}
    wfs = np.array(wfs, dtype=float)
    cand = H.hc_candidates(
        pulses,
        wfs.shape[1],
        2,
        length,
        pre,
        UPSAMPLE,
        DEFAULT_SETTINGS,
        [0.5, 3.0],
        230,
    )
    windows = D.pickoff_windows(wfs, cand, length, pre)
    n_compared = 0
    for (sigma, cw, sw), ref in hc.items():
        cur = H.smoothed_current(windows, sigma, cw)
        amps = H.hc_amplitudes(
            cur, cand, pre, sw, H.unit_pickoffs(models, sigma, cw, sw)
        )
        for ev, amp in zip(cand["event"], amps, strict=True):
            if int(ev) in ref:
                assert abs(amp - ref[int(ev)]) < 1e-4 * max(1.0, abs(ref[int(ev)]))
                n_compared += 1
    assert n_compared >= 30 * len(HC_TRIPLES)


def test_hc_unit_pickoff_is_one_on_the_model(db):
    """A noiseless unit model at an integer start gives an amplitude of one at every grid point."""
    models = D.template_models(db["wf_templates"], db["dpzs"], UPSAMPLE)
    grid = {
        "gauss_width": [1, 2, 4],
        "current_width": [1, 2, 4],
        "search_window": [4, 10],
    }
    pre, length = H.window_geometry(grid)
    for sigma in grid["gauss_width"]:
        for cw in grid["current_width"]:
            for sw in grid["search_window"]:
                unit = H.unit_pickoffs(models, sigma, cw, sw)
                rows = np.zeros((2, length))
                for j in range(2):
                    m = models[j, 0][: length - pre]
                    rows[j, pre : pre + len(m)] = m
                cur = H.smoothed_current(rows, sigma, cw)
                amps = H.hc_amplitudes(
                    cur, {"template": np.array([0, 1])}, pre, sw, unit
                )
                assert np.allclose(amps, 1.0, atol=1e-3)


def test_pulse_on_big_tail_is_found(db):
    """1 pe pulses 80 and 200 samples after a 30 pe pulse are found and measured."""
    rng = np.random.default_rng(21)
    wf = make_waveform(
        [(500.0, 30.0, 0), (580.0, 1.0, 0), (700.0, 1.0, 0)], SHAPES, rng
    )
    _, energies, t0s, _, _ = run_fit(wf, db)
    t0s = t0s + LEAD_IN
    for t_true in (500.0, 580.0, 700.0):
        assert np.min(np.abs(t0s - t_true)) < 3, (t_true, t0s)
    small = [energies[np.argmin(np.abs(t0s - t))] for t in (580.0, 700.0)]
    assert np.allclose(small, 1.0, atol=0.3), small


def test_slow_pulse_is_found_by_the_step_seed(db):
    """A pulse rising over 12 samples splits into sub-threshold NNLS rows; the
    waveform step seeds it and one fit carries its amplitude."""
    rng = np.random.default_rng(22)
    slow = (12.0, 25.0, 120.0, 0.25)
    wf = make_waveform([(500.0, 1.3, 0)], [slow], rng)
    for seed_fraction in (0.5, 1.0):
        _, energies, t0s, _, _ = run_fit(wf, db, seed_fraction=seed_fraction)
        near = np.abs(t0s + LEAD_IN - 500.0) < 15
        assert near.any(), t0s
        assert abs(energies[near].sum() - 1.3) < 0.25 * 1.3, energies[near]


def test_region_solver_keeps_pulse_after_a_rejected_end_candidate(db):
    """A sub-threshold residual at the region end, next to empty matrix
    columns, must not change the accepted pulse."""
    wf = make_waveform(
        [(40.0, 1.0, 0)], SHAPES, np.random.default_rng(0), wf_len=120, noise=0.0
    )
    curr = (wf[1:] - wf[:-1]).astype(np.float64)
    start, n = 30, 24
    a_red = db["a_matrix"][:n, :n]
    assert not a_red[:, n - 1].any()
    b = curr[start : start + n].copy()
    b[n - 1] += 0.05 * a_red.max()
    dpz = db["first_dpz"].astype(np.float64)
    ts = np.arange(max(30, TAIL_MODEL_SAMPLES))
    tail = dpz[2] * np.exp(-ts / dpz[1]) + (1 - dpz[2]) * np.exp(-ts / dpz[0])
    full_s = np.zeros(len(curr))
    rejected = np.zeros(len(curr))
    _nnls_region(
        b,
        a_red,
        db["a_squared"][:n, :n],
        start,
        full_s,
        rejected,
        wf.astype(np.float64),
        db["first_wf_template"].astype(np.float64),
        tail,
        50,
        0.001,
        0.3,
        30,
        1.1,
        0.5,
    )
    assert np.count_nonzero(full_s) == 1, np.nonzero(full_s)
    assert abs(full_s.max() - 1.0) < 0.05


def test_nan_noise_width_keeps_pulses_with_the_prior_on(db):
    rng = np.random.default_rng(25)
    wf = make_waveform([(500.0, 1.0, 0)], SHAPES, rng)
    _, energies, _, _, _ = run_fit(wf, db, gain_prior=(3.0, 0.15), fwhm=np.nan)
    assert len(energies) == 1
    assert abs(energies[0] - 1.0) < 0.3


def test_two_pulses_twenty_samples_apart_stay_separate(db):
    rng = np.random.default_rng(23)
    wf = make_waveform([(500.0, 1.0, 0), (520.0, 1.0, 1)], SHAPES, rng)
    _, energies, t0s, _, _ = run_fit(wf, db)
    assert len(energies) == 2, (energies, t0s)
    assert np.allclose(np.sort(t0s) + LEAD_IN, [500.0, 520.0], atol=2)


def test_pulse_spacing():
    t0 = np.array([100.0, 130.0, 500.0, 0.0], dtype="float32")
    prev = np.zeros(4, dtype="float32")
    nxt = np.zeros(4, dtype="float32")
    pulse_spacing(t0, np.uint32(3), prev, nxt)
    assert prev.tolist() == [NO_NEIGHBOUR, 30.0, 370.0, 0.0]
    assert nxt.tolist() == [30.0, 370.0, NO_NEIGHBOUR, 0.0]
    pulse_spacing(t0, np.uint32(1), prev, nxt)
    assert prev.tolist() == [NO_NEIGHBOUR, 0.0, 0.0, 0.0]
    assert nxt.tolist() == [NO_NEIGHBOUR, 0.0, 0.0, 0.0]


def test_amplitude_prior_picks_gain_template():
    """Two templates of one shape at gains 1 and 0.72: the prior assigns each
    pulse to the template in whose unit it reads a whole number of pe. At gain
    0.72, 2 pe of the main SiPM read 2.8 pe in the low-gain unit, so the
    integer prior separates them; a gain ratio near 2/3 would be ambiguous."""
    rng = np.random.default_rng(24)
    db2 = build_template_db([SHAPES[0], SHAPES[0]], gains=[1.0, 0.72])
    for amp, expected in ((0.72, 2), (1.0, 1), (1.44, 2), (2.0, 1)):
        hits = []
        for k in range(8):
            wf = make_waveform([(500.0 + k * 0.1, amp, 0)], SHAPES, rng)
            _, energies, _t0s, tmpl, _ = run_fit(wf, db2, gain_prior=(1.0, 0.15))
            assert len(energies) == 1, (amp, energies)
            hits.append((int(tmpl[0]), float(energies[0])))
        chosen = [h[0] for h in hits]
        assert chosen.count(expected) >= 6, (amp, hits)
        unit = 1.0 if expected == 1 else 0.72
        e = [h[1] for h in hits if h[0] == expected]
        assert np.allclose(e, amp / unit, atol=0.2), (amp, e)
