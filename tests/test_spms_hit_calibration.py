"""Tests of the SiPM hit-tier pe calibration and per-template thresholds."""

from __future__ import annotations

import logging
import pickle
import sys

import awkward as ak
import lh5
import numpy as np
import pytest
import yaml
from legenddataflowscripts.utils import convert_dict_np_to_float
from lgdo.types import Array, Table, VectorOfVectors
from matplotlib import pyplot as plt
from pygama.hit.build_hit import _reorder_table_operations

from legenddataflow.scripts.par.spms.dsp import template as T
from legenddataflow.scripts.par.spms.hit.calibrate import (
    DEFAULT_SETTINGS,
    calibrate_spm_channel,
    find_hit_threshold,
    par_spms_hit_calibration,
    peak_top,
)
from legenddataflow.scripts.par.spms.pulser import file_key, pulser_rows
from legenddataflow.scripts.par.spms.thresholds import threshold_from_spectrum

LOG = logging.getLogger("test")
DSP_THRESHOLD = 0.1


def spectrum(rng, n, gain=1.0, noise_fraction=0.25):
    """
    Isolated-pulse energies of one template: noise tail, dark plateau, pe peaks.

    Parameters
    ----------
    rng : numpy.random.Generator
        Random number generator.
    n : int
        Number of pulses.
    gain : float, optional
        Position of the 1 pe peak.
    noise_fraction : float, optional
        Fraction of pulses in the noise tail above ``DSP_THRESHOLD``.

    Returns
    -------
    numpy.ndarray
        Pulse energies, none below ``DSP_THRESHOLD``.
    """
    n_noise = int(noise_fraction * n)
    n_dark = int(0.08 * n)
    n_2pe = int(0.12 * n)
    n_1pe = n - n_noise - n_dark - n_2pe
    parts = [
        DSP_THRESHOLD + rng.exponential(0.06, n_noise),
        rng.uniform(DSP_THRESHOLD, 0.8 * gain, n_dark),
        rng.normal(gain, 0.07 * gain, n_1pe),
        rng.normal(2 * gain, 0.10 * gain, n_2pe),
    ]
    e = np.concatenate(parts)
    return np.clip(e, DSP_THRESHOLD, None)


def make_channel(n_events=4000, seed=1, n2=None, noise2=0.0, gain2=0.85):
    """
    Isolated pulses of one SiPM channel with two templates.

    Parameters
    ----------
    n_events : int, optional
        Number of events.
    seed : int, optional
        Seed of the random number generator.
    n2 : int, optional
        Largest number of template-2 pulses; the others become template 1.
    noise2 : float, optional
        Fraction of template-2 pulses in the noise tail.
    gain2 : float, optional
        Position of the template-2 1 pe peak; template 1 has it at 1.

    Returns
    -------
    tuple of lgdo.types.VectorOfVectors
        Energy, template number and t0 of the pulses of each event.
    """
    rng = np.random.default_rng(seed)
    counts = rng.poisson(2, n_events) + 1
    total = int(counts.sum())
    tmpl = rng.choice([1, 2], total)
    if n2 is not None:
        idx2 = np.where(tmpl == 2)[0]
        tmpl[idx2[n2:]] = 1
    e = np.empty(total)
    e[tmpl == 1] = spectrum(rng, int((tmpl == 1).sum()))
    e[tmpl == 2] = spectrum(
        rng, int((tmpl == 2).sum()), gain=gain2, noise_fraction=noise2
    )
    gaps = DEFAULT_SETTINGS["separation_threshold"] + 50 + rng.uniform(0, 100, total)
    t0 = np.concatenate([np.cumsum(g) for g in np.split(gaps, np.cumsum(counts)[:-1])])
    unflat = lambda x: ak.unflatten(x, counts)
    return (
        VectorOfVectors(unflat(e)),
        VectorOfVectors(unflat(tmpl.astype(np.int32))),
        VectorOfVectors(unflat(t0)),
    )


def test_shared_threshold_dsp_shape():
    rng = np.random.default_rng(3)
    energies = np.concatenate(
        [
            0.1 + rng.exponential(0.05, 4000),
            rng.uniform(0.1, 1.5, 600),
            rng.normal(1.0, 0.08, 300),
        ]
    )
    res = threshold_from_spectrum(
        energies,
        start=0.1,
        stop=1.5,
        bin_width=0.02,
        plateau_range=[0.4, 0.8],
        rise_factor=5.0,
        safety_factor=0.9,
        limits=(0.1, 1.0),
        default=0.3,
        peak_min=0.6,
        log=LOG,
    )
    assert res["edge_visible"]
    assert 0.15 < res["threshold"] < 0.5
    assert res["threshold"] < res["valley"] < 1.0
    thr, valley, limits = T.find_threshold(energies, T.DEFAULT_SETTINGS, LOG)
    assert thr == res["threshold"]
    assert valley == res["valley"]
    assert limits == (0.1, 1.0)


def test_shared_threshold_hit_shape():
    rng = np.random.default_rng(4)
    peak1 = {"mu": 1.0, "sigma": 0.07}
    energies = spectrum(rng, 5000)
    out = find_hit_threshold(energies, DSP_THRESHOLD, peak1, DEFAULT_SETTINGS, LOG)
    assert out["rethresholded"]
    assert out["threshold_mode"] == "valley"
    assert out["threshold_edge"] <= 0.6
    assert DSP_THRESHOLD < out["threshold"] < 1.0 - 3 * 0.07
    assert out["threshold"] == round(0.9 * out["threshold_valley"], 2)
    assert out["threshold_limits"] == [DSP_THRESHOLD, 1.0 - 3 * 0.07]

    edge_settings = dict(DEFAULT_SETTINGS, threshold_mode="edge")
    edge = find_hit_threshold(energies, DSP_THRESHOLD, peak1, edge_settings, LOG)
    assert edge["threshold_mode"] == "edge"
    assert edge["threshold"] == round(0.9 * edge["threshold_edge"], 2)
    assert DSP_THRESHOLD < edge["threshold"] < out["threshold"]

    quiet = find_hit_threshold(
        spectrum(rng, 5000, noise_fraction=0.0),
        DSP_THRESHOLD,
        peak1,
        DEFAULT_SETTINGS,
        LOG,
    )
    assert not quiet["noise_edge_visible"]
    assert not quiet["rethresholded"]
    assert quiet["threshold"] == DSP_THRESHOLD


def test_calibrate_channel_rethresholds_per_template():
    energy, tmpl, t0 = make_channel()
    hit_dict, results = calibrate_spm_channel(energy, tmpl, t0, LOG, DEFAULT_SETTINGS)
    assert results["dsp_threshold"] == DSP_THRESHOLD
    r1, r2 = results["template_1"], results["template_2"]
    assert r1["valid"]
    assert r1["rethresholded"]
    mu, sigma = r1["peaks"][1]["mu"], r1["peaks"][1]["sigma"]
    assert DSP_THRESHOLD < r1["threshold"] < mu - 3 * sigma
    assert np.isclose(r1["threshold_pe"], r1["threshold"] * r1["slope"] + r1["offset"])
    assert r2["valid"]
    assert not r2["rethresholded"]
    assert r2["threshold"] == DSP_THRESHOLD
    assert set(hit_dict) == {"energy_in_pe_fit", "is_valid_hit_fit"}
    assert hit_dict["is_valid_hit_fit"]["expression"] == (
        "energy_in_pe_fit > (ak.where(template_no==1, c1, 0) "
        "+ ak.where(template_no==2, c2, 0))"
    )
    assert hit_dict["is_valid_hit_fit"]["parameters"] == {
        "c1": r1["threshold_pe"],
        "c2": r2["threshold_pe"],
    }
    assert set(hit_dict["energy_in_pe_fit"]["parameters"]) == {"a1", "b1", "a2", "b2"}


def test_fallback_template_uses_mean_threshold():
    """A template whose calibration fails takes the hit threshold in pe of
    the calibrated template, not the DSP threshold."""
    energy, tmpl, t0 = make_channel(n2=100)
    _, results = calibrate_spm_channel(energy, tmpl, t0, LOG, DEFAULT_SETTINGS)
    r1, r2 = results["template_1"], results["template_2"]
    assert not r2["valid"]
    assert r2["method"] == "fallback_mean"
    assert not r2["rethresholded"]
    assert r1["rethresholded"]
    assert np.isclose(r2["threshold_pe"], r1["threshold_pe"])
    assert r2["threshold"] > DSP_THRESHOLD


def test_is_valid_hit_expression_evaluates_jagged():
    energy, tmpl, t0 = make_channel(n_events=500)
    hit_dict, results = calibrate_spm_channel(energy, tmpl, t0, LOG, DEFAULT_SETTINGS)
    ops = {
        "is_valid_hit_fit": hit_dict["is_valid_hit_fit"],
        "energy_in_pe_fit": hit_dict["energy_in_pe_fit"],
    }
    assert list(_reorder_table_operations(ops)) == [
        "energy_in_pe_fit",
        "is_valid_hit_fit",
    ]

    tbl = Table(col_dict={"energy": energy, "template_no": tmpl})
    npe = tbl.eval(
        hit_dict["energy_in_pe_fit"]["expression"],
        hit_dict["energy_in_pe_fit"]["parameters"],
    )
    tbl.add_column("energy_in_pe_fit", npe)
    flag = tbl.eval(
        hit_dict["is_valid_hit_fit"]["expression"],
        hit_dict["is_valid_hit_fit"]["parameters"],
    )
    flag = ak.flatten(flag.view_as("ak"))
    e = np.asarray(ak.flatten(energy.view_as("ak")))
    t = np.asarray(ak.flatten(tmpl.view_as("ak")))
    thr = np.array([results[f"template_{k}"]["threshold_pe"] for k in (1, 2)])[t - 1]
    a = np.array([results[f"template_{k}"]["slope"] for k in (1, 2)])[t - 1]
    b = np.array([results[f"template_{k}"]["offset"] for k in (1, 2)])[t - 1]
    expected = e * a + b > thr
    assert np.array_equal(np.asarray(flag), expected)
    assert 0 < expected.mean() < 1


def test_results_serialisable():
    energy, tmpl, t0 = make_channel(n_events=1000)
    hit_dict, results = calibrate_spm_channel(energy, tmpl, t0, LOG, DEFAULT_SETTINGS)
    out = convert_dict_np_to_float(
        {"pars": {"operations": hit_dict}, "results": results}
    )
    text = yaml.safe_dump(out)
    assert "python/object" not in text


def test_secondary_field_operations_are_suffixed():
    energy, tmpl, t0 = make_channel(n_events=1000)
    hit_dict, results = calibrate_spm_channel(
        energy, tmpl, t0, LOG, DEFAULT_SETTINGS, field="energy_hc"
    )
    assert set(hit_dict) == {"energy_in_pe_hc", "is_valid_hit_hc"}
    assert "energy_hc*a1+b1" in hit_dict["energy_in_pe_hc"]["expression"]
    assert hit_dict["is_valid_hit_hc"]["expression"].startswith("energy_in_pe_hc > (")
    assert results["template_1"]["valid"]


def test_third_field_operations_are_suffixed():
    energy, tmpl, t0 = make_channel(n_events=800)
    hit_dict, _ = calibrate_spm_channel(
        energy, tmpl, t0, LOG, DEFAULT_SETTINGS, field="energy_dplms"
    )
    assert set(hit_dict) == {"energy_in_pe_dplms", "is_valid_hit_dplms"}
    assert "energy_dplms*a1+b1" in hit_dict["energy_in_pe_dplms"]["expression"]


def test_template_with_a_wide_1pe_peak_counts_as_failed():
    """A template whose fitted 1 pe peak is too wide to be a pe peak is not
    stretched to 1 pe but takes the mean slope of the other templates. A
    width limit between the widths of the two templates makes only the wider
    one fail."""
    energy, tmpl, t0 = make_channel()
    _, results = calibrate_spm_channel(energy, tmpl, t0, LOG, DEFAULT_SETTINGS)
    r1, r2 = results["template_1"], results["template_2"]
    assert results["pooled_peak"] is not None
    assert r1["valid"]
    assert r2["valid"]
    loose = dict(
        DEFAULT_SETTINGS,
        max_template_resolution=min(r1["resolution_1pe"], r2["resolution_1pe"]) + 1e-6,
    )
    _, results = calibrate_spm_channel(energy, tmpl, t0, LOG, loose)
    failed = [
        r for r in (results["template_1"], results["template_2"]) if not r["valid"]
    ]
    ok = [r for r in (results["template_1"], results["template_2"]) if r["valid"]]
    assert len(failed) == 1
    assert failed[0]["method"] == "fallback_mean"
    assert failed[0]["slope"] == ok[0]["slope"]
    assert "own_slope" in failed[0]


def test_peak_top_is_stable_on_a_peak_with_a_shoulder():
    """The spectrum has a 1 pe peak, a low-side shoulder from afterpulses and
    a 2 pe peak. One count moved must not move the fitted width; a free
    Gaussian fit to the top more than doubles the width when one count
    moves."""
    rng = np.random.default_rng(9)
    x = np.concatenate(
        [
            rng.normal(1.0, 0.12, 8000),
            rng.normal(0.7, 0.12, 1500),
            rng.normal(2.0, 0.17, 1200),
        ]
    )
    counts, bins = np.histogram(x, bins=500, range=(0, 10))
    mu, sigma, _ = peak_top(counts, bins, 1.0, 0.2, 20)
    assert abs(mu - 1.0) < 0.03
    assert abs(sigma - 0.12) < 0.02
    moved = counts.copy()
    k = int(np.argmax(counts))
    moved[k] -= 1
    moved[k + 1] += 1
    mu2, sigma2, _ = peak_top(moved, bins, 1.0, 0.2, 20)
    assert abs(sigma2 - sigma) < 0.005
    assert abs(mu2 - mu) < 0.005


S050_T3 = [
    2,
    4,
    4,
    2,
    2,
    2,
    3,
    8,
    4,
    11,
    8,
    16,
    16,
    22,
    19,
    41,
    33,
    54,
    51,
    92,
    120,
    134,
    142,
    159,
    180,
    199,
    240,
    271,
    267,
    275,
    297,
    305,
    283,
    285,
    244,
    200,
    194,
    193,
    155,
    130,
    116,
    98,
    85,
    86,
    70,
    52,
    45,
    33,
    31,
    29,
    25,
    20,
    19,
    7,
    15,
    9,
    10,
    8,
    8,
    15,
]


def test_peak_top_does_not_flip_on_the_recorded_s050_spectrum():
    """A recorded 1 pe peak of isolated hypercurrent amplitudes, in 0.02 pe
    bins from 0.40 to 1.60, recorded in p04 r000 phy data, SiPM S050,
    template 3; the correct width is 0.14 pe. Moving one count must not
    change the fitted peak."""
    bins = np.linspace(0, 10, 501)
    fits = []
    for move in (0, 1):
        counts = np.zeros(500)
        counts[20:80] = S050_T3
        counts[23] -= move
        counts[24] += move
        fits.append(peak_top(counts, bins, bins[51], 0.2, 20))
    (mu_a, sigma_a, _), (mu_b, sigma_b, _) = fits
    assert abs(sigma_a - 0.14) < 0.01
    assert abs(sigma_b - sigma_a) < 0.002
    assert abs(mu_b - mu_a) < 0.002


KEY = "l200-p04-r000-phy-20230415T033517Z"
CHAN = "ch1052802/dsp"


def write_event_files(tmp_path, chan_ts_shift=0.0):
    """
    Write six events to DSP, TCM and raw files of one file key.

    Events 1, 4 and 5 are pulser events (raw ``daqenergy`` 65535). Events 0-4
    sit in SiPM rows 2, 0, 1, 4, 3 and event 5 has no SiPM row.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Folder for the files.
    chan_ts_shift : float, optional
        Shift of the SiPM timestamps from the event timestamps, in s.

    Returns
    -------
    tuple of str
        Paths of the DSP, TCM and raw files.
    """
    c_row = [2, 0, 1, 4, 3]
    ts = 100.0 + np.arange(6)
    chan_ts = np.empty(5)
    chan_ts[c_row] = ts[:5] + chan_ts_shift
    dsp = str(tmp_path / f"{KEY}-tier_dsp.lh5")
    lh5.write(
        Table(col_dict={"timestamp": Array(chan_ts)}), "dsp", dsp, group="ch1052802"
    )
    puls = Table(
        col_dict={
            "timestamp": Array(ts),
            "daqenergy": Array(np.uint16([0, 65535, 0, 0, 65535, 65535])),
        }
    )
    raw = str(tmp_path / f"{KEY}-tier_raw.lh5")
    lh5.write(puls, "raw", raw, group="ch1027201")
    keys = [[1027201, 1052802]] * 5 + [[1027201]]
    rows = [[e, c_row[e]] for e in range(5)] + [[5]]
    tcm = Table(
        col_dict={
            "table_key": VectorOfVectors(ak.Array(keys)),
            "row_in_table": VectorOfVectors(ak.Array(rows)),
        }
    )
    tcm_f = str(tmp_path / f"{KEY}-tier_tcm.lh5")
    lh5.write(tcm, "hardware_tcm_1", tcm_f)
    return dsp, tcm_f, raw


def test_pulser_rows_follow_the_tcm(tmp_path):
    dsp, tcm, raw = write_event_files(tmp_path)
    assert {file_key(f) for f in (dsp, tcm, raw)} == {KEY}
    mask = pulser_rows(CHAN, [dsp], [tcm], [raw], DEFAULT_SETTINGS)
    assert mask.tolist() == [True, False, False, True, False]


def test_pulser_rows_refuse_rows_of_other_events(tmp_path):
    dsp, tcm, raw = write_event_files(tmp_path, chan_ts_shift=0.5)
    with pytest.raises(ValueError, match="not the same events"):
        pulser_rows(CHAN, [dsp], [tcm], [raw], DEFAULT_SETTINGS)
    with pytest.raises(ValueError, match="no TCM or pulser file"):
        pulser_rows(CHAN, [dsp], [], [raw], DEFAULT_SETTINGS)
    with pytest.raises(ValueError, match="no TCM or pulser file"):
        pulser_rows(CHAN, [dsp], [tcm], [], DEFAULT_SETTINGS)


def test_hit_calibration_requires_pulser_files_with_tcm_files(monkeypatch, capsys):
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "par_spms_hit_calibration",
            "--tcm-files",
            f"{KEY}-tier_tcm.lh5",
            "--cal-config",
            "calconfig.yaml",
            "--table-name",
            CHAN,
            "--channel",
            "S050",
        ],
    )
    with pytest.raises(SystemExit) as exit_info:
        par_spms_hit_calibration()
    assert exit_info.value.code == 2
    assert "--pulser-files is required with --tcm-files" in capsys.readouterr().err


SCALES = {"fit": 1.0, "hc": 1.02, "dplms": 0.98}
GAINS = {1: 1.0, 2: 0.85}


def run_hit_calibration(tmp_path, monkeypatch, config, broken=None):
    """
    Run ``par-spms-hit-calibration`` on a two-template channel.

    Template ``t`` has its 1 pe peak at ``GAINS[t]`` in ``energy``.
    ``energy_hc`` and ``energy_dplms`` are ``energy`` times ``SCALES``.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Folder for the DSP, config, par and plot files.
    monkeypatch : pytest.MonkeyPatch
        Fixture that sets the command line.
    config : dict
        Calibration config.
    broken : str, optional
        Field that is 0.05 for every pulse, so it has no pe peaks and cannot
        be calibrated.

    Returns
    -------
    par : dict
        Content of the par file.
    plots : dict
        Unpickled plots, with the calibration figures closed.
    """
    energy, tmpl, t0 = make_channel(gain2=GAINS[2])
    e = energy.view_as("ak")
    amplitudes = {
        "energy": energy,
        "energy_hc": VectorOfVectors(e * SCALES["hc"]),
        "energy_dplms": VectorOfVectors(e * SCALES["dplms"]),
    }
    if broken is not None:
        amplitudes[broken] = VectorOfVectors(ak.full_like(e, 0.05))
    dsp = Table(col_dict={**amplitudes, "t0": t0, "template_no": tmpl})
    dsp_file = tmp_path / f"{KEY}-tier_dsp.lh5"
    lh5.write(dsp, "dsp", str(dsp_file), group="ch1052802")
    cal_config = tmp_path / "calconfig.yaml"
    cal_config.write_text(yaml.safe_dump(config))
    par_file = tmp_path / "par.yaml"
    plot_file = tmp_path / "plots.pkl"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "par_spms_hit_calibration",
            "--dsp-files",
            str(dsp_file),
            "--cal-config",
            str(cal_config),
            "--table-name",
            CHAN,
            "--channel",
            "S050",
            "--par-output",
            str(par_file),
            "--plot-path",
            str(plot_file),
        ],
    )
    par_spms_hit_calibration()
    with plot_file.open("rb") as f:
        plots = pickle.load(f)
    for fig in plots["calibration"].values():
        plt.close(fig)
    return yaml.safe_load(par_file.read_text()), plots


def assert_pe_scale(ops):
    """
    Assert that each pe calibration puts the 1 and 2 pe peaks at 1 and 2 pe.

    Parameters
    ----------
    ops : dict
        Hit operations. Each ``energy_in_pe_<suffix>`` in it must put the n pe
        amplitude ``n * GAINS[t] * SCALES[suffix]`` of template ``t`` at n pe,
        to within 0.5 %.
    """
    for suffix, scale in SCALES.items():
        if f"energy_in_pe_{suffix}" not in ops:
            continue
        pars = ops[f"energy_in_pe_{suffix}"]["parameters"]
        for t, gain in GAINS.items():
            for n_pe in (1, 2):
                npe = pars[f"a{t}"] * n_pe * gain * scale + pars[f"b{t}"]
                assert npe == pytest.approx(n_pe, rel=5e-3), (suffix, t)


@pytest.mark.parametrize(
    ("config", "primary", "operations"),
    [
        pytest.param(
            {},
            "hc",
            {
                "energy_in_pe_fit",
                "energy_in_pe_hc",
                "energy_in_pe_dplms",
                "is_valid_hit_fit",
                "is_valid_hit_hc",
                "is_valid_hit_dplms",
                "energy_in_pe",
                "is_valid_hit",
            },
            id="default-fields",
        ),
        pytest.param(
            {"energy_fields": ["energy"]},
            "fit",
            {"energy_in_pe_fit", "is_valid_hit_fit", "energy_in_pe", "is_valid_hit"},
            id="energy-only",
        ),
    ],
)
def test_hit_calibration_cli_calibrates_every_field(
    tmp_path, monkeypatch, config, primary, operations
):
    """Every field in ``energy_fields`` is calibrated on its own amplitudes.
    ``energy_in_pe`` and ``is_valid_hit`` repeat the operations of the first
    field."""
    out, plots = run_hit_calibration(tmp_path, monkeypatch, config)
    ops = out["pars"]["operations"]
    assert set(ops) == operations
    assert_pe_scale(ops)
    assert ops["energy_in_pe"] == {
        "expression": f"energy_in_pe_{primary}",
        "parameters": {},
    }
    assert ops["is_valid_hit"] == {
        "expression": f"is_valid_hit_{primary}",
        "parameters": {},
    }
    assert out["results"]["primary"] == primary
    assert "energy_in_pe" in plots["calibration"]


def test_hit_calibration_cli_skips_a_failed_later_field(tmp_path, monkeypatch):
    """A field after the first in ``energy_fields`` that cannot be calibrated
    gets no operations and is marked invalid in the results. The other fields
    are calibrated as usual."""
    out, plots = run_hit_calibration(tmp_path, monkeypatch, {}, broken="energy_dplms")
    ops = out["pars"]["operations"]
    assert set(ops) == {
        "energy_in_pe_fit",
        "energy_in_pe_hc",
        "is_valid_hit_fit",
        "is_valid_hit_hc",
        "energy_in_pe",
        "is_valid_hit",
    }
    assert_pe_scale(ops)
    assert ops["energy_in_pe"]["expression"] == "energy_in_pe_hc"
    assert ops["is_valid_hit"]["expression"] == "is_valid_hit_hc"
    assert out["results"]["primary"] == "hc"
    assert out["results"]["dplms"] == {
        "valid": False,
        "reason": "no template could be calibrated",
    }
    assert "energy_in_pe" in plots["calibration"]


def test_hit_calibration_cli_writes_null_pars_if_the_first_field_fails(
    tmp_path, monkeypatch
):
    """If the first field in ``energy_fields`` cannot be calibrated, the par
    file holds no operations, also none for the later fields, and there are
    no calibration plots."""
    config = {"energy_fields": ["energy_dplms", "energy_hc"]}
    out, plots = run_hit_calibration(
        tmp_path, monkeypatch, config, broken="energy_dplms"
    )
    assert out == {
        "pars": {"operations": {}},
        "results": {"valid": False, "reason": "no template could be calibrated"},
    }
    assert plots == {"calibration": {}}
