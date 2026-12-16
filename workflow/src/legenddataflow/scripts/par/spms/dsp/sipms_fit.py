"""
Template-fit DSP processors for SiPM channels with several pulse shapes.

In LEGEND several SiPMs share one DAQ channel, so single-photoelectron (1 pe)
pulses come in several shapes, one per SiPM, with different gains and decay
constants. The fit runs in two stages:

1. :func:`initial_nnls_fit` finds candidate pulse positions with a
   non-negative least-squares (NNLS) fit of one current template to the
   current (first difference of the waveform). A candidate is kept only if
   adding it lowers the chi2 of a waveform model of the pulse train.
2. :func:`downselect_template` refines each candidate: for every template it
   finds the best sub-sample phase and amplitude, keeps the template with the
   lowest waveform chi2, and drops candidates that a flat baseline explains
   better.

:func:`hypercurrent_amplitude` and :func:`dplms_amplitude` give two more
amplitudes for every fitted pulse.

The templates and design matrices come from the ``par-spms-dsp-templates``
step (:mod:`legenddataflow.scripts.par.spms.dsp.template`) through the DSP
database. DSP configs call the processors with
``module: legenddataflow.scripts.par.spms.dsp.sipms_fit``. All matrices are
lower-triangular Toeplitz (convolution) matrices: column ``j`` holds the
template shifted by ``j`` samples.
"""

from __future__ import annotations

import numpy as np
from dspeed.utils import numba_defaults_kwargs as nb_kwargs
from numba import guvectorize, njit

RETRY_LEVEL = 0.5
REFIT_MIN_FRACTION = 0.4
MERGE_SAMPLES = 4
PRE_SAMPLES = 5
TAIL_LEVEL_FRACTION = 0.3
TAIL_MODEL_SAMPLES = 600
SLOW_SUM_WINDOW = 8
PRIOR_MAX_AMPLITUDE = 2.5
NO_NEIGHBOUR = 1.0e6
MIN_REFIT_ROWS = 4
MIN_REFIT_NORM_FRACTION = 0.5
LOCAL_SEARCH = 2
REGION_PAD = 10
BURST_LEVEL = 4.0
BURST_WINDOW = 20
EXTREME_LEVEL = 10.0
EXTREME_SPACING = 20
EXTREME_WINDOW = 400


@njit(cache=True)
def _chi2(a, b):
    """
    Sum of squared differences of two arrays.

    Parameters
    ----------
    a, b : numpy.ndarray
        Arrays of equal length.

    Returns
    -------
    float
        ``sum((a - b) ** 2)``.
    """
    s = 0.0
    for i in range(len(a)):
        d = a[i] - b[i]
        s += d * d
    return s


@njit(cache=True)
def _matvec(mat, x):
    """
    Matrix-vector product ``mat @ x`` for any memory layout.

    Only the nonzero entries of ``x`` are summed: an NNLS solution holds a few
    pulses in a region of hundreds of samples.

    Parameters
    ----------
    mat : numpy.ndarray
        2D matrix.
    x : numpy.ndarray
        Vector with ``mat.shape[1]`` entries, mostly zero.

    Returns
    -------
    numpy.ndarray
        ``mat @ x``.
    """
    out = np.zeros(mat.shape[0])
    nonzero = np.where(x != 0.0)[0]
    for i in range(mat.shape[0]):
        acc = 0.0
        for j in nonzero:
            acc += mat[i, j] * x[j]
        out[i] = acc
    return out


@njit(cache=True)
def _matvec_t(mat, x, n_rows):
    """
    Product ``mat[:n_rows].T @ x[:n_rows]`` for any memory layout.

    Parameters
    ----------
    mat : numpy.ndarray
        2D matrix.
    x : numpy.ndarray
        Vector with at least ``n_rows`` entries.
    n_rows : int
        Number of leading rows used.

    Returns
    -------
    numpy.ndarray
        Vector with ``mat.shape[1]`` entries.
    """
    out = np.zeros(mat.shape[1])
    for j in range(mat.shape[1]):
        acc = 0.0
        for i in range(n_rows):
            acc += mat[i, j] * x[i]
        out[j] = acc
    return out


@njit(cache=True)
def numba_ix(arr, rows, cols):
    """
    ``arr[np.ix_(rows, cols)]`` for numba, as float64.

    Parameters
    ----------
    arr : numpy.ndarray
        2D array, also a non-contiguous view.
    rows, cols : numpy.ndarray
        Integer row and column indices.

    Returns
    -------
    numpy.ndarray
        ``(len(rows), len(cols))`` float64 array.
    """
    out = np.empty((len(rows), len(cols)), dtype=np.float64)
    for i in range(len(rows)):
        for j in range(len(cols)):
            out[i, j] = arr[rows[i], cols[j]]
    return out


@njit(cache=True)
def _is_singular(mat):
    """
    Singularity test of a small Gram matrix that does not depend on its scale.

    The Gram matrix is ``A.T @ A``, with ``A`` the design matrix restricted to
    the active columns (the pulses currently in the fit). Uses Hadamard's bound
    ``det <= prod(diag)`` for positive semi-definite matrices, so the test does
    not depend on the template amplitude.

    Parameters
    ----------
    mat : numpy.ndarray
        Square Gram matrix.

    Returns
    -------
    bool
        True if ``mat`` is empty, has a diagonal entry that is not positive, or
        ``abs(det(mat)) < 1e-10 * prod(diag(mat))``.
    """
    n = mat.shape[0]
    if n == 0:
        return True
    prod = 1.0
    for i in range(n):
        if mat[i, i] <= 0:
            return True
        prod *= mat[i, i]
    return abs(np.linalg.det(mat)) < 1e-10 * prod


@njit(cache=True)
def _previous_pulse(soln, before, max_lag):
    """
    Last pulse of ``soln`` in the ``max_lag`` samples before ``before``.

    Parameters
    ----------
    soln : numpy.ndarray
        Amplitude at every sample.
    before : int
        The search ends before this sample.
    max_lag : int
        Number of samples searched.

    Returns
    -------
    int
        Index of the last entry above zero in ``[before - max_lag, before)``,
        or -1 if there is none.
    """
    for j in range(before - 1, max(before - max_lag, 0) - 1, -1):
        if soln[j] > 0.0:
            return j
    return -1


@njit(cache=True)
def _stage1_tail(soln, waveform, wf_template, wf_tail, j, sample):
    """
    Stage-1 model level of the pulse at row ``j``, at raw sample ``sample``.

    Same construction as :func:`_build_wf_model`: the pulse starts from the
    measured level at ``j`` and the whole level decays with the tail.

    Parameters
    ----------
    soln : numpy.ndarray
        Amplitude at every sample.
    waveform : numpy.ndarray
        Baseline-subtracted waveform.
    wf_template : numpy.ndarray
        Rising edge of the waveform template on the raw grid.
    wf_tail : numpy.ndarray
        Analytic tail, 1 at its first sample.
    j : int
        Row of the pulse in ``soln``.
    sample : int
        Raw sample at which the model is evaluated.

    Returns
    -------
    float
        Model level.
    """
    tmpl_len = len(wf_template)
    lag = sample - (j + 1)
    if lag < 0:
        return waveform[j]
    if lag < tmpl_len:
        return soln[j] * wf_template[lag] + waveform[j]
    level = soln[j] * wf_template[tmpl_len - 1] + waveform[j]
    k = min(lag - tmpl_len, len(wf_tail) - 1)
    return level * wf_tail[k]


@njit(cache=True)
def _write_region(full_s, s, region_start, n, min_value):
    """
    Copy the amplitudes of one region above ``min_value`` into ``full_s``.

    Rows between the NNLS floor and ``min_value`` stay in the region fit, where
    they matter for the residual, but are not candidates.

    Parameters
    ----------
    full_s : numpy.ndarray
        Amplitude at every sample of the waveform, changed in place.
    s : numpy.ndarray
        Amplitudes of the region.
    region_start : int
        First sample of the region.
    n : int
        Number of samples in the region.
    min_value : float
        Smallest amplitude copied; smaller ones are set to zero.
    """
    for i in range(n):
        v = s[i]
        full_s[region_start + i] = v if v > min_value else 0.0


@njit(cache=True)
def _build_wf_model(
    solution, waveform, wf_template, wf_tail, start, length, zero_start
):
    """
    Waveform model of the pulses in ``solution``.

    Pulse ``i`` is drawn as ``solution[i] * wf_template`` followed by the
    analytic tail, from sample ``i + 1``. It starts from the measured waveform at
    ``i``, or from zero if ``zero_start``. Each pulse is drawn up to the next
    pulse or for ``length`` samples, so pile-up is approximated by restarting
    from the measured level rather than by adding pulses.

    Parameters
    ----------
    solution : numpy.ndarray
        Amplitude at every sample.
    waveform : numpy.ndarray
        Measured waveform, same length as ``solution``.
    wf_template : numpy.ndarray
        Rising edge of the waveform template on the raw grid.
    wf_tail : numpy.ndarray
        Analytic tail, 1 at its first sample.
    start : float
        Model level outside the pulses.
    length : int
        Longest stretch drawn for one pulse, in samples.
    zero_start : bool
        Draw every pulse from zero instead of from the measured level.

    Returns
    -------
    numpy.ndarray
        Model, same length as ``solution``.
    """
    n = len(solution)
    model = np.full(n, start)
    tmpl_len = len(wf_template)
    buf = np.empty(tmpl_len + len(wf_tail))
    samples = np.where(solution > 0)[0]
    for idx in range(len(samples)):
        i = samples[idx]
        sample = i + 1
        if sample >= n:
            break
        base = 0.0 if zero_start else waveform[i]
        for m in range(tmpl_len):
            buf[m] = solution[i] * wf_template[m] + base
        for m in range(len(wf_tail)):
            buf[tmpl_len + m] = buf[tmpl_len - 1] * wf_tail[m]

        lim = length
        if idx < len(samples) - 1 and samples[idx + 1] - i < length:
            lim = samples[idx + 1] - i
        lim = min(lim, n - sample, len(buf))
        model[sample : sample + lim] = buf[:lim]
    return model


@njit(cache=True)
def _accept_solution(
    new_soln, old_soln, new_sample, waveform, wf_template, wf_tail, length, accept_ratio
):
    """
    Decide whether the pulse added at ``new_sample`` improves the fit.

    Both solutions are turned into waveform models over ``length`` samples after
    the candidate. The new solution is accepted if its chi2 times
    ``accept_ratio`` is below the chi2 of the old one. If it is not, two more
    tries follow:

    - if the waveform two samples before the candidate is above ``RETRY_LEVEL``
      of the template maximum (the candidate sits on the tail of an earlier
      pulse), the new pulse is drawn from zero;
    - the amplitude of the new pulse is refitted on the waveform, as the
      projection of the old model's residual on the unit pulse shape. The NNLS
      fits the amplitude on the current, so a pulse that rises faster than the
      template gets too large an amplitude. The candidate passes if the refitted
      amplitude is at least ``REFIT_MIN_FRACTION`` of the NNLS one and the chi2
      test holds. Noise gives a tiny amplitude and stays rejected.

    A candidate on the tail of a pulse accepted up to ``TAIL_MODEL_SAMPLES`` raw
    samples before (level above ``TAIL_LEVEL_FRACTION`` of the template maximum)
    is compared after the modelled decay of that pulse, relative to its level at
    the candidate, is removed.

    Parameters
    ----------
    new_soln, old_soln : numpy.ndarray
        Amplitude at every sample with and without the new pulse. They index the
        current, one sample shorter than the waveform; the window ends at the
        shorter of the two.
    new_sample : int
        Sample of the new pulse in ``new_soln``.
    waveform : numpy.ndarray
        Baseline-subtracted waveform.
    wf_template : numpy.ndarray
        Rising edge of the waveform template on the raw grid.
    wf_tail : numpy.ndarray
        Analytic tail, 1 at its first sample.
    length : int
        Comparison window in samples.
    accept_ratio : float
        Chi2 ratio the new solution must beat.

    Returns
    -------
    bool
        True if the new pulse is accepted.
    """
    n = len(waveform)
    sample = new_sample + 1
    r0 = max(sample - 1, 0)
    r1 = min(sample + length, n, len(new_soln))
    start = max(waveform[min(sample, n - 1)], 0.0)
    target = waveform[r0:r1]
    if sample >= 1 and waveform[sample - 1] > TAIL_LEVEL_FRACTION * np.max(wf_template):
        j = _previous_pulse(old_soln, r0, TAIL_MODEL_SAMPLES)
        if j >= 0:
            ref = _stage1_tail(old_soln, waveform, wf_template, wf_tail, j, sample)
            det = np.empty(r1 - r0)
            for i in range(r1 - r0):
                det[i] = target[i] - (
                    _stage1_tail(old_soln, waveform, wf_template, wf_tail, j, r0 + i)
                    - ref
                )
            target = det

    new_fit = _build_wf_model(
        new_soln[r0:r1], target, wf_template, wf_tail, start, length, False
    )
    old_fit = _build_wf_model(
        old_soln[r0:r1], target, wf_template, wf_tail, start, length, False
    )
    chi_new = _chi2(target, new_fit)
    chi_old = _chi2(target, old_fit)
    if accept_ratio * chi_new < chi_old:
        return True

    if new_sample >= 2 and waveform[new_sample - 2] > RETRY_LEVEL * np.max(wf_template):
        new_fit = _build_wf_model(
            new_soln[r0:r1], target, wf_template, wf_tail, 0.0, length, True
        )
        chi_new = _chi2(target - start, new_fit)
        if accept_ratio * chi_new < chi_old:
            return True

    unit = np.zeros(r1 - r0)
    unit[new_sample - r0] = 1.0
    shape = _build_wf_model(unit, target, wf_template, wf_tail, 0.0, length, True)
    ss = _chi2(shape, np.zeros(len(shape)))
    if ss > 0:
        rs = 0.0
        for i in range(len(shape)):
            rs += (target[i] - old_fit[i]) * shape[i]
        amp = rs / ss
        if amp >= REFIT_MIN_FRACTION * new_soln[new_sample]:
            chi_new = _chi2(target, old_fit + amp * shape)
            if accept_ratio * chi_new < chi_old:
                return True
    return False


@njit(cache=True)
def _nnls_region(
    b,
    a_red,
    ata_red,
    region_start,
    full_s,
    rejected,
    waveform,
    wf_template,
    wf_tail,
    maxiter,
    tol,
    min_value,
    eval_length,
    accept_ratio,
    seed_fraction,
):
    """
    Modified active-set NNLS on one contiguous region of the current.

    Follows Bro & De Jong (1997) with two changes. At every outer step the
    ``LOCAL_SEARCH`` neighbours of the most active index are also tried, and the
    one with the lowest residual is kept. Every new pulse must pass
    :func:`_accept_solution`. Rows stay in the active set down to
    ``seed_fraction * min_value``, but only rows above ``min_value`` become
    candidates. Every trial of the local search starts from the same state, and
    the state of the best trial is kept (unchanged if all trials are singular).

    Parameters
    ----------
    b : numpy.ndarray
        Current of the region.
    a_red : numpy.ndarray
        Design matrix cut to the region length.
    ata_red : numpy.ndarray
        ``a_red.T @ a_red``.
    region_start : int
        First sample of the region in the waveform.
    full_s : numpy.ndarray
        Amplitude at every sample of the waveform, changed in place.
    rejected : numpy.ndarray
        Amplitude of every rejected candidate, changed in place.
    waveform : numpy.ndarray
        Baseline-subtracted waveform.
    wf_template : numpy.ndarray
        Rising edge of the waveform template on the raw grid.
    wf_tail : numpy.ndarray
        Analytic tail, 1 at its first sample.
    maxiter : int
        Maximum number of inner iterations.
    tol : float
        No pulse is added once the projected residual is below this.
    min_value : float
        Smallest candidate amplitude, in template units.
    eval_length : int
        Chi2 window of :func:`_accept_solution`, in samples.
    accept_ratio : float
        Chi2 ratio of :func:`_accept_solution`.
    seed_fraction : float
        Active-set floor as a fraction of ``min_value``.
    """
    n = len(b)
    floor = seed_fraction * min_value
    atb = _matvec_t(a_red, b, n)

    s = np.zeros(n)
    temp_x = np.zeros(n)
    p = np.zeros(n, dtype=np.bool_)
    tried = np.zeros(n, dtype=np.bool_)
    pidx = np.arange(n)
    w = atb.copy()
    old = full_s.copy()
    niter = 0

    while True:
        free = ~p & ~tried
        if not free.any() or not (w[free] > tol).any():
            break
        k = np.argmax(w * free)
        lo = max(k - LOCAL_SEARCH, 0)
        hi = min(k + LOCAL_SEARCH + 1, n)

        best_res = np.inf
        best_t = -1
        best_val = 0.0
        s0, p0, x0 = s.copy(), p.copy(), temp_x.copy()
        best_s, best_p, best_x = s0.copy(), p0.copy(), x0.copy()
        for t in range(lo, hi):
            p[:] = p0
            temp_x[:] = x0
            p[lo:hi] = False
            p[t] = True
            s[:] = 0.0
            mat = numba_ix(ata_red, pidx[p], pidx[p])
            if _is_singular(mat):
                continue
            s[p] = np.linalg.solve(mat, atb[p])

            while niter < maxiter and p.any() and s[p].min() <= floor:
                niter += 1
                inds = p & (s <= floor)
                alpha = (temp_x[inds] / (temp_x[inds] - s[inds] + 1e-4)).min()
                alpha = min(max(alpha, 0.0), 1.0)
                temp_x *= 1 - alpha
                temp_x += alpha * s
                p[temp_x <= floor] = False
                if not p.any():
                    break
                mat = numba_ix(ata_red, pidx[p], pidx[p])
                if _is_singular(mat):
                    break
                s[p] = np.linalg.solve(mat, atb[p])
                s[~p] = 0.0

            res = _chi2(b, _matvec(a_red, s))
            if res < best_res:
                best_res = res
                best_t = t
                best_val = s[t]
                best_s[:] = s
                best_p[:] = p
                best_x[:] = temp_x

        s[:] = best_s
        p[:] = best_p
        temp_x[:] = best_x
        s[lo:hi] = 0.0
        p[lo:hi] = False
        tried[lo:hi] = True

        if best_t >= 0 and best_val > min_value:
            s[best_t] = best_val
            p[best_t] = True
            _write_region(full_s, s, region_start, n, min_value)
            accepted = _accept_solution(
                full_s,
                old,
                region_start + best_t,
                waveform,
                wf_template,
                wf_tail,
                eval_length,
                accept_ratio,
            )
            if not accepted:
                rejected[region_start + best_t] = best_val
                full_s[region_start : region_start + n] = old[
                    region_start : region_start + n
                ]
                s[:] = full_s[region_start : region_start + n]
                p[:] = s > 0
        else:
            _write_region(full_s, s, region_start, n, min_value)

        old = full_s.copy()
        temp_x[:] = s
        w = atb - _matvec(ata_red, temp_x)
        if niter >= maxiter:
            break


@njit(cache=True)
def _select_samples(curr_waveform, waveform, wf_fwhm, curr_level, wf_level):
    """
    Mask of the samples included in the NNLS.

    A sample is a seed if the current is above ``curr_level``, or if the
    waveform rises by more than ``wf_level`` within ``SLOW_SUM_WINDOW`` samples
    and that rise is the largest within ``SLOW_SUM_WINDOW`` samples around it. A
    pulse that rises slower than the template has a small current but the full
    step, and one seed per rise keeps the regions short. The waveform must also
    exceed ``wf_level`` shortly after the seed.

    Seeds inside noise bursts are vetoed: waveform below
    ``-BURST_LEVEL * wf_fwhm`` within ``BURST_WINDOW`` samples on both sides, or
    within ``EXTREME_WINDOW`` samples of two samples below
    ``-EXTREME_LEVEL * wf_fwhm`` that are less than ``EXTREME_SPACING`` samples
    apart (one dip two samples long is enough). Nothing is vetoed if ``wf_fwhm``
    is not finite. Seeds are padded by ``REGION_PAD`` samples on both sides.

    Parameters
    ----------
    curr_waveform : numpy.ndarray
        Current (first difference) of the waveform.
    waveform : numpy.ndarray
        Baseline-subtracted waveform.
    wf_fwhm : float
        FWHM of the baseline noise.
    curr_level : float
        Seed level on the current.
    wf_level : float
        Seed level on the rise of the waveform.

    Returns
    -------
    selected : numpy.ndarray
        Bool mask of the samples in a region.
    n_vetoed : int
        Number of vetoed seeds.
    step : numpy.ndarray
        Rise at every step seed, zero elsewhere.
    """
    n = len(curr_waveform)
    n_wf = len(waveform)
    selected = np.zeros(n, dtype=np.bool_)

    if np.isfinite(wf_fwhm):
        below = np.where(waveform < -BURST_LEVEL * wf_fwhm)[0]
        extreme = np.where(waveform < -EXTREME_LEVEL * wf_fwhm)[0]
    else:
        below = np.empty(0, dtype=np.int64)
        extreme = np.empty(0, dtype=np.int64)
    if len(extreme) > 1:
        extreme = extreme[np.where(np.diff(extreme) < EXTREME_SPACING)[0]]
    else:
        extreme = extreme[:0]

    n_vetoed = 0
    rise = np.zeros(n)
    for i in range(n):
        rise[i] = waveform[min(i + SLOW_SUM_WINDOW, n_wf - 1)] - waveform[i]
    step = np.zeros(n)
    for i in range(n):
        if rise[i] > wf_level:
            lo = max(i - SLOW_SUM_WINDOW, 0)
            hi = min(i + SLOW_SUM_WINDOW + 1, n)
            if rise[i] >= np.max(rise[lo:hi]):
                step[i] = rise[i]
    for i in np.where((curr_waveform > curr_level) | (step > 0))[0]:
        lo = max(i - 2, 0)
        hi = min(i + 10, n_wf)
        if not (waveform[lo:hi] > wf_level).any():
            continue
        d = i - below
        if ((d > 0) & (d < BURST_WINDOW)).any() and (
            (d < 0) & (d > -BURST_WINDOW)
        ).any():
            n_vetoed += 1
            continue
        if (np.abs(i - extreme) < EXTREME_WINDOW).any():
            n_vetoed += 1
            continue
        selected[max(i - REGION_PAD, 0) : min(i + REGION_PAD, n)] = True
    return selected, n_vetoed, step


@guvectorize(
    [
        (
            "void(float32[::1], float32[::1], float32, float32[:,::1], float32[:,::1], "
            "float32[::1], float32[::1], int32, float32, float32, int32, float32, "
            "float32, float32[::1], float32[::1], uint32[:])"
        ),
        (
            "void(float64[::1], float64[::1], float64, float64[:,::1], float64[:,::1], "
            "float64[::1], float64[::1], int32, float64, float64, int32, float64, "
            "float64, float64[::1], float64[::1], uint32[:])"
        ),
    ],
    "(m),(l),(),(n,n),(n,n),(k),(j),(),(),(),(),(),(),(i),(i),()",
    nopython=True,
    **nb_kwargs,
)
def initial_nnls_fit(
    curr_waveform: np.ndarray,
    waveform: np.ndarray,
    wf_fwhm: float,
    a_matrix: np.ndarray,
    a_squared: np.ndarray,
    wf_template: np.ndarray,
    dpz_values: np.ndarray,
    maxiter: int,
    tol: float,
    min_value: float,
    eval_length: int,
    accept_ratio: float,
    seed_fraction: float,
    x: np.ndarray,
    rejected: np.ndarray,
    n_vetoed: np.ndarray,
) -> None:
    """
    Find candidate SiPM pulses with a one-template NNLS fit of the current.

    Seeds are current samples above ``min_value`` times the template maximum and
    steps of the waveform (:func:`_select_samples`). The regions around the
    seeds are fitted one by one with a modified active-set NNLS
    (:func:`_nnls_region`). Regions longer than the design matrix are split at
    quiet points, and the tails of pulses already found are subtracted from the
    next piece. A region seeded by a waveform step that the NNLS leaves empty
    gets one pulse at the step if it passes the chi2 test (pulses much slower
    than the template).

    Parameters
    ----------
    curr_waveform : numpy.ndarray
        Current (first difference) of the baseline-subtracted waveform.
    waveform : numpy.ndarray
        Baseline-subtracted waveform.
    wf_fwhm : float
        FWHM of the baseline noise, used for the noise-burst veto.
    a_matrix : numpy.ndarray
        Toeplitz matrix of the current template on the raw grid.
    a_squared : numpy.ndarray
        ``a_matrix.T @ a_matrix``.
    wf_template : numpy.ndarray
        Rising edge of the waveform template on the raw grid.
    dpz_values : numpy.ndarray
        ``(tau1, tau2, frac)`` of the analytic tail, in raw samples.
    maxiter : int
        Maximum number of inner NNLS iterations per region.
    tol : float
        No pulse is added once the projected residual is below this.
    min_value : float
        Smallest accepted amplitude, in template units.
    eval_length : int
        Number of samples over which the waveform chi2 is evaluated.
    accept_ratio : float
        A new pulse is accepted if ``accept_ratio * chi2_new < chi2_old``.
    seed_fraction : float
        Active-set floor of the NNLS as a fraction of ``min_value``.
    x : numpy.ndarray
        Output: amplitude at every sample, zero where no pulse starts.
    rejected : numpy.ndarray
        Output: amplitudes of the candidates rejected by the chi2 test.
    n_vetoed : numpy.ndarray
        Output: number of seeds removed by the noise-burst vetoes (a crosstalk
        indicator).

    Examples
    --------
    DSP config entry:

    .. code-block:: yaml

        solution, rejected, n_vetoed:
          function: initial_nnls_fit
          module: legenddataflow.scripts.par.spms.dsp.sipms_fit
          args:
            - wf_simple_curr
            - wf_blsub
            - wf_fwhm
            - db.templates.a_matrix
            - db.templates.a_squared
            - db.templates.first_wf_template
            - db.templates.first_dpz
            - 50
            - 0.001
            - db.templates.threshold
            - 30
            - 1.1
            - db.templates.seed_fraction
            - solution(shape=len(wf_simple_curr), dtype='f')
            - rejected(shape=len(wf_simple_curr), dtype='f')
            - n_vetoed
    """
    x[:] = 0
    rejected[:] = 0
    n_vetoed[0] = 0

    n_cols = a_matrix.shape[1]
    if n_cols == 0 or not (a_matrix > 0).any():
        return

    template_max = np.max(a_matrix[:, 0])
    wf_template_max = np.max(wf_template)
    extent = 0
    for i in range(a_matrix.shape[0]):
        if a_matrix[i, 0] > 0:
            extent = i + 1

    tau1 = dpz_values[0]
    tau2 = dpz_values[1]
    frac = dpz_values[2]
    ts = np.arange(max(eval_length, TAIL_MODEL_SAMPLES))
    wf_tail = frac * np.exp(-ts / tau2) + (1 - frac) * np.exp(-ts / tau1)

    selected, vetoed, step = _select_samples(
        curr_waveform,
        waveform,
        wf_fwhm,
        min_value * template_max,
        min_value * wf_template_max,
    )
    n_vetoed[0] = vetoed
    if not selected.any():
        return

    full_s = np.zeros(len(x))
    rej = np.zeros(len(x))
    wf = waveform.astype(np.float64)
    tmpl = wf_template.astype(np.float64)

    n = len(curr_waveform)
    pos = 0
    while pos < n:
        if not selected[pos]:
            pos += 1
            continue
        region_end = pos
        while region_end < n and selected[region_end]:
            region_end += 1

        start = pos
        while start < region_end:
            end = min(start + n_cols, region_end)
            if end < region_end:
                lo = max(end - 2 * extent, start + 1)
                end = lo + np.argmin(curr_waveform[lo:end])
            length = end - start

            b = curr_waveform[start:end].astype(np.float64)
            for j in range(max(start - extent, 0), start):
                if full_s[j] > 0:
                    for r in range(length):
                        rr = start + r - j
                        if rr < a_matrix.shape[0]:
                            b[r] -= full_s[j] * a_matrix[rr, 0]

            a_red = a_matrix[:length, :length]
            ata_red = a_squared[:length, :length]
            _nnls_region(
                b,
                a_red,
                ata_red,
                start,
                full_s,
                rej,
                wf,
                tmpl,
                wf_tail,
                maxiter,
                tol,
                min_value,
                eval_length,
                accept_ratio,
                seed_fraction,
            )
            start = end

        if not (full_s[pos:region_end] > 0).any() and (step[pos:region_end] > 0).any():
            i_step = pos + np.argmax(step[pos:region_end])
            amp = step[i_step] / wf_template_max
            if amp > min_value:
                old = full_s.copy()
                full_s[i_step] = amp
                if not _accept_solution(
                    full_s, old, i_step, wf, tmpl, wf_tail, eval_length, accept_ratio
                ):
                    full_s[i_step] = 0.0
                    rej[i_step] = amp
        pos = region_end

    x[:] = full_s
    rejected[:] = rej


@njit(cache=True)
def _decimated_model(
    buf, wf_template, tmpl_len, decay, amp, base, phase, upsample, n_out
):
    """
    Pulse model on the raw grid: template and tail at one phase, decimated.

    Parameters
    ----------
    buf : numpy.ndarray
        Work buffer of at least ``tmpl_len + len(decay)`` samples.
    wf_template : numpy.ndarray
        Upsampled waveform template.
    tmpl_len : int
        Number of template samples before the tail takes over.
    decay : numpy.ndarray
        Upsampled analytic tail, 1 at its first sample.
    amp : float
        Pulse amplitude, in template units.
    base : float
        Level the pulse starts from.
    phase : int
        Upsampled sample taken as the first raw sample.
    upsample : int
        Upsampling factor of the template.
    n_out : int
        Number of raw samples returned.

    Returns
    -------
    numpy.ndarray
        Model, ``n_out`` raw samples.
    """
    for m in range(tmpl_len):
        buf[m] = amp * wf_template[m] + base
    last = buf[tmpl_len - 1]
    for m in range(len(decay)):
        buf[tmpl_len + m] = last * decay[m]
    out = np.empty(n_out)
    for i in range(n_out):
        out[i] = buf[phase + i * upsample]
    return out


@guvectorize(
    [
        (
            "void(float32[::1], float32[::1], float32[::1], float32[:,:,::1], float32[:,:,::1], "
            "float32[:,:,::1], float32[:,:,::1], float32[:,::1], float32[:,::1], int32, int32, int32, "
            "float32, float32, float32[::1], float32[::1], float32[::1], uint32[::1], uint32[:])"
        ),
        (
            "void(float64[::1], float64[::1], float64[::1], float64[:,:,::1], float64[:,:,::1], "
            "float64[:,:,::1], float64[:,:,::1], float64[:,::1], float64[:,::1], int32, int32, int32, "
            "float64, float64, float64[::1], float64[::1], float64[::1], uint32[::1], uint32[:])"
        ),
    ],
    "(n),(m),(l),(k,j,i),(k,i,i),(k,g,h),(k,h,h),(k,f),(k,e),(),(),(),(),(),(p),(d),(d),(d),()",
    nopython=True,
    **nb_kwargs,
)
def downselect_template(
    in_solution: np.ndarray,
    curr_wf: np.ndarray,
    waveform: np.ndarray,
    curr_matrices: np.ndarray,
    squared_curr_matrices: np.ndarray,
    wf_matrices: np.ndarray,
    squared_wf_matrices: np.ndarray,
    wf_templates: np.ndarray,
    dpzs: np.ndarray,
    cs_length: int,
    pileup_length: int,
    upsample: int,
    min_value: float,
    wf_fwhm: float,
    gain_prior: np.ndarray,
    out_energies: np.ndarray,
    out_t0s: np.ndarray,
    out_template_nos: np.ndarray,
    solution_length: np.ndarray,
) -> None:
    """
    Choose template, sub-sample phase and amplitude for every candidate pulse.

    For each candidate from :func:`initial_nnls_fit` and each template, the best
    sub-sample shift is found with a one-parameter fit of the current over the
    ``upsample`` phases of the samples around the candidate. The amplitude is
    then refitted on the waveform up to the next candidate, if that window holds
    at least ``MIN_REFIT_ROWS`` samples and ``MIN_REFIT_NORM_FRACTION`` of the
    template norm: the current amplitude is biased for pulses whose rise differs
    from the template. The template with the lowest waveform chi2 is kept,
    unless a flat baseline fits the same window better.

    Parameters
    ----------
    in_solution : numpy.ndarray
        Candidate amplitude at every sample, from :func:`initial_nnls_fit`.
    curr_wf : numpy.ndarray
        Current (first difference) of the baseline-subtracted waveform.
    waveform : numpy.ndarray
        Baseline-subtracted waveform.
    curr_matrices : numpy.ndarray
        Per template: Toeplitz matrix of the upsampled current template with
        rows decimated to raw samples, ``(n_templates, rows, shifts)``.
    squared_curr_matrices : numpy.ndarray
        Per template: ``m.T @ m`` of ``curr_matrices``.
    wf_matrices, squared_wf_matrices : numpy.ndarray
        The same for the rising edge of the waveform templates.
    wf_templates : numpy.ndarray
        Per template: upsampled waveform template, ``nan`` after the sample where
        the analytic tail takes over.
    dpzs : numpy.ndarray
        Per template: ``(tau1, tau2, frac)`` of the tail, in upsampled samples.
    cs_length : int
        Chi2 window in raw samples for isolated pulses.
    pileup_length : int
        Chi2 window in raw samples when another pulse is close.
    upsample : int
        Upsampling factor of the templates.
    min_value : float
        Smallest accepted amplitude, in template units.
    wf_fwhm : float
        FWHM of the baseline noise, the scale of the amplitude prior.
    gain_prior : numpy.ndarray
        ``(weight, sigma)`` of the amplitude prior. For pulses below
        ``PRIOR_MAX_AMPLITUDE`` pe of the highest-gain template, the chi2 of a
        template is raised by ``weight * noise_var * ((amp - nint(amp)) / sigma)**2``.
        Of two templates with the same shape and different gains, the one whose
        1 pe unit the pulse matches then wins. Below 0.5 pe ``nint(amp)`` is 0,
        which pulls those fits towards 0. ``weight`` 0 turns the prior off.
    out_energies, out_t0s, out_template_nos : numpy.ndarray
        Outputs of fixed length: amplitude, start sample (with sub-sample
        resolution) and template number (from 1) of every accepted pulse, in
        time order. Pulses beyond the output length are dropped.
    solution_length : numpy.ndarray
        Output: number of accepted pulses.

    Notes
    -----
    A candidate less than ``L`` raw samples after the last accepted pulse is
    pile-up: its model starts from the measured level. ``L`` is the length of
    the first waveform template up to the hand-over, counted in upsampled
    samples. A candidate further away but on the tail of an accepted pulse
    (level above ``TAIL_LEVEL_FRACTION`` of the template maximum) has the
    modelled decay of that pulse removed from every compared window. NNLS
    candidates below the threshold do not count as earlier pulses.

    A template is dropped if its amplitude is not above ``min_value``. The best
    shift is chosen by chi2 alone, so on noise its amplitude can be negative.
    Such a template is kept only if the waveform refit is above ``min_value``
    and fits at least as well as the model with the current amplitude.

    The model drawn from zero, instead of from the level before the pulse, is
    compared with the current amplitude; when it fits best, the waveform
    amplitude is kept.

    In the flat-baseline test the window starts ``PRE_SAMPLES`` samples before
    the pulse, where the model is the start level; otherwise the window mean
    fits a step well. On a modelled tail this also rejects leftover structure of
    the tail model. A candidate close to the earlier pulse keeps the plain
    window, since there the longer window mostly admits second fits of the same
    pulse.

    Fits within ``MERGE_SAMPLES`` raw samples of the first fit of a group are
    one pulse: one candidate seen from neighbouring samples, or a slow rise
    split into several template copies. It is reported once, at the earliest
    position. Its amplitude is refitted on the waveform up to the next group, or
    else is the sum of the members; a result below ``min_value`` is dropped.

    Examples
    --------
    DSP config entry:

    .. code-block:: yaml

        energy, t0, template_no, solution_length:
          function: downselect_template
          module: legenddataflow.scripts.par.spms.dsp.sipms_fit
          args:
            - solution
            - wf_simple_curr
            - wf_blsub
            - db.templates.curr_matrices
            - db.templates.squared_curr_matrices
            - db.templates.wf_matrices
            - db.templates.squared_wf_matrices
            - db.templates.wf_templates
            - db.templates.dpzs
            - 100
            - 30
            - 4
            - db.templates.threshold
            - wf_fwhm
            - db.templates.gain_prior
            - energy(shape=100, vector_len=solution_length)
            - t0(shape=100, vector_len=solution_length)
            - template_no(shape=100, vector_len=solution_length)
            - solution_length
    """
    out_energies[:] = 0
    out_t0s[:] = 0
    out_template_nos[:] = 0
    solution_length[0] = 0

    if np.isnan(in_solution).all():
        return
    t0s = np.where(in_solution > 0)[0]
    if len(t0s) == 0:
        return

    n_tmpl = curr_matrices.shape[0]
    n_wf = len(waveform)
    n_curr = len(curr_wf)
    decay_len = cs_length * upsample
    ts = np.arange(decay_len)
    decays = np.empty((n_tmpl, decay_len))
    tmpl_len = np.empty(n_tmpl, dtype=np.int64)
    for j in range(n_tmpl):
        decays[j] = dpzs[j, 2] * np.exp(-ts / dpzs[j, 1]) + (1 - dpzs[j, 2]) * np.exp(
            -ts / dpzs[j, 0]
        )
        tmpl_len[j] = np.sum(~np.isnan(wf_templates[j]))
    max_tmpl_len = np.max(tmpl_len)
    buf = np.empty(max_tmpl_len + decay_len)
    close_len = tmpl_len[0]
    tail_len = TAIL_MODEL_SAMPLES * upsample
    ts_long = np.arange(tail_len)
    tails = np.empty((n_tmpl, tail_len))
    for j in range(n_tmpl):
        tails[j] = dpzs[j, 2] * np.exp(-ts_long / dpzs[j, 1]) + (
            1 - dpzs[j, 2]
        ) * np.exp(-ts_long / dpzs[j, 0])
    buf_long = np.empty(max_tmpl_len + tail_len)
    corr_len = cs_length + 2 * PRE_SAMPLES + 2
    corr = np.zeros(corr_len)
    peaks = np.empty(n_tmpl)
    for j in range(n_tmpl):
        peaks[j] = np.max(wf_templates[j, : max(tmpl_len[j], 1)])
    tmpl_max = max(np.max(peaks), 0.0)
    tail_level = TAIL_LEVEL_FRACTION * tmpl_max
    noise_var = (wf_fwhm / 2.355) ** 2
    prior_w = gain_prior[0] if len(gain_prior) > 0 else 0.0
    if not np.isfinite(noise_var):
        prior_w = 0.0
    prior_sig = gain_prior[1] if len(gain_prior) > 1 and gain_prior[1] > 0 else 0.15

    n_cand = len(t0s)
    found_pos = np.empty(n_cand, dtype=np.int64)
    found_energy = np.empty(n_cand)
    found_tmpl = np.empty(n_cand, dtype=np.int64)
    found_r0 = np.empty(n_cand, dtype=np.int64)
    found_res = np.empty(n_cand, dtype=np.int64)
    found_mean = np.empty(n_cand)
    found_start = np.empty(n_cand, dtype=np.int64)
    found_level = np.empty(n_cand)
    found_phase = np.empty(n_cand, dtype=np.int64)
    found_corr = np.zeros((n_cand, max(wf_matrices.shape[1], 1)))
    n_found = 0

    cses = np.empty(n_tmpl)
    raw_chi = np.empty(n_tmpl)
    sols = np.empty(n_tmpl)
    positions = np.empty(n_tmpl, dtype=np.int64)
    starts = np.empty(n_tmpl, dtype=np.int64)
    eval_lens = np.empty(n_tmpl, dtype=np.int64)
    res_idx = np.empty(n_tmpl, dtype=np.int64)

    for k in range(n_cand):
        t = t0s[k]
        r0 = max(t - 1, 0)

        close = n_found > 0 and t - found_pos[n_found - 1] // upsample < close_len
        corr[:] = 0.0
        on_tail = False
        if n_found > 0 and not close and waveform[r0] > tail_level:
            m = n_found - 1
            lag0 = r0 - found_start[m]
            if PRE_SAMPLES <= lag0 < TAIL_MODEL_SAMPLES - corr_len:
                on_tail = True
                jm = found_tmpl[m]
                pred = _decimated_model(
                    buf_long,
                    wf_templates[jm],
                    tmpl_len[jm],
                    tails[jm],
                    found_energy[m],
                    found_level[m],
                    found_phase[m],
                    upsample,
                    lag0 + corr_len,
                )
                for d in range(corr_len):
                    corr[d] = pred[lag0 - PRE_SAMPLES + d] - pred[lag0]
        pileup = close or on_tail
        if pileup:
            mean = waveform[r0]
        elif r0 - 5 >= 0:
            mean = np.median(waveform[r0 - 5 : r0])
        else:
            mean = 0.0

        cses[:] = np.nan
        for j in range(n_tmpl):
            c = curr_matrices[j]
            length = min(r0 + c.shape[0], n_curr) - r0
            if length <= 0:
                continue
            seg = curr_wf[r0 : r0 + length]

            atb = _matvec_t(c, seg, length)
            y_norm_sq = 0.0
            for i in range(length):
                y_norm_sq += seg[i] * seg[i]
            best_res = -1
            best_chi = np.inf
            for i in range(len(atb)):
                diag = squared_curr_matrices[j, i, i]
                if diag <= 0:
                    continue
                chi = y_norm_sq - atb[i] * atb[i] / diag
                if chi < best_chi:
                    best_chi = chi
                    best_res = i
            if best_res < 0:
                continue
            best_sol = atb[best_res] / squared_curr_matrices[j, best_res, best_res]

            wf_start = r0 + best_res // upsample
            if best_res % upsample != 0:
                wf_start += 1

            rows_w = wf_matrices[j].shape[0]
            gap_next = t0s[k + 1] - t if k < n_cand - 1 else n_wf - t
            final_sol = best_sol
            rows = min(rows_w, gap_next, n_wf - r0)
            if rows >= MIN_REFIT_ROWS:
                seg_w = np.empty(rows)
                for i in range(rows):
                    seg_w[i] = (
                        waveform[r0 + i]
                        - mean
                        - corr[min(i + PRE_SAMPLES, corr_len - 1)]
                    )
                atb_w = _matvec_t(wf_matrices[j], seg_w, rows)
                diag_w = 0.0
                for i in range(rows):
                    diag_w += wf_matrices[j][i, best_res] * wf_matrices[j][i, best_res]
                full_diag = squared_wf_matrices[j, best_res, best_res]
                if diag_w > 0 and diag_w >= MIN_REFIT_NORM_FRACTION * full_diag:
                    final_sol = atb_w[best_res] / diag_w

            if final_sol < min_value and best_sol < min_value:
                continue

            start = waveform[wf_start - 1] if wf_start >= 1 else 0.0
            phase = (upsample - best_res % upsample) % upsample
            length_j = tmpl_len[j]
            model_len = (length_j + decay_len - upsample + upsample - 1) // upsample

            eval_len = cs_length
            if k > 0 and t - t0s[k - 1] < model_len:
                eval_len = pileup_length
            if k < n_cand - 1 and t0s[k + 1] - t < model_len:
                eval_len = min(pileup_length, t0s[k + 1] - t)
            eval_len = min(eval_len, n_wf - wf_start, model_len)
            if eval_len <= 0:
                continue
            off = wf_start - r0 + PRE_SAMPLES
            target = np.empty(eval_len)
            for i in range(eval_len):
                target[i] = waveform[wf_start + i] - corr[min(off + i, corr_len - 1)]

            model_full = _decimated_model(
                buf,
                wf_templates[j],
                length_j,
                decays[j],
                final_sol,
                start,
                phase,
                upsample,
                eval_len,
            )
            model_curr = _decimated_model(
                buf,
                wf_templates[j],
                length_j,
                decays[j],
                best_sol,
                start,
                phase,
                upsample,
                eval_len,
            )
            model_zero = _decimated_model(
                buf,
                wf_templates[j],
                length_j,
                decays[j],
                best_sol,
                0.0,
                phase,
                upsample,
                eval_len,
            )
            chi_full = _chi2(target, model_full)
            chi_curr = _chi2(target, model_curr)
            chi_zero = _chi2(target - start, model_zero)
            chi_full = min(chi_full, chi_zero)
            if chi_curr < chi_full:
                final_sol = best_sol

            if final_sol > min_value:
                chi = min(chi_curr, chi_full)
                raw_chi[j] = chi
                if (
                    prior_w > 0.0
                    and final_sol * peaks[j] < PRIOR_MAX_AMPLITUDE * tmpl_max
                ):
                    dev = (final_sol - np.rint(final_sol)) / prior_sig
                    chi += prior_w * noise_var * dev * dev
                cses[j] = chi
            sols[j] = final_sol
            positions[j] = r0 * upsample + best_res
            res_idx[j] = best_res
            starts[j] = wf_start
            eval_lens[j] = eval_len

        best = -1
        best_chi = np.inf
        for j in range(n_tmpl):
            if not np.isnan(cses[j]) and cses[j] < best_chi:
                best_chi = cses[j]
                best = j
        if best < 0 or sols[best] < min_value:
            continue

        pre = 0 if close else min(PRE_SAMPLES, starts[best])
        n_ext = pre + eval_lens[best]
        ext = np.empty(n_ext)
        for i in range(n_ext):
            d = starts[best] - pre + i - r0 + PRE_SAMPLES
            ext[i] = (
                waveform[starts[best] - pre + i] - corr[min(max(d, 0), corr_len - 1)]
            )
        level = waveform[starts[best] - 1] if starts[best] >= 1 else 0.0
        mean_val = np.mean(ext) if len(ext) > 0 else 0.0
        chi_empty = 0.0
        chi_pulse = raw_chi[best]
        for i in range(len(ext)):
            d = ext[i] - mean_val
            chi_empty += d * d
        for i in range(pre):
            d = ext[i] - level
            chi_pulse += d * d
        if chi_empty < chi_pulse:
            continue

        found_pos[n_found] = positions[best]
        found_energy[n_found] = sols[best]
        found_tmpl[n_found] = best
        found_r0[n_found] = r0
        found_res[n_found] = res_idx[best]
        found_mean[n_found] = mean
        found_start[n_found] = starts[best]
        found_level[n_found] = waveform[starts[best] - 1] if starts[best] >= 1 else 0.0
        found_phase[n_found] = (upsample - res_idx[best] % upsample) % upsample
        for d in range(found_corr.shape[1]):
            found_corr[n_found, d] = corr[min(d + PRE_SAMPLES, corr_len - 1)]
        n_found += 1

    if n_found == 0:
        return

    order = np.argsort(found_pos[:n_found])
    n_out = 0
    max_out = len(out_energies)
    g0 = 0
    while g0 < n_found and n_out < max_out:
        g1 = g0 + 1
        while (
            g1 < n_found
            and found_pos[order[g1]] - found_pos[order[g0]] < MERGE_SAMPLES * upsample
        ):
            g1 += 1
        first = order[g0]
        if g1 - g0 == 1:
            energy = found_energy[first]
        else:
            energy = 0.0
            for m in range(g0, g1):
                energy += found_energy[order[m]]
            j = found_tmpl[first]
            r0 = found_r0[first]
            res = found_res[first]
            rows_w = wf_matrices[j].shape[0]
            next_r0 = found_r0[order[g1]] if g1 < n_found else n_wf
            rows = min(rows_w, next_r0 - r0, n_wf - r0)
            if rows >= MIN_REFIT_ROWS:
                num = 0.0
                den = 0.0
                for i in range(rows):
                    w = wf_matrices[j][i, res]
                    num += w * (
                        waveform[r0 + i]
                        - found_mean[first]
                        - found_corr[first, min(i, found_corr.shape[1] - 1)]
                    )
                    den += w * w
                full_diag = squared_wf_matrices[j, res, res]
                if den > 0 and num > 0 and den >= MIN_REFIT_NORM_FRACTION * full_diag:
                    energy = num / den
        g0 = g1
        if energy < min_value:
            continue
        out_energies[n_out] = energy
        out_t0s[n_out] = found_pos[first] / upsample
        out_template_nos[n_out] = found_tmpl[first] + 1
        n_out += 1
    solution_length[0] = n_out


@guvectorize(
    [
        "void(float32[::1], uint32, float32[::1], float32[::1])",
        "void(float64[::1], uint32, float64[::1], float64[::1])",
    ],
    "(n),()->(n),(n)",
    nopython=True,
    **nb_kwargs,
)
def pulse_spacing(
    t0: np.ndarray, n: int, dt_prev: np.ndarray, dt_next: np.ndarray
) -> None:
    """
    Samples to the previous and next fitted pulse of the event.

    A pulse that arrives while the SiPM cell recovers from the previous one
    (small ``dt_prev``) has a reduced gain.

    Parameters
    ----------
    t0 : numpy.ndarray
        Pulse start times from :func:`downselect_template`, in time order.
    n : int
        Number of valid entries of ``t0``.
    dt_prev, dt_next : numpy.ndarray
        Outputs: samples to the previous and the next pulse, ``NO_NEIGHBOUR``
        where there is none.

    Examples
    --------
    DSP config entry:

    .. code-block:: yaml

        dt_prev, dt_next:
          function: pulse_spacing
          module: legenddataflow.scripts.par.spms.dsp.sipms_fit
          args:
            - t0
            - solution_length
            - dt_prev(shape=100, vector_len=solution_length)
            - dt_next(shape=100, vector_len=solution_length)
    """
    dt_prev[:] = 0
    dt_next[:] = 0
    m = min(int(n), len(t0))
    for i in range(m):
        dt_prev[i] = t0[i] - t0[i - 1] if i > 0 else NO_NEIGHBOUR
        dt_next[i] = t0[i + 1] - t0[i] if i < m - 1 else NO_NEIGHBOUR


HC_TRUNCATE = 4.0
HC_MODEL_SAMPLES = 200
HC_FLAG_FALLBACK = 1
HC_FLAG_NEIGHBOUR = 2


@njit(cache=True)
def _smoothed_current(w, sigma, curr_width, out):
    """
    Gaussian smoothing with clamped edges, then a ``curr_width``-sample difference.

    Reproduces ``gaussian_filter1d`` followed by ``avg_current`` of the legacy
    SiPM chain. The kernel is cut at ``HC_TRUNCATE`` sigma, as in dspeed.

    Parameters
    ----------
    w : numpy.ndarray
        Waveform.
    sigma : float
        Gaussian sigma in samples.
    curr_width : int
        Difference width in samples.
    out : numpy.ndarray
        Output with ``len(w) - curr_width`` entries, filled in place.
    """
    n = len(w)
    lw = int(HC_TRUNCATE * sigma + 0.5)
    norm = 0.0
    for k in range(-lw, lw + 1):
        norm += np.exp(-0.5 * k * k / (sigma * sigma))
    smooth = np.empty(n)
    for i in range(n):
        acc = 0.0
        for k in range(-lw, lw + 1):
            j = i + k
            if j < 0:
                j = 0
            elif j >= n:
                j = n - 1
            acc += np.exp(-0.5 * k * k / (sigma * sigma)) * w[j]
        smooth[i] = acc / norm
    for i in range(n - curr_width):
        out[i] = (smooth[i + curr_width] - smooth[i]) / curr_width


@njit(cache=True)
def _template_setup(wf_templates, dpzs, upsample, model_samples):
    """
    Analytic tails, valid lengths and a work buffer for the template models.

    Parameters
    ----------
    wf_templates : numpy.ndarray
        Upsampled waveform templates, ``nan`` past the hand-over.
    dpzs : numpy.ndarray
        ``(tau1, tau2, frac)`` per template, in upsampled samples.
    upsample : int
        Upsampling factor of the templates.
    model_samples : int
        Tail length in raw samples.

    Returns
    -------
    decays : numpy.ndarray
        Upsampled tail per template, 1 at its first sample.
    tmpl_len : numpy.ndarray
        Number of valid samples per template.
    buf : numpy.ndarray
        Work buffer for :func:`_decimated_model`.
    """
    n_tmpl = wf_templates.shape[0]
    decay_len = model_samples * upsample
    ts = np.arange(decay_len)
    decays = np.empty((n_tmpl, decay_len))
    tmpl_len = np.empty(n_tmpl, dtype=np.int64)
    for j in range(n_tmpl):
        decays[j] = dpzs[j, 2] * np.exp(-ts / dpzs[j, 1]) + (1 - dpzs[j, 2]) * np.exp(
            -ts / dpzs[j, 0]
        )
        tmpl_len[j] = np.sum(~np.isnan(wf_templates[j]))
    buf = np.empty(int(np.max(tmpl_len)) + decay_len)
    return decays, tmpl_len, buf


@njit(cache=True)
def _pulse_start_and_phase(t0, upsample):
    """
    Raw start sample and upsampled phase of a fitted pulse.

    Inverts the conversion of :func:`downselect_template`.

    Parameters
    ----------
    t0 : float
        Pulse start from :func:`downselect_template`, in raw samples.
    upsample : int
        Upsampling factor of the templates.

    Returns
    -------
    wf_start : int
        First raw sample of the pulse model.
    phase : int
        Phase of the model, as used by :func:`_decimated_model`.
    """
    pos = int(np.floor(t0 * upsample + 0.5))
    r0 = pos // upsample
    res = pos % upsample
    wf_start = r0 + (1 if res != 0 else 0)
    phase = (upsample - res) % upsample
    return wf_start, phase


@guvectorize(
    [
        (
            "void(float32[::1], float32[::1], uint32[::1], float32[::1], uint32, "
            "float32[:,::1], float32[:,::1], int32, float32, int32, int32, "
            "float32[::1], uint32[::1])"
        ),
        (
            "void(float64[::1], float64[::1], uint32[::1], float64[::1], uint32, "
            "float64[:,::1], float64[:,::1], int32, float64, int32, int32, "
            "float64[::1], uint32[::1])"
        ),
    ],
    "(n),(m),(m),(m),(),(k,l),(k,j),(),(),(),()->(m),(m)",
    nopython=True,
    **nb_kwargs,
)
def hypercurrent_amplitude(
    waveform: np.ndarray,
    t0: np.ndarray,
    template_no: np.ndarray,
    energy: np.ndarray,
    n_pulses: int,
    wf_templates: np.ndarray,
    dpzs: np.ndarray,
    upsample: int,
    sigma: float,
    curr_width: int,
    search_window: int,
    energy_hc: np.ndarray,
    flag: np.ndarray,
) -> None:
    """
    Amplitude of every fitted pulse from the smoothed current at its time.

    Combines the template fit with the "hypercurrent" amplitude of the legacy
    SiPM chain. The template fit gives the pulse times, templates and pile-up
    decomposition. The amplitude is the maximum of the Gaussian-smoothed current
    (``sigma``, then a ``curr_width``-sample difference) within
    ``search_window`` samples after the fitted start, after the model of the
    other fitted pulses is subtracted. It is divided by the same value for a
    unit-amplitude template (phase 0, baseline in front), so ``energy_hc`` is in
    template units like ``energy``.

    The other pulses are modelled over ``HC_MODEL_SAMPLES`` raw samples
    (template and tail). A pulse whose model would end inside the window is not
    subtracted: the step at its end would look like a pulse in the current,
    while its tail that far out is flat.

    Parameters
    ----------
    waveform : numpy.ndarray
        Baseline-subtracted waveform.
    t0, template_no, energy : numpy.ndarray
        Outputs of :func:`downselect_template`: start sample with sub-sample
        resolution, template number (from 1) and amplitude.
    n_pulses : int
        Number of fitted pulses.
    wf_templates, dpzs : numpy.ndarray
        Upsampled waveform templates (``nan`` past the hand-over) and their
        ``(tau1, tau2, frac)`` tails, as in :func:`downselect_template`.
    upsample : int
        Upsampling factor of the templates.
    sigma : float
        Gaussian sigma in raw samples (2 in the legacy chain).
    curr_width : int
        Current difference width in raw samples (2 in the legacy chain).
    search_window : int
        Raw samples after the fitted start in which the current maximum is
        taken.
    energy_hc : numpy.ndarray
        Output: amplitude, same length as ``energy``.
    flag : numpy.ndarray
        Output: 1 where the template amplitude ``energy`` is used instead, 2
        where another pulse starts within ``search_window`` samples, else 0.
        Flag 1 is set if:

        - the template number is not valid;
        - the unit-amplitude template gives no positive current;
        - the window around the pulse start holds too few samples of the trace;
        - no positive current is left after the other pulses are subtracted
          (pulses inside the smoothing width).

    Examples
    --------
    DSP config entry:

    .. code-block:: yaml

        energy_hc, energy_hc_flag:
          function: hypercurrent_amplitude
          module: legenddataflow.scripts.par.spms.dsp.sipms_fit
          args:
            - wf_blsub
            - t0
            - template_no
            - energy
            - solution_length
            - db.templates.wf_templates
            - db.templates.dpzs
            - '4'
            - db.hc.gauss_width
            - db.hc.current_width
            - db.hc.search_window
            - energy_hc(shape=100, vector_len=solution_length)
            - energy_hc_flag(shape=100, vector_len=solution_length)
    """
    energy_hc[:] = 0
    flag[:] = 0
    n_p = min(int(n_pulses), len(t0))
    if n_p == 0 or wf_templates.shape[1] < 2:
        return
    n_wf = len(waveform)
    n_tmpl = wf_templates.shape[0]
    lw = int(HC_TRUNCATE * sigma + 0.5)

    decays, tmpl_len, buf = _template_setup(
        wf_templates, dpzs, upsample, HC_MODEL_SAMPLES
    )
    model_len = HC_MODEL_SAMPLES

    pad = lw + curr_width + 2
    unit = np.zeros(n_tmpl)
    for j in range(n_tmpl):
        seg = np.zeros(pad + model_len)
        seg[pad:] = _decimated_model(
            buf,
            wf_templates[j],
            tmpl_len[j],
            decays[j],
            1.0,
            0.0,
            0,
            upsample,
            model_len,
        )
        cur = np.empty(len(seg) - curr_width)
        _smoothed_current(seg, sigma, curr_width, cur)
        best = 0.0
        for i in range(pad, min(pad + search_window + 1, len(cur))):
            best = max(best, cur[i])
        unit[j] = best

    margin = lw + curr_width + 2
    for k in range(n_p):
        j = int(template_no[k]) - 1
        if j < 0 or j >= n_tmpl or unit[j] <= 0:
            energy_hc[k] = energy[k]
            flag[k] = HC_FLAG_FALLBACK
            continue
        start_k, _ = _pulse_start_and_phase(t0[k], upsample)
        a = max(start_k - margin, 0)
        b = min(start_k + search_window + margin + curr_width, n_wf)
        if b - a <= curr_width + 1:
            energy_hc[k] = energy[k]
            flag[k] = HC_FLAG_FALLBACK
            continue
        resid = np.empty(b - a)
        for i in range(b - a):
            resid[i] = waveform[a + i]
        neighbour = False
        for m in range(n_p):
            if m == k:
                continue
            start_m, phase_m = _pulse_start_and_phase(t0[m], upsample)
            if abs(start_m - start_k) <= search_window:
                neighbour = True
            if start_m >= b or start_m + model_len < b:
                continue
            jm = int(template_no[m]) - 1
            if jm < 0 or jm >= n_tmpl:
                continue
            model = _decimated_model(
                buf,
                wf_templates[jm],
                tmpl_len[jm],
                decays[jm],
                energy[m],
                0.0,
                phase_m,
                upsample,
                model_len,
            )
            for i in range(model_len):
                idx = start_m + i - a
                if 0 <= idx < b - a:
                    resid[idx] -= model[i]
        cur = np.empty(b - a - curr_width)
        _smoothed_current(resid, sigma, curr_width, cur)
        best = 0.0
        for i in range(start_k - a, min(start_k - a + search_window + 1, len(cur))):
            best = max(best, cur[i])
        if best <= 0:
            energy_hc[k] = energy[k]
            flag[k] = HC_FLAG_FALLBACK
        else:
            energy_hc[k] = best / unit[j]
            flag[k] = HC_FLAG_NEIGHBOUR if neighbour else 0


@guvectorize(
    [
        (
            "void(float32[::1], float32[::1], uint32[::1], float32[::1], uint32, "
            "float32[:,::1], float32[:,::1], float32[:,:,::1], float32[::1], float32[::1], "
            "int32, float32[::1], uint32[::1])"
        ),
        (
            "void(float64[::1], float64[::1], uint32[::1], float64[::1], uint32, "
            "float64[:,::1], float64[:,::1], float64[:,:,::1], float64[::1], float64[::1], "
            "int32, float64[::1], uint32[::1])"
        ),
    ],
    "(n),(m),(m),(m),(),(k,l),(k,j),(k,u,q),(k),(d),()->(m),(m)",
    nopython=True,
    **nb_kwargs,
)
def dplms_amplitude(
    waveform: np.ndarray,
    t0: np.ndarray,
    template_no: np.ndarray,
    energy: np.ndarray,
    n_pulses: int,
    wf_templates: np.ndarray,
    dpzs: np.ndarray,
    kernels: np.ndarray,
    pickoff: np.ndarray,
    domain: np.ndarray,
    upsample: int,
    energy_dplms: np.ndarray,
    flag: np.ndarray,
) -> None:
    """
    Amplitude of every fitted pulse from a DPLMS filter at its time.

    DPLMS (digital penalized least mean squares) is an optimal linear filter.
    The template fit gives the pulse times, templates and pile-up
    decomposition. The amplitude is the response of the template's DPLMS kernel
    to the waveform window that starts ``pickoff`` samples from the fitted
    start, after the model of the other fitted pulses is subtracted as in
    :func:`hypercurrent_amplitude`. The template step builds one kernel per
    template and sub-sample phase from the channel noise and the template shape
    (:mod:`.dplms`). The kernels are scaled so that a unit-amplitude template
    gives 1: ``energy_dplms`` is in template units like ``energy``.

    Unlike :func:`hypercurrent_amplitude`, small and negative values are kept: a
    linear filter fluctuates around zero on noise, and the hit-tier threshold
    removes these.

    Parameters
    ----------
    waveform : numpy.ndarray
        Baseline-subtracted waveform.
    t0, template_no, energy : numpy.ndarray
        Outputs of :func:`downselect_template`, as for
        :func:`hypercurrent_amplitude`.
    n_pulses : int
        Number of fitted pulses.
    wf_templates, dpzs : numpy.ndarray
        Upsampled waveform templates and their tails, as for
        :func:`hypercurrent_amplitude`.
    kernels : numpy.ndarray
        ``db.templates.dplms_kernels``, ``(n_templates, upsample, length)``.
    pickoff : numpy.ndarray
        ``db.templates.dplms_pickoff``: window start relative to the fitted
        pulse start, per template (negative: the window begins before the
        pulse).
    domain : numpy.ndarray
        ``db.templates.dplms_domain``, one element: 0 if the kernel acts on the
        waveform window, 1 if on its current. For the current, the window is one
        sample longer and is differenced after the other pulses are subtracted.
    upsample : int
        Upsampling factor of the templates.
    energy_dplms : numpy.ndarray
        Output: amplitude, same length as ``energy``.
    flag : numpy.ndarray
        Output: 1 where the template amplitude is used because there is no
        kernel (database default, invalid template, all-zero kernel) or the
        window leaves the trace, 2 where another pulse starts inside the window,
        else 0.

    Examples
    --------
    DSP config entry:

    .. code-block:: yaml

        energy_dplms, energy_dplms_flag:
          function: dplms_amplitude
          module: legenddataflow.scripts.par.spms.dsp.sipms_fit
          args:
            - wf_blsub
            - t0
            - template_no
            - energy
            - solution_length
            - db.templates.wf_templates
            - db.templates.dpzs
            - db.templates.dplms_kernels
            - db.templates.dplms_pickoff
            - db.templates.dplms_domain
            - '4'
            - energy_dplms(shape=100, vector_len=solution_length)
            - energy_dplms_flag(shape=100, vector_len=solution_length)
    """
    energy_dplms[:] = 0
    flag[:] = 0
    n_p = min(int(n_pulses), len(t0))
    if n_p == 0:
        return
    n_wf = len(waveform)
    n_tmpl = wf_templates.shape[0]
    length = kernels.shape[2]
    if length < 2 or wf_templates.shape[1] < 2 or kernels.shape[0] != n_tmpl:
        for k in range(n_p):
            energy_dplms[k] = energy[k]
            flag[k] = HC_FLAG_FALLBACK
        return
    decays, tmpl_len, buf = _template_setup(
        wf_templates, dpzs, upsample, HC_MODEL_SAMPLES
    )
    model_len = HC_MODEL_SAMPLES
    current = int(domain[0]) == 1
    n_win = length + 1 if current else length

    for k in range(n_p):
        j = int(template_no[k]) - 1
        start_k, phase_k = _pulse_start_and_phase(t0[k], upsample)
        usable = 0 <= j < n_tmpl and phase_k < kernels.shape[1]
        if usable:
            usable = False
            for i in range(length):
                if kernels[j, phase_k, i] != 0:
                    usable = True
                    break
        a = start_k + int(pickoff[j]) if usable else 0
        b = a + n_win
        if not usable or a < 0 or b > n_wf:
            energy_dplms[k] = energy[k]
            flag[k] = HC_FLAG_FALLBACK
            continue
        resid = np.empty(n_win)
        for i in range(n_win):
            resid[i] = waveform[a + i]
        neighbour = False
        for m in range(n_p):
            if m == k:
                continue
            start_m, phase_m = _pulse_start_and_phase(t0[m], upsample)
            if a <= start_m < b:
                neighbour = True
            if start_m >= b or start_m + model_len < b:
                continue
            jm = int(template_no[m]) - 1
            if jm < 0 or jm >= n_tmpl:
                continue
            model = _decimated_model(
                buf,
                wf_templates[jm],
                tmpl_len[jm],
                decays[jm],
                energy[m],
                0.0,
                phase_m,
                upsample,
                model_len,
            )
            for i in range(model_len):
                idx = start_m + i - a
                if 0 <= idx < n_win:
                    resid[idx] -= model[i]
        acc = 0.0
        if current:
            for i in range(length):
                acc += kernels[j, phase_k, i] * (resid[i + 1] - resid[i])
        else:
            for i in range(length):
                acc += kernels[j, phase_k, i] * resid[i]
        energy_dplms[k] = acc
        flag[k] = HC_FLAG_NEIGHBOUR if neighbour else 0
