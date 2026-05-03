"""Statistical analysis and bi-exponential fitting of correlation function data.

Replaces analysis.m.  Reads corr_data.npz produced by data_collection.py and
writes End_Parameters.npz plus per-residue PNG figures.

Run from the Average/ directory, or set WORK_DIR below.
"""

import os
import warnings

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
WORK_DIR = os.path.join('.', 'Average')   # directory containing corr_data.npz
N_RESIDUES = 159
N_TIMEPOINTS = 5000
FIT_POINTS = 3500       # fit the first 3500 time points (0–7 ns)
FIT_TIME_MAX = 7.0      # ns
ORDER_PARAM_START = 1499  # 0-based index → MATLAB 1500 (average from here to end)
N_MULTISTART = 50       # number of random starting points for fitting
# ---------------------------------------------------------------------------


def biexp_model(t: np.ndarray, tau_f: float, beta: float, tau_s: float, s: float) -> np.ndarray:
    """Bi-exponential decay: (1-s)*exp(-(t/tau_f)^beta) + s*exp(-t/tau_s)."""
    return (1.0 - s) * np.exp(-((t / tau_f) ** beta)) + s * np.exp(-t / tau_s)


def fit_residue(s: float, xdata: np.ndarray, ydata: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Fit the bi-exponential model with multiple random starting points.

    Parameters
    ----------
    s : float
        Fixed order parameter.
    xdata, ydata : np.ndarray
        Time axis (ns) and correlation function values.
    rng : np.random.Generator
        Random number generator for reproducible multi-start sampling.

    Returns
    -------
    np.ndarray, shape (3,)
        Best-fit parameters [tau_f, beta, tau_s].
    """
    if s == 0.0:
        return np.zeros(3)

    # Bind s into the model so curve_fit only optimises [tau_f, beta, tau_s]
    def model(t, tau_f, beta, tau_s):
        return biexp_model(t, tau_f, beta, tau_s, s)

    bounds_lower = [1e-10, 1e-10, 1e-10]
    bounds_upper = [np.inf, 1.0,   np.inf]
    default_p0 = np.array([1.0, 0.4, 10.0])

    best_params = default_p0.copy()
    best_cost = np.inf

    starts = [default_p0] + [
        np.array([
            rng.uniform(0.01, 5.0),
            rng.uniform(0.01, 0.99),
            rng.uniform(1.0, 100.0),
        ])
        for _ in range(N_MULTISTART - 1)
    ]

    for p0 in starts:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            try:
                popt, _ = curve_fit(
                    model, xdata, ydata,
                    p0=p0,
                    bounds=(bounds_lower, bounds_upper),
                    maxfev=20000,
                )
                cost = float(np.sum((ydata - model(xdata, *popt)) ** 2))
                if cost < best_cost:
                    best_cost = cost
                    best_params = popt
            except Exception:
                pass

    return best_params


def main() -> None:
    data_path = os.path.join(WORK_DIR, 'corr_data.npz')
    print(f'Loading {data_path} …')
    corr_data = np.load(data_path)['corr_data']   # (N_RESIDUES, N_TIMEPOINTS, n_windows)

    # ---- mean and standard deviation across time windows -------------------
    corr_mean = corr_data.mean(axis=2)   # (N_RESIDUES, N_TIMEPOINTS)
    corr_std  = corr_data.std(axis=2)
    n_windows = corr_data.shape[2]
    corr_stderr = corr_std / np.sqrt(n_windows)

    np.savez(
        os.path.join(WORK_DIR, 'corr_average.npz'),
        mean=corr_mean,
        std=corr_std,
        stderr=corr_stderr,
    )

    # ---- long-time-scale order parameter -----------------------------------
    order_parameter = corr_mean[:, ORDER_PARAM_START:].mean(axis=1)  # (N_RESIDUES,)
    np.save(os.path.join(WORK_DIR, 'order_parameter.npy'), order_parameter)

    # ---- bi-exponential fitting --------------------------------------------
    xdata = np.linspace(0.0, FIT_TIME_MAX, FIT_POINTS)
    rng = np.random.default_rng(42)

    tau_fast = np.zeros(N_RESIDUES)
    tau_slow = np.zeros(N_RESIDUES)
    beta     = np.zeros(N_RESIDUES)

    for i in range(N_RESIDUES):
        s = float(order_parameter[i])
        ydata = corr_mean[i, :FIT_POINTS]

        print(f'  Fitting residue {i + 1}/{N_RESIDUES} (S={s:.3f}) …')
        params = fit_residue(s, xdata, ydata, rng)

        tau_fast[i] = params[0]
        beta[i]     = params[1]
        tau_slow[i] = params[2]

    np.savez(
        os.path.join(WORK_DIR, 'End_Parameters.npz'),
        Order=order_parameter,
        TaoF=tau_fast,
        Beta=beta,
        TaoS=tau_slow,
    )
    print('Saved End_Parameters.npz')

    # ---- plot correlation functions with fits --------------------------------
    for i in range(N_RESIDUES):
        s     = float(order_parameter[i])
        tf    = float(tau_fast[i])
        beta_ = float(beta[i])
        ts    = float(tau_slow[i])

        ydata = corr_mean[i, :FIT_POINTS]
        y_fit = biexp_model(xdata, tf, beta_, ts, s)

        ybar   = float(ydata.mean())
        SStot  = float(np.sum((ydata - ybar) ** 2))
        SSres  = float(np.sum((ydata - y_fit) ** 2))
        R2     = 1.0 - SSres / SStot if SStot > 0 else float('nan')

        fig, ax = plt.subplots()
        ax.plot(xdata, ydata, 'b', label='Correlation Function')
        ax.plot(xdata, y_fit, 'r', label='Fit')
        ax.set_ylim([0, 1])
        ax.set_xlim([0, FIT_TIME_MAX])
        ax.legend()
        ax.set_title(f'Correlation Function – Residue {i + 1}')
        ax.set_xlabel('Time (ns)')
        ax.set_ylabel('C(t)')

        ax.text(
            0.77, 0.72,
            f'$R^2$: {R2:.2f}',
            transform=ax.transAxes,
            fontsize=9,
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.7),
        )
        eq = (
            f'y=(1−{s:.2f})·exp(−(x/{tf:.2f})$^{{{beta_:.2f}}}$)'
            f'+{s:.2f}·exp(−x/{ts:.2f})'
        )
        ax.text(
            0.05, 0.08,
            eq,
            transform=ax.transAxes,
            fontsize=7,
            bbox=dict(boxstyle='round', facecolor='white', alpha=0.7),
        )

        fig.savefig(os.path.join(WORK_DIR, f'Corr_and_Fit_R{i + 1}.png'))
        plt.close(fig)

    print('Done.')


if __name__ == '__main__':
    main()
