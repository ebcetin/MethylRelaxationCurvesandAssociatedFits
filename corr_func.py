"""Compute second-order correlation functions for methyl side-chain order parameters."""

import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def compute_corr_func(
    index_list: np.ndarray,
    resid: int,
    positions: np.ndarray,
    x: float,
    output_dir: str = '.',
) -> float:
    """Compute the second-order correlation function for a residue's side-chain vector.

    Parameters
    ----------
    index_list : array-like, shape (4,)
        0-based atom indices [origin_atom, endpoint_atom, terminal_atom, factor].
        -1 indicates unset. Side-chain vector = positions[endpoint] - positions[origin].
    resid : int
        Residue ID used for output file naming.
    positions : np.ndarray, shape (n_frames, n_atoms, 3)
        Trajectory positions after superimposition.
    x : float
        Time window duration in nanoseconds.
    output_dir : str
        Directory in which to save the .dat file and figure.

    Returns
    -------
    float
        Last value of the second-order correlation function (C(t_max)).
    """
    if index_list[0] < 0 or index_list[1] < 0:
        return 0.0

    n_frames = positions.shape[0]
    tao = min(int(x * 500), n_frames - 1)

    origin_idx = int(index_list[0])
    endpoint_idx = int(index_list[1])

    # Side-chain vector: shape (3, n_frames)
    r_side = (positions[:, endpoint_idx, :] - positions[:, origin_idx, :]).T

    norms = np.linalg.norm(r_side, axis=0)  # (n_frames,)
    norms[norms == 0.0] = 1.0               # guard against zero-length vectors
    nr_side = r_side / norms                 # normalised, shape (3, n_frames)

    # Second-order correlation function C(tau) = <P2(u(t)·u(t+tau))>
    # where P2(x) = 1.5*x^2 - 0.5.
    # tau here is the MATLAB-convention 1-based lag index:
    #   tau=1 → lag 0 (autocorrelation = 1)
    #   tau=k → lag k-1
    s_corr = np.zeros(tao)

    for tau in range(1, tao + 1):
        n = n_frames - tau
        if n <= 0:
            break

        # First-order dot products at this lag
        # Left frames: 0..n-1  |  Right frames: (tau-1)..(tau-1+n-1) = (tau-1)..(n_frames-2)
        g_col = np.einsum(
            'ki,ki->i',
            nr_side[:, :n],
            nr_side[:, tau - 1:tau - 1 + n],
        )

        # Second-order: apply P2 only where g is non-zero
        l_col = np.where(g_col != 0.0, 1.5 * g_col ** 2 - 0.5, 0.0)
        nnz = np.count_nonzero(l_col)
        if nnz > 0:
            s_corr[tau - 1] = np.sum(l_col) / nnz

    out_dat = os.path.join(output_dir, f'M_Corr_Func_R{resid}.dat')
    np.savetxt(out_dat, s_corr)

    x_corr = np.linspace(0, x, tao)
    fig, ax = plt.subplots()
    ax.plot(x_corr, s_corr)
    ax.set_ylim([0, 1])
    ax.set_title('Methyl Axis Second Order Correlation Function')
    ax.set_xlabel('Time (ns)')
    ax.set_ylabel('C(t)')
    fig.savefig(os.path.join(output_dir, f'M_Corr_Func_R{resid}.png'))
    plt.close(fig)

    return float(s_corr[-1])
