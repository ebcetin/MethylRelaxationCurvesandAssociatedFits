"""Collect per-residue correlation function data from all time-window directories.

Replaces data_collection.m.  Set BASE_DIR to the parent folder that contains
each time-window sub-directory.  Saves corr_data.npz to BASE_DIR/Average/.
"""

import os

import numpy as np


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
BASE_DIR = '.'
N_RESIDUES = 159
N_TIMEPOINTS = 5000   # rows in each M_Corr_Func_R*.dat file

TIME_WINDOW_DIRS = [
    '50-60ns',
    '60-70ns',
    '70-80ns',
    '80-90ns',
    '90-100ns',
    '100-110ns',
    '110-120ns',
    '120-130ns',
    '130-140ns',
    '140-150ns',
    '150-160ns',
    '160-170ns',
    '170-180ns',
    '180-190ns',
    '190-200ns',
    '200-210ns',
]
# ---------------------------------------------------------------------------


def load_corr_file(path: str, n_timepoints: int) -> np.ndarray:
    """Load a correlation-function .dat file, clipping negative values to 0.

    Returns a 1-D array of length n_timepoints.  If the file contains fewer
    rows than n_timepoints the remainder is left as zero.
    """
    data = np.loadtxt(path)
    out = np.zeros(n_timepoints)
    n = min(len(data), n_timepoints)
    out[:n] = np.where(data[:n] < 0.0, 0.0, data[:n])
    return out


def main() -> None:
    n_windows = len(TIME_WINDOW_DIRS)

    # corr_data[residue, timepoint, window]
    corr_data = np.zeros((N_RESIDUES, N_TIMEPOINTS, n_windows))

    for w_idx, folder in enumerate(TIME_WINDOW_DIRS):
        window_dir = os.path.join(BASE_DIR, folder)
        print(f'Reading window {folder} …')

        for res in range(N_RESIDUES):
            resid = res + 1     # 1-based to match file names
            dat_path = os.path.join(window_dir, f'M_Corr_Func_R{resid}.dat')

            if not os.path.isfile(dat_path):
                # Leave as zeros if file is missing (matches MATLAB continue)
                continue

            corr_data[res, :, w_idx] = load_corr_file(dat_path, N_TIMEPOINTS)

    out_dir = os.path.join(BASE_DIR, 'Average')
    os.makedirs(out_dir, exist_ok=True)

    out_path = os.path.join(out_dir, 'corr_data.npz')
    np.savez(out_path, corr_data=corr_data)
    print(f'\nSaved corr_data.npz to {out_dir}')


if __name__ == '__main__':
    main()
