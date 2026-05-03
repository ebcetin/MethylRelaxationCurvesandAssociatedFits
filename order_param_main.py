"""Process DCD trajectory files and compute side-chain order parameters.

Replaces order_param_main.m.  Configure BASE_DIR, PDB_FILE, and TIME_WINDOWS
to match the local directory layout before running.
"""

import os

import numpy as np

from corr_func import compute_corr_func
from pdb_index import pdb_index


# ---------------------------------------------------------------------------
# Configuration – edit to match your directory layout
# ---------------------------------------------------------------------------
BASE_DIR = '.'          # parent directory that contains each time-window folder
PDB_FILE = os.path.join(BASE_DIR, 'dhf-a107f.pdb')
N_RESIDUES = 159
TIME_WINDOW_NS = 10.0   # duration of each trajectory window (ns)

TIME_WINDOWS = [
    ('50-60ns',   'dhf-a107f-50-60ns.dcd'),
    ('60-70ns',   'dhf-a107f-60-70ns.dcd'),
    ('70-80ns',   'dhf-a107f-70-80ns.dcd'),
    ('80-90ns',   'dhf-a107f-80-90ns.dcd'),
    ('90-100ns',  'dhf-a107f-90-100ns.dcd'),
    ('100-110ns', 'dhf-a107f-100-110ns.dcd'),
    ('110-120ns', 'dhf-a107f-110-120ns.dcd'),
    ('120-130ns', 'dhf-a107f-120-130ns.dcd'),
    ('130-140ns', 'dhf-a107f-130-140ns.dcd'),
    ('140-150ns', 'dhf-a107f-140-150ns.dcd'),
    ('150-160ns', 'dhf-a107f-150-160ns.dcd'),
    ('160-170ns', 'dhf-a107f-160-170ns.dcd'),
    ('170-180ns', 'dhf-a107f-170-180ns.dcd'),
    ('180-190ns', 'dhf-a107f-180-190ns.dcd'),
    ('190-200ns', 'dhf-a107f-190-200ns.dcd'),
    ('200-210ns', 'dhf-a107f-200-210ns.dcd'),
]
# ---------------------------------------------------------------------------


def load_trajectory(pdb_file: str, dcd_file: str) -> np.ndarray:
    """Load a DCD trajectory into a (n_frames, n_atoms, 3) array."""
    import MDAnalysis as mda

    u = mda.Universe(pdb_file, dcd_file)
    positions = np.array([u.atoms.positions.copy() for _ in u.trajectory])
    return positions


def superimpose(positions: np.ndarray, ref_idx: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """Align all frames to the reference frame using the Kabsch algorithm.

    Parameters
    ----------
    positions : np.ndarray, shape (n_frames, n_atoms, 3)
    ref_idx : int
        Index of the reference frame (default 0).

    Returns
    -------
    rmsd_vals : np.ndarray, shape (n_frames,)
    aligned : np.ndarray, shape (n_frames, n_atoms, 3)
    """
    n_frames, n_atoms, _ = positions.shape
    ref = positions[ref_idx]
    ref_center = ref.mean(axis=0)
    ref_c = ref - ref_center

    rmsd_vals = np.zeros(n_frames)
    aligned = np.zeros_like(positions)

    for i in range(n_frames):
        frame = positions[i]
        frame_center = frame.mean(axis=0)
        frame_c = frame - frame_center

        H = frame_c.T @ ref_c
        U, _, Vt = np.linalg.svd(H)
        d = np.sign(np.linalg.det(Vt.T @ U.T))
        R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T

        frame_aligned = frame_c @ R.T
        diff = frame_aligned - ref_c
        rmsd_vals[i] = np.sqrt(np.mean(np.sum(diff ** 2, axis=1)))
        aligned[i] = frame_aligned + ref_center

    return rmsd_vals, aligned


def process_window(
    window_dir: str,
    dcd_path: str,
    atom_indices: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Process one time window: load, superimpose, compute correlation functions.

    Returns
    -------
    order_p : np.ndarray, shape (N_RESIDUES,)
    rmsd    : np.ndarray, shape (n_frames,)
    """
    print(f'  Loading {dcd_path}')
    positions = load_trajectory(PDB_FILE, dcd_path)

    print(f'  Superimposing {len(positions)} frames …')
    rmsd, positions = superimpose(positions)

    order_p = np.zeros(N_RESIDUES)
    for residue in range(N_RESIDUES):
        order_p[residue] = compute_corr_func(
            atom_indices[residue],
            residue + 1,        # 1-based residue ID to match original file names
            positions,
            TIME_WINDOW_NS,
            output_dir=window_dir,
        )

    return order_p, rmsd


def main() -> None:
    print('Parsing PDB …')
    atom_indices = pdb_index(PDB_FILE)

    for folder, dcd_name in TIME_WINDOWS:
        window_dir = os.path.join(BASE_DIR, folder)
        dcd_path = os.path.join(window_dir, dcd_name)

        if not os.path.isfile(dcd_path):
            print(f'WARNING: {dcd_path} not found – skipping.')
            continue

        print(f'\nProcessing {folder} …')
        order_p, rmsd = process_window(window_dir, dcd_path, atom_indices)

        np.savetxt(os.path.join(window_dir, 'Methyl_Order_Parameters_WT.dat'), order_p)
        np.savetxt(os.path.join(window_dir, 'rmsd.dat'), rmsd)
        print(f'  Saved order parameters and RMSD to {window_dir}')

    print('\nDone.')


if __name__ == '__main__':
    main()
