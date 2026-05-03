"""Parse a PDB file and return atom indices for side-chain order parameter calculations."""

import numpy as np
import MDAnalysis as mda


def pdb_index(filename: str) -> np.ndarray:
    """Parse a PDB file and return atom indices for side-chain order parameters.

    Parameters
    ----------
    filename : str
        Path to the PDB file.

    Returns
    -------
    np.ndarray, shape (159, 4)
        0-based atom indices. Columns are:
          [0] origin atom  (CA for most residues; CB for ALA; CA for GLY)
          [1] endpoint atom (CB for most residues; CA for ALA; HA1 for GLY)
          [2] terminal / third atom or 2/3 sentinel
          [3] 2/3 factor OR second terminal atom index
        The side-chain vector is computed as positions[endpoint] - positions[origin].
        Unset entries are -1.
    """
    u = mda.Universe(filename)
    atoms = u.atoms

    ind = np.full((159, 4), -1.0)
    j = 0

    for i, atom in enumerate(atoms):
        if j >= 159:
            break

        res = atom.resname
        name = atom.name

        if res == 'MET':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'CE':  ind[j, 2] = i; ind[j, 3] = 2/3; j += 1

        elif res == 'ILE':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'CG2': ind[j, 3] = i
            elif name == 'CD':  ind[j, 2] = i; j += 1

        elif res == 'SER':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'OG':  ind[j, 2] = i; ind[j, 3] = 2/3; j += 1

        elif res == 'LEU':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'CD1': ind[j, 2] = i
            elif name == 'CD2': ind[j, 3] = i; j += 1

        elif res == 'ALA':
            # For ALA: origin=CB, endpoint=CA (reversed vs. most residues)
            if name == 'N':     ind[j, 2] = i
            elif name == 'CA':  ind[j, 1] = i
            elif name == 'CB':  ind[j, 0] = i; ind[j, 3] = 2/3; j += 1

        elif res == 'VAL':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'CG1': ind[j, 2] = i
            elif name == 'CG2': ind[j, 3] = i; j += 1

        elif res == 'ASP':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'CG':  ind[j, 2] = i; ind[j, 3] = 2/3; j += 1

        elif res == 'ARG':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'CZ':  ind[j, 2] = i; ind[j, 3] = 2/3; j += 1

        elif res == 'GLU':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'CD':  ind[j, 2] = i; ind[j, 3] = 2/3; j += 1

        elif res == 'ASN':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'ND2': ind[j, 2] = i; ind[j, 3] = 2/3; j += 1

        elif res == 'PRO':
            if name == 'CD':    ind[j, 2] = i
            elif name == 'CA':  ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i; ind[j, 3] = 2/3; j += 1

        elif res == 'TRP':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'CZ3': ind[j, 2] = i; ind[j, 3] = 2/3; j += 1

        elif res == 'PHE':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'CZ':  ind[j, 2] = i; ind[j, 3] = 2/3; j += 1

        elif res == 'LYS':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'NZ':  ind[j, 2] = i; ind[j, 3] = 2/3; j += 1

        elif res == 'THR':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'OG1': ind[j, 2] = i
            elif name == 'CG2': ind[j, 3] = i; j += 1

        elif res == 'HSD':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'CE1': ind[j, 2] = i; ind[j, 3] = 2/3; j += 1

        elif res == 'GLN':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'OE1': ind[j, 2] = i
            elif name == 'NE2': ind[j, 3] = i; j += 1

        elif res == 'CYS':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'SG':  ind[j, 2] = i; ind[j, 3] = 2/3; j += 1

        elif res == 'TYR':
            if name == 'CA':    ind[j, 0] = i
            elif name == 'CB':  ind[j, 1] = i
            elif name == 'OH':  ind[j, 2] = i; ind[j, 3] = 2/3; j += 1

        elif res == 'GLY':
            # For GLY: origin=CA, endpoint=HA1
            if name == 'CA':    ind[j, 0] = i
            elif name == 'HA1': ind[j, 1] = i; ind[j, 2] = 2/3; ind[j, 3] = 2/3; j += 1

    return ind
