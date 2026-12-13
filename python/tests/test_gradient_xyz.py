import pytest
import numpy as np
import pyscf

import librint
from pyscf_comp.geometries import geometries

MOLECULES = [
    ("sto-3g", "H2"),
    ("sto-3g", "HF"),
    ("sto-3g", "LIH"),
    ("sto-3g", "H2O"),
    ("def2-svp", "H2O"),
    ("sto-3g", "NH3"),
    ("sto-3g", "CH4"),
]

@pytest.mark.parametrize("basis, geo", MOLECULES)
def test_nuclear_gradient_matches_pyscf(basis, geo):
    molecule = geometries[geo]
    atom = '\n'.join([f"{a[0]} {0.529*a[2][0]} {0.529*a[2][1]} {0.529*a[2][2]}" for a in molecule])

    mol = pyscf.gto.M(atom=atom, basis=basis, verbose=0)
    mol.cart = True

    mf = pyscf.scf.RHF(mol)
    mf.verbose = 0
    mf.conv_tol = 1e-11
    mf.kernel()
    P = mf.make_rdm1()

    g_pyscf = mf.nuc_grad_method().kernel()
    g_librint = librint.dscf.danalyticalf_xyz(mol, P)

    # not a trivially zero gradient (CH4 here is close to its minimum)
    assert np.abs(g_pyscf).max() > 1e-5
    np.testing.assert_allclose(g_librint, g_pyscf, atol=1e-6)
