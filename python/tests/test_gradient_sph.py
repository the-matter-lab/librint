import pytest
import numpy as np
import pyscf

import librint
from pyscf_comp.geometries import geometries

# spherical bases with d and f shells
MOLECULES = [
    ("def2-svp", "H2O"),
    ("def2-svp", "CH4"),
    ("cc-pvdz", "NH3"),
    ("def2-tzvp", "H2O"),
]

def build(basis, geo):
    atom = '\n'.join(f"{a[0]} {0.529*a[2][0]} {0.529*a[2][1]} {0.529*a[2][2]}" for a in geometries[geo])
    mol = pyscf.gto.M(atom=atom, basis=basis, verbose=0)
    assert not mol.cart and mol.nao != mol.nao_cart()
    return mol

def rhf(mol):
    mf = pyscf.scf.RHF(mol)
    mf.verbose = 0
    mf.conv_tol = 1e-12
    mf.kernel()
    return mf

@pytest.mark.parametrize("basis, geo", MOLECULES)
def test_nuclear_gradient_matches_pyscf(basis, geo):
    mol = build(basis, geo)
    mf = rhf(mol)
    g_pyscf = mf.nuc_grad_method().kernel()
    g_librint = librint.dscf.danalyticalf_xyz(mol, mf.make_rdm1())
    assert np.abs(g_pyscf).max() > 1e-5
    np.testing.assert_allclose(g_librint, g_pyscf, atol=1e-6)

@pytest.mark.parametrize("basis, geo", MOLECULES[:2])
def test_basis_gradient_matches_finite_differences(basis, geo):
    mol = build(basis, geo)
    g = librint.dscf.danalyticalf(mol, rhf(mol).make_rdm1())

    s1, s2 = librint.utils.split(mol._bas)
    fd = np.zeros(s2 - s1)
    for j in range(s1, s2):
        x0 = mol._env[j]
        h = 1e-5 * max(1.0, abs(x0))
        mol._env[j] = x0 + h
        ep = rhf(mol).e_tot
        mol._env[j] = x0 - h
        em = rhf(mol).e_tot
        mol._env[j] = x0
        fd[j - s1] = (ep - em) / (2 * h)

    np.testing.assert_allclose(g, fd, atol=2e-6 * max(1.0, np.abs(fd).max()))
