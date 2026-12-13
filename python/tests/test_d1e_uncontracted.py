import pytest
import numpy as np
import pyscf

import librint
from pyscf_comp.geometries import geometries

CASES = [("sto-3g", "H2O"), ("def2-svp", "H2O"), ("sto-3g", "CH4")]
INTS = [("int1e_ovlp", "dSu"), ("int1e_kin", "dTu"), ("int1e_nuc", "dVu")]

@pytest.mark.parametrize("basis, geo", CASES)
@pytest.mark.parametrize("intor, fn", INTS)
def test_matches_finite_differences(basis, geo, intor, fn):
    atom = '\n'.join(f"{a[0]} {0.529*a[2][0]} {0.529*a[2][1]} {0.529*a[2][2]}" for a in geometries[geo])
    mol = pyscf.gto.M(atom=atom, basis=basis, verbose=0)
    mol.cart = True

    d = getattr(librint.dscf, fn)(mol)
    s1, s2 = librint.utils.split(mol._bas)
    assert d.shape[0] == s2 - s1

    fd = np.zeros_like(d)
    for j in range(s1, s2):
        x0 = mol._env[j]
        h = 1e-6 * max(1.0, abs(x0))
        mol._env[j] = x0 + h
        ip = mol.intor(intor)
        mol._env[j] = x0 - h
        im = mol.intor(intor)
        mol._env[j] = x0
        fd[j - s1] = (ip - im) / (2 * h)

    assert np.abs(d).max() > 1e-3
    np.testing.assert_allclose(d, fd, atol=1e-6 * np.abs(fd).max())
