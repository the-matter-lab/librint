import numpy as np
import pyscf
from pyscf import gto, scf

import librint
from librint import components

WATER = "O 0 0 0; H 0 0.757 0.587; H 0 -0.757 0.587"
B = 0.52917721092


def test_split_reproduces_the_basis():
    # a generally contracted p shell and a d shell on O, p shells on H
    basis = {
        "O": gto.basis.load("6-31g", "O")
        + [[1, [5.0, 0.3, 0.1], [1.2, 0.5, 0.4], [0.3, 0.4, 0.8]], [2, [0.8, 1.0]]],
        "H": gto.basis.load("6-31g", "H") + [[1, [1.1, 1.0]]],
    }
    mol = gto.M(atom=WATER, basis=basis, cart=True, verbose=0)
    mol2, C = components.split_components(mol)

    assert C.shape == (mol.nao_cart(), mol2.nao_cart())
    assert mol2.nao_cart() > mol.nao_cart()
    for name in ("int1e_ovlp", "int1e_kin", "int1e_nuc"):
        np.testing.assert_allclose(C @ mol2.intor(name) @ C.T, mol.intor(name), atol=1e-12)

    mf = scf.RHF(mol)
    mf.conv_tol = 1e-12
    e_ref = mf.kernel()
    e, P = components.rhf(mol2, C)
    assert abs(e - e_ref) < 1e-9
    np.testing.assert_allclose(P, mf.make_rdm1(), atol=1e-6)


def test_component_gradient():
    mol = gto.M(atom=WATER, basis="6-31g", cart=True, verbose=0)
    mol2, C = components.split_components(mol)
    e, P = components.rhf(mol2, C)
    g = librint.dscf.danalyticalf(mol2, components.embed(P, C))
    s1, _ = librint.utils.split(mol2._bas)

    mf = scf.RHF(mol)
    mf.conv_tol = 1e-12
    mf.kernel()
    g_ref = librint.dscf.danalyticalf(mol, mf.make_rdm1())
    r1, _ = librint.utils.split(mol._bas)

    bas, bas2 = mol._bas, mol2._bas
    h = 1e-5
    checked = 0
    for i in range(mol.nbas):
        if bas[i, 0] != 0 or bas[i, 1] != 1:      # the p shells of oxygen
            continue
        copies = [j for j in range(mol2.nbas)
                  if bas2[j, 0] == 0 and bas2[j, 1] == 1 and bas2[j, 2] == bas[i, 2]
                  and np.allclose(mol2.bas_exp(j), mol.bas_exp(i))]
        assert len(copies) == 3
        nprim = bas[i, 2]
        for k in range(2 * nprim):                # exponents, then coefficients
            ptr = 5 if k < nprim else 6
            per_component = []
            for j in copies:
                t = bas2[j, ptr] + k % nprim
                per_component.append(g[t - s1])
                if k % nprim == nprim - 1:        # finite differences on the outermost primitive
                    fd = 0.0
                    for sign in (1, -1):
                        m = mol2.copy()
                        m._env = mol2._env.copy()
                        m._env[t] += sign * h
                        fd += sign * components.rhf(m, C)[0]
                    assert abs(g[t - s1] - fd / (2 * h)) < 1e-6
                    checked += 1
            # the shared parameter of the plain basis moves all three components
            assert abs(sum(per_component) - g_ref[bas[i, ptr] + k % nprim - r1]) < 1e-8
            # and in water the components are not equivalent
            if ptr == 5:
                assert np.ptp(per_component) > 1e-5
    assert checked == 12


def test_floating_centre_gradient():
    def build(pos):
        return gto.M(atom=WATER + f"; ghost-H {pos[0]} {pos[1]} {pos[2]}",
                     basis={"O": "6-31g", "H": "6-31g", "ghost-H": [[0, [0.9, 1.0]]]},
                     cart=True, verbose=0)

    def run(mol):
        mf = scf.RHF(mol)
        mf.conv_tol = 1e-12
        return mf.kernel(), mf

    pos = np.array([0.0, 0.40, 0.33])
    mol = build(pos)
    assert list(mol.atom_charges()) == [8, 1, 1, 0]
    e, mf = run(mol)
    g = librint.dscf.danalyticalf_xyz(mol, mf.make_rdm1())

    h = 1e-4
    fd = np.zeros(3)
    for d in range(3):
        for sign in (1, -1):
            p = pos.copy()
            p[d] += sign * h * B
            fd[d] += sign * run(build(p))[0]
    fd /= 2 * h
    assert np.abs(g[3]).max() > 1e-3
    np.testing.assert_allclose(g[3], fd, atol=1e-7)
    np.testing.assert_allclose(g, mf.nuc_grad_method().kernel(), atol=1e-6)
