"""Basis parameters per angular component.

A shell shares its exponents and contraction coefficients between all its
angular components, so the gradient of such a parameter is the sum over the
components. `split_components` repeats a shell once per cartesian component
and returns the map that takes one component from each copy. Every component
then has parameters of its own, and the ordinary gradients return their
derivatives separately:

    mol2, C = split_components(mol)
    e, P = rhf(mol2, C)                           # SCF in the per-component basis
    g = dscf.danalyticalf(mol2, C.T @ P @ C)      # one entry per parameter of mol2

The entries of `g` follow `mol2._env`: with `s1, _ = utils.split(mol2._bas)`,
exponent `k` of shell `s` is `g[mol2._bas[s, 5] + k - s1]` and its coefficient
`g[mol2._bas[s, 6] + k - s1]`.

`C` ties the components to the axes of the molecule's frame. A component
along another direction (a bond, say) is `R @ C` with a rotation `R` among the
used functions of that shell; everything above takes any such matrix.

The functions that `C` leaves out are still computed, so the integral loops
see more basis functions than the calculation uses.
"""
import numpy as np

ANG_OF, NPRIM_OF, NCTR_OF, PTR_EXP, PTR_COEFF = 1, 2, 3, 5, 6


def split_components(mol, lmin=1):
    """Give every cartesian component of the shells with l >= `lmin` its own
    exponents and coefficients.

    Returns `(mol2, C)`. `mol2` is a copy of `mol` in which each such shell
    appears once per component; the parameters of a copy are shared between
    the atoms of one element, as the original ones are. `C` has one row per
    basis function of `mol` and one column per basis function of `mol2`; row
    `mu` selects the function of `mol2` that stands for function `mu`. While
    all copies hold the same parameters, `C @ X2 @ C.T` is the integral matrix
    of `mol`.

    `mol2` is edited at the `_bas`/`_env` level: do not call `build()` on it.
    """
    if not mol.cart:
        raise ValueError("split_components needs a cartesian basis (mol.cart = True)")
    bas = np.asarray(mol._bas, dtype=np.int32)
    env = np.asarray(mol._env, dtype=np.double)

    ncart = lambda l: (l + 1) * (l + 2) // 2
    new_bas, origin, added, blocks = [], [], [], {}
    n_env = len(env)
    for i, b in enumerate(bas):
        l, nprim, nctr = int(b[ANG_OF]), int(b[NPRIM_OF]), int(b[NCTR_OF])
        if l < lmin:
            new_bas.append(b.copy())
            origin.append((i, -1))
            continue
        for c in range(ncart(l)):
            r = b.copy()
            if c > 0:
                # atoms of one element point at the same block; so do their copies
                key = (int(b[PTR_EXP]), int(b[PTR_COEFF]), c)
                if key not in blocks:
                    e = env[b[PTR_EXP]:b[PTR_EXP] + nprim]
                    k = env[b[PTR_COEFF]:b[PTR_COEFF] + nprim * nctr]
                    blocks[key] = (n_env, n_env + nprim)
                    added += [e, k]
                    n_env += nprim * (1 + nctr)
                r[PTR_EXP], r[PTR_COEFF] = blocks[key]
            new_bas.append(r)
            origin.append((i, c))

    mol2 = mol.copy()
    mol2._bas = np.asarray(new_bas, dtype=np.int32)
    mol2._env = np.concatenate([env] + added)

    loc, loc2 = mol.ao_loc_nr(cart=True), mol2.ao_loc_nr(cart=True)
    C = np.zeros((loc[-1], loc2[-1]))
    for j, (i, c) in enumerate(origin):
        b = bas[i]
        n, nctr = ncart(int(b[ANG_OF])), int(b[NCTR_OF])
        for ictr in range(nctr):
            for comp in (range(n) if c < 0 else (c,)):
                C[loc[i] + ictr * n + comp, loc2[j] + ictr * n + comp] = 1.0
    return mol2, C


def embed(P, C):
    """Density of the per-component basis in the basis of the expanded molecule."""
    return C.T @ P @ C


def rhf(mol2, C, conv_tol=1e-12, max_cycle=200):
    """Restricted Hartree-Fock in the basis `C` selects from `mol2`, with
    PySCF. Returns the energy and the density matrix in that basis.

    Meant as the reference SCF for small molecules: it holds the two-electron
    integrals of `mol2` in memory.
    """
    from pyscf import ao2mo, gto, scf

    n = C.shape[0]
    S = C @ mol2.intor("int1e_ovlp") @ C.T
    h = C @ (mol2.intor("int1e_kin") + mol2.intor("int1e_nuc")) @ C.T
    eri = ao2mo.restore(8, ao2mo.incore.full(mol2.intor("int2e", aosym="s8"), C.T), n)

    # PySCF's route to an SCF on given integrals: an empty molecule that only
    # carries the electron count and the nuclear repulsion
    carrier = gto.M(verbose=0)
    carrier.nelectron = mol2.nelectron
    carrier.incore_anyway = True
    e_nuc = mol2.energy_nuc()
    carrier.energy_nuc = lambda *args: e_nuc

    mf = scf.RHF(carrier)
    mf.get_hcore = lambda *args: h
    mf.get_ovlp = lambda *args: S
    mf._eri = eri
    mf.conv_tol = conv_tol
    mf.max_cycle = max_cycle
    e = mf.kernel(dm0=np.zeros((n, n)))
    if not mf.converged:
        raise RuntimeError("SCF in the per-component basis did not converge")
    return e, mf.make_rdm1()
