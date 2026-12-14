import ctypes
import numpy as np

from librint import library
from librint import utils

# The 2e analytic gradient (Enzyme reverse) is memory-safe only on the eri.rs
# kernel: cartesian shells, l <= GRAD_LMAX, any contraction, no range
# separation. Reject out-of-domain molecules with a catchable error here so the
# Rust guard's panic never aborts the process.
GRAD_LMAX = 4


def _require_grad_domain(mol):
    lmax = max(int(mol._bas[i, 1]) for i in range(mol.nbas))
    omega = float(mol._env[8]) if len(mol._env) > 8 else 0.0
    if lmax > GRAD_LMAX or omega != 0.0:
        raise ValueError(
            f"librint analytic 2e gradient supports only cartesian shells with "
            f"l <= {GRAD_LMAX} and no range separation (got max l = {lmax}, "
            f"omega = {omega}); the primal integrals (scf.int2e etc.) cover the "
            f"full domain."
        )


def grad(mol, P: np.ndarray) -> np.ndarray:
    _require_grad_domain(mol)
    atm, bas, env, nelec = utils.prep(mol)

    atm_ctypes = atm.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    bas_ctypes = bas.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    env_ctypes = env.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    P_ctypes = P.ctypes.data_as(ctypes.POINTER(ctypes.c_double))

    s1, s2 = utils.split(bas)
    denv_c = library.grad_c(atm_ctypes, len(atm.flatten()), bas_ctypes, len(bas.flatten()), env_ctypes, len(env.flatten()), P_ctypes, len(P.flatten()))
    return utils.take(denv_c, (1, s2 - s1)).flatten()

def _d1e_u(op, entry, mol) -> np.ndarray:
    atm, bas, env, nelec = utils.prep(mol)

    atm_ctypes = atm.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    bas_ctypes = bas.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    env_ctypes = env.ctypes.data_as(ctypes.POINTER(ctypes.c_double))

    nshells = utils.angl(bas, 0)

    s1, s2 = utils.split(bas)

    args = (atm_ctypes, len(atm.flatten()), bas_ctypes, len(bas.flatten()), env_ctypes, len(env.flatten()))
    if hasattr(library, "d1e_u_into"):
        # the library writes into our array: no second copy of the tensor
        out = np.zeros((nshells, nshells, s2 - s1))
        library.d1e_u_into(op, *args, out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), out.size)
        return out.transpose(2, 0, 1)
    d = entry(*args)
    return utils.take(d, (nshells, nshells, s2 - s1)).transpose(2, 0, 1)

def dSu(mol) -> np.ndarray:
    """Derivative of every overlap integral with respect to every basis
    exponent and coefficient, shape (nparams, nao, nao)."""
    return _d1e_u(0, library.dS_u, mol)

def dTu(mol) -> np.ndarray:
    """As dSu, for the kinetic energy integrals."""
    return _d1e_u(1, library.dT_u, mol)

def dVu(mol) -> np.ndarray:
    """As dSu, for the nuclear attraction integrals."""
    return _d1e_u(2, library.dV_u, mol)

def dSf(mol, P: np.ndarray) -> np.ndarray:
    atm, bas, env, nelec = utils.prep(mol)

    atm_ctypes = atm.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    bas_ctypes = bas.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    env_ctypes = env.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    P_ctypes = P.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    
    s1, s2 = utils.split(bas)

    dS_c = library.dS_c(atm_ctypes, len(atm.flatten()), bas_ctypes, len(bas.flatten()), env_ctypes, len(env.flatten()), P_ctypes, len(P.flatten()))
    return utils.take(dS_c, (s2 - s1,))


def dHcoref(mol, P: np.ndarray) -> np.ndarray:
    atm, bas, env, nelec = utils.prep(mol)

    atm_ctypes = atm.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    bas_ctypes = bas.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    env_ctypes = env.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    P_ctypes = P.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    
    s1, s2 = utils.split(bas)

    dH_c = library.dHcore_c(atm_ctypes, len(atm.flatten()), bas_ctypes, len(bas.flatten()), env_ctypes, len(env.flatten()), P_ctypes, len(P.flatten()))
    return utils.take(dH_c, (s2 - s1,))

def dRf(mol, P: np.ndarray) -> np.ndarray:
    _require_grad_domain(mol)
    atm, bas, env, nelec = utils.prep(mol)

    atm_ctypes = atm.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    bas_ctypes = bas.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    env_ctypes = env.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    P_ctypes = P.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    
    s1, s2 = utils.split(bas)

    dR_c = library.dR_c(atm_ctypes, len(atm.flatten()), bas_ctypes, len(bas.flatten()), env_ctypes, len(env.flatten()), P_ctypes, len(P.flatten()))
    return utils.take(dR_c, (s2 - s1,))

def danalyticalf(mol, P: np.ndarray) -> np.ndarray:
    _require_grad_domain(mol)
    atm, bas, env, nelec = utils.prep(mol)

    atm_ctypes = atm.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    bas_ctypes = bas.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    env_ctypes = env.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    P_ctypes = P.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    
    s1, s2 = utils.split(bas)

    dR_c = library.danalytical_c(atm_ctypes, len(atm.flatten()), bas_ctypes, len(bas.flatten()), env_ctypes, len(env.flatten()), P_ctypes, len(P.flatten()))
    return utils.take(dR_c, (s2 - s1,))

def danalyticalf_xyz(mol, P: np.ndarray) -> np.ndarray:
    """Gradient with respect to the atom coordinates, shape (natm, 3), in
    Hartree/Bohr. With a converged density P this is the RHF nuclear gradient."""
    _require_grad_domain(mol)
    atm, bas, env, nelec = utils.prep(mol)

    atm_ctypes = atm.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    bas_ctypes = bas.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    env_ctypes = env.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    P_ctypes = P.ctypes.data_as(ctypes.POINTER(ctypes.c_double))

    g = library.danalytical_xyz_c(atm_ctypes, len(atm.flatten()), bas_ctypes, len(bas.flatten()), env_ctypes, len(env.flatten()), P_ctypes, len(P.flatten()))
    return utils.take(g, (len(atm), 3))

def denergyf(mol, P: np.ndarray) -> np.ndarray:
    _require_grad_domain(mol)
    atm, bas, env, nelec = utils.prep(mol)

    atm_ctypes = atm.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    bas_ctypes = bas.ctypes.data_as(ctypes.POINTER(ctypes.c_int))
    env_ctypes = env.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    P_ctypes = P.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
    
    s1, s2 = utils.split(bas)

    dR_c = library.denergy_c(atm_ctypes, len(atm.flatten()), bas_ctypes, len(bas.flatten()), env_ctypes, len(env.flatten()), P_ctypes, len(P.flatten()))
    return utils.take(dR_c, (s2 - s1,))