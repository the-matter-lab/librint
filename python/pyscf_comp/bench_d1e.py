"""librint vs pyscfad: full derivative tensors of the 1e integrals.

d(S, T, V)/d(exponents, coefficients) for every integral, one core, one
worker process per engine and system; reports the median time of the three
tensors together and the worker's peak RSS.

Engines: librint (dscf.dSu/dTu/dVu), jax jacrev, jax jacfwd.

Usage:  ../../.venv/bin/python bench_d1e.py [out.json]
"""
import json
import os
import subprocess
import sys
import time

from bench_fair import _build_pyscf_mol, _median, _start_sampler, _time_n, _vmhwm_kb

SYSTEMS = [
    ("sto-3g", "H2O"), ("sto-3g", "NH3"), ("sto-3g", "CH4"), ("sto-3g", "C2H6"), ("sto-3g", "C6H6"),
    ("def2-svp", "H2O"), ("def2-svp", "NH3"), ("def2-svp", "CH4"), ("def2-svp", "HCN"),
    ("def2-svp", "H2CO"), ("def2-svp", "CH3OH"), ("def2-svp", "C2H6"), ("def2-svp", "C3H8"),
    ("def2-svp", "C4H10"), ("def2-svp", "C4H4O"), ("def2-svp", "C6H6"),
    ("cc-pvdz", "CH4"), ("cc-pvdz", "C2H6"), ("cc-pvdz", "C3H8"),
    ("def2-tzvp", "CH4"), ("def2-tzvp", "C3H8"),
]
INTS = ("int1e_ovlp", "int1e_kin", "int1e_nuc")
# BENCH_THREADS cores per run (default 1); the worker is pinned to that many
NTHREADS = int(os.environ.get("BENCH_THREADS", "1"))


def worker(engine, geo, basis):
    os.sched_setaffinity(0, set(sorted(os.sched_getaffinity(0))[:NTHREADS]))
    state = {"peak_kb": -1}
    _start_sampler(state)
    out = {}
    atom, mol_ref = _build_pyscf_mol(geo, basis)
    if engine == "librint":
        import librint
        fns = (librint.dscf.dSu, librint.dscf.dTu, librint.dscf.dVu)
        run = lambda: [f(mol_ref) for f in fns]
        res = run()
        out["n"] = int(sum(r.size for r in res))
    else:
        import jax
        jax.config.update("jax_platform_name", "cpu")
        jax.config.update("jax_enable_x64", True)
        from pyscfad import gto
        mol = gto.Mole()
        mol.atom = atom
        mol.unit = "Angstrom"
        mol.basis = basis
        mol.verbose = 0
        mol.cart = True
        mol.build(trace_coords=False, trace_exp=True, trace_ctr_coeff=True)
        jac = jax.jacrev if engine == "jax_rev" else jax.jacfwd
        fs = [jac(lambda m, name=name: m.intor(name)) for name in INTS]

        def run():
            r = [f(mol) for f in fs]
            for g in r:
                g.exp.block_until_ready()
                g.ctr_coeff.block_until_ready()
            return r
        res = run()
        out["n"] = int(sum(g.exp.size + g.ctr_coeff.size for g in res))
    # short runs are repeated for about a second in total (3 to 50 calls): the
    # median of three millisecond-scale calls in a fresh process is too noisy
    t0 = time.perf_counter()
    run()
    reps = max(3, min(50, int(1.0 / max(time.perf_counter() - t0, 1e-6))))
    out["median"] = _median(_time_n(run, reps))
    out["reps"] = reps
    out["peak_kb"] = max(state["peak_kb"], _vmhwm_kb())
    print("BENCH_JSON " + json.dumps(out), flush=True)


def spawn(engine, geo, basis, timeout):
    env = dict(os.environ, PYTHONHASHSEED="0")
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        env[var] = str(NTHREADS)
    env["LIBRINT_NUM_THREADS"] = str(NTHREADS)
    if NTHREADS == 1:
        env["XLA_FLAGS"] = "--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
    t0 = time.perf_counter()
    try:
        p = subprocess.run([sys.executable, os.path.abspath(__file__), "--worker", engine, geo, basis],
                           env=env, cwd=os.path.dirname(os.path.abspath(__file__)),
                           capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return {"status": "TIMEOUT", "wall": time.perf_counter() - t0}
    for line in p.stdout.splitlines():
        if line.startswith("BENCH_JSON "):
            return dict(json.loads(line[11:]), status="ok", wall=time.perf_counter() - t0)
    tail = "\n".join((p.stderr or "").splitlines()[-2:])
    oom = p.returncode in (137, -9) or "Unable to allocate" in tail or "MemoryError" in tail
    return {"status": "OOM" if oom else f"FAIL rc={p.returncode}", "stderr_tail": tail[-300:]}


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--worker":
        worker(*sys.argv[2:5])
        sys.exit(0)
    out_json = sys.argv[1] if len(sys.argv) > 1 else "bench_d1e_results.json"
    results, dead = {}, set()
    for basis, geo in SYSTEMS:
        for engine in ("librint", "jax_rev", "jax_fwd"):
            if engine in dead:
                continue
            r = spawn(engine, geo, basis, timeout=600)
            results[f"{geo}/{basis}|{engine}"] = r
            print(f"{geo}/{basis:10} {engine:8} {r['status']:10} "
                  f"{r.get('median', float('nan')):9.4f} s  {r.get('peak_kb', 0) / 2**20:6.2f} GiB  n={r.get('n')}", flush=True)
            if r["status"].startswith("FAIL") and len([k for k in results if k.endswith(engine)]) == 1:
                dead.add(engine)  # an engine that fails on the first system is unsupported, not slow
                print("   ", r.get("stderr_tail"), flush=True)
            with open(out_json, "w") as f:
                json.dump(results, f, indent=1)
