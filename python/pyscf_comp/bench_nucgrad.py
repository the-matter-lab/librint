"""librint vs PySCF: RHF nuclear gradient at a converged density.

librint: dscf.danalyticalf_xyz (Enzyme reverse, coordinates active).
PySCF:   mf.nuc_grad_method().kernel() (hand-written analytic gradient).
One worker process per engine, system and thread count; reports the median
gradient time (SCF excluded), peak RSS and the max deviation between the two.

Usage:  ../../.venv/bin/python bench_nucgrad.py [out.json]
"""
import json
import os
import subprocess
import sys
import time

from bench_d1e import SYSTEMS
from bench_fair import _build_pyscf_mol, _median, _start_sampler, _time_n, _vmhwm_kb


def worker(engine, geo, basis, threads):
    if threads == "1":
        os.sched_setaffinity(0, {sorted(os.sched_getaffinity(0))[0]})
    state = {"peak_kb": -1}
    _start_sampler(state)
    import pyscf
    _, mol = _build_pyscf_mol(geo, basis)
    mf = pyscf.scf.RHF(mol)
    mf.verbose = 0
    mf.conv_tol = 1e-11
    mf.max_memory = 200   # direct SCF: no incore ERI tensor in the peak
    mf.direct_scf = True
    mf.kernel()
    out = {"scf_peak_kb": _vmhwm_kb()}
    if engine == "librint":
        import librint
        P = mf.make_rdm1()
        run = lambda: librint.dscf.danalyticalf_xyz(mol, P)
    else:
        grad = mf.nuc_grad_method()
        grad.verbose = 0
        run = lambda: grad.kernel()
    g = run()
    out["median"] = _median(_time_n(run, 3))
    out["grad"] = g.tolist()
    out["peak_kb"] = max(state["peak_kb"], _vmhwm_kb())
    print("BENCH_JSON " + json.dumps(out), flush=True)


def spawn(engine, geo, basis, threads, timeout=1200):
    env = dict(os.environ, PYTHONHASHSEED="0")
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "LIBRINT_NUM_THREADS"):
        env[var] = threads
    try:
        p = subprocess.run([sys.executable, os.path.abspath(__file__), "--worker", engine, geo, basis, threads],
                           env=env, cwd=os.path.dirname(os.path.abspath(__file__)),
                           capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return {"status": "TIMEOUT"}
    for line in p.stdout.splitlines():
        if line.startswith("BENCH_JSON "):
            return dict(json.loads(line[11:]), status="ok")
    return {"status": f"FAIL rc={p.returncode}", "stderr_tail": "\n".join((p.stderr or "").splitlines()[-2:])[-300:]}


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--worker":
        worker(*sys.argv[2:6])
        sys.exit(0)
    out_json = sys.argv[1] if len(sys.argv) > 1 else "bench_nucgrad_results.json"
    ncpu = str(len(os.sched_getaffinity(0)))
    results = {}
    for basis, geo in SYSTEMS:
        for threads in ("1", ncpu):
            r = {e: spawn(e, geo, basis, threads) for e in ("librint", "pyscf")}
            ok = all(v["status"] == "ok" for v in r.values())
            diff = max(abs(a - b) for ra, rb in zip(r["librint"]["grad"], r["pyscf"]["grad"]) for a, b in zip(ra, rb)) if ok else None
            for e, v in r.items():
                v.pop("grad", None)
                results[f"{geo}/{basis}|{e}|{threads}"] = v
            results[f"{geo}/{basis}|maxdiff|{threads}"] = diff
            fmt = lambda v: f"{v.get('median', float('nan')):8.4f} s {v.get('peak_kb', 0) / 2**20:5.2f} GiB" if v["status"] == "ok" else v["status"]
            print(f"{geo}/{basis:10} threads={threads:>2}  librint {fmt(r['librint'])}   pyscf {fmt(r['pyscf'])}   maxdiff {diff}", flush=True)
            with open(out_json, "w") as f:
                json.dump(results, f, indent=1)
