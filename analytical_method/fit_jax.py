"""Fit driver on the fast evaluator (batch_jax): scipy differential_evolution with a vectorised objective, so a whole
generation is one device call. Same objective, rules, bounds, seeds and json output as fit.py --targets (proto mode);
--anchor-tails and --sign are not supported.

    python fit_jax.py --de --fit-gamma --targets mrk97_01,mrk97_02,mrk97_07,mrk97_08,sjh06_02 --proto-map MAP \
        --gd-lo 20 --gd-hi 250 --gp-lo 100 --gp-hi 600 --popsize 16 --maxiter 80 --seed 4 --save-json OUT.json
    python fit_jax.py --eval-only --fit-gamma --targets ... --proto-map MAP --x0 point.json      # one point
    python fit_jax.py --check --fit-gamma ... --x0 point.json --ref-syn selfcheck_syn.npz      # against numpy fit.py
"""
import argparse, json, os, time
import numpy as np

import fit as F
from constants import TIED_IC4, GAMMA_D_GB, GAMMA_P_GB, TAU_EFFCA_GB
from batch_jax import Data, Evaluator


def to_A(X, fit_gamma, cpre_only, untie):
    """X (S, n) -> A (S, 8) in NAMES_A8 order, gd (S,), gp (S,)  (fit.unpack row by row)."""
    A, gd, gp = [], [], []
    for x in X:
        a, d, p = F.unpack(x, fit_gamma, cpre_only, untie)
        A.append([a[k] for k in F.NAMES_A8]); gd.append(d); gp.append(p)
    return np.array(A, float), np.array(gd, float), np.array(gp, float)


class Objective:
    def __init__(self, data, ev, cfg):
        self.d, self.ev, self.cfg = data, ev, cfg
        self.tgt = np.array([p["tgt"] for p in data.protos]); self.sem = np.array([p["sem"] for p in data.protos])
        self.w = np.array([float(p.get("w", 1.0)) for p in data.protos])
        self.t_dev = 0.0; self.t_host = 0.0; self.calls = 0

    def rules(self, td, tp):
        """fit.objective_proto's three validity rules per member; NaN where all pass."""
        out = np.full(td.shape[0], np.nan)
        for i in range(td.shape[0]):
            viol = np.maximum(td[i] - tp[i], 0.0)
            if viol.max() > 0:
                out[i] = 1e4 * (1.0 + viol.mean() / max(np.median(tp[i]), 1e-9)); continue
            frac = float((td[i] < self.d.peak).mean())
            if frac < F.MIN_ACTIVE:
                out[i] = 1e3 * (1.0 + (F.MIN_ACTIVE - frac)); continue
            fpot = float((tp[i] < self.d.peak).mean())
            if fpot < F.MIN_POT:
                out[i] = 1e3 * (1.0 + (F.MIN_POT - fpot))
        return out

    def full(self, X):
        t0 = time.time()
        X = np.atleast_2d(X)
        A, gd, gp = to_A(X, self.cfg["fit_gamma"], self.cfg["cpre_only"], self.cfg["untie"])
        td, tp = self.d.thetas(A)
        pen = self.rules(td, tp)
        t1 = time.time()
        rho, pred, den = self.ev(td, tp, gd, gp)
        t2 = time.time()
        err = (self.w * ((pred - self.tgt) / self.sem) ** 2).sum(1)
        err = np.where((den == 0).any(1), 1e3, err)
        err = np.where(np.isnan(pen), err, pen)
        self.t_host += (t1 - t0) + (time.time() - t2); self.t_dev += t2 - t1; self.calls += 1
        return err, pred, rho

    def __call__(self, Xt):          # scipy vectorized: Xt is (n_params, S)
        return self.full(np.asarray(Xt).T)[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", required=True); ap.add_argument("--proto-map", default="")
    ap.add_argument("--fit-gamma", action="store_true"); ap.add_argument("--cpre-only", action="store_true")
    ap.add_argument("--untie-apical", action="store_true"); ap.add_argument("--apical-syns", default="")
    ap.add_argument("--a-lo", type=float, default=1.0); ap.add_argument("--a-hi", type=float, default=5.0)
    ap.add_argument("--gd-lo", type=float, default=F.GAMMA_D_BOUNDS[0]); ap.add_argument("--gd-hi", type=float, default=F.GAMMA_D_BOUNDS[1])
    ap.add_argument("--gp-lo", type=float, default=F.GAMMA_P_BOUNDS[0]); ap.add_argument("--gp-hi", type=float, default=F.GAMMA_P_BOUNDS[1])
    ap.add_argument("--de", action="store_true"); ap.add_argument("--maxiter", type=int, default=60)
    ap.add_argument("--popsize", type=int, default=8); ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--tol", type=float, default=0.01); ap.add_argument("--atol", type=float, default=0.0)
    ap.add_argument("--x0", action="append", default=[]); ap.add_argument("--save-json", default=None)
    ap.add_argument("--eval-only", action="store_true")
    ap.add_argument("--check", action="store_true", help="compare with numpy fit.objective_proto (r2 point + random)")
    ap.add_argument("--n-random", type=int, default=20); ap.add_argument("--check-workers", type=int, default=7)
    ap.add_argument("--ref-syn", default="", help="fit.py --dump-eval _syn.npz to compare final rho per synapse")
    ap.add_argument("--chunk", type=int, default=32, help="events per scan step (C)")
    ap.add_argument("--unroll", type=int, default=1)
    ap.add_argument("--dtype", default="float64", choices=["float64", "float32"], help="rho / step arithmetic on the device")
    ap.add_argument("--pop", type=int, default=0, help="DE population size exactly (Latin hypercube init); 0 = popsize*n_params")
    ap.add_argument("--bench", type=int, default=0, help="time N population calls of size popsize*n_params")
    ap.add_argument("--bench-grid", default="", help="chunk:unroll:dtype,... each timed at every --bench-pops size")
    ap.add_argument("--bench-pops", default="96,160,960")
    ap.add_argument("--save-ref", default="", help="with --check: write points, numpy errors and numpy rho here")
    ap.add_argument("--refcheck", action="append", default=[], help="npz from --save-ref: compare this evaluator with it")
    args = ap.parse_args()
    if args.untie_apical and (args.cpre_only or not args.apical_syns):
        raise SystemExit("--untie-apical needs --apical-syns and excludes --cpre-only")

    import jax
    print(f"jax {jax.__version__} devices {jax.devices()}", flush=True)
    ids = [s.strip() for s in args.targets.split(",") if s.strip()]
    pmap = {}
    if args.proto_map:
        pmap = json.loads(args.proto_map if args.proto_map.lstrip().startswith("{") else open(args.proto_map).read())
    tg = F.load_targets(ids)
    bs = []
    for pid in ids:
        pm = pmap.get(pid, {})
        ext = pm.get("extracted", os.environ.get("ANALYTICAL_EXTRACTED"))
        bas = pm.get("basis", os.environ.get("ANALYTICAL_BASIS_DIR"))
        bs.append(dict(id=pid, extracted=ext, basis=bas, proto=pm.get("proto", tg[pid]["proto"]),
                       suffix=pm.get("suffix", ""), tgt=tg[pid]["tgt"], sem=tg[pid]["sem"], w=float(pm.get("weight", 1.0))))
    apical = F.load_apical_ids(args.apical_syns) if args.apical_syns else None
    t0 = time.time()
    d = Data(bs, a_lo=args.a_lo, a_hi=args.a_hi, cpre_only=args.cpre_only, C=args.chunk, apical=apical)
    print(f"load+compress {time.time()-t0:.1f} s: {d.N} synapses, {len(d.rec)} records, kept {100*d.kept_frac:.2f} % of samples, "
          f"{d.events} events in {d.K} lanes x {d.L} chunks x {d.C} (fill {d.fill:.2f})", flush=True)
    for p in d.protos:
        print(f"protocol {p['id']:9s} {p['proto']:12s} target {p['tgt']:.4f} +- {p['sem']:.4f}  {p['n_rec']} rec  src={p['extracted']}")
    ev = Evaluator(d, unroll=args.unroll, dtype=args.dtype)
    cfg = dict(fit_gamma=args.fit_gamma, cpre_only=args.cpre_only, untie=args.untie_apical)
    obj = Objective(d, ev, cfg)

    NAMES = F.NAMES_A_CPRE if args.cpre_only else (F.NAMES_A8 if args.untie_apical else F.NAMES_A)
    NA = len(NAMES)
    lo = np.array([args.a_lo] * NA + ([args.gd_lo, args.gp_lo] if args.fit_gamma else []))
    hi = np.array([args.a_hi] * NA + ([args.gd_hi, args.gp_hi] if args.fit_gamma else []))
    x0 = np.array([TIED_IC4[k] for k in NAMES] + ([GAMMA_D_GB, GAMMA_P_GB] if args.fit_gamma else []))
    seeds = F.seeds_from_json(args.x0, NAMES, args.fit_gamma, lo, hi) if args.x0 else []
    if seeds: x0 = seeds[0]

    t0 = time.time(); e0, p0, rho0 = obj.full(x0[None]); t1 = time.time(); e0b, _, _ = obj.full(x0[None])
    print(f"x0 err {e0[0]!r}  (first call incl. compile {t1-t0:.1f} s, second {time.time()-t1:.3f} s)")
    for p, v in zip(d.protos, p0[0]): print(f"EVAL pred {p['id']} {v!r}")

    if args.check:
        check(args, d, obj, bs, pmap, ids, x0, e0[0], p0[0], rho0[0], lo, hi, cfg)
    for f in args.refcheck:
        refcheck(f, obj, f"chunk {args.chunk} unroll {args.unroll} {args.dtype}")
    if args.bench:
        S = args.popsize * len(lo)
        X = lo + np.random.default_rng(0).random((S, len(lo))) * (hi - lo)
        obj.full(X); obj.t_dev = obj.t_host = 0.0
        t0 = time.time()
        for _ in range(args.bench): obj.full(X)
        dt = (time.time() - t0) / args.bench
        print(f"BENCH population {S}: {dt:.3f} s per call (device {obj.t_dev/args.bench:.3f}, host {obj.t_host/args.bench:.3f})"
              f" -> 81 calls (80 gens + init) {81*dt:.1f} s", flush=True)
    if args.bench_grid:        # repacks d: the objects above are not used after this
        bench_grid(args, d, cfg, lo, hi)
    if args.eval_only or args.check or ((args.bench or args.bench_grid or args.refcheck) and not args.de):
        return
    if not args.de:
        raise SystemExit("only --de is implemented here")

    from scipy.optimize import differential_evolution
    de_init = {}
    if seeds or args.pop:
        from scipy.stats import qmc
        S = max(args.pop or args.popsize * len(lo), len(seeds))
        pop = lo + qmc.LatinHypercube(d=len(lo), seed=args.seed).random(S) * (hi - lo)
        if seeds: pop[:len(seeds)] = np.array(seeds)
        de_init = {"init": pop}
        print(f"DE population {S}", flush=True)
    obj.t_dev = obj.t_host = 0.0; obj.calls = 0
    t0 = time.time()
    r = differential_evolution(obj, list(zip(lo, hi)), maxiter=args.maxiter, popsize=args.popsize, polish=False,
                               seed=args.seed, disp=True, tol=args.tol, atol=args.atol,
                               vectorized=True, updating="deferred", **de_init)
    wall = time.time() - t0
    print(f"DE wall {wall:.1f} s  nit {r.nit}  nfev {r.nfev}  calls {obj.calls}  device {obj.t_dev:.1f} s  host {obj.t_host:.1f} s  "
          f"optimiser {wall-obj.t_dev-obj.t_host:.1f} s", flush=True)
    xb, eb = r.x, r.fun
    a, gd, gp = F.unpack(xb, args.fit_gamma, args.cpre_only, args.untie_apical)
    _, pb, _ = obj.full(xb[None]); pred = {p["id"]: float(v) for p, v in zip(d.protos, pb[0])}
    print("\n=== best ===")
    for k in NAMES: print(f"  {k} = {a[k]:.6f}")
    print(f"  gamma_d = {gd:.4f}   gamma_p = {gp:.4f}   weighted err {eb:.3f}   evaluations {r.nfev}")
    for p in d.protos:
        print(f"  {p['id']:>9} {p['proto']:>12} {pred[p['id']]:9.4f} {p['tgt']:9.4f} {p['sem']:7.4f}")
    if args.save_json:
        params = {"gamma_d_GB_GluSynapse": float(gd), "gamma_p_GB_GluSynapse": float(gp),
                  **{k: float(a[k]) for k in F.NAMES_A8}, "tau_effca_GB_GluSynapse": TAU_EFFCA_GB}
        protos = {p["id"]: dict(proto=p["proto"], target=p["tgt"], sem=p["sem"], pred=pred[p["id"]],
                                extracted=p["extracted"], basis=p["basis"]) for p in d.protos}
        with open(args.save_json, "w") as f:
            json.dump({"params": params, "weighted_err": float(eb), "evaluations": int(r.nfev), "offline_curve": pred,
                       "protocols": protos, "evaluator": "fit_jax", "de_wall_s": wall, "argv": os.sys.argv}, f, indent=2)
        print(f"\n  params -> {args.save_json}")


def _np_point(x):
    """numpy reference at one point (fork-shared fit._BS): (objective as fit.objective_proto, final rho per synapse)."""
    c = F._CFG
    a, gd, gp = F.unpack(x, c["fit_gamma"], c["cpre_only"], c["untie"])
    err, rhos = 0.0, []
    for p in F._BS:
        b = p["batch"]; td, tp = b.thetas(a)
        rho = b.rho_full(td, tp, gd, gp); rhos.append(rho)
        summ, _ = b.curve(rho); m = dict(zip(summ.dt, summ["mean"]))
        err += p.get("w", 1.0) * ((m[p["dt"]] - p["tgt"]) / p["sem"]) ** 2
    return err, np.concatenate(rhos)


def compare(tag, e_ref, rho_ref, e_new, rho_new):
    rel = np.abs(e_new - e_ref) / np.abs(e_ref)
    dif = np.abs(rho_new - rho_ref).max(1)
    flips = ((rho_new >= 0.5) != (rho_ref >= 0.5)).sum(1)
    for i in range(len(e_ref)):
        print(f"{tag} {i:2d} numpy {e_ref[i]:.6f} jax {e_new[i]:.6f} rel {rel[i]:.2e} rho maxdiff {dif[i]:.2e} flips {flips[i]}")
    print(f"{tag} SUMMARY points {len(e_ref)}: max rel err {rel.max():.2e} (n>1% {(rel > 0.01).sum()}), "
          f"max rho diff {dif.max():.2e}, max flips {flips.max()} of {rho_ref.shape[1]}", flush=True)


def refcheck(path, obj, label):
    z = np.load(path)
    e, _, rho = obj.full(z["P"])
    compare(f"REFCHECK[{os.path.basename(path)} | {label}]", z["e_np"], z["rho_np"], e, rho)


def bench_grid(args, d, cfg, lo, hi):
    """Time one population call for every (chunk, unroll, dtype) and population size; refcheck each config."""
    from batch_jax import Evaluator
    pops = [int(v) for v in args.bench_pops.split(",")]
    rng = np.random.default_rng(0)
    for spec in args.bench_grid.split(","):
        C, U, dt = spec.split(":"); C = int(C); U = int(U)
        t0 = time.time(); d.pack(C); tp_ = time.time() - t0
        ev = Evaluator(d, unroll=U, dtype=dt); obj = Objective(d, ev, cfg)
        print(f"GRID chunk {C} unroll {U} {dt}: {d.K} lanes x {d.L} chunks, fill {d.fill:.2f}, pack {tp_:.1f} s", flush=True)
        for f in args.refcheck:
            refcheck(f, obj, f"chunk {C} unroll {U} {dt}")
        for S in pops:
            X = lo + rng.random((S, len(lo))) * (hi - lo)
            t0 = time.time(); obj.full(X); tc = time.time() - t0
            n = max(2, args.bench); t0 = time.time()
            for _ in range(n): obj.full(X)
            dt1 = (time.time() - t0) / n
            print(f"GRID chunk {C} unroll {U} {dt} pop {S}: {dt1:.3f} s per call (first {tc:.1f} s) -> 81 calls {81*dt1:.1f} s", flush=True)


def check(args, d, obj, bs, pmap, ids, x0, e_new, p_new, rho_new, lo, hi, cfg):
    """numpy fit.py at x0 and at n_random feasible points (error and final rho per synapse); rho against --ref-syn."""
    print("\n=== check against numpy ===", flush=True)
    if args.ref_syn:
        z = np.load(args.ref_syn); ref = []
        for m in d.rec:
            ref.append(z[f"{d.protos[m['pi']]['id']}__{m['pair']}__rho_pred"])
        ref = np.concatenate(ref)
        diff = np.abs(rho_new - ref); flips = int(((rho_new >= 0.5) != (ref >= 0.5)).sum())
        print(f"CHECK rho vs {args.ref_syn}: max |diff| {diff.max():.6f}  mean {diff.mean():.2e}  "
              f"side-of-0.5 flips {flips} / {d.N}", flush=True)
    rng = np.random.default_rng(12345); pts = []; tried = 0
    while len(pts) < args.n_random and tried < 2000000:
        X = lo + rng.random((1000, len(lo))) * (hi - lo); tried += 1000
        A, gd, gp = to_A(X, cfg["fit_gamma"], cfg["cpre_only"], cfg["untie"])
        td, tp = d.thetas(A)
        okm = np.flatnonzero(np.isnan(obj.rules(td, tp)))
        pts += [X[i] for i in okm[: args.n_random - len(pts)]]
    print(f"random: {len(pts)} feasible points out of {tried} drawn (the rest return the same rule penalty in both)", flush=True)
    P = np.array([x0] + pts)
    e_j, p_j, rho_j = obj.full(P)
    F._CFG.update(cfg); F._CFG["verbose"] = False
    F._BS[:] = F.build_proto_batches(ids, pmap, False, 1, None)
    if args.untie_apical:
        apical = F.load_apical_ids(args.apical_syns)
        for p in F._BS: p["batch"].is_apical = np.isin(p["batch"].syn, np.fromiter(apical, np.int64))
        print(f"apical: {sum(int(p['batch'].is_apical.sum()) for p in F._BS)} of {sum(p['batch'].N for p in F._BS)} synapses "
              f"(jax side {int(d.is_apical.sum())})", flush=True)
    F._POOL["peak"] = F.PooledBatch(F._BS).peak
    import multiprocessing as mp
    mp.set_start_method("fork", force=True)
    t0 = time.time()
    with mp.Pool(args.check_workers) as pool:
        res = pool.map(_np_point, list(P))
    e_np = np.array([r[0] for r in res]); rho_np = np.array([r[1] for r in res])
    print(f"numpy: {len(P)} evaluations in {time.time()-t0:.1f} s on {args.check_workers} workers")
    print(f"CHECK x0 err fit.objective_proto {F.objective_proto(x0)!r}  numpy rho path {e_np[0]!r}  jax {e_j[0]!r}")
    pr_np = F.proto_predictions(x0)
    for p, v in zip(d.protos, p_j[0]):
        print(f"CHECK x0 pred {p['id']} numpy {pr_np[p['id']]!r} jax {v!r} diff {v-pr_np[p['id']]:+.5f}")
    compare("CHECK", e_np, rho_np, e_j, rho_j)
    if args.save_ref:
        np.savez_compressed(args.save_ref, P=P, e_np=e_np, rho_np=rho_np, argv=np.array(os.sys.argv))
        print(f"reference -> {args.save_ref}")


if __name__ == "__main__":
    main()
    import resource
    print(f"maxrss {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6:.2f} GB", flush=True)
