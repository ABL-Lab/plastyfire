"""Fast evaluator for the analytical plasticity fit: compressed traces + one JAX scan for a whole population.

Same rule as batch.Batch.rho_full (explicit step per stored sample, depression gated off above theta_p,
clip to [0, 1]) and the same EPSP read-out as model.epsp_ratio, in float64.

1. Compression (exact up to the step rule). With every a-coefficient >= a_lo, no threshold of a synapse can lie
   below floor = min over the bounds of a*c_pre + b*c_post (a_lo*(c_pre + c_post) for c >= 0; a_lo*c_pre
   with --cpre-only). A sample with effcai <= floor switches no term on, so between kept samples
   (effcai > floor) only the slow cubic acts:  rho' = -rho(1-rho)(1/2-rho)/tau_ind. With x = rho - 1/2 that is
   x' = x(1/4 - x^2), so u = x^2 is logistic and a gap of length t (in units of tau_ind) is solved exactly:
   u = u0 e^{t/2} / (1 + 4 u0 (e^{t/2} - 1)), sign(x) kept. The numpy code takes explicit steps of h = dt/tau_ind
   ~ 3.6e-6 there; the difference is O(h) and far below the pass marks. On the G3_8 data 1-3 % of samples are kept.
2. Lane packing. Each synapse becomes runs of kept samples; each run is cut into chunks of C events, the gap before
   the run is applied once at its first chunk and the tail gap after the synapse's last chunk, so the C steps inside
   a chunk are plain explicit steps. Synapses are packed back to back into K lanes (longest first, least-filled
   lane), so the scan length is about the longest synapse, not the sum. Inside a chunk the synapse is fixed, so its
   thresholds are gathered once. At a synapse's first chunk rho is reset to its rho0, at its last it is written out.
3. Population. Every array op carries a leading population axis P (the vmap is written out as broadcasting).
4. EPSP. Linear superposition of binarised rho (>= 0.5) over the per-pair basis, as model.epsp_from_basis, done as
   a (P, N) @ (N, records) product; a pair whose basis raises in numpy (missing file, all-zero config, or a
   singleton that is switched on) is dropped from its protocol mean, as Batch.curve does.
Non-uniform traces (npz with t_ms): step k has h_k = (t_{k+1} - t_k)/tau_ind, the last sample h = 0 (left-point
rule as written in extract.py) -- hypothesis (untested): no extract with t_ms was available to check it against.
"""
import glob, heapq, os
import numpy as np

from constants import RHO_STAR_GB, TAU_IND_GB, RHO_BINARY_THRESHOLD
import model as M
from batch import _proto_dt

assert RHO_STAR_GB == 0.5, "the closed-form gap flow assumes rho* = 1/2"


def _floor(cp, cq, a_lo, a_hi, cpre_only):
    """Lowest threshold any parameter set inside the bounds can give each synapse."""
    lo = lambda c: np.where(c >= 0, a_lo, a_hi) * c
    f = lo(cp) + (0.0 if cpre_only else lo(cq))
    return f - 1e-9 * np.abs(f)          # keep a hair more: extra samples are exact, missing ones are not


class Data:
    """All protocols of a fit, compressed and lane-packed. Host (numpy) side."""

    def __init__(self, bs, a_lo=1.0, a_hi=5.0, cpre_only=False, C=32, apical=None, lanes_factor=1.0):
        """bs: list of dict(id, extracted, basis, proto, suffix, tgt, sem, w) -- one per protocol."""
        self.C = C
        seqs = []                      # per synapse: (gap, e, h) arrays incl. tail event
        cp_all, cq_all, r0_all, peak_all, syn_all, ro_all = [], [], [], [], [], []
        rec = []                       # per record: dict(proto index, pair, slice into synapses, basis)
        self.protos = []
        n0 = 0; kept = 0; total = 0
        for pi, p in enumerate(bs):
            fs = sorted(glob.glob(os.path.join(p["extracted"], f"*__{p['proto']}{p.get('suffix', '')}.npz")))
            if not fs:
                raise FileNotFoundError(f"{p['id']}: no npz for {p['proto']} in {p['extracted']}")
            dts = set()
            for f in fs:
                pair, proto = os.path.basename(f)[:-4].split("__")
                d = np.load(f)
                e = d["effcai"]; n, T = e.shape
                cp = d["c_pre"].astype(np.float64); cq = d["c_post"].astype(np.float64)
                if "t_ms" in d.files:
                    t = d["t_ms"].astype(np.float64)
                    hk = np.append(np.diff(t), 0.0) / 1000.0 / TAU_IND_GB
                else:
                    hk = np.full(T, (float(d["dt_ms"]) / 1000.0) / TAU_IND_GB)
                Hc = np.concatenate([[0.0], np.cumsum(hk)])          # Hc[k] = time before sample k
                fl = _floor(cp, cq, a_lo, a_hi, cpre_only)
                for i in range(n):
                    k = np.flatnonzero(e[i] > fl[i])
                    prev = np.concatenate([[-1], k[:-1]])
                    gap = Hc[k] - Hc[prev + 1]                        # cubic-only time before sample k
                    tail = Hc[T] - Hc[k[-1] + 1] if len(k) else Hc[T]
                    seqs.append((np.append(gap, tail), np.append(e[i, k], -np.inf).astype(np.float32),
                                 np.append(hk[k], 0.0)))
                    kept += len(k)
                total += n * T
                cp_all.append(cp); cq_all.append(cq); r0_all.append(d["rho0"].astype(np.float64))
                ro_all.append(d["rho_obs"]); syn_all.append(d["syn"]); peak_all.append(e.max(axis=1).astype(np.float64))
                rec.append(dict(pi=pi, pair=pair, sl=slice(n0, n0 + n), basis=p.get("basis")))
                n0 += n; dts.add(_proto_dt(proto))
            self.protos.append(dict(p, dt=_proto_dt(p["proto"]), n_rec=len(fs)))
        self.N = n0
        self.c_pre = np.concatenate(cp_all); self.c_post = np.concatenate(cq_all)
        self.rho0 = np.concatenate(r0_all); self.rho_obs = np.concatenate(ro_all)
        self.syn = np.concatenate(syn_all); self.peak = np.concatenate(peak_all)
        self.rec = rec
        self.kept_frac = kept / total
        self.is_apical = np.zeros(self.N, bool) if apical is None else np.isin(self.syn, np.fromiter(apical, np.int64))
        self.seqs = seqs
        self.pack(C, lanes_factor)
        self._epsp()

    # ---- lane packing ----------------------------------------------------------------------------
    def pack(self, C, lanes_factor=1.0):
        """Chunks of C events. Every run of consecutive kept samples starts a new chunk, so the cubic-only gap
        before a run is applied once at the chunk start (Gpre); the tail gap of a synapse is applied after its
        last chunk (Gpost). Inside a chunk only plain steps remain. Padding events: e = -inf, h = 0 (no-ops)."""
        self.C = C
        chunks = []                                   # per synapse: list of (gpre, e[C], h[C]) and its tail gap
        for g, e, h in self.seqs:
            g, e, h = g[:-1], e[:-1], h[:-1]          # drop the tail pseudo-event; tail = self.seqs[s][0][-1]
            starts = np.flatnonzero(np.r_[True, g[1:] > 0]) if len(g) else np.array([], int)
            cs = []
            for r, a in enumerate(starts):
                b = starts[r + 1] if r + 1 < len(starts) else len(g)
                for c0 in range(a, b, C):
                    c1 = min(c0 + C, b)
                    cs.append((g[a] if c0 == a else 0.0, e[c0:c1], h[c0:c1]))
            if not cs:
                cs.append((0.0, e[:0], h[:0]))
            chunks.append(cs)
        nch = np.array([len(c) for c in chunks])
        cap = int(nch.max())
        K = max(1, int(np.ceil(nch.sum() / cap * lanes_factor)))
        heap = [(0, l) for l in range(K)]; lanes = [[] for _ in range(K)]
        for s in np.argsort(-nch, kind="stable"):
            f, l = heapq.heappop(heap); lanes[l].append(s); heapq.heappush(heap, (f + nch[s], l))
        L = max(f for f, _ in heap)
        N = self.N
        E = np.full((L, K, C), -np.inf, np.float32); H = np.zeros((L, K, C))
        GP = np.zeros((L, K)); GQ = np.zeros((L, K))
        SID = np.full((L, K), N, np.int32); ST = np.zeros((L, K), bool); EN = np.zeros((L, K), bool)
        for l, ss in enumerate(lanes):
            c = 0
            for s in ss:
                ST[c, l] = True
                for gp_, e_, h_ in chunks[s]:
                    GP[c, l] = gp_; E[c, l, :len(e_)] = e_; H[c, l, :len(h_)] = h_; SID[c, l] = s; c += 1
                EN[c - 1, l] = True; GQ[c - 1, l] = self.seqs[s][0][-1]
        self.lanes = dict(E=E, H=H, GP=GP, GQ=GQ, SID=SID, ST=ST, EN=EN)
        self.K, self.L = K, L
        self.events = int(sum(len(s[0]) - 1 for s in self.seqs))
        self.fill = self.events / (K * L * C)

    # ---- EPSP read-out (model.epsp_ratio, linear in the binarised rho) ----------------------------
    def _epsp(self):
        R = len(self.rec); N = self.N
        e0 = np.zeros(R); fac = np.zeros(R); ok = np.zeros(R, bool)
        dm = np.zeros(N); miss = np.zeros(N, bool)
        for r, m in enumerate(self.rec):
            sl = m["sl"]; n = sl.stop - sl.start
            pre, post = m["pair"].split("-")
            try:
                df = M.load_basis(pre, post, m["basis"])
                b_m, b_s = M.epsp_from_basis(df, self.rho0[sl])
            except Exception:
                miss[sl] = True; continue
            if b_m == 0:
                continue
            z = ",".join(["0"] * n)
            e0[r] = float(df.loc[df["config"] == z]["mean"].values[0])
            for i in range(n):
                s = ["0"] * n; s[i] = "1"
                row = df.loc[df["config"] == ",".join(s)]
                if row.empty: miss[sl.start + i] = True
                else: dm[sl.start + i] = float(row["mean"].values[0]) - e0[r]
            fac[r] = (1.0 + min((b_s / b_m) ** 2, 0.25)) / b_m
            ok[r] = True
        S2R = np.zeros((N, R))
        for r, m in enumerate(self.rec): S2R[m["sl"], r] = 1.0
        R2P = np.zeros((R, len(self.protos)))
        for r, m in enumerate(self.rec): R2P[r, m["pi"]] = 1.0
        self.ep = dict(e0=e0, fac=fac, ok=ok, dm=dm, miss=miss.astype(np.float64), S2R=S2R, R2P=R2P)

    # ---- thresholds ------------------------------------------------------------------------------
    def thetas(self, A):
        """A: (P, 8) a-coefficients in fit.NAMES_A8 order -> td, tp (P, N)."""
        ap = self.is_apical[None, :]
        c = lambda j, k: np.where(ap, A[:, k:k + 1], A[:, j:j + 1])
        return (c(0, 4) * self.c_pre + c(1, 5) * self.c_post,
                c(2, 6) * self.c_pre + c(3, 7) * self.c_post)


class Evaluator:
    """Device side: one jitted call per population. Needs jax (GPU if present, else CPU).
    dtype: float64 (default, the numpy arithmetic) or float32 for rho and the step (the trace is float32 anyway)."""

    def __init__(self, data, unroll=1, dtype="float64"):
        os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
        import jax, jax.numpy as jnp
        jax.config.update("jax_enable_x64", True)
        self.jax, self.jnp = jax, jnp
        d = data; N = d.N; C = d.C; K = d.K     # fixed at build time: Data.pack may repack later
        ft = jnp.float64 if dtype == "float64" else jnp.float32
        self.ft = ft
        lz = {k: jnp.asarray(v) for k, v in d.lanes.items()}
        lz["H"] = lz["H"].astype(ft); lz["GP"] = lz["GP"].astype(ft); lz["GQ"] = lz["GQ"].astype(ft)
        if ft == jnp.float64: lz["E"] = lz["E"].astype(ft)      # compare in float64 as numpy does
        ep = {k: jnp.asarray(v) for k, v in d.ep.items()}
        rho0 = jnp.asarray(np.append(d.rho0, 0.0)).astype(ft)
        thr = RHO_BINARY_THRESHOLD

        def flow(rho, g):
            x = rho - 0.5; u0 = x * x
            em = jnp.expm1(0.5 * g)
            u = u0 * (1.0 + em) / (1.0 + 4.0 * u0 * em)
            return jnp.where(g > 0, 0.5 + jnp.sign(x) * jnp.sqrt(u), rho)

        def rho_final(td, tp, gd, gp):
            P = td.shape[0]
            inf = jnp.full((P, 1), jnp.inf, ft)
            td = jnp.concatenate([td.astype(ft), inf], 1); tp = jnp.concatenate([tp.astype(ft), inf], 1)
            gd = gd.astype(ft)[:, None]; gp = gp.astype(ft)[:, None]

            def body(carry, x):
                rho, out = carry
                e, h, gpre, gpost, sid, st, en = x
                tdc = td[:, sid]; tpc = tp[:, sid]
                rho = jnp.where(st[None, :], rho0[sid][None, :], rho)
                rho = flow(rho, gpre[None, :])
                for i in range(C):
                    ei = e[None, :, i]
                    dep = (ei > tdc).astype(ft); pot = (ei > tpc).astype(ft)
                    rho = rho + h[None, :, i] * (-rho * (1 - rho) * (0.5 - rho)
                                                 + pot * gp * (1 - rho)
                                                 - dep * (1 - pot) * gd * rho)
                    rho = jnp.clip(rho, 0.0, 1.0)
                rho = flow(rho, gpost[None, :])
                out = out.at[:, jnp.where(en, sid, N)].set(rho)
                return (rho, out), None

            init = (jnp.zeros((P, K), ft), jnp.zeros((P, N + 1), ft))
            (_, out), _ = jax.lax.scan(body, init, (lz["E"], lz["H"], lz["GP"], lz["GQ"], lz["SID"], lz["ST"], lz["EN"]),
                                       unroll=unroll)
            return out[:, :N].astype(jnp.float64)

        def evaluate(td, tp, gd, gp):
            rho = rho_final(td, tp, gd, gp)
            on = (rho >= thr).astype(jnp.float64)
            a_m = ep["e0"][None, :] + (on * ep["dm"][None, :]) @ ep["S2R"]
            bad = ((on * ep["miss"][None, :]) @ ep["S2R"]) > 0
            valid = (ep["ok"][None, :] & ~bad).astype(jnp.float64)
            ratio = jnp.where(valid > 0, a_m * ep["fac"][None, :], 0.0)
            num = ratio @ ep["R2P"]; den = valid @ ep["R2P"]
            return rho, num / jnp.maximum(den, 1.0), den

        self._eval = jax.jit(evaluate)

    def __call__(self, td, tp, gd, gp):
        jnp = self.jnp
        rho, pred, den = self._eval(jnp.asarray(td), jnp.asarray(tp), jnp.asarray(gd), jnp.asarray(gp))
        return np.asarray(rho), np.asarray(pred), np.asarray(den)
