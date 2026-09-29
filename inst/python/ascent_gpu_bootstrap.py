#!/usr/bin/env python
"""
ASCENT GPU bootstrap backend (JAX).

Called by ASCENT_algorithm(gpu = TRUE). Reads a work directory of CSVs written
by the R side and writes one basic-bootstrap p-value per pair.

Every bootstrap replicate of a pair shares the same design X and response y and
differs only in the resample weights, so a pair's bootstrap is a batch of
frequency-weighted GLM refits: warm-started at the observed coefficients and run
for a fixed number of IRLS iterations (uniform work -> GPU-friendly). Uses
float64 for parity with the ASCENT CPU engine.

Inputs in --dir:
  C.csv       (n, k)      shared covariate columns (no intercept, no peak)
  Y.csv       (P, n)      gene counts per pair
  ATAC.csv    (P, n)      (binarized) peak per pair
  params.csv  (P, k+3)    per pair: beta_hat[intercept, peak, cov1..covk], theta
Output:
  boot_p.csv  (P,)        basic-bootstrap p-value on the peak coefficient
"""
import os, sys, argparse
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True, help="work dir with C/Y/ATAC/params CSVs")
    ap.add_argument("--R", type=int, default=50000, help="bootstrap replicates per pair")
    ap.add_argument("--tile", type=int, default=12500, help="R-chunk (bounds GPU memory)")
    ap.add_argument("--niter", type=int, default=6, help="fixed warm-started IRLS iterations")
    ap.add_argument("--regr", default="negbin", choices=["poisson", "negbin"])
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    import jax
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    from functools import partial
    EPS = 1e-10

    @partial(jax.jit, static_argnames=("regr",))
    def irls_step(beta, X, y, f, theta, regr):
        eta = jnp.clip(jnp.einsum("np,rp->rn", X, beta), -30.0, 30.0)
        mu = jnp.exp(eta)
        W = mu if regr == "poisson" else mu * (theta / (theta + mu))
        Wf = W * f
        z = eta + (y[None, :] - mu) / mu
        A = jnp.einsum("rn,np,nq->rpq", Wf, X, X) + EPS * jnp.eye(X.shape[1])[None]
        b = jnp.einsum("rn,np,rn->rp", Wf, X, z)
        return jnp.linalg.solve(A, b[..., None])[..., 0]

    def basic_p(obs, boot):
        q = 2.0 * obs - boot
        fin = jnp.isfinite(q); R = jnp.sum(fin)
        zero = jnp.sum(fin & (q <= 0.0))
        pmid = 2.0 * jnp.minimum(zero / R, (R - zero) / R)
        return jnp.where((zero == 0) | (zero == R), 2.0 / R, pmid)

    D = args.dir
    load = lambda f: np.loadtxt(os.path.join(D, f), delimiter=",", ndmin=2)
    C = load("C.csv"); Y = load("Y.csv"); A = load("ATAC.csv"); P = load("params.csv")
    npair, n = Y.shape
    theta = P[:, -1]; beta = P[:, :-1]              # beta: (P, k+2) = [intercept, peak, covs]
    ones = np.ones(n)

    out = np.full(npair, np.nan)
    for i in range(npair):
        if not np.isfinite(beta[i]).all():
            continue                               # observed fit failed on the R side
        X = jnp.asarray(np.column_stack([ones, A[i], C]))
        y = jnp.asarray(Y[i]); bh = jnp.asarray(beta[i]); th = float(theta[i])
        coefs = []; done = 0; key = jax.random.PRNGKey(args.seed + i)
        while done < args.R:
            r = min(args.tile, args.R - done)
            key, k = jax.random.split(key)
            idx = jax.random.randint(k, (r, n), 0, n)
            f = jnp.zeros((r, n)).at[jnp.arange(r)[:, None], idx].add(1.0)
            b = jnp.broadcast_to(bh, (r, X.shape[1]))
            for _ in range(args.niter):
                b = irls_step(b, X, y, f, th, args.regr)
            coefs.append(b[:, 1]); done += r
        out[i] = float(basic_p(bh[1], jnp.concatenate(coefs)))

    outpath = args.out or os.path.join(D, "boot_p.csv")
    np.savetxt(outpath, out, delimiter=",")
    print(f"ASCENT-GPU: {npair} pairs x {args.R} reps ({args.regr}) on {jax.devices()[0]}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
