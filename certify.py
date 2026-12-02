#!/usr/bin/env python3
"""Krawczyk interval certifier for planar central configurations of n equal masses.

1. Multistart damped Newton on F_i(q)=q_i - sum (q_i-q_j)/|q_i-q_j|^3 = 0 (numpy).
2. Rotate body 1 (farthest from origin) to the positive x axis; polish in the checker's square system G.
3. Build a box around each solution, certify with check.py's own krawczyk (outward rounded),
   greedily keep boxes the checker can prove pairwise distinct.
4. Write submission/ccs.json.
Usage: certify.py [n] [starts] [outdir]
"""
import json, os, sys, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# directory containing the task's check.py (gated task package, not redistributed here)
sys.path.insert(0, os.environ.get("CC_CHECK_DIR", HERE))
import check as ck  # the checker's own interval code


def F(q):  # q: (n,2)
    d = q[:, None, :] - q[None, :, :]
    r2 = (d ** 2).sum(-1) + np.eye(len(q))
    w = 1.0 / (r2 * np.sqrt(r2)); np.fill_diagonal(w, 0.0)
    return q - (d * w[:, :, None]).sum(1)


def jac(q):
    n = len(q)
    d = q[:, None, :] - q[None, :, :]
    r2 = (d ** 2).sum(-1) + np.eye(n)
    r = np.sqrt(r2)
    J = np.zeros((n, 2, n, 2))
    for i in range(n):
        for j in range(n):
            if i == j: continue
            A = np.eye(2) / r[i, j] ** 3 - 3 * np.outer(d[i, j], d[i, j]) / r[i, j] ** 5
            J[i, :, j, :] += A      # dF_i/dq_j = +A  (F_i = q_i - sum (q_i-q_j)/r^3)
            J[i, :, i, :] -= A
    for i in range(n):
        J[i, :, i, :] += np.eye(2)
    return J.reshape(2 * n, 2 * n)


def newton(q, iters=200):
    n = len(q)
    for _ in range(iters):
        f = F(q).ravel()
        if np.linalg.norm(f) < 1e-14: break
        J = jac(q)
        # J is singular along rotation; use least squares (min-norm) step
        dq = np.linalg.lstsq(J, -f, rcond=1e-12)[0]
        s = 1.0
        nf = np.linalg.norm(f)
        while s > 1e-4:
            qn = q + s * dq.reshape(n, 2)
            dmin = min(np.linalg.norm(qn[i] - qn[j]) for i in range(n) for j in range(i))
            if dmin > 1e-3 and np.linalg.norm(F(qn).ravel()) < nf:
                break
            s /= 2
        q = q + s * dq.reshape(n, 2)
    return q


def normalize(q):
    q = q - q.mean(0)
    i = int(np.argmax((q ** 2).sum(1)))
    q = q[[i] + [k for k in range(len(q)) if k != i]]
    a = math.atan2(q[0, 1], q[0, 0])
    c, s = math.cos(-a), math.sin(-a)
    q = q @ np.array([[c, -s], [s, c]]).T
    q[0, 1] = 0.0
    return q


def vars_of(q):
    return [q[0, 0]] + [v for b in range(1, len(q)) for v in (q[b, 0], q[b, 1])]


def signature(q):
    n = len(q)
    d = sorted(np.linalg.norm(q[i] - q[j]) for i in range(n) for j in range(i))
    return np.array([(q ** 2).sum()] + d)


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    starts = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
    out = sys.argv[3] if len(sys.argv) > 3 else os.path.join(HERE, "submission")
    rng = np.random.default_rng(1)
    sols = []
    for s in range(starts):
        rad = rng.uniform(0.8, 2.0)
        q = rng.normal(size=(n, 2)); q *= rad / np.sqrt((q ** 2).sum(1).max())
        if s % 20 == 0:  # some near-collinear starts
            q[:, 1] *= 0.05
        try:
            q = newton(q)
        except Exception:
            continue
        if np.linalg.norm(F(q).ravel()) > 1e-11:
            continue
        dmin = min(np.linalg.norm(q[i] - q[j]) for i in range(n) for j in range(i))
        if dmin < 1e-2 or np.abs(q.mean(0)).max() > 1e-8:
            continue
        q = normalize(q)
        sig = signature(q)
        if not any(np.abs(sig - t).max() < 1e-6 for t, _ in sols):
            sols.append((sig, q))
            print(f"start {s}: {len(sols)} classes", flush=True)
    boxes, counted = [], []
    for sig, q in sols:
        # make y_2 >= 0 convention is irrelevant for the checker; body order irrelevant
        q = normalize(q)
        v = vars_of(q)
        # polish in G with float Newton on 2n-1 vars
        for w in (1e-9, 3e-10, 1e-10, 3e-9, 1e-8, 3e-11, 1e-11):
            V = [(c - w, c + w) for c in v]
            if V[0][0] <= 0: continue
            W, why = ck.certify_box(V, n)
            if W is not None:
                break
        else:
            print("  box not certified:", why); continue
        inv = ck.invariants(W, n)
        if any(not ck.proven_distinct(inv, i2) for i2 in counted):
            print("  certified but not provably distinct"); continue
        counted.append(inv)
        boxes.append([[list(V[0]), [0.0, 0.0]]] + [[list(V[2 * b - 1]), list(V[2 * b])] for b in range(1, n)])
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "ccs.json"), "w") as f:
        json.dump({"n": n, "ccs": boxes}, f)
    print(f"numerical classes {len(sols)}, certified+distinct {len(boxes)} -> {out}/ccs.json")


if __name__ == "__main__":
    main()
