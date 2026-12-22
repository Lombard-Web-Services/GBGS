#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
sim_orbits.py — Énumération des orbites périodiques du billard du stade.
Produit data/orbits_stade.json (cache partagé par sim_h6_sr et sim_h8_amplitude).

Usage : python3 sim_orbits.py [--nmax 8] [--ns 160] [--nu 80]
"""
import json
import os
import sys
import time

import numpy as np

import billard

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
os.makedirs(DATA, exist_ok=True)
T0 = time.time()


def log(m):
    print(f"[orbits] {m}  ({time.time()-T0:.0f}s)", flush=True)


def canonical_key(pts):
    return tuple(sorted(tuple(np.round(p, 4)) for p in pts))


def main():
    nmax, ns, nu = 8, 160, 80
    args = sys.argv[1:]
    if "--nmax" in args:
        nmax = int(args[args.index("--nmax") + 1])
    if "--ns" in args:
        ns = int(args[args.index("--ns") + 1])
    if "--nu" in args:
        nu = int(args[args.index("--nu") + 1])

    seen = {}
    counts = {}
    for n in range(2, nmax + 1):
        orbs = billard.find_periodic(n, ns=ns, nu=nu, verbose=True)
        new = 0
        for o in orbs:
            k = canonical_key(o["pts"])
            if k in seen:
                continue
            seen[k] = o
            new += 1
        counts[n] = new
    log(f"total unique : {len(seen)}")

    # invariant : chaque orbite doit vérifier T^n(s,u) = (s,u)
    maxres = 0.0
    for o in seen.values():
        f = billard._F((o["s"], o["u"]), o["n"])
        maxres = max(maxres, float(np.max(np.abs(f))))
    log(f"résidu max |T^n - id| = {maxres:.2e}")

    recs = []
    for o in seen.values():
        pts = o["pts"]
        seg = np.linalg.norm(np.diff(np.vstack([pts, pts[:1]]), axis=0), axis=1)
        recs.append({
            "n": o["n"], "L": o["L"], "s": o["s"], "u": o["u"],
            "det": o["det"], "degen": o["degen"],
            "murs": [int(w) for w in o["murs"]],
            "pts": [[float(x), float(y)] for x, y in pts],
            "segs": [float(x) for x in seg],
        })
    recs.sort(key=lambda r: (r["L"], r["n"]))
    out = {
        "meta": {"systeme": "billard du stade (R=1, a=1)", "perimetre": billard.PERIM,
                 "ns": ns, "nu": nu, "nmax": nmax,
                 "complet_jusqua": 7,
                 "note": "énumération complète (cellules signe+Newton) jusqu'à n≈7 ; "
                         "au-delà la résolution de grille sous-estime les comptes"},
        "counts": {str(k): v for k, v in counts.items()},
        "orbits": recs,
    }
    path = os.path.join(DATA, "orbits_stade.json")
    with open(path, "w") as f:
        json.dump(out, f)
    log(f"écrit {path} ({len(recs)} orbites, {os.path.getsize(path)//1024} ko)")


if __name__ == "__main__":
    main()
