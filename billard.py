#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
billard.py — Billard du stade (module partagé).

Géométrie : rectangle [-1,1]x[-1,1] + deux demi-cercles de rayon 1 centrés
en (+-1,0).  Périmètre = 4 + 2*pi.

Fournit :
  step()        : un rebond (vectorisé numpy)  — pour les trajectoires
  section_map() : retour (s,u) sur tout le contour (s = arclength, u = angle
                  sortant par rapport à la normale entrante)
  find_periodic(): orbites périodiques de periode n (Newton 2D sur T^n)
  self_cross()  : auto-croisements du polygone d'orbite (angle de croisement)
  monodromy()   : matrice de monodromie du retour + longueur

Usage : import billard
"""
import math
import numpy as np

PI = math.pi
HALF_PI = math.pi / 2
TPI2 = 2.0 * math.pi + 2.0
INF = float("inf")
PERIM = 4.0 + 2.0 * np.pi
WALLS = ("haut", "bas", "arcD", "arcG")

# ---------------------------------------------------------------- geometry --
def _s_from_point(q, w):
    """arclength du point q sur le mur w (voir paramétrage ci-dessous)"""
    x, y = q[..., 0], q[..., 1]
    if w == 2:      # arc droit : phi = atan2(y, x-1) in [-pi/2, pi/2]
        return np.arctan2(y, x - 1.0) + np.pi / 2
    if w == 0:      # haut : de (1,1) vers (-1,1)
        return np.pi + (1.0 - x)
    if w == 3:      # arc gauche : phi = atan2(y, x+1) in [pi/2, 3pi/2]
        phi = np.arctan2(y, x + 1.0)
        if phi < np.pi / 2:
            phi += 2 * np.pi
        return (np.pi + 2.0) + (phi - np.pi / 2)
    return (2.0 * np.pi + 2.0) + (x + 1.0)   # bas : de (-1,-1) vers (1,-1)


def _frame(s):
    """(point, normale sortante, tangente) a l'arclength s (scalaire)"""
    s = float(s) % PERIM
    if s < np.pi:                       # arc droit
        phi = s - np.pi / 2
        q = np.array([1.0 + np.cos(phi), np.sin(phi)])
        n = np.array([np.cos(phi), np.sin(phi)])
        t = np.array([-np.sin(phi), np.cos(phi)])
    elif s < np.pi + 2:                 # haut
        u = s - np.pi
        q = np.array([1.0 - u, 1.0])
        n = np.array([0.0, 1.0])
        t = np.array([-1.0, 0.0])
    elif s < 2 * np.pi + 2:             # arc gauche
        phi = (s - (np.pi + 2.0)) + np.pi / 2
        q = np.array([-1.0 + np.cos(phi), np.sin(phi)])
        n = np.array([np.cos(phi), np.sin(phi)])
        t = np.array([-np.sin(phi), np.cos(phi)])
    else:                               # bas
        u = s - (2 * np.pi + 2.0)
        q = np.array([-1.0 + u, -1.0])
        n = np.array([0.0, -1.0])
        t = np.array([1.0, 0.0])
    return q, n, t


def _s_u_to_dir(s, u):
    q, n, t = _frame(s)
    d = -np.cos(u) * n + np.sin(u) * t
    return q, d


def _dir_to_s_u(q, w, d):
    """apres rebond sur le mur w en q : nouvelle sortie (s,u)"""
    if w == 0:
        n = np.array([0.0, 1.0]); t = np.array([-1.0, 0.0])
    elif w == 1:
        n = np.array([0.0, -1.0]); t = np.array([1.0, 0.0])
    elif w == 2:
        phi = np.arctan2(q[1], q[0] - 1.0)
        n = np.array([np.cos(phi), np.sin(phi)])
        t = np.array([-np.sin(phi), np.cos(phi)])
    else:
        phi = np.arctan2(q[1], q[0] + 1.0)
        n = np.array([np.cos(phi), np.sin(phi)])
        t = np.array([-np.sin(phi), np.cos(phi)])
    return float(_s_from_point(q, w)), float(np.arctan2(d @ t, -(d @ n)))


# ------------------------------------------------------------- ray casting --
def step(pos, dirs, eps=1e-10):
    """Un rebond vectorise : pos (N,2) interieur, dirs (N,2) unitaires."""
    pos = np.asarray(pos, float); dirs = np.asarray(dirs, float)
    N = len(pos)
    x, y = pos[:, 0], pos[:, 1]
    dx, dy = dirs[:, 0], dirs[:, 1]
    t = np.full(N, np.inf); wall = np.full(N, -1, int)
    hx = np.zeros(N); hy = np.zeros(N)

    def upd(ok, tt, wx, wy, w):
        nonlocal t, wall, hx, hy
        cand = np.where(ok, tt, np.inf)
        m = cand < t
        if np.any(m):
            t[m] = cand[m]; wall[m] = w
            hx[m] = x[m] + cand[m] * dx[m]; hy[m] = wy if np.isscalar(wy) else wy[m]
            if w in (0, 1) and not np.isscalar(wy):
                pass
            if w in (0, 1):
                hy[m] = wy
            if w in (2, 3):
                hx[m] = wx[m] if np.ndim(wx) else wx

    dys = np.where(np.abs(dy) < 1e-300, np.nan, dy)
    dxs = np.where(np.abs(dx) < 1e-300, np.nan, dx)
    # haut y = 1
    tt = (1.0 - y) / dys
    upd((dy > 0) & np.isfinite(tt) & (tt > eps), tt, None, 1.0, 0)
    # bas y = -1
    tt = (-1.0 - y) / dys
    upd((dy < 0) & np.isfinite(tt) & (tt > eps), tt, None, -1.0, 1)
    # arc droit (1,0) : valide si hit_x >= 1
    for (cx, w, sgn) in ((1.0, 2, +1), (-1.0, 3, -1)):
        bx, by = x - cx, y
        b = dx * bx + dy * by
        c0 = bx * bx + by * by - 1.0
        disc = b * b - c0
        sq = np.sqrt(np.where(disc >= 0, disc, 0.0))
        for s_ in (-1.0, +1.0):
            tt = -b + s_ * sq
            hxi = x + tt * dx; hyi = y + tt * dy
            ok = (disc >= 0) & (tt > eps) & (sgn * hxi >= 1.0 - 1e-12)
            cand = np.where(ok, tt, np.inf)
            m = cand < t
            if np.any(m):
                t[m] = cand[m]; wall[m] = w
                hx[m] = hxi[m]; hy[m] = hyi[m]

    if np.any(wall < 0):
        raise RuntimeError("rayon n'atteint pas le contour")
    q = np.stack([hx, hy], 1)
    # normales sortantes
    n = np.zeros_like(q)
    m0 = wall == 0; m1 = wall == 1; m2 = wall == 2; m3 = wall == 3
    n[m0] = (0.0, 1.0); n[m1] = (0.0, -1.0)
    n[m2] = np.stack([hx[m2] - 1.0, hy[m2]], 1)
    n[m3] = np.stack([hx[m3] + 1.0, hy[m3]], 1)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    dot = np.sum(dirs * n, axis=1, keepdims=True)
    newd = dirs - 2.0 * dot * n
    return q, newd, wall


def trajectory(q0, d0, n):
    """n rebonds : liste des points de rebond + directions sortantes + murs"""
    q = np.array([q0], float); d = np.array([d0], float)
    qs, ds, ws = [q[0]], [d[0]], []
    pos, dirv = q, d
    for _ in range(n):
        pos, dirv, w = step(pos, dirv)
        qs.append(pos[0]); ds.append(dirv[0]); ws.append(int(w[0]))
    return np.array(qs), np.array(ds), np.array(ws)


# ----------------------------------------------------------- section (s,u) --
def section_map(s, u):
    """T(s,u) -> (s',u') : un rebond sur tout le contour (scalaire, rapide)"""
    s = s % PERIM
    if s < PI:
        phi = s - HALF_PI
        qx = 1.0 + math.cos(phi); qy = math.sin(phi)
        nx = math.cos(phi); ny = math.sin(phi)
        tx = -math.sin(phi); ty = math.cos(phi)
    elif s < PI + 2.0:
        uu = s - PI
        qx = 1.0 - uu; qy = 1.0
        nx = 0.0; ny = 1.0; tx = -1.0; ty = 0.0
    elif s < TPI2:
        phi = (s - (PI + 2.0)) + HALF_PI
        qx = -1.0 + math.cos(phi); qy = math.sin(phi)
        nx = math.cos(phi); ny = math.sin(phi)
        tx = -math.sin(phi); ty = math.cos(phi)
    else:
        uu = s - TPI2
        qx = -1.0 + uu; qy = -1.0
        nx = 0.0; ny = -1.0; tx = 1.0; ty = 0.0
    cu = math.cos(u); su_ = math.sin(u)
    dx = -cu * nx + su_ * tx
    dy = -cu * ny + su_ * ty

    EPS = 1e-12
    best_t = INF; hw = -1; hx = hy = 0.0
    if dy > 0.0:
        t = (1.0 - qy) / dy
        if t > EPS:
            xx = qx + t * dx
            if abs(xx) <= 1.0 and t < best_t:
                best_t = t; hw = 0; hx = xx; hy = 1.0
    if dy < 0.0:
        t = (-1.0 - qy) / dy
        if t > EPS:
            xx = qx + t * dx
            if abs(xx) <= 1.0 and t < best_t:
                best_t = t; hw = 1; hx = xx; hy = -1.0
    for cx, w, sgn in ((1.0, 2, 1.0), (-1.0, 3, -1.0)):
        bx = qx - cx; by = qy
        b = dx * bx + dy * by
        c0 = bx * bx + by * by - 1.0
        disc = b * b - c0
        if disc >= 0.0:
            sq = math.sqrt(disc)
            for s_ in (-1.0, 1.0):
                t = -b + s_ * sq
                if t > EPS and t < best_t:
                    xx = qx + t * dx; yy = qy + t * dy
                    if sgn * xx >= 1.0 - 1e-12:
                        best_t = t; hw = w; hx = xx; hy = yy
    if hw < 0:
        raise RuntimeError("rayon")
    # normale sortante + réflexion
    if hw == 0:
        nx, ny = 0.0, 1.0; tx, ty = -1.0, 0.0
    elif hw == 1:
        nx, ny = 0.0, -1.0; tx, ty = 1.0, 0.0
    elif hw == 2:
        phi = math.atan2(hy, hx - 1.0)
        nx = math.cos(phi); ny = math.sin(phi)
        tx = -math.sin(phi); ty = math.cos(phi)
    else:
        phi = math.atan2(hy, hx + 1.0)
        nx = math.cos(phi); ny = math.sin(phi)
        tx = -math.sin(phi); ty = math.cos(phi)
    dot = dx * nx + dy * ny
    dx -= 2.0 * dot * nx; dy -= 2.0 * dot * ny
    # arclength du point d'impact
    if hw == 2:
        s1 = math.atan2(hy, hx - 1.0) + HALF_PI
    elif hw == 0:
        s1 = PI + (1.0 - hx)
    elif hw == 3:
        phi3 = math.atan2(hy, hx + 1.0)
        if phi3 < HALF_PI:
            phi3 += 2.0 * PI
        s1 = (PI + 2.0) + (phi3 - HALF_PI)
    else:
        s1 = TPI2 + (hx + 1.0)
    u1 = math.atan2(dx * tx + dy * ty, -(dx * nx + dy * ny))
    return s1, u1


def _wrap(ds):
    return (ds + PERIM / 2) % PERIM - PERIM / 2


# ------- version vectorisée (grille) --------------------------------------
def frame_batch(S):
    """(q,n,t) vectorisés pour un tableau d'arclengths"""
    S = np.asarray(S, float) % PERIM
    q = np.zeros((S.size, 2)); n = np.zeros((S.size, 2)); t = np.zeros((S.size, 2))
    m = S < np.pi
    if np.any(m):
        phi = S[m] - np.pi / 2
        q[m] = np.stack([1 + np.cos(phi), np.sin(phi)], 1)
        n[m] = np.stack([np.cos(phi), np.sin(phi)], 1)
        t[m] = np.stack([-np.sin(phi), np.cos(phi)], 1)
    m = (S >= np.pi) & (S < np.pi + 2)
    if np.any(m):
        uu = S[m] - np.pi
        q[m] = np.stack([1 - uu, np.ones_like(uu)], 1)
        n[m] = (0.0, 1.0); t[m] = (-1.0, 0.0)
    m = (S >= np.pi + 2) & (S < 2 * np.pi + 2)
    if np.any(m):
        phi = (S[m] - (np.pi + 2)) + np.pi / 2
        q[m] = np.stack([-1 + np.cos(phi), np.sin(phi)], 1)
        n[m] = np.stack([np.cos(phi), np.sin(phi)], 1)
        t[m] = np.stack([-np.sin(phi), np.cos(phi)], 1)
    m = S >= 2 * np.pi + 2
    if np.any(m):
        uu = S[m] - (2 * np.pi + 2)
        q[m] = np.stack([-1 + uu, -np.ones_like(uu)], 1)
        n[m] = (0.0, -1.0); t[m] = (1.0, 0.0)
    return q, n, t


def s_from_points_batch(Q, W):
    x, y = Q[:, 0], Q[:, 1]
    out = np.zeros(len(Q))
    m = W == 2
    if np.any(m): out[m] = np.arctan2(y[m], x[m] - 1) + np.pi / 2
    m = W == 0
    if np.any(m): out[m] = np.pi + (1 - x[m])
    m = W == 3
    if np.any(m):
        phi = np.arctan2(y[m], x[m] + 1)
        phi = np.where(phi < np.pi / 2, phi + 2 * np.pi, phi)   # ramener dans [π/2, 3π/2]
        out[m] = (np.pi + 2) + (phi - np.pi / 2)
    m = W == 1
    if np.any(m): out[m] = (2 * np.pi + 2) + (x[m] + 1)
    return out


def dir_to_su_batch(Q, W, D):
    """(s,u) après rebond, vectorisé"""
    s = s_from_points_batch(Q, W)
    n = np.zeros_like(Q); t = np.zeros_like(Q)
    m = W == 0
    if np.any(m): n[m] = (0.0, 1.0); t[m] = (-1.0, 0.0)
    m = W == 1
    if np.any(m): n[m] = (0.0, -1.0); t[m] = (1.0, 0.0)
    m = W == 2
    if np.any(m):
        phi = np.arctan2(Q[m, 1], Q[m, 0] - 1)
        n[m] = np.stack([np.cos(phi), np.sin(phi)], 1)
        t[m] = np.stack([-np.sin(phi), np.cos(phi)], 1)
    m = W == 3
    if np.any(m):
        phi = np.arctan2(Q[m, 1], Q[m, 0] + 1)
        n[m] = np.stack([np.cos(phi), np.sin(phi)], 1)
        t[m] = np.stack([-np.sin(phi), np.cos(phi)], 1)
    u = np.arctan2(np.sum(D * t, 1), -np.sum(D * n, 1))
    return s, u


def section_map_batch(S, U):
    Q, N_, T_ = frame_batch(S)
    D = -np.cos(U)[:, None] * N_ + np.sin(U)[:, None] * T_
    Q1, D1, W1 = step(Q, D)
    return dir_to_su_batch(Q1, W1, D1)


def F_batch(S, U, n):
    """F = T^n - id sur des tableaux (retourne (F1,F2))"""
    S = np.array(S, float); U = np.array(U, float)
    S0, U0 = S.copy(), U.copy()
    for _ in range(n):
        S, U = section_map_batch(S, U)
    return _wrap(S - S0), U - U0


def _F(su, n):
    s, u = su
    s0, u0 = s, u
    for _ in range(n):
        s, u = section_map(s, u)
    return np.array([_wrap(s - s0), u - u0])


def _newton(F, x0, it=30, tol=1e-12):
    x = np.array(x0, float)
    h = 1e-7
    f = F(x)
    for _ in range(it):
        if np.max(np.abs(f)) < tol:
            return x, True
        J = np.empty((2, 2))
        for k in range(2):
            e = np.zeros(2); e[k] = h
            J[:, k] = (F(x + e) - f) / h          # différences directes
        try:
            dx = np.linalg.solve(J, -f)
        except np.linalg.LinAlgError:
            return x, False
        for _ls in range(10):
            xn = x + dx
            fn = F(xn)
            if np.max(np.abs(fn)) < np.max(np.abs(f)):
                break
            dx /= 2
        else:
            return x, bool(np.max(np.abs(f)) < 1e-9)
        x, f = xn, fn
        if np.max(np.abs(dx)) < 1e-15:
            break
    return x, bool(np.max(np.abs(f)) < 1e-9)


# --------------------------------------------------------- orbites periodiques
def find_periodic(n, ns=160, nu=80, umax=1.40, verbose=False):
    """Orbites de periode exactement n (n rebonds), par cadrage signe + Newton."""
    ss = np.linspace(0, PERIM, ns, endpoint=False)
    uu = np.linspace(-umax, umax, nu)
    # 1) F sur la grille (vectorisé)
    SS, UU = np.meshgrid(ss, uu, indexing="ij")
    try:
        F1, F2 = F_batch(SS.ravel(), UU.ravel(), n)
        F1 = F1.reshape(SS.shape); F2 = F2.reshape(SS.shape)
        bad = ~np.isfinite(F1) | ~np.isfinite(F2)
        F1[bad] = np.nan; F2[bad] = np.nan
    except (RuntimeError, ValueError, FloatingPointError):
        F1 = np.full(SS.shape, np.nan); F2 = np.full(SS.shape, np.nan)
    # 2) cellules ou les deux composantes changent de signe
    cand = []
    for i in range(ns - 1):
        for j in range(nu - 1):
            c = [F1[i, j], F1[i + 1, j], F1[i, j + 1], F1[i + 1, j + 1],
                 F2[i, j], F2[i + 1, j], F2[i, j + 1], F2[i + 1, j + 1]]
            if any(not np.isfinite(v) for v in c):
                continue
            s1 = c[0] * c[1] < 0 or c[0] * c[2] < 0 or c[1] * c[3] < 0 or c[2] * c[3] < 0
            s2 = c[4] * c[5] < 0 or c[4] * c[6] < 0 or c[5] * c[7] < 0 or c[6] * c[7] < 0
            if s1 and s2:
                cand.append((0.5 * (ss[i] + ss[i + 1]), 0.5 * (uu[j] + uu[j + 1])))
    # 3) Newton depuis les centres de cellules
    found = {}
    for (s0, u0) in cand:
        try:
            x, ok = _newton(lambda z: _F(z, n), (s0, u0), it=30)
        except (RuntimeError, ValueError):
            continue
        if not ok:
            continue
        s, u = float(x[0]) % PERIM, float(x[1])
        if abs(u) >= umax:
            continue
        # periode exacte (pas de periode d | n, d < n)
        sub = False
        for d in range(1, n):
            if n % d == 0:
                sd, ud = s, u
                good = True
                for _ in range(d):
                    try:
                        sd, ud = section_map(sd, ud)
                    except (RuntimeError, ValueError):
                        good = False; break
                if good and abs(_wrap(sd - s)) < 1e-7 and abs(ud - u) < 1e-7:
                    sub = True; break
        if sub:
            continue
        pts, dirs, murs = _bounces(s, u, n)
        key = tuple(sorted((round(float(a), 6), round(float(b), 6))
                           for a, b in zip(*_su_series(s, u, n))))
        if key in found:
            continue
        L = float(np.sum(np.linalg.norm(np.diff(np.vstack([pts, pts[:1]]), axis=0), axis=1)))
        M, det = monodromy(s, u, n)
        found[key] = {"s": s, "u": u, "pts": pts, "dirs": dirs, "murs": murs,
                      "n": n, "L": L, "det": det,
                      "degen": bool(abs(det) < 1e-6)}
    out = list(found.values())
    if verbose:
        nd = sum(1 for o in out if o["degen"])
        print(f"  periode {n}: {len(out)} orbites ({nd} dégénérées), {len(cand)} cellules")
    return out


def _su_series(s, u, n):
    ss, us = [s], [u]
    for _ in range(n):
        s, u = section_map(s, u)
        ss.append(s); us.append(u)
    return np.array(ss[:-1]), np.array(us[:-1])


def _bounces(s, u, n):
    pts, dirs, murs = [], [], []
    for _ in range(n):
        q, d = _s_u_to_dir(s, u)
        pts.append(q); dirs.append(d); murs.append(_wall_of_s(s))
        s, u = section_map(s, u)
    return np.array(pts), np.array(dirs), np.array(murs)


def _wall_of_s(s):
    s = float(s) % PERIM
    if s < np.pi: return 2
    if s < np.pi + 2: return 0
    if s < 2 * np.pi + 2: return 3
    return 1


# ------------------------------------------------------- auto-croisements --
def self_cross(pts):
    """Croisements (i,j) du polygone fermé. Retourne liste
       (i, j, angle_deg, point) pour segments non adjacents."""
    P = np.asarray(pts, float)
    m = len(P)
    out = []
    for i in range(m):
        a1, a2 = P[i], P[(i + 1) % m]
        for j in range(i + 2, m):
            if i == 0 and j == m - 1:
                continue
            b1, b2 = P[j], P[(j + 1) % m]
            r = a2 - a1; svec = b2 - b1
            den = r[0] * svec[1] - r[1] * svec[0]
            if abs(den) < 1e-14:
                continue
            t = ((b1[0] - a1[0]) * svec[1] - (b1[1] - a1[1]) * svec[0]) / den
            u = ((b1[0] - a1[0]) * r[1] - (b1[1] - a1[1]) * r[0]) / den
            if 1e-9 < t < 1 - 1e-9 and 1e-9 < u < 1 - 1e-9:
                c1 = np.linalg.norm(r); c2 = np.linalg.norm(svec)
                if c1 < 1e-12 or c2 < 1e-12:
                    continue
                ca = np.clip(abs(float(r @ svec)) / (c1 * c2), -1, 1)
                ang = np.degrees(np.arccos(ca))
                if ang > 90:
                    ang = 180 - ang
                out.append((i, j, float(ang), a1 + t * r))
    return out


# ------------------------------------------------------------- monodromie --
def monodromy(s, u, n, h=1e-6):
    """M = dT^n et J = M - I en (s,u). Retourne (M, det(M-I))."""
    def Fn(z):
        s0, u0 = z
        for _ in range(n):
            s0, u0 = section_map(s0, u0)
        return np.array([_wrap(s0 - s), u0 - u]) + np.array([s, u])
    J = np.empty((2, 2))
    base = np.array([s, u])
    for k in range(2):
        e = np.zeros(2); e[k] = h
        J[:, k] = (Fn(base + e) - Fn(base - e)) / (2 * h)
    M = J
    return M, float(np.linalg.det(M - np.eye(2)))


def lyapunov_orbit(s, u, n):
    """valeur propre de |M| moyenne : lambda = log|r| / (periode en longueur)"""
    M, _ = monodromy(s, u, n)
    ev = np.linalg.eigvals(M)
    r = np.max(np.abs(ev))
    return float(np.log(max(r, 1e-300)))
