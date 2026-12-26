"""Three stars that pull on each other: their paths, and the light we see when one covers another.

A tool set for pairs of eclipsing stars with a hidden third star. start() turns two ovals (the pair, and the third star around the pair)
into places and speeds, grid() moves the three bodies along with a sixth-order step (Yoshida), chain() lists the moments
of all eclipses as seen from Earth with the light's travel time, and light() gives the share of light left when up to three
discs overlap. Compare chain() with the measured eclipse times: a third star makes them early and late.
An oval is given as lap (days), stretch, direction, tilt, and the moment when the second body is in front.
Units: Earth-Sun distances, days, Suns. Z points to us.
"""

import numpy as np
from numba import njit

G = 0.01720209895**2
CL = 173.14463267
RS = 0.004650467


@njit(cache=True)
def kep(M, e):
    M = np.mod(M + np.pi, 2 * np.pi) - np.pi
    E = M + e * np.sin(M)
    for _ in range(60):
        d = (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        E -= d
        if abs(d) < 1e-14:
            break
    return E


@njit(cache=True)
def relstate(mu, P, e, w, inc, Om, Tc, t):
    a = (mu * (P / (2 * np.pi)) ** 2) ** (1 / 3)
    n = 2 * np.pi / P
    f0 = np.pi / 2 - w
    E0 = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f0 / 2), np.sqrt(1 + e) * np.cos(f0 / 2))
    M0 = E0 - e * np.sin(E0)
    E = kep(M0 + n * (t - Tc), e)
    cE, sE = np.cos(E), np.sin(E)
    b = np.sqrt(1 - e * e)
    xp = a * (cE - e)
    yp = a * b * sE
    vx = -a * n * sE / (1 - e * cE)
    vy = a * n * b * cE / (1 - e * cE)
    cw, sw, cO, sO, ci, si = np.cos(w), np.sin(w), np.cos(Om), np.sin(Om), np.cos(inc), np.sin(inc)
    Px, Py, Pz = cO * cw - sO * sw * ci, sO * cw + cO * sw * ci, sw * si
    Qx, Qy, Qz = -cO * sw - sO * cw * ci, -sO * sw + cO * cw * ci, cw * si
    return np.array(
        [
            xp * Px + yp * Qx,
            xp * Py + yp * Qy,
            xp * Pz + yp * Qz,
            vx * Px + vy * Qx,
            vx * Py + vy * Qy,
            vx * Pz + vy * Qz,
        ]
    )


@njit(cache=True)
def start(mA, mB, mC, el1, el2, t):
    M = mA + mB
    r = relstate(G * M, el1[0], el1[1], el1[2], el1[3], 0.0, el1[4], t)
    R = relstate(G * (M + mC), el2[0], el2[1], el2[2], el2[3], el2[5], el2[4], t)
    T = M + mC
    s = np.empty((3, 6))
    s[0] = -mC / T * R - mB / M * r
    s[1] = -mC / T * R + mA / M * r
    s[2] = M / T * R
    return s


@njit(cache=True)
def acc(x, m, a):
    a[:] = 0
    for i in range(2):
        for j in range(i + 1, 3):
            d0 = x[j, 0] - x[i, 0]
            d1 = x[j, 1] - x[i, 1]
            d2 = x[j, 2] - x[i, 2]
            q = d0 * d0 + d1 * d1 + d2 * d2
            q = G / (q * np.sqrt(q))
            a[i, 0] += m[j] * q * d0
            a[i, 1] += m[j] * q * d1
            a[i, 2] += m[j] * q * d2
            a[j, 0] -= m[i] * q * d0
            a[j, 1] -= m[i] * q * d1
            a[j, 2] -= m[i] * q * d2


W1, W2, W3 = -1.17767998417887, 0.235573213359357, 0.784513610477560
W0 = 1 - 2 * (W1 + W2 + W3)
YK = np.array([W3, W2, W1, W0, W1, W2, W3])


@njit(cache=True, fastmath=True)
def run(s, m, h, n, out):
    """out[k] = x,v,a of the three bodies after k steps of h (6th-order Yoshida, written out by hand for speed)"""
    ax, ay, az, bx, by, bz, cx, cy, cz = s[0, 0], s[0, 1], s[0, 2], s[1, 0], s[1, 1], s[1, 2], s[2, 0], s[2, 1], s[2, 2]
    au, av, aw, bu, bv, bw, cu, cv, cw = s[0, 3], s[0, 4], s[0, 5], s[1, 3], s[1, 4], s[1, 5], s[2, 3], s[2, 4], s[2, 5]
    ma, mb, mc = G * m[0], G * m[1], G * m[2]
    dr = np.empty(8)
    ki = np.empty(7)
    for z in range(7):
        ki[z] = YK[z] * h
    dr[0] = 0.5 * ki[0]
    dr[7] = 0.5 * ki[6]
    for z in range(1, 7):
        dr[z] = 0.5 * (ki[z - 1] + ki[z])
    for k in range(n + 1):
        if k > 0:
            for z in range(8):
                g = dr[z]
                ax += g * au
                ay += g * av
                az += g * aw
                bx += g * bu
                by += g * bv
                bz += g * bw
                cx += g * cu
                cy += g * cv
                cz += g * cw
                if z == 7:
                    break
                p1, p2, p3 = bx - ax, by - ay, bz - az
                q = p1 * p1 + p2 * p2 + p3 * p3
                ab = 1 / (q * np.sqrt(q))
                r1, r2, r3 = cx - ax, cy - ay, cz - az
                q = r1 * r1 + r2 * r2 + r3 * r3
                ac = 1 / (q * np.sqrt(q))
                t1, t2, t3 = cx - bx, cy - by, cz - bz
                q = t1 * t1 + t2 * t2 + t3 * t3
                bc = 1 / (q * np.sqrt(q))
                g = ki[z]
                au += g * (mb * ab * p1 + mc * ac * r1)
                av += g * (mb * ab * p2 + mc * ac * r2)
                aw += g * (mb * ab * p3 + mc * ac * r3)
                bu += g * (-ma * ab * p1 + mc * bc * t1)
                bv += g * (-ma * ab * p2 + mc * bc * t2)
                bw += g * (-ma * ab * p3 + mc * bc * t3)
                cu -= g * (ma * ac * r1 + mb * bc * t1)
                cv -= g * (ma * ac * r2 + mb * bc * t2)
                cw -= g * (ma * ac * r3 + mb * bc * t3)
        p1, p2, p3 = bx - ax, by - ay, bz - az
        q = p1 * p1 + p2 * p2 + p3 * p3
        ab = 1 / (q * np.sqrt(q))
        r1, r2, r3 = cx - ax, cy - ay, cz - az
        q = r1 * r1 + r2 * r2 + r3 * r3
        ac = 1 / (q * np.sqrt(q))
        t1, t2, t3 = cx - bx, cy - by, cz - bz
        q = t1 * t1 + t2 * t2 + t3 * t3
        bc = 1 / (q * np.sqrt(q))
        o = out[k]
        o[0, 0] = ax
        o[0, 1] = ay
        o[0, 2] = az
        o[1, 0] = bx
        o[1, 1] = by
        o[1, 2] = bz
        o[2, 0] = cx
        o[2, 1] = cy
        o[2, 2] = cz
        o[0, 3] = au
        o[0, 4] = av
        o[0, 5] = aw
        o[1, 3] = bu
        o[1, 4] = bv
        o[1, 5] = bw
        o[2, 3] = cu
        o[2, 4] = cv
        o[2, 5] = cw
        o[0, 6] = mb * ab * p1 + mc * ac * r1
        o[0, 7] = mb * ab * p2 + mc * ac * r2
        o[0, 8] = mb * ab * p3 + mc * ac * r3
        o[1, 6] = -ma * ab * p1 + mc * bc * t1
        o[1, 7] = -ma * ab * p2 + mc * bc * t2
        o[1, 8] = -ma * ab * p3 + mc * bc * t3
        o[2, 6] = -ma * ac * r1 - mb * bc * t1
        o[2, 7] = -ma * ac * r2 - mb * bc * t2
        o[2, 8] = -ma * ac * r3 - mb * bc * t3


@njit(cache=True)
def grid(s, m, tref, t0, t1, h):
    nb = int(np.ceil((tref - t0) / h))
    nf = int(np.ceil((t1 - tref) / h))
    O = np.empty((nb + nf + 1, 3, 9))
    b = np.empty((nb + 1, 3, 9))
    f = np.empty((nf + 1, 3, 9))
    run(s, m, -h, nb, b)
    run(s, m, h, nf, f)
    for k in range(nb + 1):
        O[nb - k] = b[k]
    for k in range(1, nf + 1):
        O[nb + k] = f[k]
    return O, tref - nb * h


@njit(cache=True)
def at(O, t0, h, t, q):
    """q[3,6]: apparent x,y,z and v at clock time t (each body seen where it was when the light left)"""
    u = (t - t0) / h
    k = int(u)
    k = min(max(k, 0), O.shape[0] - 2)
    u -= k
    u2 = u * u
    u3 = u2 * u
    u4 = u3 * u
    u5 = u4 * u
    a0 = 1 - 10 * u3 + 15 * u4 - 6 * u5
    a1 = 10 * u3 - 15 * u4 + 6 * u5
    b0 = (u - 6 * u3 + 8 * u4 - 3 * u5) * h
    b1 = (-4 * u3 + 7 * u4 - 3 * u5) * h
    c0 = (0.5 * u2 - 1.5 * u3 + 1.5 * u4 - 0.5 * u5) * h * h
    c1 = (0.5 * u3 - u4 + 0.5 * u5) * h * h
    d0 = (-30 * u2 + 60 * u3 - 30 * u4) / h
    e0 = 1 - 18 * u2 + 32 * u3 - 15 * u4
    e1 = -12 * u2 + 28 * u3 - 15 * u4
    f0 = (u - 4.5 * u2 + 6 * u3 - 2.5 * u4) * h
    f1 = (1.5 * u2 - 4 * u3 + 2.5 * u4) * h
    for i in range(3):
        for j in range(3):
            p, w, g = O[k, i, j], O[k, i, 3 + j], O[k, i, 6 + j]
            p1, w1, g1 = O[k + 1, i, j], O[k + 1, i, 3 + j], O[k + 1, i, 6 + j]
            q[i, j] = a0 * p + a1 * p1 + b0 * w + b1 * w1 + c0 * g + c1 * g1
            q[i, 3 + j] = d0 * p - d0 * p1 + e0 * w + e1 * w1 + f0 * g + f1 * g1
        dl = q[i, 2] / CL
        for j in range(3):
            q[i, j] += q[i, 3 + j] * dl


@njit(cache=True)
def conj(O, t0, h, t, i, j, q):
    """moment near t when bodies i and j are closest on the sky; returns t, distance, speed, z_j-z_i"""
    for _ in range(12):
        at(O, t0, h, t, q)
        dx = q[j, 0] - q[i, 0]
        dy = q[j, 1] - q[i, 1]
        vx = q[j, 3] - q[i, 3]
        vy = q[j, 4] - q[i, 4]
        s = -(dx * vx + dy * vy) / (vx * vx + vy * vy)
        s = min(max(s, -0.5), 0.5)
        t += s
        if abs(s) < 1e-9:
            break
    at(O, t0, h, t, q)
    dx = q[j, 0] - q[i, 0]
    dy = q[j, 1] - q[i, 1]
    return (
        t,
        np.sqrt(dx * dx + dy * dy),
        np.sqrt((q[j, 3] - q[i, 3]) ** 2 + (q[j, 4] - q[i, 4]) ** 2),
        q[j, 2] - q[i, 2],
    )


_x, _w = np.polynomial.legendre.leggauss(16)
GT = 0.5 * np.pi * (_x + 1)
GW = 0.5 * np.pi * _w
GC = np.cos(GT)
GS = np.sin(GT)


@njit(cache=True)
def loss(R, u1, u2, n, d, ph, Rk):
    """share of a star's light covered by n discs (center distance d, direction ph, radius Rk); radius cut at every edge so each piece is smooth"""
    e = np.empty(6)
    m = 1
    e[0] = 0.0
    hi = 0.0
    for k in range(n):
        hi = max(hi, min(R, d[k] + Rk[k]))
    for k in range(n):
        for z in (abs(Rk[k] - d[k]), d[k] + Rk[k]):
            if 0 < z < hi:
                e[m] = z
                m += 1
    e[m] = hi
    m += 1
    e[1:m] = np.sort(e[1:m])
    s = 0.0
    ca = np.zeros(2)
    aa = np.zeros(2)
    for p in range(m - 1):
        lo, h2 = e[p], e[p + 1]
        if h2 - lo < 1e-12:
            continue
        mid, hf = 0.5 * (lo + h2), 0.5 * (h2 - lo)
        full = False
        nk = 0
        w = np.zeros(2, np.int64)
        for k in range(n):
            if mid + d[k] <= Rk[k]:
                full = True
            elif mid < d[k] + Rk[k] and mid > d[k] - Rk[k]:
                w[nk] = k
                nk += 1
        if nk == 0 and not full:
            continue
        for g in range(16):
            r = mid - hf * GC[g]
            mu = np.sqrt(max(0.0, 1 - (r / R) ** 2))
            I = 1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2
            if full:
                cov = 2 * np.pi
            else:
                for z in range(nk):
                    k = w[z]
                    x = (r * r + d[k] * d[k] - Rk[k] * Rk[k]) / (2 * r * d[k])
                    aa[z] = np.arccos(min(1.0, max(-1.0, x)))
                    ca[z] = ph[k]
                if nk == 1:
                    cov = 2 * aa[0]
                else:
                    D = abs((ca[0] - ca[1] + np.pi) % (2 * np.pi) - np.pi)
                    sm = aa[0] + aa[1]
                    ov = min(max(0.0, sm - D), 2 * min(aa[0], aa[1]))
                    if sm + D > 2 * np.pi and ov < 2 * min(aa[0], aa[1]):
                        ov += sm + D - 2 * np.pi
                    cov = 2 * sm - ov
            s += I * r * cov * GS[g] * GW[g] * hf
    return s / (np.pi * R * R * (1 - u1 / 3 - u2 / 6))


@njit(cache=True)
def light(O, t0, h, t, ns, ex, R, L, u1, u2):
    """share of light seen at times t, averaged over ns steps inside each exposure ex"""
    out = np.empty(len(t))
    q = np.empty((3, 6))
    d = np.empty(2)
    ph = np.empty(2)
    Rk = np.empty(2)
    Ls = L[0] + L[1] + L[2]
    for a in range(len(t)):
        tot = 0.0
        for b in range(ns[a]):
            at(O, t0, h, t[a] + ex[a] * ((b + 0.5) / ns[a] - 0.5), q)
            f = 0.0
            for i in range(3):
                n = 0
                for j in range(3):
                    if j != i and q[j, 2] > q[i, 2]:
                        dx = q[j, 0] - q[i, 0]
                        dy = q[j, 1] - q[i, 1]
                        dd = np.sqrt(dx * dx + dy * dy)
                        if dd < R[i] + R[j]:
                            d[n] = dd
                            ph[n] = np.arctan2(dy, dx)
                            Rk[n] = R[j]
                            n += 1
                f += L[i] * (loss(R[i], u1[i], u2[i], n, d, ph, Rk) if n else 0.0)
            tot += f
        out[a] = 1 - tot / ns[a] / Ls
    return out


@njit(cache=True)
def chain(O, t0, h, i, j, Ta, k0, P, klo, khi, q):
    """moments of all A-B conjunctions counted in half laps: k0 at Ta; returns times, distances, speeds, depth order"""
    n = khi - klo + 1
    T = np.empty((n, 4))
    te = t0 + (O.shape[0] - 1) * h
    T[k0 - klo] = np.array(conj(O, t0, h, Ta, i, j, q))
    for k in range(k0 + 1, khi + 1):
        g = T[k - 1 - klo, 0] + P / 2 if k < k0 + 2 else T[k - 2 - klo, 0] + P
        T[k - klo] = np.array(conj(O, t0, h, min(g, te), i, j, q))
    for k in range(k0 - 1, klo - 1, -1):
        g = T[k + 1 - klo, 0] - P / 2 if k > k0 - 2 else T[k + 2 - klo, 0] - P
        T[k - klo] = np.array(conj(O, t0, h, max(g, t0), i, j, q))
    return T
