# FCET-eSpinLab: electrospinning simulation
# Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# Copyright (c) 2026 Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# SPDX-License-Identifier: MIT
# License: MIT; the full text is in the LICENSE file in the repository root.
"""Fast Python (Numba) model of the electrospinning jet.

The physics follows the JETSPIN / Reneker–Yarin model: the jet is a chain of beads connected by
viscoelastic (Maxwell) elements; the beads are acted on by the external field, Coulomb
repulsion, the viscoelastic force, surface tension, gravity and air drag.
Solvent evaporation and solidification follow Yarin, Koombhongse, Reneker (2001).

Difference from JETSPIN: in the "protok" (flow) mode volume and charge enter the jet at the rates
Q and I (current), so the jet radius at the nozzle adjusts itself to the flow rate.
The "jetspin" mode uses a constant radius a0, like the original code (for comparison).

Units: CGS (cm, g, s, statC, statV). The x axis runs from the nozzle towards the collector.
Segment k connects bead k and bead k+1 (the last bead is connected to the nozzle);
the volume, stress and composition of the segment are assigned to bead k. Bead i0 is the oldest.
"""
import math

import numpy as np

try:
    from numba import njit
    IMA_NUMBA = True
except Exception:  # works without Numba, but very slowly
    IMA_NUMBA = False

    def njit(*a, **k):
        def omot(f):
            return f
        return omot if not (a and callable(a[0])) else a[0]

# indices in the parameter vector p
(P_E, P_G0, P_MU0, P_ALFA, P_RHO, P_PHI0, P_B, P_M, P_GRAV, P_RHOA, P_NUA,
 P_DIFF, P_CSAT, P_CINF, P_RHOS, P_Q, P_I, P_LSTEP, P_H, P_A0, P_MOD,
 P_PAMP, P_POMEGA, P_PHIMAX, P_GCAP, P_SUM, P_DTMAX, P_ISP, P_ZRAK, P_LREF, P_GSOL, P_NMAXREF, P_AC, P_KOTP, P_WDIV, P_R0, P_CSATW, P_N) = range(38)

NBLIZU = 8     # neighbours (by index) whose Coulomb force is computed in every step
NDAL = 10      # the far field is refreshed every NDAL steps

# columns of the deposit record
D_T, D_Y, D_Z, D_ADRY, D_PHI, D_L, D_V, D_AWET, D_N = range(9)

SUHO = 0.98          # the fiber is considered dry (solid) when the polymer fraction exceeds SUHO · the maximum fraction
HAR_MAX = 1e3        # upper limit of the hardening factor at the smallest fiber diameter
ODBACI_PRIKOVANIH = 40   # the free end is discarded when this many beads behind it are on the collector
BLIZU_METE_CM = 2.0      # the part of the discarded end closer to the collector than this is recorded as deposited


@njit(cache=True)
def _zabiljezi(dep, ndep, t, r, v, vol, volp, l, k):
    """Writes bead k (segment length l) into the deposit record."""
    dep[ndep, D_T] = t
    dep[ndep, D_Y] = r[k, 1]; dep[ndep, D_Z] = r[k, 2]
    dep[ndep, D_ADRY] = math.sqrt(volp[k] / (math.pi * l))
    dep[ndep, D_PHI] = volp[k] / vol[k]
    dep[ndep, D_L] = l
    dep[ndep, D_V] = math.sqrt(v[k, 0] ** 2 + v[k, 1] ** 2 + v[k, 2] ** 2)
    dep[ndep, D_AWET] = math.sqrt(vol[k] / (math.pi * l))
    return ndep + 1


@njit(cache=True)
def _modul(phi, l, volpk, G0, mu0, phi0, B, mexp, gcap, ac2pi, phisol, gsol):
    """Modulus and viscosity of a segment: dependence on the polymer fraction (Yarin), finite
    chain extensibility (hardening at the smallest fiber diameter) and the solid dry fiber."""
    muk = mu0 * 10.0 ** (B * (phi ** mexp - phi0 ** mexp))
    thetak = mu0 / G0 * phi / phi0
    Gk = muk / thetak
    if Gk > gcap * G0:
        Gk = gcap * G0
        muk = Gk * thetak
    har = ac2pi * l / volpk
    har = min(1.0 + har * har, HAR_MAX)
    Gk *= har; muk *= har * har          # fully stretched chains no longer relax
    if phi >= phisol:                    # the dry fiber is solid: elastic, without relaxation
        Gk = max(Gk, gsol * har)
        muk = Gk * 1e3
    return Gk, muk


@njit(cache=True)
def _napredak(r, v, sig, vol, volp, q, i0, n1, t, t_cilj, max_koraka, p, dep, ndep, sjeme, koraka0):
    E = p[P_E]; G0 = p[P_G0]; mu0 = p[P_MU0]; alfa = p[P_ALFA]; rho = p[P_RHO]
    phi0 = p[P_PHI0]; B = p[P_B]; mexp = p[P_M]; grav = p[P_GRAV]
    rhoa = p[P_RHOA]; nua = p[P_NUA]; Dv = p[P_DIFF]; csat = p[P_CSAT]; cinf = p[P_CINF]
    rhos = p[P_RHOS]; Q = p[P_Q]; I = p[P_I]; lstep = p[P_LSTEP]; h = p[P_H]
    a0 = p[P_A0]; protok_mod = p[P_MOD] < 0.5
    pamp = p[P_PAMP]; pomega = p[P_POMEGA]; phimax = p[P_PHIMAX]; gcap = p[P_GCAP]
    sum_amp = p[P_SUM]; dtmax = p[P_DTMAX]
    isparavanje = p[P_ISP] > 0.5; zrak = p[P_ZRAK] > 0.5
    lref = p[P_LREF]; gsol = p[P_GSOL]; phisol = SUHO * phimax
    nmaxref = int(p[P_NMAXREF])
    ac2pi = p[P_AC] * p[P_AC] * math.pi
    kotp = p[P_KOTP]; csatw = p[P_CSATW]
    # needle–plate field: fraction wdiv of the field of a point charge at the needle tip (+ image charge behind the plate)
    wdiv = p[P_WDIV]; R02 = p[P_R0] * p[P_R0]
    Qn = E * h / (1.0 / p[P_R0] - 1.0 / (2.0 * h)) if p[P_R0] > 0.0 else 0.0
    Edal = np.zeros((r.shape[0], 3))     # field of the distant charges, refreshed every NDAL steps
    osvjezi = True
    nmax = r.shape[0]
    F = np.zeros((nmax, 3))
    ll = np.zeros(nmax); aa = np.zeros(nmax); tt = np.zeros((nmax, 3))
    koraka = 0
    dt = dtmax
    noz = np.zeros(3)
    np.random.seed(sjeme)
    while t < t_cilj and koraka < max_koraka:
        n = n1 - i0
        noz[1] = pamp * math.cos(pomega * t)
        noz[2] = pamp * math.sin(pomega * t)
        # --- segment geometry ---
        omega2 = 0.0
        lmin = 1e30
        for k in range(i0, n1):
            if k == n1 - 1:
                dx = noz[0] - r[k, 0]; dy = noz[1] - r[k, 1]; dz = noz[2] - r[k, 2]
            else:
                dx = r[k + 1, 0] - r[k, 0]; dy = r[k + 1, 1] - r[k, 1]; dz = r[k + 1, 2] - r[k, 2]
            l = math.sqrt(dx * dx + dy * dy + dz * dz) + 1e-30
            ll[k] = l
            tt[k, 0] = dx / l; tt[k, 1] = dy / l; tt[k, 2] = dz / l
            aa[k] = math.sqrt(vol[k] / (math.pi * l))
            if l < lmin:
                lmin = l
        # --- forces ---
        amax = 0.0
        qn = 0.0
        for k in range(i0, n1):
            qn += q[k]
        qn /= n
        for k in range(i0, n1):
            mk = rho * vol[k]
            fx = q[k] * E * (1.0 - wdiv) + mk * grav
            fy = 0.0; fz = 0.0
            if wdiv > 0.0:
                xk = r[k, 0]; rr2 = r[k, 1] * r[k, 1] + r[k, 2] * r[k, 2]
                d1 = (xk * xk + rr2 + R02) ** 1.5
                d2 = ((2.0 * h - xk) ** 2 + rr2) ** 1.5
                c = q[k] * wdiv * Qn
                fx += c * (xk / d1 + (2.0 * h - xk) / d2)
                cr = c * (1.0 / d1 - 1.0 / d2)
                fy += cr * r[k, 1]; fz += cr * r[k, 2]
            # viscoelastic force: segment k pulls bead k towards k+1, segment k-1 towards k-1
            s = math.pi * aa[k] * aa[k] * sig[k]
            fx += s * tt[k, 0]; fy += s * tt[k, 1]; fz += s * tt[k, 2]
            if k > i0:
                s = math.pi * aa[k - 1] * aa[k - 1] * sig[k - 1]
                fx -= s * tt[k - 1, 0]; fy -= s * tt[k - 1, 1]; fz -= s * tt[k - 1, 2]
                # surface tension: returns the curved jet towards a straight shape
                cx = tt[k, 0] - tt[k - 1, 0]; cy = tt[k, 1] - tt[k - 1, 1]; cz = tt[k, 2] - tt[k - 1, 2]
                lsr = 0.5 * (ll[k] + ll[k - 1])
                asr = 0.5 * (aa[k] + aa[k - 1])
                st = alfa * math.pi * asr * asr / lsr
                fx += st * cx; fy += st * cy; fz += st * cz
            # Coulomb (charge j distributed over a ring of radius a_j): near neighbours in
            # every step, distant ones through the stored field (several time steps)
            if osvjezi:
                ex = 0.0; ey = 0.0; ez = 0.0
                for j in range(i0, n1):
                    if j < k - NBLIZU or j > k + NBLIZU:
                        dx = r[k, 0] - r[j, 0]; dy = r[k, 1] - r[j, 1]; dz = r[k, 2] - r[j, 2]
                        R2 = dx * dx + dy * dy + dz * dz + aa[j] * aa[j]
                        c = q[j] / (R2 * math.sqrt(R2))
                        ex += c * dx; ey += c * dy; ez += c * dz
                Edal[k, 0] = ex; Edal[k, 1] = ey; Edal[k, 2] = ez
            fx += q[k] * Edal[k, 0]; fy += q[k] * Edal[k, 1]; fz += q[k] * Edal[k, 2]
            for j in range(max(i0, k - NBLIZU), min(n1, k + NBLIZU + 1)):
                if j != k:
                    dx = r[k, 0] - r[j, 0]; dy = r[k, 1] - r[j, 1]; dz = r[k, 2] - r[j, 2]
                    R2 = dx * dx + dy * dy + dz * dz + aa[j] * aa[j]
                    c = q[k] * q[j] / (R2 * math.sqrt(R2))
                    fx += c * dx; fy += c * dy; fz += c * dz
            # charge at the nozzle (mean bead charge, as in JETSPIN)
            dx = r[k, 0] - noz[0]; dy = r[k, 1] - noz[1]; dz = r[k, 2] - noz[2]
            R2 = dx * dx + dy * dy + dz * dz + aa[n1 - 1] * aa[n1 - 1]
            c = q[k] * qn / (R2 * math.sqrt(R2))
            fx += c * dx; fy += c * dy; fz += c * dz
            # air drag along the jet (JETSPIN eq. 2.13)
            if zrak:
                vt = v[k, 0] * tt[k, 0] + v[k, 1] * tt[k, 1] + v[k, 2] * tt[k, 2]
                avt = abs(vt)
                if avt > 0.0:
                    fd = 0.65 * math.pi * aa[k] * ll[k] * rhoa * (2.0 * aa[k] / nua) ** (-0.81) * avt ** 1.19
                    sg = 1.0 if vt > 0 else -1.0
                    fx -= sg * fd * tt[k, 0]; fy -= sg * fd * tt[k, 1]; fz -= sg * fd * tt[k, 2]
            F[k, 0] = fx / mk; F[k, 1] = fy / mk; F[k, 2] = fz / mk
            if r[k, 0] >= h:               # the bead is on the collector: it does not move
                F[k, 0] = 0.0; F[k, 1] = 0.0; F[k, 2] = 0.0
                continue
            ak = math.sqrt(F[k, 0] ** 2 + F[k, 1] ** 2 + F[k, 2] ** 2)
            if ak > amax:
                amax = ak
            phi = volp[k] / vol[k]
            Gk, _ = _modul(phi, ll[k], volp[k], G0, mu0, phi0, B, mexp, gcap, ac2pi, phisol, gsol)
            w2 = Gk / (rho * ll[k] * ll[k])
            if w2 > omega2:
                omega2 = w2
        osvjezi = (koraka + 1) % NDAL == 0
        # --- time step ---
        dt = dtmax
        if omega2 > 0.0:
            d1 = 0.2 / math.sqrt(omega2)
            if d1 < dt:
                dt = d1
        if amax > 0.0:
            d2 = 0.1 * math.sqrt(lmin / amax)
            if d2 < dt:
                dt = d2
        if t + dt > t_cilj:
            dt = t_cilj - t + 1e-15
        # --- motion ---
        for k in range(i0, n1):
            for c in range(3):
                v[k, c] += F[k, c] * dt
            if zrak:
                # transverse air drag on a cylinder (C_D = 1 + 10 Re^-2/3, White), implicit
                vt = v[k, 0] * tt[k, 0] + v[k, 1] * tt[k, 1] + v[k, 2] * tt[k, 2]
                nx = v[k, 0] - vt * tt[k, 0]; ny = v[k, 1] - vt * tt[k, 1]; nz = v[k, 2] - vt * tt[k, 2]
                vn = math.sqrt(nx * nx + ny * ny + nz * nz)
                if vn > 1e-12:
                    Re = 2.0 * aa[k] * vn / nua + 1e-12
                    cd = 1.0 + 10.0 * Re ** (-2.0 / 3.0)
                    gam = kotp * rhoa * cd * vn / (math.pi * rho * aa[k]) * (vol[k] / (math.pi * aa[k] * aa[k] * ll[k]))
                    f = 1.0 / (1.0 + gam * dt) - 1.0
                    v[k, 0] += f * nx; v[k, 1] += f * ny; v[k, 2] += f * nz
            if sum_amp > 0.0:
                v[k, 1] += sum_amp * math.sqrt(dt) * np.random.normal()
                v[k, 2] += sum_amp * math.sqrt(dt) * np.random.normal()
            for c in range(3):
                r[k, c] += v[k, c] * dt
        t += dt
        koraka += 1
        noz[1] = pamp * math.cos(pomega * t)
        noz[2] = pamp * math.sin(pomega * t)
        # --- stress (Maxwell, exact relaxation) and evaporation ---
        for k in range(i0, n1):
            if k == n1 - 1:
                dx = noz[0] - r[k, 0]; dy = noz[1] - r[k, 1]; dz = noz[2] - r[k, 2]
            else:
                dx = r[k + 1, 0] - r[k, 0]; dy = r[k + 1, 1] - r[k, 1]; dz = r[k + 1, 2] - r[k, 2]
            ln = math.sqrt(dx * dx + dy * dy + dz * dz) + 1e-30
            phi = volp[k] / vol[k]
            Gk, muk = _modul(phi, ll[k], volp[k], G0, mu0, phi0, B, mexp, gcap, ac2pi, phisol, gsol)
            sig[k] = (sig[k] + Gk * (ln - ll[k]) / ll[k]) * math.exp(-dt * Gk / muk)
            if isparavanje and phi < phimax:
                a = math.sqrt(vol[k] / (math.pi * ln))
                vm = math.sqrt(v[k, 0] ** 2 + v[k, 1] ** 2 + v[k, 2] ** 2)
                Re = 2.0 * a * vm / nua
                Sh = 0.495 * Re ** (1.0 / 3.0) * math.sqrt(nua / Dv)
                if Sh < 0.3:
                    Sh = 0.3
                akt = (1.0 - phi) / (1.0 - phi0)        # solvent activity (1 at the start)
                # water leaves only if its vapor pressure is above the humidity of the air; other solvents always
                voda = akt * csatw - cinf
                if voda < 0.0:
                    voda = 0.0
                tok = Sh * Dv / (2.0 * a) * (akt * csat + voda)   # g cm^-2 s^-1
                if tok > 0.0:
                    dV = tok * 2.0 * math.pi * a * ln * dt / rhos
                    vmin = volp[k] / phimax
                    vol[k] = max(vol[k] - dV, vmin)
        # --- inflow through the nozzle and insertion of a new bead ---
        kl = n1 - 1
        if protok_mod:
            vol[kl] += Q * dt
            volp[kl] += Q * dt * phi0
            q[kl] += I * dt
        dx = r[kl, 0] - noz[0]; dy = r[kl, 1] - noz[1]; dz = r[kl, 2] - noz[2]
        dl = math.sqrt(dx * dx + dy * dy + dz * dz)
        if dl >= 2.0 * lstep and n1 < nmax:
            f = lstep / dl
            r[n1, 0] = noz[0] + dx * f; r[n1, 1] = noz[1] + dy * f; r[n1, 2] = noz[2] + dz * f
            for c in range(3):
                v[n1, c] = 0.5 * v[kl, c]
            sig[n1] = sig[kl]
            for c in range(3):
                Edal[n1, c] = Edal[kl, c]
            if protok_mod:
                vol[n1] = vol[kl] * f; volp[n1] = volp[kl] * f; q[n1] = q[kl] * f
                vol[kl] -= vol[n1]; volp[kl] -= volp[n1]; q[kl] -= q[n1]
            else:
                vol[n1] = math.pi * a0 * a0 * lstep
                volp[n1] = vol[n1] * phi0
                q[n1] = I / Q * vol[n1]
                v[n1, 0] += 0.5 * Q / (math.pi * a0 * a0)
            n1 += 1
        # --- collector: a bead that crosses the collector plane is written to the deposit, loses its charge (the
        # collector is grounded) and stays pinned; it is removed from the chain when it reaches its head ---
        for k in range(i0, n1 - 2):
            if r[k, 0] >= h:
                if q[k] != 0.0 and ndep < dep.shape[0]:
                    ndep = _zabiljezi(dep, ndep, t, r, v, vol, volp, ll[k] if ll[k] > 0 else lstep, k)
                q[k] = 0.0
                r[k, 0] = h
                v[k, 0] = 0.0; v[k, 1] = 0.0; v[k, 2] = 0.0
        while n1 - i0 > 2 and (r[i0, 0] >= h or r[i0 + 1, 0] >= h):   # and the free end at the collector
            i0 += 1
        # if many pinned beads have accumulated behind the free end, the end is discarded
        if (koraka0 + koraka) % 200 == 0:
            prvi = -1; prikovano = 0
            for k in range(i0, n1 - 2):
                if r[k, 0] >= h:
                    prikovano += 1
                    if prvi < 0:
                        prvi = k
            if prikovano > ODBACI_PRIKOVANIH and prvi > i0:
                # the parts of the end that are already right at the collector (within 2 cm) are recorded as deposited
                for k in range(i0, prvi):
                    if r[k, 0] > h - BLIZU_METE_CM and q[k] != 0.0 and ndep < dep.shape[0]:
                        ndep = _zabiljezi(dep, ndep, t, r, v, vol, volp, ll[k] if ll[k] > 0 else lstep, k)
                i0 = prvi
        # --- refinement: a segment that is too long is split in two (so that the jet coils are visible) ---
        if lref > 0.0 and (koraka0 + koraka) % 50 == 0:
            k = i0
            while k < n1 - 1 and n1 < nmax - 2 and n1 - i0 < nmaxref:
                dx = r[k + 1, 0] - r[k, 0]; dy = r[k + 1, 1] - r[k, 1]; dz = r[k + 1, 2] - r[k, 2]
                if dx * dx + dy * dy + dz * dz > lref * lref and r[k, 0] < h:
                    for j in range(n1 - 1, k, -1):
                        for c in range(3):
                            r[j + 1, c] = r[j, c]; v[j + 1, c] = v[j, c]
                        sig[j + 1] = sig[j]; vol[j + 1] = vol[j]; volp[j + 1] = volp[j]; q[j + 1] = q[j]
                    for c in range(3):
                        r[k + 1, c] = 0.5 * (r[k, c] + r[k + 2, c])
                        v[k + 1, c] = 0.5 * (v[k, c] + v[k + 2, c])
                    vol[k] *= 0.5; volp[k] *= 0.5; q[k] *= 0.5
                    vol[k + 1] = vol[k]; volp[k + 1] = volp[k]; q[k + 1] = q[k]; sig[k + 1] = sig[k]
                    n1 += 1
                    k += 2
                    osvjezi = True
                else:
                    k += 1
        # --- coarsening: when there are too many beads, short neighbouring segments are merged ---
        if (koraka0 + koraka) % 10 == 5 and lref > 0.0:
            previse = n1 - i0 > nmaxref
            prag = lref * (n1 - i0) / nmaxref
            k = i0
            while k < n1 - 6:
                la = 0.0; lb = 0.0; lc = 0.0
                for c in range(3):
                    la += (r[k + 1, c] - r[k, c]) ** 2
                    lb += (r[k + 2, c] - r[k + 1, c]) ** 2
                    lc += (r[k + 2, c] - r[k, c]) ** 2
                la = math.sqrt(la); lb = math.sqrt(lb); lc = math.sqrt(lc) + 1e-12
                # dry (stiff) short segments are always merged: otherwise they determine the time step
                suho = volp[k] >= phisol * vol[k] and volp[k + 1] >= phisol * vol[k + 1]
                zbijeno = la < 0.3 * lstep                # the beads have almost collided
                if r[k + 1, 0] < h and (zbijeno or (previse and la + lb < prag) or (suho and la + lb < 0.4 * lref)):
                    # bead k+1 disappears; its volume, charge and momentum pass to k,
                    # and the stress is set so that the tension in the fiber stays the same
                    m1 = vol[k]; m2 = vol[k + 1]
                    nap = (sig[k] * m1 + sig[k + 1] * m2) / (la + lb + 1e-12)   # mean tension per unit length
                    for c in range(3):
                        v[k, c] = (m1 * v[k, c] + m2 * v[k + 1, c]) / (m1 + m2)
                    sig[k] = nap * lc / (m1 + m2)
                    vol[k] += vol[k + 1]; volp[k] += volp[k + 1]; q[k] += q[k + 1]
                    for j in range(k + 1, n1 - 1):
                        for c in range(3):
                            r[j, c] = r[j + 1, c]; v[j, c] = v[j + 1, c]
                        sig[j] = sig[j + 1]; vol[j] = vol[j + 1]; volp[j] = volp[j + 1]; q[j] = q[j + 1]
                    n1 -= 1
                    osvjezi = True
                k += 1
        if n1 >= nmax - 2:
            break
    return i0, n1, t, ndep, koraka, dt


class Mlaz:
    """State of the jet and its advance in time."""

    def __init__(self, p: np.ndarray, nmax=6000, max_dep=200000, sjeme=317):
        self.p = np.asarray(p, float).copy()
        self.nmax = nmax
        self.r = np.zeros((nmax, 3)); self.v = np.zeros((nmax, 3))
        self.sig = np.zeros(nmax); self.vol = np.ones(nmax); self.volp = np.ones(nmax)
        self.q = np.zeros(nmax)
        self.dep = np.zeros((max_dep, D_N)); self.ndep = 0
        self.t = 0.0; self.koraka = 0; self.dt = 0.0; self.sjeme = sjeme
        a0, lstep, Q, I, phi0 = (self.p[i] for i in (P_A0, P_LSTEP, P_Q, P_I, P_PHI0))
        self.i0, self.n1 = 0, 1
        self.r[0, 0] = lstep
        self.v[0, 0] = Q / (math.pi * a0 * a0)
        self.vol[0] = math.pi * a0 * a0 * lstep
        self.volp[0] = self.vol[0] * phi0
        self.q[0] = I / Q * self.vol[0]

    def _sazmi(self):
        if self.i0 > self.nmax // 2:
            s = slice(self.i0, self.n1); n = self.n1 - self.i0
            for arr in (self.r, self.v, self.sig, self.vol, self.volp, self.q):
                arr[:n] = arr[s].copy()
            self.i0, self.n1 = 0, n

    def napreduj(self, dt_ukupno: float, max_koraka=10_000_000):
        self._sazmi()
        self.sjeme += 1
        self.i0, self.n1, self.t, self.ndep, k, self.dt = _napredak(
            self.r, self.v, self.sig, self.vol, self.volp, self.q, self.i0, self.n1,
            self.t, self.t + dt_ukupno, max_koraka, self.p, self.dep, self.ndep, self.sjeme, self.koraka)
        self.koraka += k
        return k

    # --- view of the state ---
    @property
    def perle(self):
        s = slice(self.i0, self.n1)
        return self.r[s]

    def polumjeri(self):
        s = slice(self.i0, self.n1)
        r = self.r[s]
        nxt = np.vstack([r[1:], [[0.0, 0.0, 0.0]]])
        l = np.linalg.norm(nxt - r, axis=1) + 1e-30
        return np.sqrt(self.vol[s] / (np.pi * l))

    def udio_polimera(self):
        s = slice(self.i0, self.n1)
        return self.volp[s] / self.vol[s]

    def depozit(self, od=0):
        return self.dep[od:self.ndep]


def statistika_depozita(d, phimax=1.0):
    """Summary of the mat on the collector from the deposit record d (the same calculation for the display and the calibration)."""
    dn = 2e7 * d[:, D_ADRY]                               # dry fiber diameter, nm
    return {
        "promjer_sloja_cm": 2 * float(np.percentile(np.hypot(d[:, D_Y], d[:, D_Z]), 95)),
        "promjer_niti_nm": float(np.median(dn)),
        "promjer_niti_p10_nm": float(np.percentile(dn, 10)),
        "promjer_niti_p90_nm": float(np.percentile(dn, 90)),
        "brzina_m_s": float(np.median(d[:, D_V])) / 100,
        "udio_polimera_na_meti": float(np.median(d[:, D_PHI])),
        "udio_mokrih": float(np.mean(d[:, D_PHI] < SUHO * phimax)),
    }
