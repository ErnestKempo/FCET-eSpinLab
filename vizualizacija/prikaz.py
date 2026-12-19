# FCET-eSpinLab: electrospinning simulation
# Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# Copyright (c) 2026 Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# SPDX-License-Identifier: MIT
# License: MIT; the full text is in the LICENSE file in the repository root.
"""Drawing of the simulation: 3D view (needle, Taylor cone, jet, collector), the enlarged cone
and the view of the collector on which the fiber mat forms. Used both in the interactive
program and when saving an animation."""
import math

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize
from matplotlib.patches import Circle, Polygon, Rectangle
from mpl_toolkits.mplot3d.art3d import Line3DCollection

from model import Mlaz, Sustav
from model import mlaz as M
from model.sustav import POVLACENJE_STOSCA, TAYLOR_KUT

BOJA_OTOPINE = "#3a86c8"
BOJA_VLAKNA = "#1d3557"
MOKRO_SUHO = plt.get_cmap("coolwarm")       # blue = wet (a lot of solvent), red = dry


class Prikaz:
    def __init__(self, sustav: Sustav, fig=None, podrucje=(0.0, 0.0, 1.0, 1.0),
                 ms_po_slici=0.25, max_koraka_po_slici=6000, max_tocaka_mete=6000):
        self.s = sustav
        self.ms_po_slici = ms_po_slici
        self.max_koraka = max_koraka_po_slici
        self.max_tocaka = max_tocaka_mete
        self.fig = fig or plt.figure(figsize=(14, 8))
        x0, y0, w, h = podrucje
        self.ax3 = self.fig.add_axes([x0, y0 + 0.02 * h, 0.52 * w, 0.96 * h], projection="3d")
        self.axc = self.fig.add_axes([x0 + 0.56 * w, y0 + 0.56 * h, 0.2 * w, 0.4 * h])
        self.axi = self.fig.add_axes([x0 + 0.78 * w, y0 + 0.56 * h, 0.22 * w, 0.4 * h]); self.axi.axis("off")
        self.axm = self.fig.add_axes([x0 + 0.58 * w, y0 + 0.05 * h, 0.4 * w, 0.44 * h])
        self.txt = self.axi.text(0, 1, "", va="top", ha="left", fontsize=8.5, family="monospace")
        self.faza_kapi = 0.0
        self.pokreni_ispocetka()

    # ------------------------------------------------------------------ state
    def pokreni_ispocetka(self):
        self.mlaz = Mlaz(self.s.parametri())
        self.dep_od = 0
        self._postavi_osi()

    def ocisti_metu(self):
        self.dep_od = self.mlaz.ndep

    def primijeni_parametre(self):
        """Called when the user changes a parameter: the jet continues with the new conditions."""
        p = self.s.parametri()
        if abs(p[M.P_H] - self.mlaz.p[M.P_H]) > 1e-9 or p[M.P_LSTEP] != self.mlaz.p[M.P_LSTEP]:
            self.pokreni_ispocetka()
            return
        self.mlaz.p[:] = p
        self.ocisti_metu()
        if self.s.polumjer_igle_cm * 1e4 != self.Rn:
            self._nacrtaj_stozac_podlogu()

    def korak(self):
        if self.s.ima_mlaz:
            self.mlaz.napreduj(self.ms_po_slici * 1e-3, self.max_koraka)
        else:
            self.faza_kapi = (self.faza_kapi + 0.02) % 1.0
        self.nacrtaj()

    # ------------------------------------------------------------------ axes
    def _postavi_osi(self):
        s = self.s
        h = s.udaljenost_cm
        ax = self.ax3
        ax.clear()
        R = max(6.0, 0.9 * h)
        ax.set_xlim(-R, R); ax.set_ylim(-R, R); ax.set_zlim(h + 0.5, -2.5)   # nozzle at the top
        ax.set_xlabel("y / cm"); ax.set_ylabel("z / cm"); ax.set_zlabel("x / cm")
        ax.set_box_aspect((1, 1, (h + 3) / (2 * R) * 1.25))
        ax.view_init(elev=14, azim=-58)
        # collector
        g = np.linspace(-R, R, 2)
        Y, Z = np.meshgrid(g, g)
        ax.plot_surface(Y, Z, np.full_like(Y, h), color="#b8b8b8", alpha=0.35, shade=False)
        # needle
        self.l_igla, = ax.plot([0, 0], [0, 0], [-2.5, 0], color="#555", solid_capstyle="butt",
                               lw=self._debljina_igle())
        self.l_dep3, = ax.plot([], [], [], color=BOJA_VLAKNA, lw=0.35, alpha=0.55)
        self.l_mlaz = Line3DCollection([np.zeros((2, 3))], linewidths=1.2)
        ax.add_collection3d(self.l_mlaz, autolim=False)
        self.naslov = ax.set_title("", fontsize=10, y=0.94, pad=0)   # fixed position, so that the title does not leave the window
        # collector, top view
        am = self.axm
        am.clear()
        am.set_aspect("equal"); am.set_xlim(-R, R); am.set_ylim(-R, R)
        am.set_xlabel("y / cm"); am.set_ylabel("z / cm")
        am.set_facecolor("#ededed")
        self.l_dep2, = am.plot([], [], color=BOJA_VLAKNA, lw=0.3, alpha=0.5)
        self.t_dep2, = am.plot([], [], ".", color="#c1121f", ms=5)
        self.krug = Circle((0, 0), 0.0, fill=False, ec="#c1121f", ls="--", lw=1)
        am.add_patch(self.krug)
        am.set_title("Collector: fiber mat formation", fontsize=10)
        self._nacrtaj_stozac_podlogu()

    def _debljina_igle(self):
        """Line width of the needle in the 3D view (schematic, grows with the outer diameter)."""
        return 1.5 + 1.6 * self.s.vanjski_promjer_igle_mm

    def _nacrtaj_stozac_podlogu(self):
        ac = self.axc
        ac.clear()
        Rn = self.s.polumjer_igle_cm * 1e4          # µm, inner radius
        Rv = max(self.s.vanjski_promjer_igle_mm * 500, 1.05 * Rn)   # µm, outer radius
        self.Rn = Rn
        self.l_igla.set_linewidth(self._debljina_igle())
        ac.set_xlim(-2.2 * Rn, 2.2 * Rn); ac.set_ylim(2.4 * Rn, -1.0 * Rn)
        ac.set_aspect("equal"); ac.set_xticks([]); ac.set_ylabel("µm", fontsize=8)
        ac.tick_params(labelsize=7)
        ac.add_patch(Rectangle((-Rv, -1.2 * Rn), Rv - Rn, 1.2 * Rn, color="#666"))      # needle wall
        ac.add_patch(Rectangle((Rn, -1.2 * Rn), Rv - Rn, 1.2 * Rn, color="#666"))
        ac.add_patch(Rectangle((-Rn, -1.2 * Rn), 2 * Rn, 1.2 * Rn, color=BOJA_OTOPINE, alpha=0.55))
        self.stozac = Polygon(np.zeros((3, 2)), closed=True, color=BOJA_OTOPINE, alpha=0.8)
        ac.add_patch(self.stozac)
        self.l_stmlaz, = ac.plot([], [], color=BOJA_OTOPINE, lw=1.5)
        self.naslov_c = ac.set_title("Taylor cone", fontsize=10)

    # ------------------------------------------------------------------ drawing
    def _oblik_stosca(self):
        """Meniscus at the needle tip depending on the ratio U/U_crit (schematic view of the regimes)."""
        s, Rn = self.s, self.Rn
        x = s.omjer_napona
        if x < 1.0:
            # pendant drop that grows and detaches; the closer the voltage is to the critical one, the more elongated it is
            rast = 0.5 + 0.9 * self.faza_kapi
            izd = 1.0 + 0.8 * x
            fi = np.linspace(0, math.pi, 40)
            px = Rn * (0.95 + 0.25 * rast) * np.cos(fi)
            py = Rn * rast * izd * np.sin(fi)
            return np.column_stack([px, py]), None, "dripping: voltage below critical"
        # cone: full Taylor angle at U ≈ U_crit; with increasing voltage it shortens and recedes
        skr = float(np.clip(1.0 - 0.4 * (x - 1.0), 0.25, 1.0))
        visina = Rn / math.tan(TAYLOR_KUT) * skr
        baza = Rn * (1.0 if x < POVLACENJE_STOSCA else 0.7)
        a_mlaz = max(self.mlaz.polumjeri()[-1] * 1e4, 0.5) if self.mlaz.n1 > self.mlaz.i0 else 5.0
        a_crt = max(a_mlaz, 0.012 * Rn)             # so that the jet is visible even when it is very thin
        yy = np.linspace(0, visina, 25)
        # slightly concave profile that passes into the jet
        rr = a_crt + (baza - a_crt) * (1 - yy / visina) ** 1.35
        poly = np.vstack([np.column_stack([rr, yy]), np.column_stack([-rr[::-1], yy[::-1]])])
        opis = "stable cone and jet" if x < POVLACENJE_STOSCA else "cone recedes (voltage too high)"
        return poly, (visina, a_crt, a_mlaz), opis

    def nacrtaj(self):
        s, m = self.s, self.mlaz
        ima_mlaz = s.ima_mlaz
        # --- cone ---
        poly, mlaz_info, opis = self._oblik_stosca()
        self.stozac.set_xy(poly)
        if mlaz_info:
            visina, a_crt, a_mlaz = mlaz_info
            r = m.perle
            n = min(len(r), 12)
            if n:
                # start of the jet: lateral deflection magnified so that the onset of the instability is visible
                yy = visina + (r[::-1][:n, 0]) * 1e4 * 0.02
                xx = r[::-1][:n, 1] * 1e4 * 0.05
                self.l_stmlaz.set_data(np.concatenate([[0], xx]), np.concatenate([[visina], yy]))
                self.l_stmlaz.set_linewidth(max(0.8, 2 * a_crt / self.Rn * 40))
            self.naslov_c.set_text(f"Taylor cone\n{opis}\njet at outlet ≈ {2 * a_mlaz:.0f} µm")
        else:
            self.l_stmlaz.set_data([], [])
            self.naslov_c.set_text(f"Taylor cone\n{opis}")
        self.naslov_c.set_fontsize(8.5)
        # --- jet in 3D ---
        r = m.perle
        if ima_mlaz and len(r) > 1:
            tocke = np.vstack([r, [[0, 0, 0]]])[:, [1, 2, 0]]
            seg = np.stack([tocke[:-1], tocke[1:]], axis=1)
            phi = m.udio_polimera()
            norm = Normalize(s.vol_udio_polimera, s.udio_polimera_suho)
            self.l_mlaz.set_segments(seg)
            self.l_mlaz.set_color(MOKRO_SUHO(norm(phi)))
            a = m.polumjeri()
            self.l_mlaz.set_linewidths(np.clip(0.6 + 0.9 * np.log10(a * 1e4 + 1.0) * 2, 0.5, 4))
        else:
            self.l_mlaz.set_segments([])
        # --- deposit ---
        d = m.dep[self.dep_od:m.ndep]
        if len(d) > self.max_tocaka:
            d = d[-self.max_tocaka:]
        if len(d):
            y, z = d[:, M.D_Y], d[:, M.D_Z]
            self.l_dep2.set_data(y, z)
            self.t_dep2.set_data(y[-1:], z[-1:])
            self.l_dep3.set_data_3d(y, z, np.full(len(y), s.udaljenost_cm - 0.01))
            st = M.statistika_depozita(d, s.udio_polimera_suho)
            self.krug.set_radius(st["promjer_sloja_cm"] / 2)
        else:
            self.l_dep2.set_data([], []); self.t_dep2.set_data([], [])
            self.l_dep3.set_data_3d([], [], [])
            self.krug.set_radius(0.0)
            st = None
        self.naslov.set_text(f"t = {m.t * 1e3:6.2f} ms    beads in jet: {m.n1 - m.i0}"
                             if ima_mlaz else "No jet: raise the voltage above the critical value")
        self.txt.set_text(self._tekst(d, st))

    def _tekst(self, d, st):
        s = self.s
        z = s.sazetak()
        red = [
            f"needle        {z['needle']}, {z['needle inner diameter / mm']:.2f}/{z['needle outer diameter / mm']:.2f} mm",
            f"U / U_crit    {s.napon_kV:5.1f} / {z['critical voltage / kV']:.1f} kV",
            f"field         {z['field / kV cm⁻¹']:.2f} kV/cm",
            f"current       {z['current / nA']:.0f} nA",
            f"viscosity     {z['viscosity at T / Pa·s']:.2f} Pa·s",
            f"surf. tension {z['surface tension / mN m⁻¹']:.1f} mN/m",
            f"permittivity  {z['mixture permittivity']:.1f}",
            f"dipole        {z['mixture dipole moment / D']:.2f} D",
            f"boiling point {z['mixture boiling point / °C']:.0f} °C",
            f"vapor press.  {z['solvent vapor pressure / kPa']:.2f} kPa",
            "",
        ]
        if len(d) > 5:
            red += [
                "ON COLLECTOR",
                f"mat diameter  {st['promjer_sloja_cm']:5.1f} cm (95 %)",
                f"fiber diam.   {st['promjer_niti_nm']:5.0f} nm (median)",
                f"  range       {st['promjer_niti_p10_nm']:.0f}–{st['promjer_niti_p90_nm']:.0f} nm",
                f"arrival speed {st['brzina_m_s']:5.1f} m/s",
                f"wet fibers    {100 * st['udio_mokrih']:3.0f} %",
            ]
        else:
            red += ["ON COLLECTOR", "no fibers yet"]
        return "\n".join(red)
