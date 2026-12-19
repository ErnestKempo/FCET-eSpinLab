# FCET-eSpinLab: electrospinning simulation
# Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# Copyright (c) 2026 Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# SPDX-License-Identifier: MIT
# License: MIT; the full text is in the LICENSE file in the repository root.
"""Interactive electrospinning simulation.

Run:   python interaktivno.py     or in Spyder: open this file and press Run (F5)
       python interaktivno.py kitozan_3_octena     starts with the given system (name or file name)

The polymer/solvent systems in the list are read from the text files in the folder sustavi/; a new system is
added by copying sustavi/_novi_sustav_primjer.toml (see the README).

Shows the needle with the Taylor cone, the jet (blue = wet, red = dried) and the collector
on which the fiber mat forms. The sliders change the process conditions (including the needle, G8 to G30),
the solution properties and the environment; the jet continues with the new conditions and the collector
is cleared so that the new pattern can be seen. Time is slowed down strongly: one frame is a fraction of a millisecond.

The "Record video" button records the window to MP4 until it is pressed again; the files are
saved in rezultati/video/. From the console: APLIKACIJA.snimi("experiment.mp4") and APLIKACIJA.zaustavi_snimanje().
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # also works from Spyder, regardless of the working directory


def _prozor_umjesto_konzole():
    """In Spyder/IPython figures are normally drawn in the console (inline), where sliders do not work.
    Switches the display to a separate window."""
    try:
        ip = get_ipython()          # exists only in IPython (Spyder, Jupyter)
    except NameError:
        return
    for pozadina in ("qt", "tk"):
        try:
            ip.run_line_magic("matplotlib", pozadina)
            return
        except Exception:
            pass
    print("Warning: could not open a separate window. In Spyder set "
          "Tools > Preferences > IPython console > Graphics > Backend: Qt and restart the console.")


_prozor_umjesto_konzole()
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from matplotlib.widgets import Button, RadioButtons, Slider

from model import GRESKE, MAPA_SUSTAVA, PREDLOSCI, Smjesa, nadji, napravi, upozorenja
from model.sustav import IGLA_G_MAX, IGLA_G_MIN
from vizualizacija.prikaz import Prikaz
from vizualizacija.snimanje import Snimac

# (system attribute, label, min, max, logarithmic, format)
KLIZNICI = [
    ("napon_kV",            "Voltage / kV",              5, 30, False, "%.1f"),
    ("udaljenost_cm",       "Distance / cm",             5, 25, False, "%.1f"),
    ("protok_uL_min",       "Flow rate / µL min⁻¹",      1, 60, False, "%.1f"),
    ("igla_G",              "Needle / G",                IGLA_G_MIN, IGLA_G_MAX, False, "G%d"),
    ("maseni_udio_polimera","Polymer mass fraction",     0.01, 0.40, False, "%.3f"),
    ("viskoznost_Pas",      "Viscosity / Pa·s",          0.03, 10, True, "%.2f"),
    ("relaksacija_ms",      "Relaxation time / ms",      0.2, 20, True, "%.2f"),
    ("vodljivost_S_m",      "Conductivity / S m⁻¹",      1e-5, 1, True, "%.1e"),
    ("udio_prvog",          "Solvent 1 fraction (vol.)", 0.0, 1.0, False, "%.2f"),
    ("temperatura_C",       "Temperature / °C",          5, 45, False, "%.0f"),
    ("vlaznost",            "Relative humidity",         0.0, 0.95, False, "%.2f"),
    ("k_naboj",             "Charge factor (calibr.)",   1e-3, 1, True, "%.3f"),
    ("k_isparavanje",       "Evaporation factor (cal.)", 0.01, 2, True, "%.2f"),
    ("sum_brzine",          "Air disturbance",           0, 600, False, "%.0f"),
]


VELICINA = (15.0, 9.4)      # intended display size in inches; the layout and the fonts scale with the window


class Aplikacija:
    def __init__(self, predlozak=None):
        if not PREDLOSCI:
            raise SystemExit(f"No system could be loaded from {MAPA_SUSTAVA}. Run: python provjeri_sustave.py")
        self.predlozak = nadji(predlozak).naziv if predlozak else next(iter(PREDLOSCI))
        self.sustav = napravi(self.predlozak)
        _ispisi_upozorenja(self.predlozak)
        self.fig = plt.figure(figsize=VELICINA)
        if self.fig.canvas.manager:
            self.fig.canvas.manager.set_window_title("FCET-eSpinLab: electrospinning simulation")
        self.prikaz = Prikaz(self.sustav, fig=self.fig, podrucje=(0.0, 0.27, 0.80, 0.73))
        self.pauza = False
        self._gradim = False
        self.snimac = Snimac()
        self._napravi_kontrole()
        self.fig.canvas.mpl_connect("close_event", lambda _: self.zaustavi_snimanje())
        self.fig.canvas.mpl_connect("resize_event", self._prilagodi_mjerilo)
        self.anim = FuncAnimation(self.fig, self._slika, interval=40, cache_frame_data=False)

    # ----------------------------------------------------------- controls
    def _vrijednost(self, atribut):
        if atribut == "udio_prvog":
            return self.sustav.smjesa.vol[0]
        return getattr(self.sustav, atribut)

    def _napravi_kontrole(self):
        self.kliznici = {}
        redaka = math.ceil(len(KLIZNICI) / 3)       # three columns of sliders
        for i, (atr, natpis, lo, hi, log, fmt) in enumerate(KLIZNICI):
            st, red = divmod(i, redaka)
            ax = self.fig.add_axes([0.11 + st * 0.30, 0.215 - red * 0.042, 0.15, 0.022])
            v = self._vrijednost(atr)
            if atr == "igla_G":                     # integer steps; the inner diameter is printed next to the gauge
                sl = Slider(ax, natpis, lo, hi, valinit=v, valstep=1, valfmt=fmt)
                sl.valtext.set_text(self._natpis_igle())
            elif log:
                sl = Slider(ax, natpis, math.log10(lo), math.log10(hi), valinit=math.log10(v))
                sl.valtext.set_text(fmt % v)
            else:
                sl = Slider(ax, natpis, lo, hi, valinit=v, valfmt=fmt)
            sl.label.set_fontsize(8.5); sl.valtext.set_fontsize(8.5)
            sl.on_changed(lambda val, a=atr: self._promjena(a))
            self.kliznici[atr] = (sl, log, fmt)
        axr = self.fig.add_axes([0.80, 0.52, 0.195, 0.30], facecolor="#f4f4f4")
        axr.set_title("Polymer / solvent system", fontsize=9)
        self.radio = RadioButtons(axr, list(PREDLOSCI), active=list(PREDLOSCI).index(self.predlozak))
        for t in self.radio.labels:             # a long list of systems gets smaller letters
            t.set_fontsize(min(7.5, 52.0 / max(len(PREDLOSCI), 1)))
        self.radio.on_clicked(self._predlozak)
        self.gumbi = []
        for j, (natpis, fn) in enumerate([("Pause / resume", self._pauza),
                                          ("Restart", self._ponovno),
                                          ("Clear collector", self._ocisti),
                                          ("Record video", self._snimanje)]):
            b = Button(self.fig.add_axes([0.82, 0.44 - j * 0.05, 0.15, 0.04]), natpis)
            b.label.set_fontsize(9); b.on_clicked(fn); self.gumbi.append(b)
        self.gumb_snimi = self.gumbi[-1]
        self.t_snimanje = self.fig.text(0.895, 0.5, "", fontsize=7.5, ha="center", va="center", color="#c1121f")
        self.fig.text(0.815, 0.278, "Jet: blue = wet, red = dried.\nDashed circle: 95 % of the fibers.",
                      fontsize=7.5, va="top")
        self.fig.text(0.992, 0.012, "Design by FKIT", fontsize=9, ha="right", va="bottom", color="#555555")

    def _natpis_igle(self):
        return f"G{self.sustav.igla_G} ({self.sustav.promjer_igle_mm:.2f} mm)"

    def _promjena(self, atribut):
        if self._gradim:
            return
        sl, log, fmt = self.kliznici[atribut]
        v = 10 ** sl.val if log else sl.val
        if log:
            sl.valtext.set_text(fmt % v)
        if atribut == "udio_prvog":
            stari = self.sustav.smjesa
            if len(stari.otapala) >= 2:
                x = min(max(v, 0.001), 0.999)
                self.sustav.smjesa = Smjesa({stari.otapala[0].naziv: x, stari.otapala[1].naziv: 1 - x})
        elif atribut == "igla_G":
            self.sustav.igla_G = int(round(v))
            sl.valtext.set_text(self._natpis_igle())
        else:
            setattr(self.sustav, atribut, v)
        self.prikaz.primijeni_parametre()

    def _postavi_kliznike(self):
        self._gradim = True
        for atr, (sl, log, fmt) in self.kliznici.items():
            v = self._vrijednost(atr)
            sl.set_val(math.log10(v) if log else v)
            if log:
                sl.valtext.set_text(fmt % v)
            elif atr == "igla_G":
                sl.valtext.set_text(self._natpis_igle())
        self._gradim = False

    def _predlozak(self, naziv):
        # the process conditions stay as set with the sliders, unless the file of the new system gives its own
        zadrzi = {a: getattr(self.sustav, a) for a in
                  ("napon_kV", "udaljenost_cm", "protok_uL_min", "igla_G", "temperatura_C", "vlaznost",
                   "k_naboj", "k_isparavanje", "sum_brzine") if a not in PREDLOSCI[naziv]}
        self.predlozak = naziv
        self.sustav = napravi(naziv, **zadrzi)
        _ispisi_upozorenja(naziv)
        self.prikaz.s = self.sustav
        self._postavi_kliznike()
        self.prikaz.pokreni_ispocetka()

    def _pauza(self, _=None):
        self.pauza = not self.pauza

    def _ponovno(self, _=None):
        self.prikaz.pokreni_ispocetka()

    def _ocisti(self, _=None):
        self.prikaz.ocisti_metu()

    def _prilagodi_mjerilo(self, _=None):
        """When the window is smaller or larger than intended (e.g. on a smaller screen), the whole display
        is scaled together with the fonts, so that the labels do not overlap or leave the window."""
        fig = self.fig
        sir, vis = fig.get_size_inches() * fig.dpi          # window size in pixels
        dpi = max(min(sir / VELICINA[0], vis / VELICINA[1]), 40.0)
        if abs(dpi - fig.dpi) > 0.5:
            fig._set_dpi(dpi, forward=False)                # without changing the window size
            fig.set_size_inches(sir / dpi, vis / dpi, forward=False)
            fig.canvas.draw_idle()

    # ----------------------------------------------------------- video recording
    def snimi(self, putanja=None, fps=20):
        """Starts recording the window to a video (MP4; GIF if there is no ffmpeg). Without a path it saves to
        rezultati/video/simulation_<date>_<time>.mp4. Nothing is recorded while the simulation is paused."""
        try:
            putanja = self.snimac.pocni(self.fig, putanja, fps=fps)
        except Exception as e:
            self.t_snimanje.set_text("Recording failed (see console)")
            print("Recording failed:", e)
            return None
        self.gumb_snimi.label.set_text("Stop recording")
        self.gumb_snimi.label.set_color("#c1121f")
        self.t_snimanje.set_text("● recording")
        print("Recording to:", putanja)
        return putanja

    def zaustavi_snimanje(self):
        """Ends the recording and returns the path of the saved file."""
        if not self.snimac.snima:
            return None
        self._kraj_snimanja(self.snimac.zavrsi())
        return self.snimac.putanja

    def _kraj_snimanja(self, putanja):
        self.gumb_snimi.label.set_text("Record video")
        self.gumb_snimi.label.set_color("black")
        if putanja:
            self.t_snimanje.set_text(f"Saved: {putanja.name}")
            print(f"Video saved ({self.snimac.trajanje_s:.1f} s): {putanja}")
        else:
            self.t_snimanje.set_text("Video not saved (see console)")
        self.fig.canvas.draw_idle()

    def _snimanje(self, _=None):
        if self.snimac.snima:
            self.zaustavi_snimanje()
        else:
            self.snimi()
        self.fig.canvas.draw_idle()

    def _slika(self, _):
        if self.pauza:
            return
        self.prikaz.korak()
        if self.snimac.snima:
            self.t_snimanje.set_text(f"● recording  {self.snimac.trajanje_s:.0f} s")
            if not self.snimac.slika():             # interrupted (error or full GIF length)
                self._kraj_snimanja(None if self.snimac.slika_n == 0 else self.snimac.putanja)


def _ispisi_upozorenja(naziv):
    u = upozorenja(naziv)
    if u:
        print(f"\n{naziv}:\n" + "\n".join("  ! " + x for x in u), flush=True)


def main(sustav=None):
    """sustav: name or file name of the system shown first (default: the first in the list)."""
    plt.close("all")            # close the window of the previous run (Spyder)
    for datoteka, greska in GRESKE.items():
        print(f"System file not loaded: {greska}", flush=True)
    app = Aplikacija(sustav)
    plt.show()
    return app


if __name__ == "__main__":
    APLIKACIJA = main(sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("-") else None)         # the reference is kept so that the animation does not stop when the script ends
