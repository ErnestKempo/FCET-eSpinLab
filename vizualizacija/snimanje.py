# FCET-eSpinLab: electrospinning simulation
# Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# Copyright (c) 2026 Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# SPDX-License-Identifier: MIT
# License: MIT; the full text is in the LICENSE file in the repository root.
"""Recording of the simulation to a video file (MP4), with GIF as a fallback when there is no ffmpeg.

ffmpeg is searched for in this order: the matplotlib setting, the system (PATH), the imageio-ffmpeg package
(`pip install imageio-ffmpeg`, which brings its own ffmpeg, so nothing else has to be installed on Windows).
"""
import os
import shutil
from datetime import datetime
from pathlib import Path

import matplotlib as mpl
from matplotlib.animation import FFMpegWriter, PillowWriter

MAPA_VIDEA = Path(__file__).resolve().parent.parent / "rezultati" / "video"
GIF_MAX_SLIKA = 250         # the GIF is kept in memory until the end of the recording, so its length is limited


class _PisacMP4(FFMpegWriter):
    """FFMpegWriter whose frame size does not depend on the window. Every frame of a video must have the same
    size in pixels, while the window may be resized during recording; the figure is therefore returned to the
    size it had at the start of the recording only for saving the frame, without touching the window."""

    def setup(self, fig, outfile, dpi=None):
        dpi = dpi or fig.dpi
        sir, vis = fig.get_size_inches()
        self._px = (int(round(sir * dpi)) // 2 * 2, int(round(vis * dpi)) // 2 * 2)   # h264 requires even numbers
        super().setup(fig, outfile, dpi=dpi)

    @property
    def frame_size(self):
        return self._px

    def _adjust_frame_size(self):
        return (self._px[0] + 0.01) / self.dpi, (self._px[1] + 0.01) / self.dpi

    def grab_frame(self, **savefig_kwargs):
        fig = self.fig
        velicina = fig.get_size_inches().copy()
        fig.set_size_inches(self._w, self._h, forward=False)
        try:
            fig.savefig(self._proc.stdin, format=self.frame_format, dpi=self.dpi, **savefig_kwargs)
        finally:
            fig.set_size_inches(velicina, forward=False)


class _PisacGIF(PillowWriter):
    """PillowWriter with a constant frame size (see _PisacMP4)."""

    def setup(self, fig, outfile, dpi=None):
        super().setup(fig, outfile, dpi=dpi)
        self._velicina = fig.get_size_inches().copy()

    def grab_frame(self, **savefig_kwargs):
        fig = self.fig
        velicina = fig.get_size_inches().copy()
        fig.set_size_inches(self._velicina, forward=False)
        try:
            super().grab_frame(**savefig_kwargs)
        finally:
            fig.set_size_inches(velicina, forward=False)


def nadji_ffmpeg():
    """Returns the path to ffmpeg or None."""
    zadano = mpl.rcParams["animation.ffmpeg_path"]
    for kandidat in (zadano, "ffmpeg"):
        put = kandidat if os.path.isfile(kandidat) else shutil.which(kandidat)
        if put:
            return put
    try:
        import imageio_ffmpeg
        return imageio_ffmpeg.get_ffmpeg_exe()
    except Exception:
        return None


def ima_ffmpeg():
    return nadji_ffmpeg() is not None


def napravi_pisac(putanja, fps=20):
    """Returns (writer, path). If a video is requested and there is no ffmpeg, a GIF of the same name is saved."""
    putanja = Path(putanja)
    if putanja.suffix.lower() != ".gif":
        ffmpeg = nadji_ffmpeg()
        if ffmpeg:
            mpl.rcParams["animation.ffmpeg_path"] = ffmpeg
            return _PisacMP4(fps=fps, codec="h264", bitrate=4000,
                                metadata={"title": "FCET-eSpinLab: electrospinning simulation"}), putanja
        print("Warning: ffmpeg not found, saving a GIF instead. For MP4 install: pip install imageio-ffmpeg")
        putanja = putanja.with_suffix(".gif")
    return _PisacGIF(fps=fps), putanja


class Snimac:
    """Records frames of the figure while the simulation runs: pocni() -> slika() for each frame -> zavrsi()."""

    def __init__(self):
        self.pisac = None
        self.putanja = None
        self.slika_n = 0
        self.fps = 20

    @property
    def snima(self):
        return self.pisac is not None

    @property
    def trajanje_s(self):
        return self.slika_n / self.fps

    def pocni(self, fig, putanja=None, fps=20, dpi=100):
        if self.snima:
            self.zavrsi()
        if putanja is None:
            putanja = MAPA_VIDEA / f"simulation_{datetime.now():%Y%m%d_%H%M%S}.mp4"
        putanja = Path(putanja)
        if not putanja.is_absolute():
            putanja = MAPA_VIDEA.parent.parent / putanja
        putanja.parent.mkdir(parents=True, exist_ok=True)
        pisac, putanja = napravi_pisac(putanja, fps)
        if isinstance(pisac, PillowWriter):
            dpi = min(dpi, 60)
        pisac.setup(fig, str(putanja), dpi=dpi)
        self.pisac, self.putanja, self.fps, self.slika_n = pisac, putanja, fps, 0
        return putanja

    def slika(self):
        """Adds the current appearance of the figure to the video. Returns False if the recording had to stop."""
        if not self.snima:
            return False
        try:
            self.pisac.grab_frame()
        except Exception as e:              # e.g. ffmpeg has quit or the disk is full
            print("Recording interrupted:", e)
            self.zavrsi()
            return False
        self.slika_n += 1
        if isinstance(self.pisac, PillowWriter) and self.slika_n >= GIF_MAX_SLIKA:
            self.zavrsi()
            return False
        return True

    def zavrsi(self):
        """Closes the file and returns its path (None if nothing was being recorded)."""
        if not self.snima:
            return None
        pisac, self.pisac = self.pisac, None
        try:
            pisac.finish()
        except Exception as e:
            print("Error while saving the video:", e)
            return None
        return self.putanja
