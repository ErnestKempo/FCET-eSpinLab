# FCET-eSpinLab: electrospinning simulation
# Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# Copyright (c) 2026 Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# SPDX-License-Identifier: MIT
# License: MIT; the full text is in the LICENSE file in the repository root.
"""Quadratic response-surface model (RSM), an open replacement for Design-Expert.

Model in coded factors x_i ∈ [-1, 1]:
    y = b0 + Σ b_i x_i + Σ b_ij x_i x_j + Σ b_ii x_i²
Least-squares fit, ANOVA table, R², adjusted R²,
predicted R² (PRESS) and optional backward elimination of non-significant terms
(respecting the model hierarchy).
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations

import numpy as np
import pandas as pd
from scipy import optimize, stats


@dataclass
class Term:
    ime: str
    idx: tuple  # () constant, (i,) linear, (i, j) interaction, (i, i) quadratic

    def vrijednost(self, X: np.ndarray) -> np.ndarray:
        out = np.ones(X.shape[0])
        for k in self.idx:
            out = out * X[:, k]
        return out


def puni_kvadratni(slova: list[str]) -> list[Term]:
    k = len(slova)
    terms = [Term("Intercept", ())]
    terms += [Term(slova[i], (i,)) for i in range(k)]
    terms += [Term(slova[i] + slova[j], (i, j)) for i, j in combinations(range(k), 2)]
    terms += [Term(slova[i] + "²", (i, i)) for i in range(k)]
    return terms


class QuadraticRSM:
    def __init__(self, faktori: list[str], odziv: str):
        self.faktori = faktori
        self.odziv = odziv
        self.slova = [chr(ord("A") + i) for i in range(len(faktori))]
        self.terms = puni_kvadratni(self.slova)

    # --- coding ----------------------------------------------------------
    def kodiraj(self, X: np.ndarray) -> np.ndarray:
        return (X - self.centar) / self.poluraspon

    def dekodiraj(self, Xc: np.ndarray) -> np.ndarray:
        return Xc * self.poluraspon + self.centar

    def _dizajn(self, Xc: np.ndarray, terms=None) -> np.ndarray:
        terms = self.terms if terms is None else terms
        return np.column_stack([t.vrijednost(Xc) for t in terms])

    # --- fitting ---------------------------------------------------------
    def fit(self, df: pd.DataFrame, eliminacija_alpha: float | None = None):
        X = df[self.faktori].to_numpy(float)
        y = df[self.odziv].to_numpy(float)
        self.xmin, self.xmax = X.min(0), X.max(0)
        self.centar = (self.xmin + self.xmax) / 2
        self.poluraspon = np.where(self.xmax > self.xmin, (self.xmax - self.xmin) / 2, 1.0)
        self.Xc, self.y = self.kodiraj(X), y
        self._ols()
        if eliminacija_alpha is not None:
            self._eliminacija_unatrag(eliminacija_alpha)
        return self

    def _ols(self):
        D = self._dizajn(self.Xc)
        n, p = D.shape
        beta, *_ = np.linalg.lstsq(D, self.y, rcond=None)
        res = self.y - D @ beta
        sse = float(res @ res)
        dfe = n - p
        mse = sse / dfe if dfe > 0 else np.nan
        XtX_inv = np.linalg.pinv(D.T @ D)
        se = np.sqrt(np.diag(XtX_inv) * mse)
        with np.errstate(divide="ignore", invalid="ignore"):
            tval = beta / se
        pval = 2 * stats.t.sf(np.abs(tval), dfe) if dfe > 0 else np.full(p, np.nan)
        H = D @ XtX_inv @ D.T
        h = np.clip(np.diag(H), 0, 1 - 1e-12)
        press = float(np.sum((res / (1 - h)) ** 2))
        sst = float(np.sum((self.y - self.y.mean()) ** 2))
        self.beta, self.se, self.pval = beta, se, pval
        self.n, self.p, self.dfe, self.sse, self.mse = n, p, dfe, sse, mse
        self.r2 = 1 - sse / sst
        self.r2_adj = 1 - (sse / dfe) / (sst / (n - 1)) if dfe > 0 else np.nan
        self.r2_pred = 1 - press / sst
        self.press = press
        ssr = sst - sse
        dfr = p - 1
        ima_test = dfe > 0 and dfr > 0          # a model with only the constant has no F-test
        self.F = (ssr / dfr) / mse if ima_test else np.nan
        self.p_model = stats.f.sf(self.F, dfr, dfe) if ima_test else np.nan
        self.reziduali = res

    def _eliminacija_unatrag(self, alpha: float):
        while True:
            kandidati = []
            for k, t in enumerate(self.terms):
                if not t.idx:
                    continue
                # hierarchy: do not drop a term that is contained in a higher-order term
                sadrzan = any(
                    len(o.idx) > len(t.idx) and set(t.idx) <= set(o.idx)
                    for o in self.terms if o is not t
                )
                if not sadrzan and self.pval[k] > alpha:
                    kandidati.append((self.pval[k], k))
            if not kandidati:
                break
            _, k = max(kandidati)
            del self.terms[k]
            self._ols()

    # --- prediction and optimization ------------------------------------
    def predict(self, X: np.ndarray) -> np.ndarray:
        X = np.atleast_2d(np.asarray(X, float))
        return self._dizajn(self.kodiraj(X)) @ self.beta

    def jednadzba(self, kodirano: bool = True) -> str:
        dijelovi = []
        for t, b in zip(self.terms, self.beta):
            naziv = "" if not t.idx else t.ime
            dijelovi.append(f"{b:+.4g}{('·' + naziv) if naziv else ''}")
        return f"{self.odziv} = " + " ".join(dijelovi)

    def anova(self) -> pd.DataFrame:
        return pd.DataFrame({
            "term": [t.ime for t in self.terms],
            "coefficient": self.beta,
            "std. error": self.se,
            "p": self.pval,
        })

    def sazetak(self) -> str:
        return (f"n = {self.n}, terms = {self.p}, R² = {self.r2:.3f}, "
                f"adjusted R² = {self.r2_adj:.3f}, predicted R² = {self.r2_pred:.3f}, "
                f"F = {self.F:.2f}, p(model) = {self.p_model:.3g}")

    def optimiraj(self, cilj: str = "min", fiksno: dict | None = None,
                  donja_granica_odziva: float | None = None, n_start: int = 50,
                  seed: int = 0):
        """Searches for the optimum within the studied range of the factors.

        cilj (goal): "min" or "max"; fiksno (fixed): {factor_index: value};
        donja_granica_odziva (lower response bound): e.g. > 0 to avoid the region without fibers.
        """
        rng = np.random.default_rng(seed)
        fiksno = fiksno or {}
        znak = 1 if cilj == "min" else -1
        slobodni = [i for i in range(len(self.faktori)) if i not in fiksno]

        def puni(xs):
            x = np.empty(len(self.faktori))
            x[slobodni] = xs
            for i, v in fiksno.items():
                x[i] = v
            return x

        def f(xs):
            return znak * float(self.predict(puni(xs))[0])

        cons = []
        if donja_granica_odziva is not None:
            cons.append({"type": "ineq",
                         "fun": lambda xs: float(self.predict(puni(xs))[0]) - donja_granica_odziva})
        bounds = [(self.xmin[i], self.xmax[i]) for i in slobodni]
        best = None
        for _ in range(n_start):
            x0 = np.array([rng.uniform(lo, hi) for lo, hi in bounds])
            r = optimize.minimize(f, x0, bounds=bounds, constraints=cons, method="SLSQP")
            if r.success and (best is None or r.fun < best.fun):
                best = r
        if best is None:
            return None
        x = puni(best.x)
        return dict(zip(self.faktori, x)) | {self.odziv: float(self.predict(x)[0])}
