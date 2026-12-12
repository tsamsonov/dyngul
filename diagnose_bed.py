"""Диагностика: совпадает ли дно из профиля (morph.csv: z_bed_m) с реальным
понижением ЦМР вблизи линии тальвега.

Для каждой точки профиля по нормали к линии берётся окно ±HALF_WIDTH м,
в нём ищется минимальная высота ЦМР. Сравниваем:
  * DEM на самой линии,
  * DEM-минимум по нормали,
  * z_bed из morph.csv.

Строит рисунок dem_vs_bed_diag.png и печатает сводку.

Запуск:
    PYTHONPATH=python .venv/bin/python diagnose_bed.py
"""

import os

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import rasterio

from dyngul.io import load_project
from dyngul.incise import _sample_bilinear

HALF_WIDTH = 40.0     # полуширина окна поиска дна по нормали, м
STEP = 1.0
RESULTS = "results_years.csv"
PNG = "dem_vs_bed_diag.png"


def _line_stations(line_xy, line_dist, xx):
    L = float(line_dist[-1])
    s = (xx - xx[0]) / (xx[-1] - xx[0]) * L
    return (np.interp(s, line_dist, line_xy[:, 0]),
            np.interp(s, line_dist, line_xy[:, 1]))


def main():
    project = load_project("data/dyngul.toml")
    morph = pd.read_csv("data/morph.csv")
    df = pd.read_csv(RESULTS)
    df = df[df.year == df.year.max()].sort_values("x")

    xx = morph.x_m.values.astype(float)
    z_bed = morph.z_bed_m.values.astype(float)
    z_init = df.z_init.values  # должно совпадать с z_bed

    line_xy = np.asarray(project["line_xy"], dtype=float)
    line_dist = np.asarray(project["line_dist"], dtype=float)
    with rasterio.open(project["dem_path"]) as src:
        dem = src.read(1).astype(float)
        tr = src.transform
    coeffs = (tr.a, tr.b, tr.c, tr.d, tr.e, tr.f)

    # ориентируем линию от устья вверх
    if _sample_bilinear(dem, coeffs, line_xy[0, 0], line_xy[0, 1]) > \
       _sample_bilinear(dem, coeffs, line_xy[-1, 0], line_xy[-1, 1]):
        line_xy = line_xy[::-1]
        line_dist = np.concatenate(
            [[0.0], np.cumsum(np.hypot(np.diff(line_xy[:, 0]),
                                       np.diff(line_xy[:, 1])))])

    Xc, Yc = _line_stations(line_xy, line_dist, xx)

    # нормаль к линии в каждой точке
    tx = np.gradient(Xc)
    ty = np.gradient(Yc)
    tn = np.hypot(tx, ty)
    tn[tn == 0] = 1.0
    nx, ny = -ty / tn, tx / tn

    T = np.arange(-HALF_WIDTH, HALF_WIDTH + 1e-9, STEP)
    XS = Xc[:, None] + nx[:, None] * T[None, :]
    YS = Yc[:, None] + ny[:, None] * T[None, :]
    ZS = _sample_bilinear(dem, coeffs, XS, YS)

    dem_line = ZS[:, np.argmin(np.abs(T))]
    imin = np.argmin(ZS, axis=1)
    dem_min = ZS[np.arange(ZS.shape[0]), imin]
    t_min = T[imin]

    diff_min = z_bed - dem_min          # насколько профильное дно ниже минимума ЦМР
    diff_line = z_bed - dem_line
    print("Совпадение z_init (results) и z_bed (morph): max|Δ| = %.4f м"
          % np.abs(z_init - z_bed).max())
    print("Дно ЦМР по нормали (±%.0f м) vs z_bed:" % HALF_WIDTH)
    print("  |z_bed − DEM_min|:  mean=%.2f  median=%.2f  max=%.2f м"
          % (np.abs(diff_min).mean(), np.median(np.abs(diff_min)),
             np.abs(diff_min).max()))
    print("  доля точек |z_bed − DEM_min| < 0.5 м: %.0f%%"
          % (100 * (np.abs(diff_min) < 0.5).mean()))
    print("  систематический сдвиг z_bed − DEM_min: mean=%.2f м"
          % diff_min.mean())

    sel = [1, 50, 100, 150, 180, 200, 210, 220, 240, 260, 300, 350]
    print("\n  x    z_bed   DEM(линия)  DEM_min  t_min  z_bed−DEM_min")
    for xv in sel:
        i = int(np.argmin(np.abs(xx - xv)))
        print("  %3.0f  %7.2f  %9.2f  %8.2f  %5.1f  %+8.2f"
              % (xx[i], z_bed[i], dem_line[i], dem_min[i], t_min[i],
                 diff_min[i]))

    # ---------- рисунок ----------
    ext = (tr.c, tr.c + tr.a * dem.shape[1],
           tr.f + tr.e * dem.shape[0], tr.f)
    fig = plt.figure(figsize=(16, 10))

    ax0 = fig.add_subplot(2, 2, 1)
    ax0.imshow(dem, origin="upper", extent=ext, cmap="gist_earth")
    ax0.plot(Xc, Yc, color="cyan", lw=1.2, label="линия (GPKG)")
    ax0.plot(Xc + nx * t_min, Yc + ny * t_min, "r.", ms=3,
             label="минимум ЦМР по нормали")
    ax0.set_title("Линия и положение реального минимума ЦМР")
    ax0.legend(loc="upper right", fontsize=8)

    ax1 = fig.add_subplot(2, 2, 2)
    ax1.plot(xx, z_bed, "k-", lw=1.8, label="z_bed (morph.csv)")
    ax1.plot(xx, dem_line, color="grey", lw=1.0, label="ЦМР на линии")
    ax1.plot(xx, dem_min, color="red", lw=1.2, ls="--",
             label="мин. ЦМР по нормали")
    ax1.set_xlabel("x, м")
    ax1.set_ylabel("Отметка, м")
    ax1.set_title("Продольный профиль: дно профиля vs ЦМР")
    ax1.grid(True, alpha=0.3)
    ax1.legend()

    ax2 = fig.add_subplot(2, 2, 3)
    for xv in [100, 150, 180, 210, 240, 300]:
        i = int(np.argmin(np.abs(xx - xv)))
        ax2.plot(T, ZS[i], lw=1.3, label="x=%d" % xv)
        ax2.axhline(z_bed[i], color=ax2.lines[-1].get_color(), lw=0.8, ls=":")
    ax2.axvline(0, color="k", lw=0.8, ls="--", alpha=0.5)
    ax2.set_xlabel("смещение по нормали, м")
    ax2.set_ylabel("Отметка ЦМР, м")
    ax2.set_title("Поперечные сечения ЦМР (пунктир — z_bed)")
    ax2.grid(True, alpha=0.3)
    ax2.legend(fontsize=8, ncol=2)

    ax3 = fig.add_subplot(2, 2, 4)
    ax3.scatter(dem_min, z_bed, s=8, c=t_min, cmap="viridis")
    lim = [min(dem_min.min(), z_bed.min()), max(dem_min.max(), z_bed.max())]
    ax3.plot(lim, lim, "k--", lw=1, label="1:1")
    ax3.set_xlabel("мин. ЦМР по нормали, м")
    ax3.set_ylabel("z_bed (morph.csv), м")
    ax3.set_title("z_bed vs реальный минимум ЦМР")
    ax3.grid(True, alpha=0.3)
    ax3.legend()

    fig.tight_layout()
    fig.savefig(PNG, dpi=130)
    plt.close(fig)
    print("\nРисунок: %s" % PNG)


if __name__ == "__main__":
    main()
