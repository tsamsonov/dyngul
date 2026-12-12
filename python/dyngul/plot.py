"""Визуализация результатов модели DYNGUL.

Функции здесь принимают либо саму модель (:class:`~dyngul.DyngulModel`),
либо уже посчитанные массивы (в т.ч. реальный DEM для врезания оврага).

Модуль импортируется отдельно от ядра: ``import dyngul`` НЕ тянет за собой
``matplotlib``/``plotly``/``rasterio``. Подключайте нужные функции явно::

    from dyngul.plot import plot_profiles, gully_mesh

или через пространство имён модуля::

    from dyngul import plot
    plot.plot_profiles(model)
"""

from __future__ import annotations

import numpy as np


def _surface_from_profile(df):
    """Строит 2D-поверхность «результирующей ЦМР» оврага по его сечениям.

    По X — расстояние вдоль профиля, по Y — поперечное расстояние. Для каждого
    узла сечение — трапеция: плоское дно ``bbm`` на отметке ``z_bed_w``, откосы
    до бровки ``±bvv/2`` на отметке ``z_init``; за бровкой — исходная
    поверхность ``z_init``.

    Возвращает ``(xx, yy, before, after, incised)``: исходную поверхность,
    поверхность после вреза и булеву маску снятого слоя.
    """
    df = df.sort_values("x")
    xx = df["x"].to_numpy(dtype=float)
    z_init = df["z_init"].to_numpy(dtype=float)
    z_bed = df["z_bed_w"].to_numpy(dtype=float)
    bbm = df["bbm"].to_numpy(dtype=float)
    bvv = df["bvv"].to_numpy(dtype=float)

    hb = 0.5 * bbm
    ht = 0.5 * bvv
    ymax = float(ht.max()) + 20.0          # +20 м исходной поверхности по бокам
    dy = 0.5
    yy = np.arange(-ymax, ymax + 1e-9, dy)

    ay = np.abs(yy)[None, :]
    frac = np.clip((ay - hb[:, None]) / np.maximum((ht - hb)[:, None], 1e-9), 0.0, 1.0)
    after = np.where(
        ay <= hb[:, None], z_bed[:, None],
        np.where(ay <= ht[:, None],
                 z_bed[:, None] + frac * (z_init[:, None] - z_bed[:, None]),
                 z_init[:, None]),
    )
    before = np.repeat(z_init[:, None], yy.size, axis=1)
    incised = (before - after) > 1e-6
    return xx, yy, before, after, incised


def plot_profiles(model, path=None):
    """Продольные профили (дно, врез) и вид сверху (бровки) по годам.

    3 панели по ``sharex``: отметка дна (исходное + по годам после эрозии),
    глубина вреза, бровки оврага (``±bvv/2`` от осевой линии).

    Параметры
    ----------
    model : DyngulModel
        Модель, для которой уже вызван ``model.run(...)``.
    path : str, optional
        Путь для сохранения PNG. Если None — фигура не сохраняется и не
        закрывается (удобно дорисовывать или показывать).

    Возвращает
    ----------
    fig, axes : matplotlib.figure.Figure, tuple[Axes, ...]
        Собранная фигура и три оси ``(ax_bed, ax_inc, ax_map)``.
    """
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter

    all_years_df = model.get_results_as_dataframe()

    fig, (ax_bed, ax_inc, ax_map) = plt.subplots(
        3,
        1,
        figsize=(10, 9),
        sharex=True,
        gridspec_kw={"height_ratios": [2, 1, 1.5]},
    )

    ax_bed.plot(model.xx, model.zo_init, "k--", linewidth=1.5, label="Исходное дно")

    years = sorted(all_years_df["year"].unique())
    show_years = sorted({years[0], years[len(years) // 2], years[-1]})
    cmap = plt.get_cmap("viridis")
    colors = cmap(np.linspace(0.15, 0.85, len(show_years)))

    for year, color in zip(show_years, colors):
        prof = all_years_df[all_years_df["year"] == year]
        ax_bed.plot(
            prof["x"],
            prof["z_bed_w"],
            color=color,
            label=f"Дно после эрозии, {year} г.",
        )
        ax_inc.plot(
            prof["x"],
            model.zo_init - prof["z_bed_w"],
            color=color,
            label=f"Врез, {year} г.",
        )
        # Вид сверху: бровки оврага на ±bvv/2 (bvv — ширина поверху),
        # Y=0 соответствует осевой линии.
        half = prof["bvv"] / 2.0
        ax_map.plot(
            prof["x"], -half, color=color, linewidth=1.3,
            label=f"Бровки, {year} г.",
        )
        ax_map.plot(prof["x"], half, color=color, linewidth=1.3)

    # Если эрозия не меняет профиль, финальное дно после вреза может
    # отличаться от последнего годового среза — покажем его пунктиром.
    if not np.allclose(model.zo, model.zo_w):
        final_year = years[-1]
        ax_bed.plot(
            model.xx,
            model.zo,
            color=colors[-1],
            linestyle=":",
            label=f"Дно после вреза, {final_year} г.",
        )
        ax_inc.plot(
            model.xx,
            model.zo_init - model.zo,
            color=colors[-1],
            linestyle=":",
            label=f"Врез после размыва, {final_year} г.",
        )

    # Осевая линия (Y = 0) на виде сверху
    ax_map.axhline(0.0, color="grey", linewidth=0.8, linestyle="--", alpha=0.7,
                   label="Осевая линия")

    ax_bed.set_ylabel("Отметка дна, м")
    ax_bed.set_title("Продольные профили и вид сверху")
    ax_bed.grid(True, alpha=0.3)
    ax_bed.legend()

    ax_inc.set_ylabel("Глубина вреза, м")
    ax_inc.invert_yaxis()
    ax_inc.grid(True, alpha=0.3)
    ax_inc.legend()

    ax_map.set_xlabel("Расстояние, м")
    ax_map.set_ylabel("Ширина от осевой, м")
    # Подписи по Y — положительные в обе стороны (расстояние от осевой линии)
    ax_map.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{abs(v):g}"))
    ax_map.grid(True, alpha=0.3)
    ax_map.legend()

    fig.tight_layout()
    if path is not None:
        fig.savefig(path, dpi=150)
        plt.close(fig)
    return fig, (ax_bed, ax_inc, ax_map)


def plot_incision_panels(df, path=None):
    """4 панели: ЦМР до/после вреза, снятый слой и поперечное сечение.

    Строится по ** сечениям модели** (не по реальному DEM). Для реального DEM
    используйте :func:`map_incision`.
    """
    import matplotlib.pyplot as plt

    xx, yy, before, after, _ = _surface_from_profile(df)
    ext = (xx[0], xx[-1], yy[0], yy[-1])
    vmin = float(min(before.min(), after.min()))
    vmax = float(before.max())

    fig, ax = plt.subplots(2, 2, figsize=(14, 9))
    ax[0, 0].imshow(before.T, origin="lower", extent=ext, aspect="auto",
                    cmap="gist_earth", vmin=vmin, vmax=vmax)
    ax[0, 0].set_title("ЦМР до вреза")
    ax[0, 1].imshow(after.T, origin="lower", extent=ext, aspect="auto",
                    cmap="gist_earth", vmin=vmin, vmax=vmax)
    ax[0, 1].set_title("ЦМР после вреза (результирующая)")

    diff = before - after
    im = ax[1, 0].imshow(diff.T, origin="lower", extent=ext, aspect="auto", cmap="magma", vmin=0)
    fig.colorbar(im, ax=ax[1, 0], label="глубина вреза, м")
    ax[1, 0].set_title("Снятый слой (ЦМР − врез)")

    k = int(np.argmax(diff.max(axis=1)))
    ax[1, 1].plot(yy, before[k], color="#8c564b", lw=1.6, label="ЦМР до")
    ax[1, 1].plot(yy, after[k], color="#1f77b4", lw=2.0, label="ЦМР после")
    ax[1, 1].set_title("Сечение x = %.0f м (глубина %.2f м)" % (xx[k], diff[k].max()))
    ax[1, 1].set_xlabel("поперечное расстояние, м")
    ax[1, 1].set_ylabel("Z, м")
    ax[1, 1].legend(fontsize=9)
    ax[1, 1].grid(alpha=0.3)

    for a in (ax[0, 0], ax[0, 1], ax[1, 0]):
        a.set_xlabel("расстояние, м")
    fig.suptitle("Врезание оврага в результирующую ЦМР (по сечениям модели)", fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    if path is not None:
        fig.savefig(path, dpi=150)
        plt.close(fig)
    return fig, ax


def gully_mesh(df, year=None):
    """3D-поверхность «результирующей ЦМР» оврага (по сечениям модели).

    Показывает всю поверхность коридора (включая исходную землю по бокам от
    бровок); врезанная часть окрашивается красным.

    Параметры
    ----------
    df : pandas.DataFrame
        Результат ``get_results_as_dataframe()`` (все годы).
    year : int или None
        Год для визуализации. Если None, используется последний год.

    Возвращает
    ----------
    fig : plotly.graph_objects.Figure
    """
    import matplotlib.pyplot as plt
    import plotly.graph_objects as go

    if year is not None:
        df_year = df[df['year'] == year].copy()
    else:
        df_year = df[df['year'] == df['year'].max()].copy()
    if df_year.empty:
        raise ValueError(f"Нет данных для года {year}")

    df_year = df_year.sort_values('x')

    x = df_year['x'].values
    z_bed = df_year['z_bed'].values
    bvv = df_year['bvv'].values
    z_init = df_year['z_init'].values

    n = len(x)
    _, yy, before, after, incised = _surface_from_profile(df_year)

    # surfacecolor: 0..1 — высота (рельеф), 2.0 — врезанная часть (красная)
    lo = float(np.nanmin(after))
    hi = float(np.nanmax(after))
    rng = hi - lo if hi > lo else 1.0
    sval = (after - lo) / rng
    sval = np.where(incised, 2.0, sval)
    cmap = plt.get_cmap("gist_earth")
    colorscale = []
    nt = 20
    for kk in range(nt):
        t = kk / (nt - 1)
        r, g, b = (int(255 * c) for c in cmap(0.12 + 0.8 * t)[:3])
        colorscale.append([0.5 * t, "rgb(%d,%d,%d)" % (r, g, b)])
    colorscale.append([0.5005, "rgb(255,0,0)"])
    colorscale.append([1.0, "rgb(210,0,0)"])

    fig = go.Figure()
    fig.add_trace(go.Surface(
        x=x, y=yy, z=after.T,
        surfacecolor=sval.T,
        cmin=0.0, cmax=2.0,
        colorscale=colorscale,
        showscale=False,
        name="Результирующая ЦМР",
        lighting=dict(ambient=0.55, diffuse=0.7, roughness=0.4),
    ))

    # Контур бровок и тальвега
    fig.add_trace(go.Scatter3d(
        x=x, y=np.zeros(n), z=z_bed,
        mode='lines', line=dict(color='blue', width=4),
        name='Тальвег'
    ))
    fig.add_trace(go.Scatter3d(
        x=x, y=-bvv/2, z=z_init,
        mode='lines', line=dict(color='grey', width=2, dash='dash'),
        name='Левая бровка'
    ))
    fig.add_trace(go.Scatter3d(
        x=x, y=bvv/2, z=z_init,
        mode='lines', line=dict(color='grey', width=2, dash='dash'),
        name='Правая бровка'
    ))

    fig.update_layout(
        title=f"Овраг, год {df_year['year'].iloc[0]}" if year is not None else "Овраг",
        scene=dict(
            xaxis_title='Расстояние (м)',
            yaxis_title='Поперечное расстояние (м)',
            zaxis_title='Высота (м)',
            aspectmode='data'
        ),
        height=700,
    )
    return fig


def _dem_extent(transform, nx, ny):
    a, _b, c, _d, e, f = (transform.a, transform.b, transform.c,
                          transform.d, transform.e, transform.f)
    x0, x1 = c, c + a * nx
    y0, y1 = f, f + e * ny
    return (min(x0, x1), max(x0, x1), min(y0, y1), max(y0, y1))


def map_incision(arr, transform, new_arr, mask, sample_xy, final_df,
                 path=None):
    """4 панели в реальных координатах: ЦМР до/после (врез красным), снятый
    слой и поперечное сечение."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize

    from dyngul.incise import _sample_bilinear

    Xc = sample_xy[:, 0]
    Yc = sample_xy[:, 1]

    ny, nx = arr.shape
    extent = _dem_extent(transform, nx, ny)
    fig, ax = plt.subplots(2, 2, figsize=(15, 10))

    ax[0, 0].imshow(arr, origin="upper", extent=extent, cmap="gist_earth")
    ax[0, 0].set_title("ЦМР до вреза")

    norm = Normalize(float(arr.min()), float(arr.max()))
    rgb = plt.get_cmap("gist_earth")(norm(new_arr))
    rgb[mask] = (1.0, 0.0, 0.0, 1.0)
    ax[0, 1].imshow(rgb, origin="upper", extent=extent)
    ax[0, 1].set_title("ЦМР после вреза (врезанное — красным)")

    rem = arr - new_arr
    im = ax[1, 0].imshow(rem, origin="upper", extent=extent, cmap="magma", vmin=0)
    fig.colorbar(im, ax=ax[1, 0], label="глубина вреза, м")
    ax[1, 0].set_title("Снятый слой (ЦМР − врез)")

    for a_ in (ax[0, 0], ax[0, 1], ax[1, 0]):
        a_.plot(Xc, Yc, "-", color="cyan", lw=0.9)
        a_.set_aspect("equal")
        a_.ticklabel_format(style="plain", useOffset=False)
        for lb in a_.get_xticklabels():
            lb.set_rotation(30)

    coeffs = (transform.a, transform.b, transform.c,
              transform.d, transform.e, transform.f)
    k = int(np.argmax(final_df.incision_w.values))
    tx, ty = np.gradient(Xc), np.gradient(Yc)
    tn = np.hypot(tx, ty)
    tn[tn == 0] = 1.0
    nxv, nyv = -ty / tn, tx / tn
    half = float(final_df.bvv.values[k]) / 2.0 + 20.0
    offs = np.linspace(-half, half, 241)
    zx = _sample_bilinear(arr, coeffs, Xc[k] + offs * nxv[k], Yc[k] + offs * nyv[k])
    zn = _sample_bilinear(new_arr, coeffs, Xc[k] + offs * nxv[k], Yc[k] + offs * nyv[k])
    ax[1, 1].plot(offs, zx, color="#8c564b", lw=1.4, label="ЦМР до")
    ax[1, 1].plot(offs, zn, color="#1f77b4", lw=1.8, label="ЦМР после")
    i0 = int(np.argmin(np.abs(offs)))
    h = float(zx[i0] - zn[i0])
    ax[1, 1].set_title("Сечение: h=%.2f м (до−после), bbm=%.2f, bvv=%.2f"
                       % (h, final_df.bbm.values[k], final_df.bvv.values[k]))
    ax[1, 1].set_xlabel("поперечное смещение, м")
    ax[1, 1].set_ylabel("Z, м")
    ax[1, 1].legend(fontsize=9)
    ax[1, 1].grid(alpha=0.3)

    fig.suptitle("Реальный DEM: врезание оврага по модели", fontsize=13)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    if path is not None:
        fig.savefig(path, dpi=150)
        plt.close(fig)
    return fig, ax


def map_incision_3d(arr, transform, new_arr, mask, sample_xy, final_df,
                    path=None):
    """3D-поверхность результирующего DEM (врезанная часть — красным).

    Возвращает ``plotly.graph_objects.Figure``.
    """
    import matplotlib.pyplot as plt
    import plotly.graph_objects as go
    from matplotlib.colors import hsv_to_rgb, rgb_to_hsv

    Xc = sample_xy[:, 0]
    Yc = sample_xy[:, 1]
    bed_z = final_df.z_bed_w.values

    a, b, c, d, e, f = (transform.a, transform.b, transform.c,
                        transform.d, transform.e, transform.f)
    ny, nx = new_arr.shape
    step = max(1, int(np.ceil(max(nx, ny) / 600)))
    ii = np.arange(0, ny, step)
    jj = np.arange(0, nx, step)
    X = c + a * (jj + 0.5)[None, :] + b * (ii + 0.5)[:, None]
    Y = f + d * (jj + 0.5)[None, :] + e * (ii + 0.5)[:, None]
    Z = new_arr[np.ix_(ii, jj)]
    M = mask[np.ix_(ii, jj)]

    Z_EXAG = 3.0  # вертикальное преувеличение (растягиваем Z при отрисовке)

    lo = float(np.nanmin(Z))
    hi = float(np.nanmax(Z))
    rng = hi - lo if hi > lo else 1.0
    sval = (Z - lo) / rng
    sval = np.where(M, 2.0, sval)

    # палитра gist_earth, чуть светлее и насыщеннее (умеренно)
    cmap = plt.get_cmap("gist_earth")
    colorscale = []
    nt = 20
    for kk in range(nt):
        t = kk / (nt - 1)
        h, s, v = rgb_to_hsv(cmap(0.12 + 0.8 * t)[:3])
        rgb = hsv_to_rgb((h, min(1.0, s * 1.35), min(1.0, v * 1.16 + 0.05)))
        r, g, bl = (int(255 * ch) for ch in rgb)
        colorscale.append([0.5 * t, "rgb(%d,%d,%d)" % (r, g, bl)])
    colorscale.append([0.5005, "rgb(255,0,0)"])
    colorscale.append([1.0, "rgb(210,0,0)"])

    # изолинии через 5 м по высоте (в отрисованных единицах Z×Z_EXAG)
    z0 = np.ceil(lo / 5.0) * 5.0
    contours_z = dict(
        show=True,
        start=float(z0 * Z_EXAG),
        end=float(hi * Z_EXAG),
        size=float(5.0 * Z_EXAG),
        color="rgba(35,35,35,0.9)",
        width=3,
        usecolormap=False,
    )

    fig = go.Figure()
    fig.add_trace(go.Surface(x=X, y=Y, z=Z * Z_EXAG, surfacecolor=sval, cmin=0.0,
                             cmax=2.0, colorscale=colorscale, showscale=False,
                             name="Результирующая ЦМР",
                             contours=dict(z=contours_z),
                             lighting=dict(ambient=0.55, diffuse=0.7, roughness=0.4)))

    # подписи высот вдоль изолиний (приподняты над поверхностью)
    try:
        lv = np.arange(z0, hi + 1e-9, 5.0)
        if lv.size:
            fT = plt.figure()
            axT = fT.add_subplot(111)
            CS = axT.contour(X, Y, Z, levels=lv)
            segs_per_level = getattr(CS, "allsegs", None)
            if segs_per_level is None:
                segs_per_level = [c.get_segments() for c in CS.collections]
            plt.close(fT)
            LZ_LIFT = 6.0   # подъём подписей над поверхностью (ед. отрисовки)
            lx, ly, lz, lt = [], [], [], []
            for li, segs in enumerate(segs_per_level):
                arrs = [np.asarray(sg) for sg in segs if len(sg) >= 2]
                if not arrs:
                    continue
                main = max(arrs, key=len)
                if len(main) < 5:
                    continue
                for fr in (0.3, 0.7):
                    p = main[int(fr * (len(main) - 1))]
                    lx.append(float(p[0]))
                    ly.append(float(p[1]))
                    lz.append(float(lv[li] * Z_EXAG) + LZ_LIFT)
                    lt.append("%.0f" % lv[li])
            if lx:
                fig.add_trace(go.Scatter3d(
                    x=lx, y=ly, z=lz, mode="text", text=lt,
                    textposition="middle center",
                    textfont=dict(size=11, color="black"),
                    showlegend=False, hoverinfo="skip",
                ))
    except Exception as exc:
        print("Не удалось подписать изолинии: %s" % exc)

    zc = np.asarray(bed_z, dtype=float)
    fig.add_trace(go.Scatter3d(x=Xc, y=Yc, z=zc * Z_EXAG, mode="lines",
                               line=dict(color="blue", width=4), name="Тальвег дна"))

    # Подписи оси Z — в реальных метрах (несмотря на растяжение ×3)
    zt = np.linspace(lo, hi, 6)
    fig.update_layout(
        title="Результирующая ЦМР (врезанная часть — красным)",
        scene=dict(
            xaxis_title="X, м", yaxis_title="Y, м",
            zaxis=dict(title="Z, м",
                       tickvals=list(zt * Z_EXAG),
                       ticktext=["%.1f" % v for v in zt]),
            aspectmode="data",
        ),
        height=760,
    )
    return fig
