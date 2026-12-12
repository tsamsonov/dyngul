"""Врезание оврага в ЦМР по результатам моделирования DYNGUL.

Каждое поперечное сечение оврага — трапеция, перпендикулярная линии дна
(тальвегу):

* дно — плоское, шириной ``bottom_widths`` на отметке ``z_bed = z_dem - depth``;
* бровки — на отметке исходной ЦМР, на расстоянии ``top_widths / 2`` от оси;
* между ними — прямолинейный откос (сопряжение с ЦМР на бровке).

Сечения интерполируются вдоль изогнутой линии дна: линия плотно
передискретизируется, для каждого пикселя ищется ближайшая точка оси,
считается знаковое поперечное смещение и по нему — высота трапеции.
Готовая поверхность вреза «внедряется» в исходную ЦМР (берётся минимум,
т.е. рельеф только понижается).

Пример
------
>>> import rasterio
>>> from dyngul.incise import incise_gully
>>> with rasterio.open("dem.tif") as src:
...     new = incise_gully(src, line_xy, profile_df)
...     profile = src.profile
...     profile.update(dtype="float32")
...     with rasterio.open("dem_incised.tif", "w", **profile) as dst:
...         dst.write(new.astype("float32"), 1)
"""

from __future__ import annotations

import numpy as np


def _affine_coeffs(transform):
    """Коэффициенты аффинного преобразования (a, b, c, d, e, f)."""
    if transform is None:
        raise ValueError("transform обязателен, если dem передан массивом")
    if all(hasattr(transform, k) for k in "abcdef"):
        return (float(transform.a), float(transform.b), float(transform.c),
                float(transform.d), float(transform.e), float(transform.f))
    a, b, c, d, e, f = transform
    return float(a), float(b), float(c), float(d), float(e), float(f)


def _world_to_frac(coeffs, x, y):
    """Мировые координаты -> дробные индексы пикселей (центры = целые)."""
    a, b, c, d, e, f = coeffs
    det = a * e - b * d
    xc = np.asarray(x) - c
    yf = np.asarray(y) - f
    col = (e * xc - b * yf) / det - 0.5
    row = (-d * xc + a * yf) / det - 0.5
    return col, row


def _sample_bilinear(arr, coeffs, x, y):
    """Билинейная выборка высот ЦМР в мировых точках (x, y)."""
    ny, nx = arr.shape
    col, row = _world_to_frac(coeffs, x, y)
    j0 = np.floor(col).astype(int)
    i0 = np.floor(row).astype(int)
    tx = col - j0
    ty = row - i0
    j0 = np.clip(j0, 0, nx - 2)
    i0 = np.clip(i0, 0, ny - 2)
    z00 = arr[i0, j0]
    z01 = arr[i0, j0 + 1]
    z10 = arr[i0 + 1, j0]
    z11 = arr[i0 + 1, j0 + 1]
    return (z00 * (1 - tx) * (1 - ty) + z01 * tx * (1 - ty)
            + z10 * (1 - tx) * ty + z11 * tx * ty)


def sample_line(line_xy, line_dist, xx):
    """Положение точек профиля ``xx`` на реальной линии дна (тальвеге).

    Профиль модели задан вдоль прямой с абсциссами ``xx``; линия дна — это
    изогнутая полилиния ``line_xy`` с накопленным вдоль неё расстоянием
    ``line_dist``. Функция линейно растягивает ``xx`` на всю длину линии
    (по доле длины ``0..1``) и интерполирует координаты линии в этих
    положениях.

    Параметры
    ----------
    line_xy : (N, 2) array
        Координаты точек линии дна в порядке профиля (X, Y).
    line_dist : (N,) array или None
        Накопленное расстояние вдоль линии, м (``line_dist[0] == 0``).
        Если None — вычисляется из ``line_xy``.
    xx : (M,) array
        Абсциссы точек расчётного профиля, м.

    Возвращает
    ----------
    sample_xy : (M, 2) ndarray
        Координаты точек профиля на реальной линии дна (столбцы X и Y).
    """
    line_xy = np.asarray(line_xy, dtype=np.float64)
    xx = np.asarray(xx, dtype=np.float64)
    if line_dist is None:
        line_dist = np.concatenate(
            [[0.0], np.cumsum(np.hypot(np.diff(line_xy[:, 0]),
                                       np.diff(line_xy[:, 1])))])
    else:
        line_dist = np.asarray(line_dist, dtype=np.float64)
    L = float(line_dist[-1])
    s = (xx - xx[0]) / (xx[-1] - xx[0]) * L
    Xc = np.interp(s, line_dist, line_xy[:, 0])
    Yc = np.interp(s, line_dist, line_xy[:, 1])
    return np.column_stack([Xc, Yc])


def check_line(dem, coeffs, line_xy):
    """Проверяет/ориентирует линию дна: начало должно быть у устья (ниже).

    Сравнивает отметку ЦМР в первом и последнем узлах линии. Если линия
    задана «сверху вниз» (первый узел выше последнего), она разворачивается
    так, чтобы начало оказалось ниже по рельефу (в устье).

    Параметры
    ----------
    dem : ndarray
        2D-массив высот ЦМР.
    coeffs : 6-последовательность
        Коэффициенты аффинного преобразования ``(a, b, c, d, e, f)``.
    line_xy : (N, 2) array
        Координаты точек линии дна (X, Y) в произвольном порядке.

    Возвращает
    ----------
    line_xy : (N, 2) array
        Линия, ориентированная от устья (низ) к вершине (верх). Если
        ориентация уже правильная, возвращается исходный массив (без копии).
    """
    line_xy = np.asarray(line_xy, dtype=np.float64)
    z_a = _sample_bilinear(dem, coeffs, line_xy[0, 0], line_xy[0, 1])
    z_b = _sample_bilinear(dem, coeffs, line_xy[-1, 0], line_xy[-1, 1])
    if z_a <= z_b:
        return line_xy
    return line_xy[::-1]


def incise_gully(
    dem,
    line_xy,
    profile=None,
    depths=None,
    bottom_widths=None,
    top_widths=None,
    transform=None,
    *,
    bed=None,
    surface=None,
    nodata=None,
    max_step=None,
    return_mask=False,
):
    """Врезает овраг в ЦМР по результатам моделирования.

    Параметры
    ---------
    dem : rasterio.DatasetReader | ndarray
        ЦМР. Если передан открытый растр (rasterio), читается 1-й канал и
        берутся ``transform``/``nodata``; иначе — 2D-массив (тогда нужен
        ``transform``).
    line_xy : (N, 2) array | (x_array, y_array)
        Координаты точек оси (тальвега) в СК растра, в порядке профиля.
    profile : pandas.DataFrame, optional
        Профиль модели (например, ``model.get_final_profile()``). Из него
        берутся отметки дна после вреза и ширины:
        ``z_bed_w`` → ``bed``, ``bbm`` → ``bottom_widths``,
        ``bvv`` → ``top_widths``. Если задан, нижеперечисленные
        массивы можно опустить.
    depths : (N,) array, optional
        Глубина вреза в каждой точке оси, м (например, ``zz``/``zz_w``).
    bottom_widths : (N,) array, optional
        Ширина дна в каждой точке, м (например, ``bbm``).
    top_widths : (N,) array, optional
        Ширина по бровкам, м (например, ``bvv``). Если не задана — сечение
        прямоугольное (``top = bottom``).
    transform : affine.Affine | 6-последовательность, optional
        Аффинное преобразование пиксель→мир; нужно, только если ``dem`` —
        массив (для растра берётся из него).
    bed : (N,) array, optional
        Отметка дна после вреза (например, ``z_bed_w``); альтернатива
        ``depths``.
    surface : (N,) array, optional
        Отметка исходной поверхности (``z_init``); нужна только при передаче
        ``depths`` (врез считается как ``surface - depths``).
    nodata : float, optional
        Значение no-data исходной ЦМР (такие пиксели не трогаются).
    max_step : float, optional
        Шаг передискретизации оси, м. По умолчанию ~полпикселя (0.25…1 м).
    return_mask : bool, default False
        Если True — вернуть ещё булев массив изменённых пикселей.

    Возвращает
    ----------
    ndarray (и, при ``return_mask``, булев массив)
        Новая ЦМР с врезанным оврагом (float64); исходный массив не меняется.
    """
    if profile is not None:
        if bottom_widths is None:
            bottom_widths = profile["bbm"]
        if top_widths is None:
            top_widths = profile.get("bvv", bottom_widths)
        if bed is None and depths is None:
            bed = profile["z_bed_w"]

    if hasattr(dem, "read") and hasattr(dem, "transform"):
        arr = np.asarray(dem.read(1), dtype=np.float64)
        if transform is None:
            transform = dem.transform
        if nodata is None:
            nodata = getattr(dem, "nodata", None)
    else:
        arr = np.array(dem, dtype=np.float64, copy=True)

    coeffs = _affine_coeffs(transform)
    a, b, c, d, e, f = coeffs

    if isinstance(line_xy, (tuple, list)) and len(line_xy) == 2:
        lx = np.asarray(line_xy[0], dtype=np.float64)
        ly = np.asarray(line_xy[1], dtype=np.float64)
    else:
        lxy = np.asarray(line_xy, dtype=np.float64)
        if lxy.ndim != 2 or lxy.shape[1] != 2:
            lxy = lxy.T
        lx, ly = lxy[:, 0], lxy[:, 1]

    depths = None if depths is None else np.asarray(depths, dtype=np.float64)
    bed = None if bed is None else np.asarray(bed, dtype=np.float64)
    surface = None if surface is None else np.asarray(surface, dtype=np.float64)
    bw = np.asarray(bottom_widths, dtype=np.float64)
    tw = bw if top_widths is None else np.asarray(top_widths, dtype=np.float64)
    n = lx.size
    if depths is None and bed is None:
        raise ValueError("нужно задать depths или bed")
    for _arr in (depths, bed, surface, bw, tw):
        if _arr is not None and _arr.size != n:
            raise ValueError("длины массивов должны совпадать с числом точек линии")

    s_pt = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(lx), np.diff(ly)))])
    L = float(s_pt[-1])
    if L <= 0:
        raise ValueError("длина линии нулевая")

    px_size = 0.5 * (np.hypot(a, d) + np.hypot(b, e))
    if max_step is None:
        max_step = max(0.25, min(1.0, 0.5 * px_size))
    s_d = np.arange(0.0, L, max_step)
    if s_d[-1] < L:
        s_d = np.append(s_d, L)
    px = np.interp(s_d, s_pt, lx)
    py = np.interp(s_d, s_pt, ly)
    depth_d = np.interp(s_d, s_pt, depths) if depths is not None else None
    bed_d = np.interp(s_d, s_pt, bed) if bed is not None else None
    surf_d = np.interp(s_d, s_pt, surface) if surface is not None else None
    bwd = np.interp(s_d, s_pt, bw)
    twd = np.maximum(np.interp(s_d, s_pt, tw), bwd)

    tx = np.gradient(px)
    ty = np.gradient(py)
    tn = np.hypot(tx, ty)
    tn[tn == 0] = 1.0
    tx /= tn
    ty /= tn

    zdem_c = _sample_bilinear(arr, coeffs, px, py)
    if bed_d is not None:
        zbed_d = bed_d
    elif surf_d is not None:
        zbed_d = surf_d - depth_d
    else:
        zbed_d = zdem_c - depth_d

    hmax = 0.5 * float(np.nanmax(twd))
    col_l, row_l = _world_to_frac(coeffs, px, py)
    pad = int(np.ceil(hmax / px_size)) + 2
    j0 = max(0, int(np.floor(np.nanmin(col_l))) - pad)
    j1 = min(arr.shape[1] - 1, int(np.ceil(np.nanmax(col_l))) + pad)
    i0 = max(0, int(np.floor(np.nanmin(row_l))) - pad)
    i1 = min(arr.shape[0] - 1, int(np.ceil(np.nanmax(row_l))) + pad)

    if j1 <= j0 or i1 <= i0:
        out = arr.copy()
        return (out, np.zeros_like(arr, dtype=bool)) if return_mask else out

    ii, jj = np.mgrid[i0:i1 + 1, j0:j1 + 1]
    X = (a * (jj + 0.5) + b * (ii + 0.5) + c).ravel()
    Y = (d * (jj + 0.5) + e * (ii + 0.5) + f).ravel()
    dem_px = arr[i0:i1 + 1, j0:j1 + 1].ravel()

    out_px = dem_px.copy()
    changed = np.zeros(X.size, dtype=bool)

    K = px.size
    step = max_step
    chunk = max(256, int(4_000_000 / max(K, 1)))
    for c0 in range(0, X.size, chunk):
        c1 = min(X.size, c0 + chunk)
        cx = X[c0:c1]
        cy = Y[c0:c1]
        dd = (cx[:, None] - px[None, :]) ** 2 + (cy[:, None] - py[None, :]) ** 2
        k = np.argmin(dd, axis=1)
        ddx = cx - px[k]
        ddy = cy - py[k]
        along = tx[k] * ddx + ty[k] * ddy
        dperp = tx[k] * ddy - ty[k] * ddx
        ad = np.abs(dperp)
        beyond = ((k == 0) & (along < -0.5 * step)) | ((k == K - 1) & (along > 0.5 * step))

        hb = np.maximum(0.5 * bwd[k], 0.8 * px_size)   # дно не уже ~1.6 пикселя
        ht = np.maximum(0.5 * twd[k], hb)
        zb = zbed_d[k]
        dem_c = dem_px[c0:c1]

        frac = np.clip((ad - hb) / np.maximum(ht - hb, 1e-9), 0.0, 1.0)
        ztrap = zb + frac * (dem_c - zb)
        ztrap = np.where(ad <= hb, zb, ztrap)

        valid = (ad <= ht) & (ht > 0) & (~beyond) & np.isfinite(ztrap)
        if nodata is not None:
            valid &= dem_c != nodata
        carve = valid & (ztrap < dem_c)
        out_px[c0:c1][carve] = ztrap[carve]
        changed[c0:c1] = carve

    out = arr.copy()
    out[i0:i1 + 1, j0:j1 + 1] = out_px.reshape(ii.shape)
    if return_mask:
        mask = np.zeros(arr.shape, dtype=bool)
        mask[i0:i1 + 1, j0:j1 + 1] = changed.reshape(ii.shape)
        return out, mask
    return out


def warp_dem_to_bed(
    dem,
    line_xy,
    bed,
    transform=None,
    *,
    radius=100.0,
    nodata=None,
    max_step=1.0,
    return_delta=False,
):
    """«Подтягивает» ЦМР к заданным отметкам дна вдоль линии (тальвега).

    Поправка ``bed - dem`` фиксируется в точках оси и равна нулю на
    расстоянии ``radius`` от линии; между ними она находится как решение
    уравнения Лапласа (гармоническое поле):

    * на самой линии высота ЦМР становится равной ``bed``;
    * на расстоянии ``radius`` и дальше ЦМР не меняется;
    * между ними поле гладкое, без «вееров» (в отличие от чисто радиального
      веса, который давал полосы перпендикулярно линии).

    Параметры
    ---------
    dem : rasterio.DatasetReader | ndarray
        ЦМР (как в :func:`incise_gully`).
    line_xy : (N, 2) array
        Координаты точек оси (тальвега) в СК растра, в порядке профиля.
    bed : (N,) array
        Требуемые отметки дна (например, ``z_init`` — дно до вреза) в точках
        линии, м.
    radius : float
        Радиус затухания поправки, м (по умолчанию 100).
    nodata : float, optional
        Значение nodata; такие пиксели не меняются.

    Возвращает
    ----------
    ndarray
        Новая ЦМР (копия). Если ``return_delta=True`` — кортеж
        ``(new_dem, delta, weight)``, где ``delta`` — добавленная поправка,
        ``weight`` — вес (1 на линии, 0 за радиусом).
    """
    if hasattr(dem, "read"):
        if nodata is None:
            nodata = dem.nodata
        if transform is None:
            transform = dem.transform
        arr = dem.read(1).astype(np.float64)
    else:
        arr = np.asarray(dem, dtype=np.float64)
    coeffs = _affine_coeffs(transform)
    a, b, c, d, e, f = coeffs

    line_xy = np.asarray(line_xy, dtype=np.float64)
    if line_xy.ndim != 2 or line_xy.shape[1] != 2:
        raise ValueError("line_xy должен быть массивом (N, 2)")
    bed = np.asarray(bed, dtype=np.float64).ravel()
    if bed.size != line_xy.shape[0]:
        raise ValueError("длина bed должна совпадать с числом точек линии")

    lx = line_xy[:, 0]
    ly = line_xy[:, 1]
    s_pt = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(lx), np.diff(ly)))])
    L = float(s_pt[-1])
    if L <= 0:
        raise ValueError("длина линии нулевая")

    # плотная передискретизация оси
    s_d = np.arange(0.0, L, max_step)
    if s_d[-1] < L:
        s_d = np.append(s_d, L)
    px = np.interp(s_d, s_pt, lx)
    py = np.interp(s_d, s_pt, ly)
    bed_d = np.interp(s_d, s_pt, bed)

    # поправка вдоль оси: bed - dem
    zdem_axis = _sample_bilinear(arr, coeffs, px, py)
    delta_axis = bed_d - zdem_axis

    # область: габарит линии, расширенный на radius
    px_size = 0.5 * (np.hypot(a, d) + np.hypot(b, e))
    col_l, row_l = _world_to_frac(coeffs, px, py)
    pad = int(np.ceil(radius / px_size)) + 2
    j0 = max(0, int(np.floor(np.nanmin(col_l))) - pad)
    j1 = min(arr.shape[1] - 1, int(np.ceil(np.nanmax(col_l))) + pad)
    i0 = max(0, int(np.floor(np.nanmin(row_l))) - pad)
    i1 = min(arr.shape[0] - 1, int(np.ceil(np.nanmax(row_l))) + pad)

    out = arr.copy()
    delta = np.zeros_like(arr)
    weight = np.zeros_like(arr)
    if j1 <= j0 or i1 <= i0:
        if return_delta:
            return out, delta, weight
        return out

    ii, jj = np.mgrid[i0:i1 + 1, j0:j1 + 1]
    X = (a * (jj + 0.5) + b * (ii + 0.5) + c).ravel()
    Y = (d * (jj + 0.5) + e * (ii + 0.5) + f).ravel()
    dem_px = arr[i0:i1 + 1, j0:j1 + 1].ravel()

    # ---- расстояние до оси и поправка вдоль неё (по сегментам) ----
    P0x = px[:-1]
    P0y = py[:-1]
    Sx = px[1:] - P0x
    Sy = py[1:] - P0y
    L2 = Sx * Sx + Sy * Sy
    L2[L2 == 0] = 1e-12
    Slen = np.sqrt(L2)
    s0 = s_d[:-1]
    nseg = P0x.size

    dist_all = np.full(X.size, 10.0 * radius)
    delta_near = np.zeros(X.size)
    chunk = max(256, int(2_000_000 / max(nseg, 1)))
    for c0 in range(0, X.size, chunk):
        c1 = min(X.size, c0 + chunk)
        cx = X[c0:c1, None]
        cy = Y[c0:c1, None]
        dx = cx - P0x[None, :]
        dy = cy - P0y[None, :]
        t = (dx * Sx[None, :] + dy * Sy[None, :]) / L2[None, :]
        np.clip(t, 0.0, 1.0, out=t)
        pdx = dx - t * Sx[None, :]
        pdy = dy - t * Sy[None, :]
        d2 = pdx * pdx + pdy * pdy
        amin = np.argmin(d2, axis=1)
        rows = np.arange(cx.shape[0])
        dist_all[c0:c1] = np.sqrt(d2[rows, amin])
        s_at = s0[amin] + t[rows, amin] * Slen[amin]
        delta_near[c0:c1] = np.interp(s_at, s_d, delta_axis)

    shp = ii.shape
    dist_g = dist_all.reshape(shp)
    delta_near_g = delta_near.reshape(shp)
    dem_g = dem_px.reshape(shp)

    # допустимые пиксели (внутри радиуса, не nodata)
    region = (dist_g <= radius) & np.isfinite(dem_g)
    if nodata is not None:
        region &= dem_g != nodata
    axis = region & (dist_g <= 0.75 * px_size)
    unknown = region & ~axis

    def _nb(u):
        """Сумма 4 соседей (вне сетки считается 0)."""
        s = np.zeros_like(u)
        s[1:-1, 1:-1] = (u[:-2, 1:-1] + u[2:, 1:-1]
                         + u[1:-1, :-2] + u[1:-1, 2:])
        return s

    def _apply(v):
        """Оператор Лапласа для неизвестных ячеек (в v фиксированные = 0)."""
        return np.where(unknown, 4.0 * v - _nb(v), 0.0)

    # Дирихле: на оси — поправка, вне области — 0
    fixed_val = np.zeros(shp)
    fixed_val[axis] = delta_near_g[axis]

    delta_g = np.zeros(shp)
    if unknown.any():
        b = np.where(unknown, _nb(fixed_val), 0.0)
        x = np.zeros(shp)
        r = b - _apply(x)
        z = np.where(unknown, r / 4.0, 0.0)
        p = z.copy()
        rz = float((r[unknown] * z[unknown]).sum())
        ref = float((b[unknown] ** 2).sum()) or 1.0
        nit = max(50, 4 * int(shp[0] + shp[1]))
        for _ in range(nit):
            Ap = _apply(p)
            denom = float((p[unknown] * Ap[unknown]).sum())
            if denom == 0.0 or rz == 0.0:
                break
            alpha = rz / denom
            x += alpha * p
            r -= alpha * Ap
            if float((r[unknown] ** 2).sum()) < 1e-10 * ref:
                break
            z = np.where(unknown, r / 4.0, 0.0)
            rz_new = float((r[unknown] * z[unknown]).sum())
            p = z + (rz_new / rz) * p
            rz = rz_new
        delta_g[unknown] = x[unknown]
    delta_g[axis] = delta_near_g[axis]

    out_g = dem_g.copy()
    out_g[region] = dem_g[region] + delta_g[region]

    weight_g = np.where(region, np.clip(1.0 - dist_g / radius, 0.0, 1.0), 0.0)
    weight_g[axis] = 1.0

    out[i0:i1 + 1, j0:j1 + 1] = out_g.reshape(shp)
    delta[i0:i1 + 1, j0:j1 + 1] = np.where(region, delta_g, 0.0).reshape(shp)
    weight[i0:i1 + 1, j0:j1 + 1] = weight_g.reshape(shp)
    if return_delta:
        return out, delta, weight
    return out

