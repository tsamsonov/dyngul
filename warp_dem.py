"""Коррекция ЦМР под линию тока (тальвег) оврага.

Вдоль линии тальвега высоты ЦМР приводятся к отметкам дна до вреза
(``z_init``). Поправка затухает до нуля на радиусе ``RADIUS`` м (решается
уравнение Лапласа); за пределами радиуса ЦМР не меняется.

``z_init`` берётся напрямую из конфигурации (``morph.csv``), поэтому скрипт
независим от расчёта модели. Результат сохраняется рядом с исходной ЦМР под
именем с суффиксом ``_warped``; исходный файл не изменяется.

Коррекция ЦМР — опциональный шаг «на усмотрение исследователя»; в модель
она не встроена.

Запуск::

    PYTHONPATH=python .venv/bin/python warp_dem.py [config.toml]
"""

import os
import sys

import numpy as np
import rasterio

from dyngul.incise import _sample_bilinear, check_line, sample_line, warp_dem_to_bed
from dyngul.io import load_project

# Параметры корректировки.
RADIUS = 100.0          # радиус затухания поправки, м
CONFIG = "data/dyngul.toml"

config = sys.argv[1] if len(sys.argv) > 1 else CONFIG
config = os.path.abspath(config)

project = load_project(config)
xx = np.asarray(project["xx"], dtype=float)
z_init = np.asarray(project["zo_init"], dtype=float)
line_xy = np.asarray(project["line_xy"], dtype=float)
dem_path = project["dem_path"]
if not dem_path:
    raise SystemExit("В TOML-конфиге не задан [files].dem")

with rasterio.open(dem_path) as src:
    dem = src.read(1).astype(np.float64)
    transform = src.transform
    nodata = src.nodata
    profile = src.profile.copy()

coeffs = (transform.a, transform.b, transform.c,
          transform.d, transform.e, transform.f)

# ориентируем линию от устья вверх (низ -> верх по DEM)
line_xy = check_line(dem, coeffs, line_xy)

sample_xy = sample_line(line_xy, None, xx)

new_dem, delta, weight = warp_dem_to_bed(
    dem, sample_xy, z_init, transform=coeffs, radius=RADIUS,
    nodata=nodata, return_delta=True,
)

# контроль: высота новой ЦМР на оси должна равняться z_init
new_axis = _sample_bilinear(new_dem, coeffs, sample_xy[:, 0], sample_xy[:, 1])
err = np.abs(new_axis - z_init)
print("Радиус затухания: %.0f м" % RADIUS)
print("Изменено пикселей: %d из %d" % (int((weight > 0).sum()), dem.size))
print("Поправка: min=%.2f max=%.2f м" % (delta.min(), delta.max()))
print("Ошибка на оси: max=%.3f м, mean=%.3f м" % (err.max(), err.mean()))

# сохраняем под именем с суффиксом _warped, исходную ЦМР не трогаем
root, ext = os.path.splitext(dem_path)
out_path = root + "_warped" + ext
profile.update(dtype="float32", nodata=nodata, compress="deflate")
with rasterio.open(out_path, "w", **profile) as dst:
    dst.write(new_dem.astype("float32"), 1)
print("Скорректированная ЦМР: %s" % out_path)
