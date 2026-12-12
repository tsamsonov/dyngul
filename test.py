"""
Тестовый запуск модели DYNGUL на данных из `data/dyngul.toml`.
Предполагается, что библиотека dyngul уже установлена (maturin develop).
"""

import sys

sys.path.insert(0, '/Volumes/Cloud/GitHub/dyngul/python')

import numpy as np
import rasterio

from dyngul import DyngulModel, overview
from dyngul.incise import check_line, incise_gully, sample_line
from dyngul.io import load_project
from dyngul.plot import map_incision, map_incision_3d, plot_profiles

# Путь к проекту в новом формате (TOML + CSV)
CONFIG_PATH = "data/dyngul.toml"

# Имена выходных файлов
CSV_PATH = "results_years.csv"
PROFILE_PNG = "profile.png"
INCISION_PNG = "incision.png"
GULLY_HTML = "gully_3d.html"

# Чтение данных
print("Чтение данных...")
print(f"  → конфигурация: {CONFIG_PATH}")
project = load_project(CONFIG_PATH)
discharges = project["discharges"]
line_xy = project.get("line_xy")
dem_path = project.get("dem_path")

overview(project)

# Создание модели напрямую из конфигурации
model = DyngulModel.from_project(project)

# Запуск расчёта
print("Запуск модели...")
model.run(discharges)

overview(model)

# Вывод результато
final_df = model.get_final_profile()
print("\nФинальный профиль (первые 5 точек):")
print(final_df.head())

# Сохранение всех годовых срезов в CSV
all_years_df = model.get_results_as_dataframe()
all_years_df.to_csv(CSV_PATH, index=False)
print(f"Годовые результаты сохранены в {CSV_PATH}")

# Визуализация: отметки дна, глубина вреза и вид сверху (бровки)
plot_profiles(model, PROFILE_PNG)
print(f"График сохранён в {PROFILE_PNG}")

# Визуализация врезания в реальную ЦМР
with rasterio.open(dem_path) as src:
    dem_arr = src.read(1).astype(np.float64)
    transform = src.transform
    nodata = src.nodata

coeffs = (transform.a, transform.b, transform.c,
          transform.d, transform.e, transform.f)

# ориентируем линию так, чтобы начало было у устья (ниже по DEM)
line_xy = check_line(dem_arr, coeffs, line_xy)

sample_xy = sample_line(line_xy, None, model.xx)

# Врезаем только новую эрозию: от поверхности (z_init) до z_bed_w
new_dem, mask = incise_gully(
    dem_arr, sample_xy, final_df,
    transform=coeffs, nodata=nodata, return_mask=True,
)
print("Врезано пикселей (новая эрозия): %d из %d"
      % (int(mask.sum()), dem_arr.size))

map_incision(dem_arr, transform, new_dem, mask, sample_xy, final_df,
             INCISION_PNG)
print(f"Карта врезания сохранена в {INCISION_PNG}")

fig = map_incision_3d(dem_arr, transform, new_dem, mask, sample_xy, final_df)

fig.show()  # интерактивно (в браузере/Jupyter)
fig.write_html(GULLY_HTML)
print(f"Интерактивный 3D-график сохранён в {GULLY_HTML}")
