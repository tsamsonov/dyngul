# Визуализация — `dyngul.plot`

Модуль доступен по `from dyngul.plot import ...`. Импортируется отдельно,
чтобы `import dyngul` не тянул Matplotlib/Plotly/rasterio.

## Функции

| Функция | Назначение | Бэкенд |
|---------|-----------|--------|
| `plot_profiles(model, path=None)` | Продольные профили (дно, врез) + вид сверху | Matplotlib |
| `plot_incision_panels(df, path=None)` | 4 панели по **сечениям модели** (не реальному DEM) | Matplotlib |
| `gully_mesh(df, year=None)` | 3D-поверхность коридора по сечениям модели | Plotly |
| `map_incision(arr, transform, new_arr, mask, sample_xy, final_df, path=None)` | 4 панели **в реальных координатах** | Matplotlib |
| `map_incision_3d(arr, transform, new_arr, mask, sample_xy, final_df, path=None)` | 3D-поверхность результирующего DEM (врезанное — красным) | Plotly |

## Различие двух 3D-представлений

- `gully_mesh` / `plot_incision_panels` строят **модельную** поверхность по
  сечениям профиля (без реального DEM);
- `map_incision` / `map_incision_3d` работают с **реальным** DEM
  (массив + аффинное преобразование), результат `incise_gully`.

## Пример

```python
from dyngul.plot import map_incision, map_incision_3d

map_incision(dem_arr, transform, new_dem, mask, sample_xy, final_df, "incision.png")
fig = map_incision_3d(dem_arr, transform, new_dem, mask, sample_xy, final_df)
fig.write_html("gully_3d.html")
```

Значение `path` — путь сохранения PNG (для Matplotlib). Для Plotly фигуру
сохраняет вызывающий через `fig.write_html(...)` / `fig.write_image(...)`.

Детальные сигнатуры — в [Справочнике API](../api/reference.md).
