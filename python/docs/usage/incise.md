# Врезание в ЦМР — `dyngul.incise`

Модуль переносит результат модели на реальную ЦМР (DEM): «врезает» овраг
в рельеф и строит поверхности.

## Основные функции

| Функция | Назначение |
|---------|-----------|
| `sample_line(line_xy, line_dist, xx)` | Проецирует расчётные абсциссы `xx` на реальную полилинию тальвега |
| `check_line(dem, coeffs, line_xy)` | Ориентирует линию от устья (низ) к вершине (верх) |
| `incise_gully(dem, line_xy, profile=None, ...)` | Врезает овраг (трапеции сечений) в ЦМР |
| `warp_dem_to_bed(dem, line_xy, bed, ...)` | Плавная посадка ЦМР на модельное дно |

## Рабочий порядок

1. **Ориентировать линию** (начало — у устья, ниже по рельефу):
   ```python
   line_xy = check_line(dem, coeffs, line_xy)
   ```
2. **Спроецировать узлы профиля** на реальную линию дна:
   ```python
   sample_xy = sample_line(line_xy, None, model.xx)
   ```
3. **Врезать** овраг. Высокоуровневый вызов — передать `profile` (DataFrame
   `get_final_profile()`); низкоуровневые массивы (`depths`, `bottom_widths`,
   `top_widths`, `bed`, `surface`) нужны только для переопределения отдельных
   величин:
   ```python
   new_dem, mask = incise_gully(
       dem, sample_xy, final_df,
       transform=coeffs, nodata=nodata, return_mask=True,
   )
   ```

## Посадка ЦМР на модельное дно

`warp_dem_to_bed` корректирует ЦМР так, чтобы ось совпала с модельным дном,
плавно затухая по радиусу от оси:

```python
warped = warp_dem_to_bed(dem, line_xy, bed, transform=coeffs, radius=100.0)
```

Готовый скрипт коррекции — `warp_dem.py` в корне (сохраняет `*_warped.tif`).

Детальные сигнатуры — в [Справочнике API](../api/reference.md).
