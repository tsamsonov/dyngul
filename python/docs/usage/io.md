# Ввод/вывод и миграция — `dyngul.io`

## Новый формат (TOML + CSV)

| Функция | Назначение |
|---------|-----------|
| `load_project(config_path)` | Читает весь проект → `dict` |
| `read_config_toml(path)` | Конфиг `dyngul.toml` |
| `read_morph_csv(path, indices, z_bottom)` | Продольный профиль (`morph.csv`) |
| `read_discharges_csv(path)` | Ряд расходов (`discharges.csv`) |
| `read_line_csv(path)` | Линия тальвега |
| `read_gpkg_line(path, layer)` | Линия из GeoPackage |

Запись:

| Функция | Назначение |
|---------|-----------|
| `write_project(project, out_dir)` | Пишет весь проект (config + csv) |
| `write_config_toml(project, path)` | Конфиг |
| `write_morph_csv(project, path)` | Морфология |
| `write_discharges_csv(project, path)` | Расходы с привязкой дат |

## Миграция старых форматов

```python
from dyngul.io import v2_to_project, write_project

project = v2_to_project("data/legacy/v2")
write_project(project, "data")   # dyngul.toml, morph.csv, discharges.csv
```

| Функция | Назначение |
|---------|-----------|
| `v1_to_project(v1_dir)` | Legacy-формат v1 → новый проект |
| `v2_to_project(v2_dir)` | Legacy-формат v2 → новый проект |

## Устаревшие функции (legacy, `DeprecationWarning`)

| Функция | Формат |
|---------|--------|
| `read_param` / `read_ln0_new` / `read_discharges_new` | v2 |
| `read_ln0` / `read_param2` / `read_discharges` | v1 |

Детальные сигнатуры — в [Справочнике API](../api/reference.md).
