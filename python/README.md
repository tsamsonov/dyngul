# DYNGUL Python bindings

Python-интерфейс для модели овражной эрозии DYNGUL, реализованной на Rust.

> **Версия 2025** — реализует обновлённую модель (`DINGULx10.f90`),
> включающую исправления: единицы расхода, эмпирические формулы сечения,
> геометрию откосов, смену слоя породы, схему эрозии, методы скорости.

> **Документация.** Полное руководство и справочник API — в
> [`docs/`](docs/) (MkDocs Material). Сборка: установите `pip install -e ".[docs]"`,
> затем из каталога `python/` запустите `mkdocs serve` (или `mkdocs build`).

## Сборка

1. Убедитесь, что установлен Rust и Python ≥3.8.
2. Установите maturin:
   ```bash
   pip install maturin
   ```
3. Соберите расширение:
   ```bash
   cd python
   maturin develop --release
   ```

> **macOS / Xcode 27.** В `python/build.rs` автоматически добавляются
> `-Wl,-undefined,dynamic_lookup` и `-Wl,-bind_at_load`. Второй флаг обходит
> баг линковщика `ld-27106`, из-за которого dyld отказывался загружать
> расширение с ошибкой `mis-aligned LINKEDIT string pool`.
> Благодаря этому также работает обычный `cargo build --workspace`.

## Входные данные

Проект описывается конфигурационным файлом `dyngul.toml` и таблицами CSV
(`morph.csv`, `discharges.csv`). Подробное описание формата — в
[`docs/data_format.md`](docs/data_format.md).

## Использование

```python
from dyngul import DyngulModel, overview
from dyngul.io import load_project

project = load_project("data/dyngul.toml")
model = DyngulModel.from_project(project)
model.run(project["discharges"])
overview(model)
```

Готовый пример полного цикла — `test.py` в корне репозитория (модель →
врезание в ЦМР → визуализация → `results_years.csv`, `profile.png`,
`incision.png`, `gully_3d.html`).

Полное руководство и справочник всех функций — в [`docs/`](docs/).
