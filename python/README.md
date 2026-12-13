# DYNGUL Python bindings

Python-интерфейс для модели овражной эрозии DYNGUL, реализованной на Rust.

> **Версия 2025** — реализует обновлённую модель (`DINGULx10.f90`),
> включающую исправления: единицы расхода, эмпирические формулы сечения,
> геометрию откосов, смену слоя породы, схему эрозии, методы скорости.

> **Документация.** Полное руководство и справочник API — в
> [`docs/`](docs/) (MkDocs Material). Сборка: установите `pip install -e ".[docs]"`,
> затем из каталога `python/` запустите `mkdocs serve` (или `mkdocs build`).

## Установка

Готовые колёса публикуются на PyPI для CPython 3.8–3.12:

| Платформа | Колесо |
| --- | --- |
| Linux x86_64 / aarch64 | `manylinux_2_17` |
| macOS Intel и Apple Silicon | `universal2` |
| Windows x64 | `win_amd64` |

```bash
pip install dyngul
```

Там, где готового колеса нет (например, musllinux/Alpine), pip соберёт пакет
из sdist — для этого понадобится Rust (`rustup`).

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

## Тесты

Дымовой тест собранного пакета (тот же, что запускает CI после сборки колёс):

```bash
python tests/smoke.py    # из каталога python/
pytest tests/smoke.py    # то же через pytest
```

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

## Релиз

Сборку колёс и публикацию выполняет workflow
[`.github/workflows/wheels.yml`](../.github/workflows/wheels.yml). Он собирает
колёса для Linux (x86_64, aarch64), macOS (universal2) и Windows (x64) на
CPython 3.8–3.12, а также sdist, и проверяет готовые колёса дымовым тестом.

1. Обновите версию в `pyproject.toml`, `Cargo.toml` и `../core/Cargo.toml`
   (она должна совпадать во всех трёх файлах) и пересоберите `Cargo.lock`
   (`cargo build`).
2. Закоммитьте изменения и поставьте тег: `git tag v0.2.0`.
3. Отправьте тег: `git push origin v0.2.0`.

Workflow соберёт пакеты, прогонит тесты и приложит колёса и sdist к GitHub
Release. Публикация на PyPI временно закомментирована в workflow: чтобы
включить, раскомментируйте шаг `Publish to PyPI` в job `release` (нужен
секрет `PYPI_API_TOKEN` либо Trusted Publishing на pypi.org).
