# Быстрый старт

## Установка

Если для вашей платформы есть готовое колесо на PyPI (Linux x86_64/aarch64,
macOS Intel/Apple Silicon, Windows x64, CPython 3.8–3.12):

```bash
pip install dyngul
```

Сборка из исходников (см. ниже) нужна, если готового колеса нет (например,
musllinux/Alpine) или если вы вносите правки в ядро.

## Сборка расширения

1. Убедитесь, что установлен Rust и Python ≥ 3.8.
2. Установите maturin:
   ```bash
   pip install maturin
   ```
3. Соберите расширение:
   ```bash
   cd python
   maturin develop --release
   ```

!!! note "macOS / Xcode 27"
    В `python/build.rs` автоматически добавляются
    `-Wl,-undefined,dynamic_lookup` и `-Wl,-bind_at_load`. Второй флаг обходит
    баг линковщика `ld-27106` (ошибка `mis-aligned LINKEDIT string pool`).
    Благодаря этому работает и обычный `cargo build --workspace`.

## Минимальный пример

```python
from dyngul import DyngulModel, overview
from dyngul.io import load_project

project = load_project("data/dyngul.toml")

model = DyngulModel.from_project(project)
model.run(project["discharges"])

overview(model)

final_df = model.get_final_profile()          # финальный профиль (DataFrame)
all_years = model.get_results_as_dataframe()  # все годовые срезы
```

Готовый скрипт, покрывающий весь цикл (модель → врез → визуализация →
сохранение), — `test.py` в корне репозитория.

## Полный цикл «модель → врезание в ЦМР»

```python
import numpy as np
import rasterio
from dyngul import DyngulModel
from dyngul.incise import check_line, incise_gully, sample_line

dem_path = project["dem_path"]
with rasterio.open(dem_path) as src:
    dem = src.read(1).astype(np.float64)
    transform = src.transform
    nodata = src.nodata

coeffs = (transform.a, transform.b, transform.c,
          transform.d, transform.e, transform.f)

line_xy = check_line(dem, coeffs, project["line_xy"])
sample_xy = sample_line(line_xy, None, model.xx)

new_dem, mask = incise_gully(
    dem, sample_xy, final_df,
    transform=coeffs, nodata=nodata, return_mask=True,
)
```

Полное описание функций — в разделе [Врезание в ЦМР](usage/incise.md).
