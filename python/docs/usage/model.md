# Модель — `DyngulModel`

Модель рассчитывает эволюцию продольного профиля оврага под действием серии
паводков.

## Создание

Два способа:

```python
from dyngul import DyngulModel

# 1) Из проекта (словарь load_project / v1_to_project / v2_to_project)
model = DyngulModel.from_project(project)

# 2) Напрямую из массивов
model = DyngulModel(
    xx=..., zo_init=..., f=..., un=..., stslop=..., ay=...,
    zpodd=..., dt=..., k_walls=..., bet=..., ak_courant=...,
    scr=..., k_velos=..., ff0=..., courant=...,
)
```

## Запуск

```python
model.run(discharges)  # discharges: [(год, расход), ...]
```

## Результаты

| Метод | Возвращает |
|-------|-----------|
| `get_final_profile()` | `DataFrame` финального профиля (`bbm`, `bvv`, `z_bed_w`, `z_init`, `incision`, `incision_w`, …) |
| `get_results_as_dataframe()` | `DataFrame` со всеми годовыми срезами |

## Визуализация

Методы `DyngulModel` лениво импортируют `dyngul.plot` (не тянут
Matplotlib/Plotly при обычном `import dyngul`):

| Метод | Назначение |
|-------|-----------|
| `plot_profiles(path=None)` | Продольные профили + вид сверху |
| `plot_incision_panels(path=None)` | 4 панели по сечениям модели |
| `plot_mesh(year=None)` | Интерактивная 3D-поверхность (Plotly) |

## Сводка по объекту

```python
from dyngul import overview

overview(project)  # сводка по проекту
overview(model)    # сводка по модели после расчёта
```

Детальные сигнатуры — в [Справочнике API](../api/reference.md).
