"""Печать сводки о проекте или о результатах модели DYNGUL."""

from __future__ import annotations


def _overview_project(project):
    """Печатает сводку параметров проекта (словарь из `load_project`)."""
    xx = project["xx"]
    discharges = project["discharges"]
    print(f"Профиль: {len(xx)} точек")
    print(f"Число слоёв: {len(project['un'])}")
    print(f"Паводков: {len(discharges)}")
    print(f"ff0 = {project['ff0']:.3e} м², k_velos = {project['k_velos']}, "
          f"k_walls = {project['k_walls']}, "
          f"ak_courant = {project['ak_courant']}, "
          f"courant = {project['courant']}, Scr = {project['scr']}")


def _overview_model(model):
    """Печатает сводку результатов расчёта (`DyngulModel`)."""
    print(f"Суммарный объём выноса: {model.total_volume_change:.3f} м³")
    print(f"Максимальный врез: {model.zz_w.max():.3f} м")


def overview(obj):
    """Печатает сводку о проекте или о результатах модели.

    Параметры
    ----------
    obj : dict | DyngulModel
        * dict — проект из `dyngul.io.load_project` (печатает параметры
          конфигурации);
        * DyngulModel — модель, для которой вызван `run(...)` (печатает
          итоговые величины: объём и глубину).

    Примеры
    --------
    >>> from dyngul import overview
    >>> overview(load_project("data/dyngul.toml"))
    >>> overview(model)
    """
    # Импортируем модель лениво, чтобы overview/get_project не тянули Rust-ядро
    # до момента, когда она действительно понадобится.
    from ._model import DyngulModel

    if isinstance(obj, DyngulModel):
        _overview_model(obj)
    elif isinstance(obj, dict):
        _overview_project(obj)
    else:
        raise TypeError(
            "overview() ожидает dict (проект из load_project) или DyngulModel, "
            f"получено {type(obj).__name__}"
        )
