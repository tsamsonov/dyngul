"""
DYNGUL – динамическая модель овражной эрозии
=============================================
Python-интерфейс к расчётному ядру на Rust.
"""

from . import io
from ._model import DyngulModel
from ._overview import overview
from .incise import check_line, incise_gully, sample_line, warp_dem_to_bed

# Визуализация подключается отдельно (`from dyngul import plot` или
# `from dyngul.plot import ...`), чтобы `import dyngul` не тянул matplotlib/
# plotly/rasterio. Методы `DyngulModel.plot_*` импортируют plot лениво.

__all__ = [
    "DyngulModel",
    "check_line",
    "incise_gully",
    "io",
    "sample_line",
    "overview",
    "warp_dem_to_bed",
]
