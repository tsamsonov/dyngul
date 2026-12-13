"""
Дымовой тест собранного пакета dyngul.

В CI (`.github/workflows/wheels.yml`) запускается после установки готовых
колёс из артефактов — так проверяется, что расширение на Rust собралось
и загружается на каждой платформе. Локально подходит после сборки:

    python python/tests/smoke.py

Файл совместим и с pytest (`pytest python/tests/smoke.py`), поэтому в CI
не требуется ставить дополнительный тестовый фреймворк.
"""

import numpy as np

from dyngul import DyngulModel


def test_extension_loaded():
    """Ядро на Rust импортируется и экспортирует `run_ov03`."""
    from dyngul import _core

    assert callable(_core.run_ov03), "в dyngul._core нет функции run_ov03"


def test_tiny_profile():
    """Минимальный расчёт: 4 точки профиля, 3 паводка."""
    xx = np.array([0.0, 10.0, 20.0, 30.0])
    zo = np.array([-1.0, -2.0, -3.0, -4.0])
    f = np.array([100.0, 1000.0, 5000.0, 10000.0])

    model = DyngulModel(xx, zo, f, un=[1.0], stslop=[0.5], ay=[1e-5])
    model.run([(1, 1.0), (2, 2.0), (3, 3.0)])

    assert model.zo.shape == xx.shape
    assert model.zz.shape == xx.shape
    assert len(model.history) == 3
    assert np.isfinite(model.total_volume_change)


if __name__ == "__main__":
    import platform
    import sys

    test_extension_loaded()
    test_tiny_profile()
    # Сообщение намеренно на ASCII: консоль Windows по умолчанию (cp1252/cp866)
    # не умеет печатать кириллицу и падает с UnicodeEncodeError.
    print(
        "dyngul: smoke test passed"
        f" (Python {platform.python_version()}, {sys.platform})"
    )
