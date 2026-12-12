"""Python-интерфейс к расчётному ядру DYNGUL (обновлённая версия 2025)."""

import numpy as np


def _courant_params(courant):
    """
    Преобразует значение `courant` в пару (mode, percentile) для ядра.

    - `courant < 0` (обычно -1) — шаг по первому узлу, как в Fortran, (0, 0.0);
    - `courant` 0..100 — перцентиль по узлам, (1, значение);
       0 — минимум (самый мелкий шаг), 50 — медиана, 100 — максимум.
    """
    pct = float(courant)
    if pct < 0.0:
        return 0, 0.0
    return 1, pct


class DyngulModel:
    """
    Модель овражной эрозии DYNGUL.

    Параметры
    ---------
    xx : array_like
        Абсциссы точек профиля, м.
    zo_init : array_like
        Начальные отметки дна, м.
    f : array_like
        Площади водосбора, приходящиеся на точку, м².
    un : array_like
        Критические скорости слоёв, м/с (k значений).
    stslop : array_like
        Углы откоса слоёв, **радианы** (k значений).
    ay : array_like
        Коэффициенты эродируемости слоёв (k значений).
    zpodd : array_like, shape (nn, k+1), по умолчанию None
        Высоты **верхов** слоёв, м. `zpodd[i][j]` — отметка верха слоя `j`
        (0-based). `zpodd[i][k]` — дно последнего слоя (обычно `zo[0] - 100`).
        Если None, строится автоматически: `[zo_init + 0.3, zo_init - 100]`.
    dt : float, по умолчанию 86400.0
        Базовый временной шаг, с.
    k_walls : int, по умолчанию 0
        0 — обрушение откосов после каждого дня; 1 — раз в год.
    bet : float, по умолчанию 1.0
        Коэффициент сетки (0 < bet <= 1); `alf = bet - 0.5`.
    ak_courant : float, по умолчанию 0.15
        Коэффициент для расчёта критического временного шага.
    scr : float, по умолчанию 0.5
        Критический уклон на порогах, рад (≈ 28.6°).
    k_velos : int, по умолчанию 1
        1 — расчётная `q0/(bb*hh)`;
        2 — Шези–Маннинг по уклону;
        3 — Шези–Маннинг + расход.
    ff0 : float, по умолчанию 1e6
        Площадь водосбора гидропоста, м². **Обязательно переопределить**
        на фактическое значение.
    """

    def __init__(
        self,
        xx,
        zo_init,
        f,
        un,
        stslop,
        ay,
        zpodd=None,
        dt=86400.0,
        k_walls=0,
        bet=1.0,
        ak_courant=0.15,
        scr=0.5,
        k_velos=1,
        ff0=1e6,
        courant=-1,
    ):
        self.xx = np.ascontiguousarray(xx, dtype=np.float64)
        self.nn = len(self.xx)
        self.zo_init = np.ascontiguousarray(zo_init, dtype=np.float64).copy()
        self.f = np.ascontiguousarray(f, dtype=np.float64)
        self.un = np.ascontiguousarray(un, dtype=np.float64)
        self.stslop = np.ascontiguousarray(stslop, dtype=np.float64)
        self.ay = np.ascontiguousarray(ay, dtype=np.float64)
        self.k = len(self.un)
        self.dt = float(dt)

        self.k_walls = int(k_walls)
        self.bet = float(bet)
        self.ak_courant = float(ak_courant)
        self.scr = float(scr)
        self.k_velos = int(k_velos)
        self.ff0 = float(ff0)
        # Способ выбора шага по Куранту:
        #   -1 (отрицательное) — как в Fortran (шаг по первому узлу профиля);
        #   0..100 — перцентиль по узлам (0 — минимум, 100 — максимум).
        self.courant = courant

        # --- zpodd: высоты верхов слоёв, (nn, k+1) ---
        if zpodd is None:
            # Автогенерация: верх 1-го слоя = zo + 0.3, дно последнего = zo[0] - 100
            top = self.zo_init + 0.3
            bottom = np.full(self.nn, self.zo_init[0] - 100.0, dtype=np.float64)
            if self.k == 1:
                self.zpodd = np.column_stack([top, bottom])
            else:
                # Равномерное разбиение между top и bottom
                self.zpodd = np.empty((self.nn, self.k + 1), dtype=np.float64)
                self.zpodd[:, 0] = top
                self.zpodd[:, self.k] = bottom
                for j in range(1, self.k):
                    frac = j / self.k
                    self.zpodd[:, j] = top * (1.0 - frac) + bottom * frac
        else:
            zpodd_arr = np.asarray(zpodd, dtype=np.float64)
            if zpodd_arr.ndim == 1:
                # Один общий профиль на все точки (длина k+1)
                if zpodd_arr.shape[0] != self.k + 1:
                    raise ValueError(
                        f"1D zpodd должен иметь длину k+1 = {self.k + 1}, "
                        f"получено {zpodd_arr.shape[0]}"
                    )
                self.zpodd = np.tile(zpodd_arr, (self.nn, 1))
            elif zpodd_arr.ndim == 2:
                if zpodd_arr.shape == (self.k + 1, self.nn):
                    # Старый формат: (k+1, nn) — по слоям, поворачиваем в (nn, k+1)
                    self.zpodd = zpodd_arr.T.copy()
                elif zpodd_arr.shape == (self.nn, self.k + 1):
                    self.zpodd = np.ascontiguousarray(zpodd_arr)
                else:
                    raise ValueError(
                        f"2D zpodd должен быть ({self.nn}, {self.k + 1}) "
                        f"или старый формат ({self.k + 1}, {self.nn}), "
                        f"получено {zpodd_arr.shape}"
                    )
            else:
                raise ValueError("zpodd должен быть 1D или 2D")

        # --- Инициализация состояний ---
        self.bbm = np.full(self.nn, 0.3, dtype=np.float64)
        self.bvv = np.full(self.nn, 0.3, dtype=np.float64)
        self.ww = np.zeros(self.nn, dtype=np.float64)
        self.zo = self.zo_init.copy()
        self.zo_w = self.zo_init.copy()
        self.zz = np.zeros(self.nn, dtype=np.float64)
        self.zz_w = np.zeros(self.nn, dtype=np.float64)
        self.k_layer = np.ones(self.nn, dtype=np.int64)
        self.nvcr = np.zeros(self.nn, dtype=np.int64)
        self.nv = np.zeros(self.nn, dtype=np.int64)
        self.n_negs = np.zeros(self.nn, dtype=np.int64)
        self.total_volume_change = 0.0
        self.history = []
        self._results_cache = None

    @classmethod
    def from_project(cls, project):
        """Альтернативный конструктор: строит модель из словаря `load_project`.

        Словарь (результат `dyngul.io.load_project` или адаптеров
        `v1_to_project`/`v2_to_project` в новом формате) содержит ключи:

        * обязательные: ``xx``, ``zo_init``, ``f``, ``un``, ``stslop``, ``ay``;
        * ``zpodd`` — высоты верхов слоёв (если нет, строится автоматически);
        * ``dt``, ``k_walls``, ``bet``, ``ak_courant``, ``scr``, ``k_velos``,
          ``ff0``, ``courant`` — числовые параметры модели.

        Ключ ``discharges`` (последовательность расходов) и ключи
        ``line_xy``/``line_dist``/``dem_path`` (геометрия линии тальвега и
        путь к ЦМР) модель игнорирует: они нужны для визуализации, а не для
        самого расчёта. Расходы передаются отдельно в `DyngulModel.run`.

        Пример
        -------
        >>> from dyngul.io import load_project
        >>> from dyngul import DyngulModel
        >>> prj = load_project("data/dyngul.toml")
        >>> model = DyngulModel.from_project(prj)
        >>> model.run(prj["discharges"])
        """
        keys = (
            "xx", "zo_init", "f", "un", "stslop", "ay", "zpodd",
            "dt", "k_walls", "bet", "ak_courant", "scr", "k_velos",
            "ff0", "courant",
        )
        kwargs = {k: project[k] for k in keys}
        return cls(**kwargs)

    def run(self, discharges):
        """
        Запускает расчёт.

        Параметры
        ---------
        discharges : sequence of (year, qf) or (year, qf, date_iso)
            Год (int) и абсолютный расход (float, м³/с). Третий элемент (дата,
            строка `YYYY-MM-DD`) необязателен и ядром игнорируется — он нужен
            только для однозначной привязки события к дате в выводе/анализе.
        """
        from . import _core

        if len(discharges) == 0:
            raise ValueError("Пустая последовательность расходов")

        years = [int(d[0]) for d in discharges]
        qfs = [float(d[1]) for d in discharges]
        pairs = list(zip(years, qfs))

        courant_mode, courant_pct = _courant_params(self.courant)

        out = _core.run_ov03(
            nn=self.nn,
            k=self.k,
            xx=self.xx,
            zo=self.zo,
            zpodd=self.zpodd,
            f=self.f,
            stslop=self.stslop,
            un=self.un,
            ay=self.ay,
            discharges=pairs,
            dt=self.dt,
            k_walls=self.k_walls,
            bet=self.bet,
            ak_courant=self.ak_courant,
            scr=self.scr,
            k_velos=self.k_velos,
            ff0=self.ff0,
            courant_mode=courant_mode,
            courant_percentile=courant_pct,
        )

        self.zo = np.asarray(out["zo"], dtype=np.float64)
        self.zo_w = np.asarray(out["zo_w"], dtype=np.float64)
        self.zz = np.asarray(out["zz"], dtype=np.float64)
        self.zz_w = np.asarray(out["zz_w"], dtype=np.float64)
        self.bbm = np.asarray(out["bbm"], dtype=np.float64)
        self.bvv = np.asarray(out["bvv"], dtype=np.float64)
        self.ww = np.asarray(out["ww"], dtype=np.float64)
        self.k_layer = np.asarray(out["k_layer"], dtype=np.int64)
        self.nvcr = np.asarray(out["nvcr"], dtype=np.int64)
        self.nv = np.asarray(out["nv"], dtype=np.int64)
        self.n_negs = np.asarray(out["n_negs"], dtype=np.int64)
        self.total_volume_change = float(out["total_volume"])
        self.history = list(out["history"])
        self._results_cache = out

    def get_final_profile(self):
        """Финальный профиль (pandas.DataFrame)."""
        import pandas as pd

        return pd.DataFrame({
            "x": self.xx,
            "z_init": self.zo_init,
            "z_bed": self.zo,
            "z_bed_w": self.zo_w,
            "incision": self.zz,
            "incision_w": self.zz_w,
            "bbm": self.bbm,
            "bvv": self.bvv,
            "ww": self.ww,
            "k_layer": self.k_layer,
            "nvcr": self.nvcr,
            "nv": self.nv,
            "n_negs": self.n_negs,
        })

    def get_results_as_dataframe(self):
        """
        Многолетняя история расчёта (pandas.DataFrame), по одному срезу на год.

        Колонки совпадают с `get_final_profile()`, плюс `year` и индекс точки `i`.
        Если история пуста (расчёт не запускался), возвращается финальный профиль.
        """
        import pandas as pd

        if not self.history:
            return self.get_final_profile()

        frames = []
        idx = np.arange(self.nn)
        for snap in self.history:
            frames.append(pd.DataFrame({
                "year": int(snap["year"]),
                "i": idx,
                "x": self.xx,
                "z_init": self.zo_init,
                "z_bed": np.asarray(snap["zo"], dtype=np.float64),
                "z_bed_w": np.asarray(snap["zo_w"], dtype=np.float64),
                "incision": np.asarray(snap["zz"], dtype=np.float64),
                "incision_w": np.asarray(snap["zz_w"], dtype=np.float64),
                "bbm": np.asarray(snap["bbm"], dtype=np.float64),
                "bvv": np.asarray(snap["bvv"], dtype=np.float64),
                "ww": np.asarray(snap["ww"], dtype=np.float64),
            }))
        return pd.concat(frames, ignore_index=True)

    # --- Удобные обёртки над dyngul.plot (вариант C) --------------------------
    # Сами функции живут в `dyngul.plot`: `import dyngul` НЕ тянет matplotlib/
    # plotly. Эти методы — тонкие драйверы «подал модель — получил картинку»;
    # импорт происходит лениво, в момент вызова.

    def plot_profiles(self, path=None):
        """Продольные профили (дно, врез) и вид сверху (бровки) по годам.

        Обёртка над `dyngul.plot.plot_profiles(self, path)`.
        """
        from .plot import plot_profiles

        return plot_profiles(self, path=path)

    def plot_incision_panels(self, path=None):
        """4 панели по сечениям модели (ЦМР до/после, снятый слой, сечение).

        Обёртка над `dyngul.plot.plot_incision_panels(final_df, path)`.
        """
        from .plot import plot_incision_panels

        return plot_incision_panels(self.get_final_profile(), path=path)

    def plot_mesh(self, year=None):
        """3D-поверхность «результирующей ЦМР» оврага (по сечениям модели).

        Возвращает `plotly.graph_objects.Figure`. Обёртка над
        `dyngul.plot.gully_mesh(all_years_df, year)`.
        """
        from .plot import gully_mesh

        return gully_mesh(self.get_results_as_dataframe(), year=year)
