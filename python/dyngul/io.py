"""Чтение входных файлов DYNGUL (новый формат TOML/CSV и адаптеры для v1/v2)."""

import csv
import os
import sqlite3
import struct
from datetime import date, timedelta

import numpy as np

try:  # Python >= 3.11
    import tomllib
except ModuleNotFoundError:  # Python 3.8-3.10: штатный бэкпорт из stdlib
    import tomli as tomllib


def read_param(filepath):
    """
    Читает `Param.txt` (обновлённый формат).

    Формат (каждое значение — с новой строки; после числа может идти комментарий):
        k
        un[1]
        stslop[1]
        ay[1]
        ...
        un[k]
        stslop[k]
        ay[k]
        fname_morph
        fname_q
        fname_rez
        fname_head
        k_walls
        alf bet
        ak_courant
        Scr
        m1 m2
        k_point
        fname_point   (если k_point > 0)

    Возвращает dict с ключами:
        k, un, stslop, ay, fname_morph, fname_q, fname_rez, fname_head,
        k_walls, alf, bet, ak_courant, scr, m1, m2, k_point, fname_point
    """
    with open(filepath, "r") as f:
        lines = [ln.strip() for ln in f if ln.strip()]
    if not lines:
        raise ValueError("Param.txt пуст")

    k = int(lines[0].split()[0])
    rest = lines[1:]

    # un, stslop, ay задаются по слоям: un1, stslop1, ay1, un2, ...
    vals = []
    pos = 0
    while len(vals) < 3 * k and pos < len(rest):
        parts = rest[pos].split()
        if parts:
            vals.append(float(parts[0]))
        pos += 1
    if len(vals) < 3 * k:
        raise ValueError(
            f"Ожидалось {3 * k} значений un/stslop/ay, получено {len(vals)}"
        )
    un = np.array(vals[0::3][:k], dtype=np.float64)
    stslop = np.array(vals[1::3][:k], dtype=np.float64)
    ay = np.array(vals[2::3][:k], dtype=np.float64)

    def first_token(idx):
        return rest[idx].split()[0]

    # Имена файлов (первый токен, остальное — комментарий)
    fname_morph = first_token(pos); pos += 1
    fname_q = first_token(pos); pos += 1
    fname_rez = first_token(pos); pos += 1
    fname_head = first_token(pos); pos += 1

    # Дополнительные параметры
    k_walls = int(float(first_token(pos))); pos += 1
    # alf и bet могут быть в одной строке
    if pos < len(rest) and len(rest[pos].split()) >= 2:
        parts = rest[pos].split()
        alf = float(parts[0]); bet = float(parts[1]); pos += 1
    else:
        alf = float(first_token(pos)); pos += 1
        bet = float(first_token(pos)); pos += 1
    ak_courant = float(first_token(pos)); pos += 1
    scr = float(first_token(pos)); pos += 1
    # m1 и m2 могут быть в одной строке
    if pos < len(rest) and len(rest[pos].split()) >= 2:
        parts = rest[pos].split()
        m1 = int(float(parts[0])); m2 = int(float(parts[1])); pos += 1
    else:
        m1 = int(float(first_token(pos))); pos += 1
        m2 = int(float(first_token(pos))); pos += 1
    k_point = int(float(first_token(pos))); pos += 1
    fname_point = first_token(pos) if pos < len(rest) else ""
    pos += 1

    return {
        "k": k,
        "un": un,
        "stslop": stslop,
        "ay": ay,
        "fname_morph": fname_morph,
        "fname_q": fname_q,
        "fname_rez": fname_rez,
        "fname_head": fname_head,
        "k_walls": k_walls,
        "alf": alf,
        "bet": bet,
        "ak_courant": ak_courant,
        "scr": scr,
        "m1": m1,
        "m2": m2,
        "k_point": k_point,
        "fname_point": fname_point,
    }


def read_ln0_new(filepath, k):
    """
    Читает морфологический файл в обновлённом формате.

    Формат:
        nn
        xx[i]  f[i]  zo[i]  zpodd[i][0]  ...  zpodd[i][k-1]
        (по одной строке на точку)

    В файле `DINGULx10` задаются `k` границ слоёв. Нижняя граница
    `zpodd[i][k] = zo[0] - 100` добавляется автоматически. Если в строке
    уже есть `k+1` границ, они читаются как есть.

    Возвращает dict:
        nn, xx, f, zo, zpodd (массив (nn, k+1))
    """
    with open(filepath, "r") as f:
        lines = [ln.strip() for ln in f if ln.strip()]
    if not lines:
        raise ValueError("Файл морфологии пуст")

    nn = int(lines[0].split()[0])
    xx = np.zeros(nn)
    f_arr = np.zeros(nn)
    zo = np.zeros(nn)
    zpodd = np.zeros((nn, k + 1))

    for i in range(nn):
        parts = lines[1 + i].split()
        if len(parts) < 3 + k:
            raise ValueError(
                f"Строка {i + 1}: ожидалось {3 + k} значений "
                f"(x, f, zo и {k} границ слоёв), получено {len(parts)}"
            )
        xx[i] = float(parts[0])
        f_arr[i] = float(parts[1])
        zo[i] = float(parts[2])
        n_bounds = min(k + 1, len(parts) - 3)
        for j in range(n_bounds):
            zpodd[i, j] = float(parts[3 + j])

    # В формате DINGULx10 нижняя граница не задаётся — добавляем её.
    if len(lines[1].split()) - 3 < k + 1:
        zpodd[:, k] = zo[0] - 100.0

    return {"nn": nn, "xx": xx, "f": f_arr, "zo": zo, "zpodd": zpodd}


def read_discharges_new(filepath):
    """
    Читает файл расходов в обновлённом формате.

    Формат:
        ntime  dt  ff0  k_velos  nyear0
        year  qf   (m³/s)
        ...

    Возвращает:
        discharges : list of (year: int, qf: float)
        dt : float
        ff0 : float
        k_velos : int
        nyear0 : int
    """
    with open(filepath, "r") as f:
        lines = [ln.strip() for ln in f if ln.strip() and not ln.startswith("#")]
    if not lines:
        raise ValueError("Файл расходов пуст")

    header = lines[0].split()
    if len(header) < 5:
        raise ValueError(
            f"Первая строка файла расходов должна содержать 5 значений "
            f"(ntime dt ff0 k_velos nyear0), получено {len(header)}"
        )
    ntime = int(float(header[0]))
    dt = float(header[1])
    ff0 = float(header[2])
    k_velos = int(float(header[3]))
    nyear0 = int(float(header[4]))

    discharges = []
    for line in lines[1: 1 + ntime]:
        parts = line.split()
        if len(parts) < 2:
            continue
        year = int(float(parts[0]))
        qf = float(parts[1])
        discharges.append((year, qf))

    if len(discharges) < ntime:
        print(
            f"Предупреждение: ожидалось {ntime} записей расходов, "
            f"прочитано {len(discharges)}"
        )

    return discharges, dt, ff0, k_velos, nyear0


# ---------------------------------------------------------------------------
# Старые функции оставлены для обратной совместимости, но помечены как устаревшие.
# ---------------------------------------------------------------------------

def read_ln0(filepath):
    """
    [Устаревший] Читает файл ln0.txt в старом формате.

    Старый формат: nn; xx[i] f[i]; nn; xx[i] zo[i]; [nn; xx[i] zpodd[j][i]]*
    Возвращает dict с ключами: nn, xx, f, zo, zpodd (список массивов), k.
    """
    import warnings
    warnings.warn(
        "read_ln0 устарел; используйте read_ln0_new для формата 2025",
        DeprecationWarning,
        stacklevel=2,
    )
    with open(filepath, "r") as f:
        data = []
        for line in f:
            parts = line.strip().split()
            if not parts:
                continue
            data.extend(float(p) for p in parts)

    pos = 0
    nn = int(data[pos]); pos += 1
    xx = np.zeros(nn)
    f_arr = np.zeros(nn)
    for i in range(nn):
        xx[i] = data[pos]; pos += 1
        f_arr[i] = data[pos]; pos += 1

    nn2 = int(data[pos]); pos += 1
    if nn2 != nn:
        raise ValueError("Несовпадение числа точек между блоками")
    zo = np.zeros(nn)
    for i in range(nn):
        _ = data[pos]; pos += 1
        zo[i] = data[pos]; pos += 1

    zpodd = [zo + 0.3]
    while pos < len(data):
        nn_s = int(data[pos]); pos += 1
        if nn_s != nn:
            break
        arr = np.zeros(nn)
        for i in range(nn):
            _ = data[pos]; pos += 1
            arr[i] = data[pos]; pos += 1
        zpodd.append(arr)
    zpodd.append(np.full(nn, -100.0))
    k = len(zpodd) - 1
    return {"nn": nn, "xx": xx, "f": f_arr, "zo": zo, "zpodd": zpodd, "k": k}


def read_param2(filepath):
    """
    [Устаревший] Читает Param2.txt (старый формат).
    Возвращает (un, stslop, ay).
    """
    import warnings
    warnings.warn(
        "read_param2 устарел; используйте read_param для формата 2025",
        DeprecationWarning,
        stacklevel=2,
    )
    with open(filepath, "r") as f:
        lines = [line.strip() for line in f if line.strip()]
    if not lines:
        raise ValueError("Файл Param2.txt пуст")
    k = int(lines[0])
    params = []
    for line in lines[1:]:
        for token in line.split():
            try:
                params.append(float(token))
            except ValueError:
                break
        if len(params) >= 3 * k:
            break
    if len(params) < 3 * k:
        raise ValueError(f"Ожидалось {3*k} значений параметров, получено {len(params)}")
    un = np.array(params[0::3])
    stslop = np.array(params[1::3])
    ay = np.array(params[2::3])
    return un, stslop, ay


def read_discharges(filepath):
    """
    [Устаревший] Читает файл расходов в старом формате.
    Возвращает (discharges, dt).
    """
    import warnings
    warnings.warn(
        "read_discharges устарел; используйте read_discharges_new для формата 2025",
        DeprecationWarning,
        stacklevel=2,
    )
    with open(filepath, "r") as f:
        lines = [
            line.strip()
            for line in f
            if line.strip() and not line.startswith("#")
        ]
    if not lines:
        raise ValueError("Файл расходов пуст")
    header_parts = lines[0].split()
    if len(header_parts) < 2:
        raise ValueError("Первая строка должна содержать ntime и dt")
    ntime = int(float(header_parts[0]))
    dt = float(header_parts[1])
    years = []
    qfs = []
    for line in lines[1: 1 + ntime]:
        vals = line.split()
        if len(vals) < 2:
            continue
        years.append(int(float(vals[0])))
        qfs.append(float(vals[1]))
    if len(years) < ntime:
        print(f"Предупреждение: ожидалось {ntime} записей, прочитано {len(years)}")
    return list(zip(years, qfs)), dt


# ============================================================================
# Новый формат: dyngul.toml + morph.csv + discharges.csv
# ============================================================================

MORPH_COLUMNS = ["x_m", "area_m2", "z_bed_m"]


def _fmt(v):
    """TOML-совместимое представление числа/строки."""
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        s = repr(float(v))
        return s if ("." in s or "e" in s or "E" in s) else s + ".0"
    return '"' + str(v).replace('"', '\\"') + '"'


def write_config_toml(project, path):
    """Записывает конфигурацию в `dyngul.toml`."""
    model = project["model"]
    lines = ["[model]"]
    for key in ("dt", "ff0", "k_walls", "alf", "bet", "ak_courant", "scr",
                "k_velos", "z_bottom"):
        lines.append(f"{key} = {_fmt(model[key])}")
    if "courant" in model:
        lines.append(f"courant = {_fmt(model['courant'])}")
    lines.append("")
    for layer in project["layers"]:
        lines.append("[[layers]]")
        lines.append(f"index = {_fmt(layer['index'])}")
        lines.append(f"un = {_fmt(layer['un'])}")
        lines.append(f"stslop = {_fmt(layer['stslop'])}")
        lines.append(f"ay = {_fmt(layer['ay'])}")
        lines.append("")
    lines.append("[files]")
    for key, val in project["files"].items():
        lines.append(f"{key} = {_fmt(val)}")
    lines.append("")
    with open(path, "w") as f:
        f.write("\n".join(lines))


def write_morph_csv(project, path):
    """Записывает морфологию: `x_m, area_m2, z_bed_m, top_<index>, ...`."""
    morph = project["morph"]
    layers = project["layers"]
    tops = np.asarray(morph["tops"], dtype=np.float64)
    header = MORPH_COLUMNS + [f"top_{lay['index']}" for lay in layers]
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for i in range(len(morph["xx"])):
            row = [morph["xx"][i], morph["f"][i], morph["zo"][i]]
            row.extend(tops[i, j] for j in range(len(layers)))
            w.writerow(row)


def distribute_year_dates(year, n):
    """
    Равномерно распределяет `n` событий внутри календарного года.

    Возвращает список `datetime.date` от 1 января до 31 декабря. Для суточных
    рядов (n == 365/366) даты совпадают с настоящими днями года; для «длинных»
    рядов (например, 372 = 12×31 в v2) события уплотняются равномерно по году.
    """
    if n <= 0:
        return []
    days_in_year = 366 if (year % 4 == 0 and (year % 100 != 0 or year % 400 == 0)) else 365
    if n == 1:
        return [date(year, 1, 1)]
    return [
        date(year, 1, 1) + timedelta(days=int(round(i * (days_in_year - 1) / (n - 1))))
        for i in range(n)
    ]


def attach_dates(discharges):
    """
    Дополняет последовательность `(year, q)` датами, равномерно распределяя
    события каждого года по календарю. Возвращает список `(year, q, date_iso)`.

    Порядок строк сохраняется; события каждого года нумеруются в порядке
    появления, поэтому исходный порядок не обязан быть отсортирован по году.
    """
    counts = {}
    for year, _q in discharges:
        counts[year] = counts.get(year, 0) + 1
    dates_by_year = {y: distribute_year_dates(y, n) for y, n in counts.items()}
    running = {}
    out = []
    for year, q in discharges:
        i = running.get(year, 0)
        running[year] = i + 1
        out.append((year, q, dates_by_year[year][i].isoformat()))
    return out


def write_discharges_csv(project, path):
    """Записывает расходы в CSV: `datetime,q_m3s` (ISO `YYYY-MM-DD`)."""
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["datetime", "q_m3s"])
        for rec in project["discharges"]:
            year = int(rec[0])
            q = float(rec[1])
            if len(rec) >= 3 and rec[2]:
                dt = str(rec[2])
            else:
                dt = f"{year:04d}-01-01"
            w.writerow([dt, q])


def write_project(project, out_dir):
    """Записывает весь проект в новом формате: TOML + два CSV."""
    os.makedirs(out_dir, exist_ok=True)
    project = dict(project)
    project.setdefault("files", {"morph": "morph.csv", "discharges": "discharges.csv"})
    write_config_toml(project, os.path.join(out_dir, "dyngul.toml"))
    write_morph_csv(project, os.path.join(out_dir, project["files"]["morph"]))
    write_discharges_csv(project, os.path.join(out_dir, project["files"]["discharges"]))




def read_config_toml(path):
    """Читает `dyngul.toml`. Возвращает dict(model, layers, files)."""
    with open(path, "rb") as f:
        data = tomllib.load(f)
    if "model" not in data or "layers" not in data:
        raise ValueError("TOML должен содержать секции [model] и [[layers]]")
    return data


def _ordered_layers(layers):
    """
    Проверяет и упорядочивает слои по `index`. Индексы должны быть
    уникальными и равными 0..k-1.
    """
    if not layers:
        raise ValueError("Список [[layers]] пуст")
    for lay in layers:
        if "index" not in lay:
            raise ValueError("Каждый [[layers]] должен содержать index")
    ordered = sorted(layers, key=lambda lay: int(lay["index"]))
    indices = [int(lay["index"]) for lay in ordered]
    if indices != list(range(len(layers))):
        raise ValueError(
            f"Индексы слоёв должны быть 0..{len(layers) - 1} без пропусков, "
            f"получено {indices}"
        )
    return ordered


def read_morph_csv(path, indices, z_bottom):
    """
    Читает CSV морфологии. `indices` — список индексов слоёв из TOML.
    Порядок колонок в файле не важен: они находятся по имени `top_<index>`.
    Возвращает dict(nn, xx, f, zo, zpodd), где zpodd имеет порядок 0..k-1.
    """
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        fieldnames = reader.fieldnames or []
        required = ["x_m", "area_m2", "z_bed_m"] + [f"top_{i}" for i in indices]
        missing = [c for c in required if c not in fieldnames]
        if missing:
            raise ValueError(
                f"В morph.csv не хватает колонок: {', '.join(missing)}"
            )
        rows = list(reader)
    nn = len(rows)
    k = len(indices)
    xx = np.zeros(nn)
    f_arr = np.zeros(nn)
    zo = np.zeros(nn)
    zpodd = np.zeros((nn, k + 1))
    for i, row in enumerate(rows):
        xx[i] = float(row["x_m"])
        f_arr[i] = float(row["area_m2"])
        zo[i] = float(row["z_bed_m"])
        for col_j, idx in enumerate(indices):
            zpodd[i, col_j] = float(row[f"top_{idx}"])
        zpodd[i, k] = float(z_bottom)
    return {"nn": nn, "xx": xx, "f": f_arr, "zo": zo, "zpodd": zpodd}


def read_discharges_csv(path):
    """
    Читает CSV расходов (`datetime,q_m3s`, ISO `YYYY-MM-DD`).

    Обратная совместимость: если колонка называется `year` (без дат), даты
    распределяются равномерно по каждому году через `attach_dates`.

    Возвращает список кортежей `(year, q, date_iso)`. `year` выводится из даты
    и нужен ядру модели для определения границ года; `date_iso` — фактическая
    дата события.
    """
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return []

    has_dt = "datetime" in rows[0]
    recs = []
    for row in rows:
        q = float(row["q_m3s"])
        if has_dt:
            dt = str(row["datetime"]).strip()
            if not dt:
                continue
            year = int(dt[:4])
            recs.append((year, q, dt))
        else:
            year = int(float(row["year"]))
            recs.append((year, q))
    if not has_dt:
        recs = attach_dates(recs)
    return recs


def read_line_csv(path):
    """
    Читает координаты осевой линии дна (тальвега): колонки ``x, y`` (м).

    Заголовок необязателен. Возвращает dict(line_xy — (N,2), line_dist — (N,)).
    """
    with open(path, newline="") as f:
        first = f.readline().strip()
    try:
        float(first.split(",")[0])
        has_header = False
    except ValueError:
        has_header = True
    if has_header:
        data = np.genfromtxt(path, delimiter=",", names=True)
        x = np.atleast_1d(np.asarray(data["x"], dtype=np.float64))
        y = np.atleast_1d(np.asarray(data["y"], dtype=np.float64))
    else:
        a = np.loadtxt(path, delimiter=",")
        x, y = a[:, 0].astype(np.float64), a[:, 1].astype(np.float64)
    xy = np.column_stack([x, y])
    dist = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(y)))])
    return {"line_xy": xy, "line_dist": dist}


def read_gpkg_line(path, layer):
    """
    Читает первую LineString из слоя GeoPackage (без зависимостей — через
    sqlite3 и разбор WKB). Возвращает dict(line_xy — (N,2), line_dist — (N,)).
    """
    con = sqlite3.connect(path)
    try:
        row = con.execute(f'SELECT geom FROM "{layer}" LIMIT 1').fetchone()
    finally:
        con.close()
    if row is None or row[0] is None:
        raise ValueError(f"в слое {layer} нет геометрии")
    blob = row[0]
    if blob[0:2] != b"GP":
        raise ValueError("не GPKG-геометрия")
    flags = blob[3]
    env = (flags >> 1) & 0x07
    off = 8 + {0: 0, 1: 32, 2: 48, 3: 48, 4: 64}[env]
    wkb = blob[off:]
    bo = "<" if wkb[0] == 1 else ">"
    gtype = struct.unpack_from(bo + "I", wkb, 1)[0]
    if gtype >= 3000:
        ncoord = 4
    elif gtype >= 1000:
        ncoord = 3
    else:
        ncoord = 2
    if gtype % 1000 != 2:
        raise ValueError(f"ожидалась LineString, получено {gtype}")
    n = struct.unpack_from(bo + "I", wkb, 5)[0]
    pos = 9
    coords = np.empty((n, 2))
    for i in range(n):
        vals = struct.unpack_from(bo + "d" * ncoord, wkb, pos)
        pos += 8 * ncoord
        coords[i, 0] = vals[0]
        coords[i, 1] = vals[1]
    dist = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(coords[:, 0]), np.diff(coords[:, 1])))])
    return {"line_xy": coords, "line_dist": dist}


def load_project(config_path):
    """Читает новый формат (TOML + CSV) и возвращает данные для модели."""
    base = os.path.dirname(os.path.abspath(config_path))
    cfg = read_config_toml(config_path)
    model = cfg["model"]
    layers = _ordered_layers(cfg["layers"])
    files = cfg["files"]
    indices = [int(lay["index"]) for lay in layers]

    morph = read_morph_csv(
        os.path.join(base, files["morph"]), indices, model["z_bottom"],
    )
    discharges = read_discharges_csv(os.path.join(base, files["discharges"]))

    line_xy = line_dist = None
    if files.get("line"):
        lp = os.path.join(base, files["line"])
        if lp.lower().endswith(".gpkg"):
            line = read_gpkg_line(lp, files.get("line_layer", ""))
        else:
            line = read_line_csv(lp)
        line_xy, line_dist = line["line_xy"], line["line_dist"]
    dem_path = os.path.join(base, files["dem"]) if files.get("dem") else None

    un = np.array([lay["un"] for lay in layers], dtype=np.float64)
    stslop = np.array([lay["stslop"] for lay in layers], dtype=np.float64)
    ay = np.array([lay["ay"] for lay in layers], dtype=np.float64)

    return {
        "xx": morph["xx"],
        "zo_init": morph["zo"],
        "f": morph["f"],
        "zpodd": morph["zpodd"],
        "un": un,
        "stslop": stslop,
        "ay": ay,
        "discharges": discharges,
        "dt": float(model["dt"]),
        "ff0": float(model["ff0"]),
        "k_velos": int(model["k_velos"]),
        "nyear0": discharges[0][0] if discharges else int(model.get("nyear0", 1500)),
        "k_walls": int(model["k_walls"]),
        "bet": float(model["bet"]),
        "ak_courant": float(model["ak_courant"]),
        "scr": float(model["scr"]),
        "courant": model.get("courant", -1),
        "line_xy": line_xy,
        "line_dist": line_dist,
        "dem_path": dem_path,
    }


# ============================================================================
# Адаптеры: старый текст (v1/v2) -> новый TOML/CSV
# ============================================================================

def v1_to_project(v1_dir):
    """
    Преобразует старый формат v1 (`ln0.txt`, `PARAM2.txt`, `S_150.txt`)
    во внутренний dict проекта. Расход `S_150.txt` в L/(м²·с) переводится
    в абсолютный м³/с.
    """
    ln0 = read_ln0(os.path.join(v1_dir, "ln0.txt"))
    un, stslop, ay = read_param2(os.path.join(v1_dir, "PARAM2.txt"))
    discharges, dt = read_discharges(os.path.join(v1_dir, "S_150.txt"))

    k = len(un)
    zo = np.asarray(ln0["zo"], dtype=np.float64)
    ff0 = float(np.max(ln0["f"]))
    discharges_abs = [(yr, q / 1000.0 * ff0) for (yr, q) in discharges]
    tops = (zo + 0.3).reshape(-1, 1)

    return {
        "model": {
            "dt": dt, "ff0": ff0, "k_walls": 0, "alf": 0.5, "bet": 1.0,
            "ak_courant": 0.15, "scr": 0.5, "k_velos": 1,
            "z_bottom": float(zo[0] - 100.0),
        },
        "layers": [{"index": i, "un": float(un[i]), "stslop": float(stslop[i]),
                    "ay": float(ay[i])} for i in range(k)],
        "morph": {"xx": np.asarray(ln0["xx"]), "f": np.asarray(ln0["f"]),
                  "zo": zo, "tops": tops},
        "discharges": attach_dates(discharges_abs),
    }


def v2_to_project(v2_dir):
    """
    Преобразует формат v2 (2025): `PARAM.txt`, `ln51b.txt`, `S_151t.txt`
    во внутренний dict проекта. Расход уже абсолютный (м³/с).
    """
    p = read_param(os.path.join(v2_dir, "PARAM.txt"))
    k = p["k"]
    ln0 = read_ln0_new(os.path.join(v2_dir, "ln51b.txt"), k)
    discharges, dt, ff0, k_velos, nyear0 = read_discharges_new(
        os.path.join(v2_dir, "S_151t.txt"),
    )
    zpodd = np.asarray(ln0["zpodd"], dtype=np.float64)
    tops = zpodd[:, :k]

    return {
        "model": {
            "dt": dt, "ff0": ff0, "k_walls": p["k_walls"],
            "alf": p["alf"], "bet": p["bet"],
            "ak_courant": p["ak_courant"], "scr": p["scr"],
            "k_velos": k_velos, "z_bottom": float(zpodd[0, k]),
        },
        "layers": [{"index": i, "un": float(p["un"][i]),
                    "stslop": float(p["stslop"][i]),
                    "ay": float(p["ay"][i])} for i in range(k)],
        "morph": {"xx": np.asarray(ln0["xx"]), "f": np.asarray(ln0["f"]),
                  "zo": np.asarray(ln0["zo"]), "tops": tops},
        "discharges": attach_dates(discharges),
    }

