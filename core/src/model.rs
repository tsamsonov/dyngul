//! Чистое расчётное ядро модели овражной эрозии DYNGUL.
//!
//! Реализует обновлённую (2025, `DINGULx10.f90`) версию модели Сидорчука.
//! По сравнению с исходной версией (`gully erosion model.f90`) здесь учтены:
//!
//! 1. **Единицы расхода.** Вводной расход `qf` — абсолютный, м³/с.
//!    Специфический расход вычисляется как `qf / ff0`, где `ff0` — площадь
//!    водосбора гидропоста, м² (ранее ошибочно использовался `qf / 1000`).
//! 2. **Эмпирические формулы сечения.** Глубина `hh = 0.21 * q0^0.3`,
//!    ширина потока `bb = 3.4 * q0^0.45` (ранее `0.52 * q0^0.45` и `3.0 * q0^0.4`).
//! 3. **Геометрия обрушения откосов.** Угол откоса `sts` задаётся в радианах,
//!    в расчётном уравнении используется `tan(sts)` (ранее ошибочно `atan(sts)`).
//! 4. **Смена слоя породы.** Свойства текущего слоя породы пересчитываются
//!    после каждого эпизода размыва (ранее — один раз в день, до размыва).
//!    Для однослойного случая (`k == 1`) свойства назначаются явно — ранее
//!    слой вообще не находились и эрозия не происходила.
//! 5. **Схема эрозии.** Предиктор на полшага по времени + корректор на шаг
//!    с явной аппроксимацией интенсивности `az*q`. Значения вреза/боковой
//!    эрозии сначала рассчитываются для всех узлов, затем применяются синхронно.
//!    Учёт ограничения отрицательного уклона: врез не может превысить
//!    превышение соседней вершины (`|vr| <= 0.95 * (zo[i]-zo[i-1])`).
//! 6. **Критический уклон порога.** Порог `Scr` параметризуется
//!    (ранее захардкожен 0.5). Для скорости на пороге используется текущая
//!    скорость `v(i)` (ранее ошибочно соседняя `v(i-1)`).
//! 7. **Методы скорости.** Три варианта: расчётный, Шези–Маннинга по уклону
//!    и Шези–Маннинга с расходом. Для последних двух скорость пересчитывается
//!    на каждом малом шаге после осадки дна.
//! 8. **Ширина дна.** В начале каждого дня ширина дна `bbm` и верха `bvv`
//!    «подтягиваются» до ширины потока (поток занимает всё дно).
//! 9. **Опасность обвалов откосов.** Выполняется по дню (`k_walls = 0`)
//!    или по году (`k_walls = 1`). Различаются значения `zo` (после размыва)
//!    и `zo_w` (после обвалов).
//! 10. **Диагностика.** Отслеживаются: `nvcr` (критические уклоны),
//!     `nv` (скорость ниже критической), `n_negs` (срабатывания ограничения
//!     отрицательного уклона), `k_layer` (текущий слой породы).
//!
//! Не зависит от Python или других внешних интерфейсов.

/// Счётчики диагностических событий по всем узлам.
#[derive(Debug, Clone, Default)]
pub struct Counters {
    /// Число срабатываний критического уклона (на порогах).
    pub nvcr: Vec<usize>,
    /// Число шагов, когда скорость была ниже критической.
    pub nv: Vec<usize>,
    /// Число срабатываний ограничения отрицательного уклона.
    pub n_negs: Vec<usize>,
}

/// Параметры модели DYNGUL (обновлённая версия).
///
/// Значения по умолчанию соответствуют типичному выбору из `DINGULx10.f90`.
/// Все числовые параметры можно переопределить при построении модели.
#[derive(Debug, Clone)]
pub struct ModelParams {
    /// 0 — обрушение откосов считается после каждого дня (по умолчанию);
    /// 1 — только раз в год.
    pub k_walls: i32,
    /// Коэффициент сетки (0 < bet <= 1).
    pub bet: f64,
    /// Коэффициент сетки. В оригинале `alf = bet - 0.5`.
    pub alf: f64,
    /// Коэффициент для расчёта критического временного шага (Courant).
    pub ak_courant: f64,
    /// Способ выбора шага по Куранту:
    /// 0 — как в `DINGULx10.f90` (только по первому узлу профиля);
    /// 1 — по перцентилю распределения `dx/(az*q)` по узлам (см.
    ///     `courant_percentile`).
    pub courant_mode: i32,
    /// Перцентиль (0..100) для `courant_mode == 1`:
    /// 0 — минимум (самый «быстрый» узел — консервативно, самый мелкий шаг);
    /// 50 — медиана; 100 — максимум (самый крупный шаг).
    pub courant_percentile: f64,
    /// Критический уклон на порогах (рад). Если уклон превышает это значение,
    /// скорость приводится к критической для жёсткого уступа.
    pub scr: f64,
    /// Индекс первой точки, по которой выводится результат (1-based, инклюзивно).
    pub m1: i32,
    /// Индекс последней точки, по которой выводится результат (1-based, инклюзивно).
    pub m2: i32,
    /// Метод расчёта скорости:
    /// 1 — расчётная `q0/(bb*hh)`;
    /// 2 — Шези–Маннинг по уклону `sqrt(dz)*hh^(2/3)/0.06`;
    /// 3 — Шези–Маннинг + расход `((sqrt(dz)/0.06)^(3/5))*((q0/bb)^(2/5))`.
    pub k_velos: i32,
    /// Начальный год (для определения годовых срезок в выводе).
    pub nyear0: i32,
    /// Площадь водосбора гидропоста, м². Используется для перевода
    /// абсолютного расхода в слой стока.
    pub ff0: f64,
}

impl Default for ModelParams {
    fn default() -> Self {
        Self {
            k_walls: 0,
            bet: 1.0,
            // alf = bet - 0.5
            alf: 0.5,
            ak_courant: 0.15,
            courant_mode: 0,
            courant_percentile: 0.0,
            scr: 0.5,
            m1: 1,
            m2: 0, // 0 означает «по умолчанию — все точки»
            k_velos: 1,
            nyear0: 1500,
            ff0: 1e6, // безопасный дефолт; обязательно переопределить
        }
    }
}

/// Годовой срез состояния модели.
///
/// Используется для построения многолетней истории расчёта (по одному срезу
/// на каждый год, в котором были паводки). Индексы всех векторов совпадают
/// с `xx` (0-based).
#[derive(Debug, Clone)]
pub struct YearSnapshot {
    /// Год, к концу которого относится срез.
    pub year: i32,
    /// Отметка дна после размыва, м.
    pub zo: Vec<f64>,
    /// Отметка дна после обвалов откосов, м.
    pub zo_w: Vec<f64>,
    /// Глубина оврага после размыва, `zz = zz00 - zo`, м.
    pub zz: Vec<f64>,
    /// Глубина оврага после обвалов, `zz_w = zz00 - zo_w`, м.
    pub zz_w: Vec<f64>,
    /// Ширина дна, м.
    pub bbm: Vec<f64>,
    /// Ширина верха, м.
    pub bvv: Vec<f64>,
    /// Накопленная площадь размыва сечения (согласована с шириной дна), м².
    pub ww: Vec<f64>,
}

/// Выходные срезы модели: профиль, ширина, объёмы, диагностические счётчики.
///
/// Индексы всех векторов совпадают с `xx` (0-based).
#[derive(Debug, Clone)]
pub struct Profile {
    /// Отметка дна после размыва (до обвалов откосов), м.
    pub zo: Vec<f64>,
    /// Отметка дна после обвалов откосов, м.
    pub zo_w: Vec<f64>,
    /// Начальная (перманентная) отметка дна, м.
    pub zz00: Vec<f64>,
    /// Глубина оврага после размыва, `zz = zz00 - zo`, м.
    pub zz: Vec<f64>,
    /// Глубина оврага после обвалов, `zz_w = zz00 - zo_w`, м.
    pub zz_w: Vec<f64>,
    /// Ширина дна, м.
    pub bbm: Vec<f64>,
    /// Ширина верха, м.
    pub bvv: Vec<f64>,
    /// Накопленная площадь размыва сечения (согласована с шириной дна), м².
    pub ww: Vec<f64>,
    /// Индекс текущего слоя грунта (1-based).
    pub k_layer: Vec<usize>,
    /// Счётчики: nvcr, nv, n_negs.
    pub counters: Counters,
    /// Суммарный объём размыва за весь расчёт, м³.
    pub total_volume: f64,
    /// Годовая история состояния (по одному срезу на год с паводками).
    pub history: Vec<YearSnapshot>,
}

impl Profile {
    /// Глубина оврага в точке `i` (0-based) после размыва.
    pub fn incision(&self, i: usize) -> f64 {
        self.zz[i]
    }
}

/// Находит эрозионные свойства слоя породы по текущей отметке дна.
///
/// `zpodd` — высоты **верхов** слоёв, `zpodd[i][j]` — отметка верха слоя `j`
/// (0-based, `j = 0..k`). Верхняя граница — `zpodd[i][0]`, нижняя (дно
/// последнего слоя) — `zpodd[i][k]` (обязательно задать, обычно `zo(1) - 100`).
///
/// Выбранный слой `l` (0-based) удовлетворяет: `zpodd[i][l+1] < zo[i] <= zpodd[i][l]`.
///
/// Заполняет:
/// - `az[i]`  — коэффициент эродируемости слоя,
/// - `wn[i]`  — критическая скорость,
/// - `sts[i]` — угол откоса (рад),
/// - `k_layer[i]` — индекс слоя (1-based), 0, если слой не найден.
///
/// Если слой не найден (дно ниже всех слоёв или выше всех), значения
/// не изменяются, а `k_layer[i] = 0`.
pub fn find_layer_properties(
    nn: usize,
    k: usize,
    un: &[f64],
    wn: &mut [f64],
    az: &mut [f64],
    ay: &[f64],
    zo: &[f64],
    zpodd: &[Vec<f64>],
    stslop: &[f64],
    sts: &mut [f64],
    k_layer: &mut [usize],
) {
    debug_assert!(zpodd.len() >= k + 1, "zpodd must have k+1 boundaries");
    for i in 0..nn {
        let lzo = (zo[i] * 1000.0).round() as i64;
        for l in 0..k {
            // lzp1 = верх слоя l, lzp2 = верх слоя l+1 (ниже)
            let lzp1 = (zpodd[i][l] * 1000.0).round() as i64;
            let lzp2 = (zpodd[i][l + 1] * 1000.0).round() as i64;
            if lzo > lzp2 && lzo <= lzp1 {
                az[i] = ay[l];
                wn[i] = un[l];
                sts[i] = stslop[l];
                k_layer[i] = l + 1; // 1-based
                break;
            }
        }
    }
}

/// Преобразование поперечного сечения оврага (обрушение откосов).
///
/// Для каждой точки `i`:
///   `tf = tan(sts[i])`,
///   `zf = bbm[i] * tf / 2`,
///   `zk = zf^2 + ww[i] * tf`,
///   `zg = -zf + sqrt(zk)`,
///   `bvv[i] = bbm[i] + 2 * zg / tf`,
///   `zo_w[i] = zz00[i] - zg`.
///
/// В отличие от старой версии здесь:
/// - используется `tan` (угол `sts` — в радианах),
/// - цикл идёт по всем узлам `i = 0..nn`,
/// - результат пишется в отдельный массив `zo_w`, исходный `zo` не затрагивается,
/// - `ww` согласуется с текущей шириной дна: если русло расширилось, площадь
///   сечения пересчитывается так, чтобы ранее достигнутая глубина не уменьшалась.
///
/// Врезания, меньшие или равные нулю, не вызывают обрушения (условие `zk < 0`).
pub fn walls_transformation(
    nn: usize,
    bbm: &[f64],
    bvv: &mut [f64],
    ww: &mut [f64],
    sts: &[f64],
    zz00: &[f64],
    zo_w: &mut [f64],
) {
    for i in 0..nn {
        let sk = sts[i];
        if sk.abs() < 1e-12 {
            // нулевой угол — откос не может быть построён; оставляем zo_w = zz00
            zo_w[i] = zz00[i];
            continue;
        }
        let tf = sk.tan();
        let zf = bbm[i] * tf / 2.0;

        // Глубина до текущего преобразования. Ширина дна могла увеличиться
        // (bbm «подтягивается» до ширины потока), поэтому прежняя площадь
        // размыва может уже не обеспечивать прежнюю глубину. Дополняем ww
        // до площади, соответствующей этой глубине при новой ширине:
        //   S = bbm * z + z^2 / tf.
        let prev_zg = (zz00[i] - zo_w[i]).max(0.0);
        let area_for_prev = bbm[i] * prev_zg + prev_zg * prev_zg / tf;
        if ww[i] < area_for_prev {
            ww[i] = area_for_prev;
        }

        let wk = ww[i];
        let zk = zf * zf + wk * tf;
        if zk < 0.0 {
            // нет объёма выноса — обрушения нет
            bvv[i] = bbm[i];
            zo_w[i] = zz00[i];
            continue;
        }
        let zg = -zf + zk.sqrt();
        bvv[i] = bbm[i] + 2.0 * zg / tf;
        zo_w[i] = zz00[i] - zg;
    }
}

/// Вспомогательная: расчёт скорости по выбранному методу.
#[inline]
fn compute_velocity(k_velos: i32, dz: f64, hh: f64, q0: f64, bb: f64) -> f64 {
    match k_velos {
        2 => (dz.sqrt() * hh.powf(2.0 / 3.0)) / 0.06,
        3 => ((dz.sqrt() / 0.06).powf(3.0 / 5.0)) * ((q0 / bb).powf(2.0 / 5.0)),
        _ => q0 / (bb * hh.max(1e-12)), // k_velos == 1 или дефолт
    }
}

/// Создаёт снимок годового состояния по текущим полям модели.
#[allow(clippy::too_many_arguments)]
fn make_snapshot(
    year: i32,
    zo: &[f64],
    zo_w: &[f64],
    zz: &[f64],
    zz_w: &[f64],
    bbm: &[f64],
    bvv: &[f64],
    ww: &[f64],
) -> YearSnapshot {
    YearSnapshot {
        year,
        zo: zo.to_vec(),
        zo_w: zo_w.to_vec(),
        zz: zz.to_vec(),
        zz_w: zz_w.to_vec(),
        bbm: bbm.to_vec(),
        bvv: bvv.to_vec(),
        ww: ww.to_vec(),
    }
}

/// Главная процедура расчёта эрозии (обновлённая версия).
///
/// # Аргументы
/// * `nn` — число точек профиля.
/// * `k` — число слоёв грунта.
/// * `xx` — абсциссы точек, м. (по сути это расстояния вдоль линии профиля)
/// * `zo` — начальная отметка дна (!изменяется в процессе расчетов!).
/// * `zpodd` — высоты верхов слоёв; `zpodd[i].len() == k + 1`.
/// * `f` — площадь водосбора, приходящаяся на точку, м².
/// * `stslop` — углы откоса слоёв, рад.
/// * `un` — критические скорости для слоёв, м/с.
/// * `ay` — коэффициенты эродируемости слоёв.
/// * `discharges` — последовательность `(год, расход м³/с)`.
/// * `dt` — базовый временной шаг, с (обычно 86400 для суточного шага).
/// * `params` — параметры модели (см. [`ModelParams`]).
///
/// # Возврат
/// Итоговый [`Profile`] со всеми срезами и счётчиками.
///
/// # Примечание о временном шаге
/// Как и в оригинале, базовый `dt` делится на `nt` подшагов (Courant),
/// где `nt = int(dt / (ak_courant * dx[0] / (az[0] * q[0])))`.
#[allow(clippy::too_many_arguments)]
pub fn run_ov03(
    nn: usize,
    k: usize,
    xx: &[f64],
    zo: &mut [f64],
    zpodd: &[Vec<f64>],
    f: &[f64],
    stslop: &[f64],
    un: &[f64],
    ay: &[f64],
    discharges: &[(i32, f64)],
    dt: f64,
    params: &ModelParams,
) -> Profile {
    assert!(nn >= 3, "need at least 3 points");
    assert!(k >= 1, "need at least 1 layer");
    assert!(zpodd.len() >= k + 1, "zpodd must have k+1 boundaries");
    assert!(
        params.bet > 0.0 && params.bet <= 1.0,
        "bet must be in (0, 1]"
    );
    let n1 = nn - 1;

    // --- локальные поля ---
    let mut v = vec![0.0f64; nn];
    let mut wn = vec![0.0f64; nn];
    let mut az = vec![0.0f64; nn];
    let mut sts = vec![0.0f64; nn];
    let mut k_layer = vec![0usize; nn];
    let mut bbm = vec![0.3f64; nn];
    let mut bvv = vec![0.3f64; nn];
    let mut zz = vec![0.0f64; nn];
    let mut zz_w = vec![0.0f64; nn];
    let zz00: Vec<f64> = zo.to_vec();
    let mut zo_w: Vec<f64> = zo.to_vec();
    let mut q = vec![0.0f64; nn];
    let mut q0 = vec![0.0f64; nn];
    let mut hh = vec![0.0f64; nn];
    let mut bb = vec![0.0f64; nn];
    let mut dz = vec![0.0f64; nn];
    let mut dx = vec![0.0f64; nn];
    let mut ww = vec![0.0f64; nn];
    let mut vr_arr = vec![0.0f64; nn];
    let mut br_arr = vec![0.0f64; nn];
    let mut counters = Counters {
        nvcr: vec![0usize; nn],
        nv: vec![0usize; nn],
        n_negs: vec![0usize; nn],
    };

    let mut w00 = 0.0f64;

    for i in 0..n1 {
        dx[i] = xx[i + 1] - xx[i];
    }
    dx[n1] = dx[n1 - 1];

    // Начальные уклоны дна
    for i in 1..nn {
        dz[i] = (zo[i] - zo[i - 1]) / dx[i];
        if dz[i] <= 1e-5 {
            dz[i] = 1e-5;
        }
    }
    dz[0] = dz[1];

    let ntime = discharges.len();
    // Если известен первый год расчёта, не создаём искусственную границу года
    // (иначе состояние сбрасывалось бы перед самым первым паводком).
    let mut nyear0 = discharges.first().map(|d| d.0).unwrap_or(params.nyear0);
    let mut history: Vec<YearSnapshot> = Vec::new();

    // --- Главный цикл по паводкам ---
    for jj in 0..ntime {
        let (nyear, qf) = discharges[jj];

        // --- Граница года (до обработки первого паводка нового года) ---
        if nyear != nyear0 {
            if params.k_walls == 1 {
                // годовое обрушение
                walls_transformation(nn, &bbm, &mut bvv, &mut ww, &sts, &zz00, &mut zo_w);
                for i in 0..nn {
                    zz[i] = zz00[i] - zo[i];
                    zz_w[i] = zz00[i] - zo_w[i];
                    zo[i] = zo_w[i];
                }
            }

            // Сохраняем срез завершившегося года (после возможных годовых обвалов)
            for i in 0..nn {
                zz[i] = zz00[i] - zo[i];
                zz_w[i] = zz00[i] - zo_w[i];
            }
            history.push(make_snapshot(
                nyear0, zo, &zo_w, &zz, &zz_w, &bbm, &bvv, &ww,
            ));

            nyear0 = nyear;
            // Сброс счётчиков
            for i in 1..nn {
                zo[i] = zo_w[i];
                counters.nvcr[i] = 0;
                counters.nv[i] = 0;
                counters.n_negs[i] = 0;
            }
        }

        if qf <= 0.0 {
            continue; // без расхода — размыва нет
        }
        let qmm0 = qf / params.ff0;

        // Гидравлические характеристики вдоль профиля
        for i in 0..nn {
            q0[i] = qmm0 * f[i];
            if q0[i] <= 1e-36 {
                continue;
            }
            hh[i] = 0.21 * q0[i].powf(0.3);
            bb[i] = 3.4 * q0[i].powf(0.45);
            if bb[i] <= 0.0 {
                bb[i] = 0.3;
            }
            // Ширина дна/верха «подтягивается» до ширины потока
            if bbm[i] <= bb[i] {
                bbm[i] = bb[i];
            }
            if bvv[i] <= bbm[i] {
                bvv[i] = bbm[i];
            }
            v[i] = compute_velocity(params.k_velos, dz[i], hh[i], q0[i], bb[i]);

            // Критическая скорость на пороге
            if dz[i] >= params.scr {
                let d0 = hh[i];
                let h0 = d0 + v[i] * v[i] / 19.62;
                let vcr = 0.45 * (19.62 * h0).sqrt();
                if v[i] <= vcr {
                    v[i] = vcr;
                }
                counters.nvcr[i] += 1;
            }
            q[i] = q0[i] / bb[i];
        }

        // Свойства слоя породы
        if k == 1 {
            for i in 0..nn {
                az[i] = ay[0];
                wn[i] = un[0];
                sts[i] = stslop[0];
                k_layer[i] = 1;
            }
        } else {
            find_layer_properties(
                nn,
                k,
                un,
                &mut wn,
                &mut az,
                ay,
                zo,
                zpodd,
                stslop,
                &mut sts,
                &mut k_layer,
            );
        }

        // Критический временной шаг (Курант). Режим задаётся параметром:
        //   0 — как в DINGULx10.f90: только по первому узлу профиля;
        //   1 — по перцентилю распределения dx/(az*q) по узлам
        //       (0 — минимум = самый мелкий шаг, 100 — максимум).
        let ttt = if params.courant_mode == 0 {
            if az[0].abs() > 1e-12 && q[0].abs() > 1e-12 {
                params.ak_courant * dx[0] / (az[0] * q[0])
            } else {
                dt
            }
        } else {
            let mut vals: Vec<f64> = Vec::with_capacity(nn);
            for i in 0..nn {
                let aq = az[i] * q[i];
                if aq > 1e-12 && dx[i] > 0.0 {
                    vals.push(dx[i] / aq);
                }
            }
            if vals.is_empty() {
                dt
            } else {
                vals.sort_by(|a, b| a.total_cmp(b));
                let p = params.courant_percentile.clamp(0.0, 100.0);
                let idx = (((p / 100.0) * (vals.len() - 1) as f64).round()) as usize;
                params.ak_courant * vals[idx]
            }
        };
        let mut nt = (dt / ttt.max(1e-12)) as usize;
        if nt < 1 {
            nt = 1;
        }

        // Сброс локальных полей шага
        for i in 0..nn {
            vr_arr[i] = 0.0;
            br_arr[i] = 0.0;
        }
        // ww НЕ сбрасывается: это накопленная площадь размыва, по которой
        // считается обрушение откосов (иначе дно возвращалось бы вверх).

        // --- Цикл по малым шагам dt0 ---
        for _i11 in 0..nt {
            let dt0 = dt / nt as f64;
            // 1) Расчёт вреза и боковой эрозии для всех узлов.
            // Верхняя граница nn-2 (не включая): для узла i нужен i+2,
            // хвостовые узлы обрабатываются отдельно (vr(n1), vr(nn)).
            for i in 1..(nn - 2) {
                let si = dt0 / dx[i];
                if q0[i] <= 1e-36 {
                    continue;
                }
                // Пересчёт скорости для методов 2/3 (по актуальному уклону)
                if params.k_velos == 2 || params.k_velos == 3 {
                    v[i] = compute_velocity(params.k_velos, dz[i], hh[i], q0[i], bb[i]);
                }
                if v[i] <= wn[i] {
                    counters.nv[i] += 1;
                    continue;
                }

                // На пороге используем коэффициент эродируемости текущего узла
                // (в оригинале az(i-1)=az(i+1)=az(i+2)=az(i))
                let aqi2 = (az[i - 1] * q[i - 1] + az[i] * q[i]) / 2.0;
                let aqi3 = (az[i] * q[i] + az[i + 1] * q[i + 1]) / 2.0;
                let aqi4 = (az[i + 1] * q[i + 1] + az[i + 2] * q[i + 2]) / 2.0;

                // Запрет отрицательного уклона (выравнивание, а не пропуск)
                if zo[i] <= zo[i - 1] {
                    zo[i] = zo[i - 1];
                }

                // Предиктор на полшага по времени
                let aoi2 = (1.0 - params.bet) * zo[i - 1] + params.bet * zo[i]
                    - params.alf * si * (zo[i] * aqi3 - zo[i - 1] * aqi2) / 2.0;
                let aoi3 = (1.0 - params.bet) * zo[i] + params.bet * zo[i + 1]
                    - params.alf * si * (zo[i + 1] * aqi4 - zo[i] * aqi3) / 2.0;

                // Корректор на полный шаг
                let xx0 = (params.alf - params.bet) * zo[i + 1] * aqi4
                    + (2.0 * params.bet - 1.0) * zo[i] * aqi3
                    + (1.0 - params.alf - params.bet) * zo[i - 1] * aqi2
                    + aoi3 * aqi3
                    - aoi2 * aqi2;
                let mut vr0 = -si * xx0 / (2.0 * params.alf);

                // Ограничение: врез не может превысить превышение над соседней вершиной
                if vr0.abs() > (zo[i] - zo[i - 1]) {
                    vr0 = -0.95 * (zo[i] - zo[i - 1]);
                    counters.n_negs[i] += 1;
                }
                if vr0 >= 0.0 {
                    vr0 = 0.0;
                }
                vr_arr[i] = vr0;

                // Боковая (береговая) эрозия — расширение дна
                let bm = bbm[i] / bb[i];
                let br0 = if bm <= 10.0 {
                    -vr0 * hh[i] * 0.22 / bb[i]
                } else if bm <= 20.0 {
                    -vr0 * hh[i] * 2.2 / bbm[i]
                } else {
                    0.0
                };
                br_arr[i] = br0;

                // Локальный объём выноса
                let w = -(vr0 * bb[i]) - (br0 * vr0 * 2.0);
                ww[i] += w;
                w00 += w * dx[i];
            }
            // Хвостовые узлы: vr(n1)=vr(n1-1), vr(nn)=vr(n1)
            // (индексы 1-based в оригинале → 0-based: vr[nn-2]=vr[nn-3], vr[nn-1]=vr[nn-2])
            // Порядок важен: сначала n1 (nn-2), потом nn (nn-1)
            let last_inner = nn - 3; // 0-based индекс последнего рассчитанного узла
            vr_arr[nn - 2] = vr_arr[last_inner];
            br_arr[nn - 2] = br_arr[last_inner];
            vr_arr[nn - 1] = vr_arr[nn - 2];
            br_arr[nn - 1] = br_arr[nn - 2];

            // 2) Применение результатов: обновляем zo и bbm синхронно
            for i in 1..nn {
                zo[i] += vr_arr[i];
                bbm[i] += br_arr[i];
                vr_arr[i] = 0.0;
                br_arr[i] = 0.0;
                if bbm[i] < bb[i] {
                    bbm[i] = bb[i];
                }
                // Обновляем уклон дна
                dz[i] = (zo[i] - zo[i - 1]) / dx[i];
                if dz[i] <= 1e-5 {
                    dz[i] = 1e-5;
                }
            }
            bbm[0] = bbm[1];
            dz[0] = dz[1];

            // 3) Обновление свойств слоя (если дно опустилось в новый слой)
            if k > 1 {
                find_layer_properties(
                    nn,
                    k,
                    un,
                    &mut wn,
                    &mut az,
                    ay,
                    zo,
                    zpodd,
                    stslop,
                    &mut sts,
                    &mut k_layer,
                );
            }
        }

        // --- Обрушение откосов ---
        if params.k_walls == 0 {
            // ежедневное
            walls_transformation(nn, &bbm, &mut bvv, &mut ww, &sts, &zz00, &mut zo_w);
            for i in 0..nn {
                zz[i] = zz00[i] - zo[i];
                zz_w[i] = zz00[i] - zo_w[i];
                zo[i] = zo_w[i];
            }
        }

        // (граница года обработана в начале итерации, до первого паводка года)
    }

    // Финальный срез
    for i in 0..nn {
        zz[i] = zz00[i] - zo[i];
        zz_w[i] = zz00[i] - zo_w[i];
    }
    // Последний год в истории
    history.push(make_snapshot(
        nyear0, zo, &zo_w, &zz, &zz_w, &bbm, &bvv, &ww,
    ));

    Profile {
        zo: zo.to_vec(),
        zo_w,
        zz00,
        zz,
        zz_w,
        bbm,
        bvv,
        ww,
        k_layer,
        counters,
        total_volume: w00,
        history,
    }
}


// ТЕСТЫ

#[cfg(test)]
mod tests {
    use super::*;

    fn setup(nn: usize, k: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<Vec<f64>>) {
        let xx: Vec<f64> = (0..nn).map(|i| i as f64).collect();
        let zo: Vec<f64> = xx.iter().map(|x| 100.0 + 0.2 * x).collect();
        let f: Vec<f64> = (0..nn).map(|i| 1000.0 + 500.0 * i as f64).collect();
        let zpodd: Vec<Vec<f64>> = zo
            .iter()
            .map(|z| {
                if k == 1 {
                    vec![z + 0.3, z - 100.0]
                } else {
                    vec![z + 0.3, z - 0.5, z - 100.0]
                }
            })
            .collect();
        (xx, zo, f, zpodd)
    }

    fn params() -> ModelParams {
        ModelParams {
            bet: 1.0,
            alf: 0.5,
            ak_courant: 0.15,
            scr: 0.5,
            k_velos: 1,
            ff0: 1e6,
            ..Default::default()
        }
    }

    #[test]
    fn single_layer_multi_year_history() {
        let nn = 20;
        let k = 1;
        let (xx, mut zo, f, zpodd) = setup(nn, k);
        let un = vec![0.1];
        let stslop = vec![50.0_f64.to_radians()];
        let ay = vec![0.003];
        let discharges = vec![(2000, 5.0), (2000, 3.0), (2001, 2.0), (2002, 1.0)];

        let p = run_ov03(
            nn,
            k,
            &xx,
            &mut zo,
            &zpodd,
            &f,
            &stslop,
            &un,
            &ay,
            &discharges,
            3600.0,
            &params(),
        );

        assert_eq!(p.history.len(), 3);
        assert_eq!(
            p.history.iter().map(|h| h.year).collect::<Vec<_>>(),
            vec![2000, 2001, 2002]
        );
        assert!(p.zo.iter().all(|v| v.is_finite()));
        assert!(p.bbm.iter().all(|v| v.is_finite()));
        assert!(p.total_volume >= 0.0);
        // Дно не может подняться выше начального, а врез должен быть неотрицательным.
        for (z0, z) in p.zz00.iter().zip(p.zo.iter()) {
            assert!(*z <= z0 + 1e-9);
        }
        assert!(p.zz.iter().all(|v| *v >= -1e-9));
        // Многолетний врез накапливается: годовые срезы не уменьшаются.
        for pair in p.history.windows(2) {
            for (a, b) in pair[0].zz_w.iter().zip(pair[1].zz_w.iter()) {
                assert!(*b >= *a - 1e-9);
            }
            let sum_a: f64 = pair[0].zz_w.iter().sum();
            let sum_b: f64 = pair[1].zz_w.iter().sum();
            assert!(
                sum_b > sum_a + 1e-9,
                "год {}: врез не вырос ({sum_a} -> {sum_b})",
                pair[1].year
            );
            for (a, b) in pair[0].ww.iter().zip(pair[1].ww.iter()) {
                assert!(*b >= *a - 1e-12, "накопленная площадь размыва уменьшилась");
            }
        }
    }

    #[test]
    fn two_layers_do_not_panic() {
        let nn = 15;
        let k = 2;
        let (xx, mut zo, f, zpodd) = setup(nn, k);
        let un = vec![0.1, 0.0];
        let stslop = vec![50.0_f64.to_radians(), 0.0];
        let ay = vec![0.003, 0.0];
        let discharges = vec![(2010, 10.0), (2011, 3.0)];

        let p = run_ov03(
            nn,
            k,
            &xx,
            &mut zo,
            &zpodd,
            &f,
            &stslop,
            &un,
            &ay,
            &discharges,
            3600.0,
            &params(),
        );
        assert_eq!(p.history.len(), 2);
        assert!(p.zo.iter().all(|v| v.is_finite()));
        assert!(p.k_layer.iter().all(|l| *l >= 1));
    }

    #[test]
    fn yearly_walls_mode_runs() {
        let nn = 12;
        let k = 1;
        let (xx, mut zo, f, zpodd) = setup(nn, k);
        let un = vec![0.1];
        let stslop = vec![50.0_f64.to_radians()];
        let ay = vec![0.003];
        let discharges = vec![(2020, 4.0), (2021, 4.0)];
        let p = run_ov03(
            nn,
            k,
            &xx,
            &mut zo,
            &zpodd,
            &f,
            &stslop,
            &un,
            &ay,
            &discharges,
            3600.0,
            &ModelParams {
                k_walls: 1,
                ..params()
            },
        );
        assert_eq!(p.history.len(), 2);
        assert!(p.zo_w.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn widening_does_not_raise_bed() {
        let zz00 = vec![100.0];
        let sts = vec![50.0_f64.to_radians()];
        let mut bbm = vec![0.3];
        let mut bvv = vec![0.3];
        let mut ww = vec![0.0];
        let mut zo_w = zz00.clone();

        // Небольшой размыв при узком дне.
        ww[0] = 0.5;
        walls_transformation(1, &bbm, &mut bvv, &mut ww, &sts, &zz00, &mut zo_w);
        let z_narrow = zo_w[0];

        // Дно расширилось, площадь размыва прежняя: глубина не должна уменьшиться.
        bbm[0] = 1.2;
        walls_transformation(1, &bbm, &mut bvv, &mut ww, &sts, &zz00, &mut zo_w);
        assert!(
            zo_w[0] <= z_narrow + 1e-12,
            "дно поднялось при расширении русла: {} -> {}",
            z_narrow,
            zo_w[0]
        );
        assert!(
            ww[0] >= 0.5,
            "площадь сечения не была согласована с шириной"
        );
    }

    #[test]
    fn find_layer_properties_picks_correct_layer() {
        let nn = 3;
        let zo = vec![99.0, 99.5, 100.0];
        let zpodd = vec![
            vec![100.3, 99.0, 0.0],
            vec![100.3, 99.0, 0.0],
            vec![100.3, 99.0, 0.0],
        ];
        let un = vec![0.1, 0.2];
        let ay = vec![0.003, 0.004];
        let stslop = vec![0.5, 0.6];
        let mut wn = vec![0.0; nn];
        let mut az = vec![0.0; nn];
        let mut sts = vec![0.0; nn];
        let mut k_layer = vec![0usize; nn];
        find_layer_properties(
            nn,
            2,
            &un,
            &mut wn,
            &mut az,
            &ay,
            &zo,
            &zpodd,
            &stslop,
            &mut sts,
            &mut k_layer,
        );
        assert_eq!(k_layer, vec![2, 1, 1]);
        assert_eq!(az, vec![0.004, 0.003, 0.003]);
    }
}
