//! PyO3-обвязка для расчётного ядра DYNGUL (обновлённая версия).
//!
//! Публичный интерфейс: `run_ov03(...)` — запуск расчёта и возврат
//! numpy-массивов всех выходов. Файлового I/O здесь нет: это забота
//! Python-слоя (`python/dyngul/io.py` и `_model.py`).

use numpy::{PyArray1, PyArray2};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

/// Декодирует `zpodd` в `Vec<Vec<f64>>` (по одному вектору на точку).
///
/// Принимаются:
/// - список/кортеж из `nn` 1D-массивов (каждый длины `k+1`);
/// - 2D-массив формы `(nn, k+1)`.
fn extract_zpodd(_py: Python, obj: &PyAny, nn: usize, k: usize) -> PyResult<Vec<Vec<f64>>> {
    // 1) Попробуем как 2D-массив
    if let Ok(arr) = obj.downcast::<PyArray2<f64>>() {
        let shape = arr.shape();
        if shape[0] != nn || shape[1] != k + 1 {
            return Err(pyo3::exceptions::PyValueError::new_err(format!(
                "zpodd 2D массив должен быть ({} x {}), получено ({}, {})",
                nn,
                k + 1,
                shape[0],
                shape[1]
            )));
        }
        let data = unsafe { arr.as_slice()? };
        let mut out = Vec::with_capacity(nn);
        for i in 0..nn {
            out.push(data[i * (k + 1)..i * (k + 1) + (k + 1)].to_vec());
        }
        return Ok(out);
    }
    // 2) Список из 1D-массивов
    let list = obj.downcast::<pyo3::types::PyList>()?;
    if list.len() != nn {
        return Err(pyo3::exceptions::PyValueError::new_err(format!(
            "zpodd список должен содержать {} элементов, получено {}",
            nn,
            list.len()
        )));
    }
    let mut out = Vec::with_capacity(nn);
    for item in list.iter() {
        let arr = item.downcast::<PyArray1<f64>>()?;
        let slice = unsafe { arr.as_slice()? };
        if slice.len() != k + 1 {
            return Err(pyo3::exceptions::PyValueError::new_err(format!(
                "каждый вектор zpodd должен иметь длину {}, получено {}",
                k + 1,
                slice.len()
            )));
        }
        out.push(slice.to_vec());
    }
    Ok(out)
}

#[pyfunction]
#[pyo3(
    signature = (
        nn, k, xx, zo, zpodd, f, stslop, un, ay, discharges, dt,
        k_walls = 0, bet = 1.0, ak_courant = 0.15, scr = 0.5,
        k_velos = 1, ff0 = 1e6, courant_mode = 0, courant_percentile = 0.0,
    )
)]
fn run_ov03(
    py: Python,
    nn: usize,
    k: usize,
    xx: numpy::PyReadonlyArray1<f64>,
    zo: numpy::PyReadonlyArray1<f64>,
    zpodd: &pyo3::PyAny,
    f: numpy::PyReadonlyArray1<f64>,
    stslop: numpy::PyReadonlyArray1<f64>,
    un: numpy::PyReadonlyArray1<f64>,
    ay: numpy::PyReadonlyArray1<f64>,
    discharges: Vec<(i32, f64)>,
    dt: f64,
    k_walls: i32,
    bet: f64,
    ak_courant: f64,
    scr: f64,
    k_velos: i32,
    ff0: f64,
    courant_mode: i32,
    courant_percentile: f64,
) -> PyResult<Py<PyDict>> {
    let xx = xx.as_slice()?.to_vec();
    let mut zo_mut: Vec<f64> = zo.as_slice()?.to_vec();
    let f = f.as_slice()?.to_vec();
    let stslop = stslop.as_slice()?.to_vec();
    let un = un.as_slice()?.to_vec();
    let ay = ay.as_slice()?.to_vec();

    let zpodd_data = extract_zpodd(py, zpodd, nn, k)?;

    let params = dyngul_core::model::ModelParams {
        k_walls,
        bet,
        alf: bet - 0.5,
        ak_courant,
        scr,
        k_velos,
        ff0,
        courant_mode,
        courant_percentile,
        ..Default::default()
    };

    let profile = dyngul_core::model::run_ov03(
        nn,
        k,
        &xx,
        &mut zo_mut,
        &zpodd_data,
        &f,
        &stslop,
        &un,
        &ay,
        &discharges,
        dt,
        &params,
    );

    // Упаковываем результат в dict из numpy-массивов
    let dict = PyDict::new(py);
    dict.set_item("zo", PyArray1::from_vec(py, profile.zo.clone()))?;
    dict.set_item("zo_w", PyArray1::from_vec(py, profile.zo_w.clone()))?;
    dict.set_item("zz00", PyArray1::from_vec(py, profile.zz00.clone()))?;
    dict.set_item("zz", PyArray1::from_vec(py, profile.zz.clone()))?;
    dict.set_item("zz_w", PyArray1::from_vec(py, profile.zz_w.clone()))?;
    dict.set_item("bbm", PyArray1::from_vec(py, profile.bbm.clone()))?;
    dict.set_item("bvv", PyArray1::from_vec(py, profile.bvv.clone()))?;
    dict.set_item("ww", PyArray1::from_vec(py, profile.ww.clone()))?;
    dict.set_item(
        "k_layer",
        PyArray1::from_vec(
            py,
            profile
                .k_layer
                .iter()
                .map(|&x| x as i64)
                .collect::<Vec<i64>>(),
        ),
    )?;
    dict.set_item(
        "nvcr",
        PyArray1::from_vec(
            py,
            profile
                .counters
                .nvcr
                .iter()
                .map(|&x| x as i64)
                .collect::<Vec<i64>>(),
        ),
    )?;
    dict.set_item(
        "nv",
        PyArray1::from_vec(
            py,
            profile
                .counters
                .nv
                .iter()
                .map(|&x| x as i64)
                .collect::<Vec<i64>>(),
        ),
    )?;
    dict.set_item(
        "n_negs",
        PyArray1::from_vec(
            py,
            profile
                .counters
                .n_negs
                .iter()
                .map(|&x| x as i64)
                .collect::<Vec<i64>>(),
        ),
    )?;
    dict.set_item("total_volume", profile.total_volume)?;

    // Годовая история расчёта: список словарей с массивами.
    let history = PyList::empty(py);
    for snap in &profile.history {
        let item = PyDict::new(py);
        item.set_item("year", snap.year)?;
        item.set_item("zo", PyArray1::from_vec(py, snap.zo.clone()))?;
        item.set_item("zo_w", PyArray1::from_vec(py, snap.zo_w.clone()))?;
        item.set_item("zz", PyArray1::from_vec(py, snap.zz.clone()))?;
        item.set_item("zz_w", PyArray1::from_vec(py, snap.zz_w.clone()))?;
        item.set_item("bbm", PyArray1::from_vec(py, snap.bbm.clone()))?;
        item.set_item("bvv", PyArray1::from_vec(py, snap.bvv.clone()))?;
        item.set_item("ww", PyArray1::from_vec(py, snap.ww.clone()))?;
        history.append(item)?;
    }
    dict.set_item("history", history)?;

    Ok(dict.into())
}

#[pymodule]
fn _core(_py: Python, m: &PyModule) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(run_ov03, m)?)?;
    Ok(())
}
