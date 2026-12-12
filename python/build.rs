fn main() {
    // На macOS расширение Python (cdylib) не должно линковаться с libpython:
    // символы CPython разрешаются при импорте (-undefined dynamic_lookup).
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("macos") {
        println!("cargo:rustc-link-arg=-Wl,-undefined,dynamic_lookup");
        // Обход бага ld-27106 (Xcode 27): string pool в __LINKEDIT получается
        // не выровненным на 8 байт, если таблица indirect-символов нечётной
        // длины, и dyld отказывается загружать модуль. -bind_at_load убирает
        // ленивую привязку и делает раскладку корректной.
        println!("cargo:rustc-link-arg=-Wl,-bind_at_load");
    }
}
