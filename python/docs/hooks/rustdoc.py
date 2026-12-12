"""Хук MkDocs: генерирует документацию Rust-ядра через `cargo doc` и копирует
её в итоговый ``site/rustdoc``, чтобы она была частью единого сайта.

Запускается автоматически при ``mkdocs build`` / ``mkdocs serve``.
"""

import shutil
import subprocess
from pathlib import Path


def _root() -> Path:
    """Корень репозитория (…/python/docs/hooks → вверх на 3)."""
    return Path(__file__).resolve().parents[3]


def _generate_rustdoc() -> Path:
    """Генерирует rustdoc во временный каталог и возвращает путь к его корню.

    Копировать нужно весь каталог ``doc/`` (не только ``doc/dyngul_core``), т.к.
    rustdoc раскладывает общие статические ресурсы (``static.files/``, ``crates.js``,
    ``src-files.js``, ``settings.html``, ``help.html``, ``search.index/``) рядом с
    крейтом, а HTML ссылается на них через ``../``.
    """
    root = _root()
    tmp_target = root / "target" / "rustdoc-hook"

    subprocess.run(
        [
            "cargo", "doc", "--no-deps", "--lib", "-p", "core",
            "--target-dir", str(tmp_target),
        ],
        cwd=root,
        check=True,
        capture_output=True,
    )

    doc_root = tmp_target / "doc"
    if not (doc_root / "dyngul_core").exists():
        raise FileNotFoundError(f"rustdoc не создал каталог {doc_root / 'dyngul_core'}")
    return doc_root


def on_post_build(config, **kwargs):
    """Копируем rustdoc в site/ ПОСЛЕ сборки (после очистки каталога)."""
    src = _generate_rustdoc()
    site_rustdoc = Path(config["site_dir"]).resolve() / "rustdoc"
    # Переносим весь doc/ (общие ресурсы + крейт dyngul_core).
    shutil.copytree(src, site_rustdoc, dirs_exist_ok=True)
