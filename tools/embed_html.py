#!/usr/bin/env python3
"""phys_engine: вшивание HTML в бинарник (генератор C++-заголовка).

tools/interactive.html → build/ui_html.hpp: массив строк с xxd-подобным
R"-литералом. Сервер (`phys_engine serve`) отдаёт этот HTML на GET / —
один исполняемый файл, ничего не ищется на диске.

Использование:
    python3 tools/embed_html.py tools/interactive.html build/ui_html.hpp
"""
import sys
from pathlib import Path


def cxx_literal(text: str) -> str:
    """C++ string-literal с редким RawString-разделителем."""
    delim = "UIHTML"
    while f'){delim}"' in text:  # разделитель не должен встречаться в тексте
        delim += "X"
    return f'R"-{delim}({text})-{delim}"'


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    src, dst = Path(sys.argv[1]), Path(sys.argv[2])
    html = src.read_text(encoding="utf-8")
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(
        "// Сгенерировано tools/embed_html.py — не редактировать вручную.\n"
        f"// Источник: {src.name} ({len(html)} байт).\n"
        "#pragma once\n"
        "#include <string>\n"
        "namespace phys::server {\n"
        "inline const std::string kUiHtml =\n"
        f"    {cxx_literal(html)};\n"
        "} // namespace phys::server\n",
        encoding="utf-8",
    )
    print(f"{dst}: {len(html)} байт из {src}")


if __name__ == "__main__":
    main()
