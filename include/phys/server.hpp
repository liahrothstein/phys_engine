// phys_engine: встроенный HTTP-сервер интерактивного UI.
// Раздаёт HTML (собирается в бинарник на этапе сборки из
// tools/interactive.html через embed_html.py) и обрабатывает
// POST /simulate {"scene": "...", "p.<параметр>": число} —
// физику считает то же ядро, что в demo/export/MP4.
#pragma once
#include <string>

namespace phys::server {

/// Запускает сервер на 127.0.0.1:port (port=0 — свободный порт на выбор
/// системы) и печатает в консоль фактический адрес UI. Блокируется до
/// Ctrl+C. Коды возврата: 0 — штатно, 1 — ошибка сокета.
int run(int port, const std::string& html);

} // namespace phys::server
