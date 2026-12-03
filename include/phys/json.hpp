// phys_engine: мини-парсер JSON без зависимостей (для сервера).
// Поддерживает ровно то, что шлёт UI: объект со скалярными полями
// (число/строка/bool) и вложенные объекты. Не пытается быть полным
// парсером: чужой JSON с массивами/escaping'ом — ошибка парсинга.
#pragma once
#include <map>
#include <string>
#include <variant>

namespace phys::json {

// Скалярное значение: число, строка, bool или null.
using Value = std::variant<double, std::string, bool, std::nullptr_t>;

/// Разбор JSON-объекта {"k": v, ...} в карту. false — синтаксическая
/// ошибка или не-объект на верхнем уровне.
bool parseObject(const std::string& text, std::map<std::string, Value>& out);

/// Значение поля как число (bool → 0/1, строка → strtod, иначе 0).
double asNumber(const Value& v);

} // namespace phys::json
