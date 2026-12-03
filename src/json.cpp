// phys_engine: реализация мини-парсера JSON (см. json.hpp).
#include "phys/json.hpp"
#include <cctype>
#include <cstdlib>
#include <optional>

namespace phys::json {

namespace {

struct Parser {
    const char* p;
    const char* end;
    bool ok = true;

    void ws() {
        while (p < end && std::isspace(static_cast<unsigned char>(*p))) ++p;
    }

    bool eat(char c) {
        ws();
        if (p < end && *p == c) {
            ++p;
            return true;
        }
        return false;
    }

    bool literal(const char* s) {
        ws();
        size_t n = 0;
        while (s[n]) ++n;
        if (static_cast<size_t>(end - p) < n) return false;
        for (size_t i = 0; i < n; ++i)
            if (p[i] != s[i]) return false;
        p += n;
        return true;
    }

    // Строка: только \" \\ \/ \n \t \r (достаточно для UI-строк).
    std::optional<std::string> string() {
        ws();
        if (p >= end || *p != '"') return std::nullopt;
        ++p;
        std::string out;
        while (p < end && *p != '"') {
            if (*p == '\\') {
                ++p;
                if (p >= end) return std::nullopt;
                switch (*p) {
                case '"': out += '"'; break;
                case '\\': out += '\\'; break;
                case '/': out += '/'; break;
                case 'n': out += '\n'; break;
                case 't': out += '\t'; break;
                case 'r': out += '\r'; break;
                default: return std::nullopt;
                }
            } else {
                out += *p;
            }
            ++p;
        }
        if (p >= end) return std::nullopt; // нет закрывающей кавычки
        ++p; // '"'
        return out;
    }

    std::optional<double> number() {
        ws();
        char* numEnd = nullptr;
        const double v = std::strtod(p, &numEnd);
        if (numEnd == p) return std::nullopt;
        p = numEnd;
        return v;
    }

    // Скаляр: число | строка | true | false | null.
    bool scalar(Value& out) {
        ws();
        if (p < end && *p == '"') {
            auto s = string();
            if (!s) return false;
            out = *s;
            return true;
        }
        if (literal("true")) { out = true; return true; }
        if (literal("false")) { out = false; return true; }
        if (literal("null")) { out = nullptr; return true; }
        auto n = number();
        if (!n) return false;
        out = *n;
        return true;
    }
};

} // namespace

bool parseObject(const std::string& text, std::map<std::string, Value>& out) {
    Parser ps{text.data(), text.data() + text.size()};
    if (!ps.eat('{')) return false;
    out.clear();

    ps.ws();
    if (ps.eat('}')) return true; // пустой объект

    while (true) {
        auto key = ps.string();
        if (!key) return false;
        if (!ps.eat(':')) return false;
        Value v;
        if (!ps.scalar(v)) return false;
        out[*key] = v;
        if (ps.eat(',')) continue;
        if (ps.eat('}')) return true;
        return false;
    }
}

double asNumber(const Value& v) {
    if (const double* d = std::get_if<double>(&v)) return *d;
    if (const bool* b = std::get_if<bool>(&v)) return *b ? 1.0 : 0.0;
    if (const std::string* s = std::get_if<std::string>(&v))
        return std::atof(s->c_str());
    return 0.0;
}

} // namespace phys::json
