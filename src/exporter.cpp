// physengine: экспорт траекторий сцены в JSON (см. exporter.hpp).
#include "phys/exporter.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

namespace phys {

namespace {
// Достаточная точность для гладкой интерполяции, без лишних знаков
// (поток уходит в браузер, размер имеет значение).
void pf(std::string& out, double v) {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%.6f", v);
    out += buf;
}

// Экранирование строки для JSON-литерала (\", \\, управляющие).
std::string esc(const std::string& s) {
    std::string out;
    out.reserve(s.size() + 8);
    for (char c : s) {
        switch (c) {
        case '"': out += "\\\""; break;
        case '\\': out += "\\\\"; break;
        case '\n': out += "\\n"; break;
        case '\t': out += "\\t"; break;
        case '\r': out += "\\r"; break;
        default: out += c;
        }
    }
    return out;
}
} // namespace

std::string exportSceneJson(const scenes::SceneMeta& meta, World& world,
                            const ExportOpts& opts) {
    std::string f;
    f.reserve(1 << 16);

    f += "{\n\"id\": \"";
    f += esc(meta.id);
    f += "\",\n\"title\": \"";
    f += esc(meta.title);
    f += "\",\n\"subtitle\": \"";
    f += esc(meta.subtitle);
    f += "\",\n\"notes\": \"";
    f += esc(meta.notes);
    f += "\",\n\"integrator\": \"";
    f += esc(meta.integrator);
    f += "\",\n\"dt\": ";
    // Буфер под строки меты с русскими подписями (UTF-8: до 4 байт/символ,
    // поэтому 64 мало — snprintf молча резал бы посреди символа).
    char buf[1024];
    std::snprintf(buf, sizeof(buf), "%.10g", meta.dt);
    f += buf;
    f += ",\n\"fps\": ";
    std::snprintf(buf, sizeof(buf), "%.10g", 1.0 / (meta.dt * opts.sampleEvery));
    f += buf;
    f += ",\n\"hasGround\": ";
    f += meta.hasGround ? "true" : "false";
    f += ",\n\"springs\": [";
    for (size_t i = 0; i < meta.springs.size(); ++i) {
        std::snprintf(buf, sizeof(buf), "%s[%d,%d]", i ? "," : "",
                      meta.springs[i].first, meta.springs[i].second);
        f += buf;
    }
    f += "],\n\"bodies\": [\n";
    for (size_t i = 0; i < meta.bodies.size(); ++i) {
        const auto& b = meta.bodies[i];
        std::snprintf(buf, sizeof(buf),
                      "  {\"label\": \"%s\", \"mass\": %.10g, \"radius\": %.10g, "
                      "\"isStatic\": %s, \"color\": \"%s\", \"halo\": \"%s\", "
                      "\"trail\": \"%s\"}%s\n",
                      esc(b.label).c_str(), b.mass, b.radius,
                      b.isStatic ? "true" : "false", esc(b.color).c_str(),
                      esc(b.halo).c_str(), esc(b.trail).c_str(),
                      i + 1 < meta.bodies.size() ? "," : "");
        f += buf;
    }
    f += "],\n\"fields\": [\n";
    for (size_t i = 0; i < meta.fields.size(); ++i) {
        const auto& p = meta.fields[i];
        // value — фактическое (клампнутое) значение параметра.
        std::snprintf(buf, sizeof(buf),
                      "  {\"name\": \"%s\", \"label\": \"%s\", \"unit\": \"%s\", "
                      "\"min\": %.10g, \"max\": %.10g, \"step\": %.10g, "
                      "\"value\": %.10g}%s\n",
                      esc(p.name).c_str(), esc(p.label).c_str(),
                      esc(p.unit).c_str(), p.min, p.max, p.step, p.value,
                      i + 1 < meta.fields.size() ? "," : "");
        f += buf;
    }
    f += "],\n\"frames\": [\n";

    // Прогон: шаг как в PNG-демо, кадр каждые sampleEvery шагов.
    const int nBodies = static_cast<int>(world.bodies().size());
    const double E0 = meta.totalEnergy(world.bodies()); // энергия первого кадра
    long frameIdx = 0;
    double driftMax = 0.0;

    auto writeFrame = [&](double tt) {
        if (frameIdx) f += ",\n";
        std::snprintf(buf, sizeof(buf), "[%.6f,[", tt);
        f += buf;
        for (int i = 0; i < nBodies; ++i) {
            const auto& b = world.bodies()[i];
            // Кадр приземления: тело ниже земли рисуем на уровне земли.
            double y = (meta.hasGround && b.pos.y < 0.0) ? 0.0 : b.pos.y;
            if (i) f += ",";
            f += "[";
            pf(f, b.pos.x); f += ",";
            pf(f, y); f += ",";
            pf(f, b.vel.x); f += ",";
            pf(f, b.vel.y);
            f += "]";
        }
        f += "],";
        const double E = meta.totalEnergy(world.bodies());
        driftMax = std::max(driftMax, std::abs(E - E0));
        pf(f, E);
        f += "]";
        ++frameIdx;
    };

    double t = 0.0;
    bool stopped = false;
    for (; t <= meta.duration + 1e-9 && !stopped; t += meta.dt) {
        if (meta.stopWhen && meta.stopWhen(world.bodies(), t)) {
            writeFrame(t); // кадр приземления
            stopped = true;
            break;
        }
        if (frameIdx % opts.sampleEvery == 0) writeFrame(t);
        world.step(meta.dt);
        ++frameIdx;
    }

    std::snprintf(buf, sizeof(buf),
                  "\n],\n\"E0\": %.10g,\n\"driftMax\": %.3e,\n\"nFrames\": %ld\n}\n",
                  E0, driftMax, frameIdx);
    f += buf;
    return f;
}

} // namespace phys
