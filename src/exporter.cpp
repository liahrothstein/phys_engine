// phys_engine: экспорт траекторий сцены в JSON (см. exporter.hpp).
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
    // Буфер под строки меты с русскими подписями (UTF-8: до 4 байт/символ,
    // поэтому 64 мало — snprintf молча резал бы посреди символа).
    char buf[1024];

    f += "{\n\"id\": \"";
    f += esc(meta.id);
    f += "\",\n\"title\": \"";
    f += esc(meta.title);
    f += "\",\n\"section\": \"";
    f += esc(meta.section);
    f += "\",\n\"subtitle\": \"";
    f += esc(meta.subtitle);
    f += "\",\n\"notes\": \"";
    f += esc(meta.notes);
    f += "\",\n\"theory\": \"";
    f += esc(meta.theory);
    f += "\",\n\"formulas\": [\n";
    for (size_t i = 0; i < meta.formulas.size(); ++i) {
        std::snprintf(buf, sizeof(buf),
                      "  {\"formula\": \"%s\", \"meaning\": \"%s\"}%s\n",
                      esc(meta.formulas[i].formula).c_str(),
                      esc(meta.formulas[i].meaning).c_str(),
                      i + 1 < meta.formulas.size() ? "," : "");
        f += buf;
    }
    f += "],\n\"integrator\": \"";
    f += esc(meta.integrator);
    f += "\",\n\"dt\": ";
    std::snprintf(buf, sizeof(buf), "%.10g", meta.dt);
    f += buf;
    f += ",\n\"fps\": ";
    const int everyFps = std::max(opts.sampleEvery, meta.sampleEvery);
    std::snprintf(buf, sizeof(buf), "%.10g", 1.0 / (meta.dt * everyFps));
    f += buf;
    f += ",\n\"overlay\": \"";
    switch (meta.overlay) {
    case scenes::Overlay::Ground:     f += "ground"; break;
    case scenes::Overlay::River:      f += "river";  break;
    case scenes::Overlay::CircleAxes: f += "circle"; break;
    default:                          f += "none";   break;
    }
    f += "\"";
    f += ",\n\"riverWidth\": ";
    std::snprintf(buf, sizeof(buf), "%.10g", meta.riverWidth);
    f += buf;
    f += ",\n\"showVelocity\": ";
    f += meta.showVelocity ? "true" : "false";
    f += ",\n\"showAccel\": ";
    f += meta.showAccel ? "true" : "false";
    f += ",\n\"accelSymbol\": \"";
    f += esc(meta.accelSymbol);
    f += "\"";
    if (!meta.velColor.empty()) {
        f += ",\n\"velColor\": \"";
        f += esc(meta.velColor);
        f += "\"";
    }
    if (meta.pathDimBelow)
        f += ",\n\"pathDimBelow\": true";
    if (!meta.pathDimName2.empty()) {
        f += ",\n\"pathDimName2\": \"";
        f += esc(meta.pathDimName2);
        f += "\"";
    }
    if (meta.axesXDeg != 0.0) {
        f += ",\n\"axesXDeg\": ";
        std::snprintf(buf, sizeof(buf), "%.10g", meta.axesXDeg);
        f += buf;
    }
    if (meta.axesYDeg != 90.0) {
        f += ",\n\"axesYDeg\": ";
        std::snprintf(buf, sizeof(buf), "%.10g", meta.axesYDeg);
        f += buf;
    }
    f += ",\n\"launchV0\": ";
    std::snprintf(buf, sizeof(buf), "%.10g", meta.launchV0);
    f += buf;
    f += ",\n\"launchAngleDeg\": ";
    std::snprintf(buf, sizeof(buf), "%.10g", meta.launchAngleDeg);
    f += buf;
    f += ",\n\"circleCenter\": [";
    std::snprintf(buf, sizeof(buf), "%.10g,%.10g",
                  meta.circleCenterX, meta.circleCenterY);
    f += buf;
    f += "]";
    f += ",\n\"circleRadius\": ";
    std::snprintf(buf, sizeof(buf), "%.10g", meta.circleRadius);
    f += buf;
    f += ",\n\"markers\": [";
    for (size_t i = 0; i < meta.markers.size(); ++i) {
        std::snprintf(buf, sizeof(buf), "%s[%.10g,\"", i ? "," : "",
                      meta.markers[i].first);
        f += buf;
        f += esc(meta.markers[i].second);
        f += "\"]";
    }
    f += "]";
    f += ",\n\"springs\": [";
    for (size_t i = 0; i < meta.springs.size(); ++i) {
        std::snprintf(buf, sizeof(buf), "%s[%d,%d]", i ? "," : "",
                      meta.springs[i].first, meta.springs[i].second);
        f += buf;
    }
    f += "],\n\"ropes\": [";
    for (size_t i = 0; i < meta.ropes.size(); ++i) {
        std::snprintf(buf, sizeof(buf), "%s[%d,%d]", i ? "," : "",
                      meta.ropes[i].first, meta.ropes[i].second);
        f += buf;
    }
    f += "],\n\"inclineDeg\": ";
    std::snprintf(buf, sizeof(buf), "%.10g", meta.inclineDeg);
    f += buf;
    f += ",\n\"inclineLen\": ";
    std::snprintf(buf, sizeof(buf), "%.10g", meta.inclineLen);
    f += buf;
    f += ",\n\"tableH\": ";
    std::snprintf(buf, sizeof(buf), "%.10g", meta.tableH);
    f += buf;
    f += ",\n\"ceilH\": ";
    std::snprintf(buf, sizeof(buf), "%.10g", meta.ceilH);
    f += buf;
    f += ",\n\"pedestal\": ";
    f += meta.pedestal ? "true" : "false";
    f += ",\n\"armPerp\": ";
    f += meta.armPerp ? "true" : "false";
    f += ",\n\"leverAxes\": ";
    f += meta.leverAxes ? "true" : "false";
    f += ",\n\"hangStrings\": [";
    for (size_t i = 0; i < meta.hangStrings.size(); ++i) {
        const auto& hs = meta.hangStrings[i];
        std::snprintf(buf, sizeof(buf),
                      "%s{\"body\": %d, \"at\": %.10g, \"to\": %d}",
                      i ? "," : "", hs.body, hs.at, hs.to);
        f += buf;
    }
    f += "]";
    // Статика: дорожки (виды равновесия)
    f += ",\n\"tracks\": [";
    for (size_t i = 0; i < meta.tracks.size(); ++i) {
        const auto& t = meta.tracks[i];
        std::snprintf(buf, sizeof(buf),
                      "%s{\"kind\": %d, \"y0\": %.10g, \"k\": %.10g, "
                      "\"x0\": %.10g, \"x1\": %.10g, \"label\": \"%s\"}",
                      i ? "," : "", t.kind, t.y0, t.k, t.x0, t.x1,
                      esc(t.label).c_str());
        f += buf;
    }
    f += "]";
    // Статика: плечи сил (размерные линии вдоль балки)
    f += ",\n\"armDims\": [";
    for (size_t i = 0; i < meta.armDims.size(); ++i) {
        const auto& a = meta.armDims[i];
        std::snprintf(buf, sizeof(buf),
                      "%s{\"body\": %d, \"from\": %.10g, \"to\": %.10g, "
                      "\"side\": %.10g, \"label\": \"%s\"}",
                      i ? "," : "", a.body, a.from, a.to, a.side,
                      esc(a.label).c_str());
        f += buf;
    }
    f += "]";
    // Статика: дуги моментов (знаки: по часовой — плюс)
    f += ",\n\"momentVecs\": [";
    for (size_t i = 0; i < meta.momentVecs.size(); ++i) {
        const auto& m = meta.momentVecs[i];
        std::snprintf(buf, sizeof(buf),
                      "%s{\"body\": %d, \"label\": \"%s\", \"color\": \"%s\"}",
                      i ? "," : "", m.body, esc(m.label).c_str(),
                      esc(m.color).c_str());
        f += buf;
    }
    f += "]";
    f += ",\n\"forceParallelogram\": ";
    f += meta.forceParallelogram ? "true" : "false";
    f += ",\n\"axes\": ";
    f += meta.axes ? "true" : "false";
    f += ",\n\"pathDimBody\": " + std::to_string(meta.pathDimBody);
    f += ",\n\"pathDimBody2\": " + std::to_string(meta.pathDimBody2);
    f += ",\n\"hydro\": {";
    f += "\n\"tanks\": [";
    for (size_t i = 0; i < meta.hydroTanks.size(); ++i) {
        const auto& t = meta.hydroTanks[i];
        std::snprintf(buf, sizeof(buf),
                      "%s{\"x0\": %.10g, \"y0\": %.10g, \"x1\": %.10g, "
                      "\"y1\": %.10g, \"wallTop\": %.10g, \"walls\": %s, "
                      "\"name\": \"%s\", \"color\": \"%s\", "
                      "\"rho\": %.10g, \"surfaceBody\": %d, "
                      "\"bottomBody\": %d, \"liquid\": %s}",
                      i ? "," : "", t.x0, t.y0, t.x1, t.y1, t.wallTop,
                      t.walls ? "true" : "false", esc(t.name).c_str(),
                      esc(t.color).c_str(), t.rho, t.surfaceBody,
                      t.bottomBody, t.liquid ? "true" : "false");
        f += buf;
    }
    f += "],\n\"pistons\": [";
    for (size_t i = 0; i < meta.hydroPistons.size(); ++i) {
        const auto& p = meta.hydroPistons[i];
        std::snprintf(buf, sizeof(buf),
                      "%s{\"x0\": %.10g, \"x1\": %.10g, "
                      "\"thickness\": %.10g, \"rodW\": %.10g, "
                      "\"rodLen\": %.10g, \"topPlate\": %.10g, "
                      "\"body\": %d, \"label\": \"%s\"}",
                      i ? "," : "", p.x0, p.x1, p.thickness, p.rodW,
                      p.rodLen, p.topPlate, p.body, esc(p.label).c_str());
        f += buf;
    }
    f += "],\n\"hud\": {";
    for (size_t i = 0; i < meta.hudValues.size(); ++i) {
        std::snprintf(buf, sizeof(buf), "%s\"%s\": %.10g",
                      i ? "," : "", esc(meta.hudValues[i].first).c_str(),
                      meta.hudValues[i].second);
        f += buf;
    }
    f += "}}";
    f += ",\n\"forceVecs\": [";
    for (size_t i = 0; i < meta.forceVecs.size(); ++i) {
        std::string anchor;
        if (meta.forceVecs[i].ax != 0.0 || meta.forceVecs[i].ay != 0.0) {
            std::snprintf(buf, sizeof(buf),
                          ", \"ax\": %.10g, \"ay\": %.10g",
                          meta.forceVecs[i].ax, meta.forceVecs[i].ay);
            anchor = buf;
        }
        std::snprintf(buf, sizeof(buf),
                      "%s{\"body\": %d, \"label\": \"%s\", "
                      "\"color\": \"%s\"%s}",
                      i ? "," : "", meta.forceVecs[i].body,
                      esc(meta.forceVecs[i].label).c_str(),
                      esc(meta.forceVecs[i].color).c_str(),
                      anchor.c_str());
        f += buf;
    }
    f += "],\n\"frameLabels\": [";
    for (size_t i = 0; i < meta.frameLabels.size(); ++i) {
        std::snprintf(buf, sizeof(buf), "%s\"%s\"", i ? "," : "",
                      esc(meta.frameLabels[i]).c_str());
        f += buf;
    }
    f += "],\n\"bodies\": [\n";
    for (size_t i = 0; i < meta.bodies.size(); ++i) {
        const auto& b = meta.bodies[i];
        std::string bodyJson;
        std::snprintf(buf, sizeof(buf),
                      "  {\"label\": \"%s\", \"mass\": %.10g, \"radius\": %.10g, "
                      "\"isStatic\": %s, \"isJoint\": %s, "
                      "\"shape\": \"%s\", \"rotDeg\": %.10g, "
                      "\"beamA\": %.10g, \"beamB\": %.10g, "
                      "\"beamT\": %.10g, "
                      "\"color\": \"%s\", "
                      "\"halo\": \"%s\", \"trail\": \"%s\"",
                      esc(b.label).c_str(), b.mass, b.radius,
                      b.isStatic ? "true" : "false",
                      b.isJoint ? "true" : "false",
                      esc(b.shape).c_str(), b.rotDeg,
                      b.beamA, b.beamB, b.beamT,
                      esc(b.color).c_str(),
                      esc(b.halo).c_str(), esc(b.trail).c_str());
        bodyJson = buf;
        // Буква «O» у оси вращения тела (ось рычага, шкив, штырь)
        if (b.axisO) bodyJson += ",\"axisO\": true";
        // Рождение/смерть тела (разрыв снаряда: скрытые тела)
        if (b.bornAt > 0.0)
            bodyJson += ",\"bornAt\": " + std::to_string(b.bornAt);
        if (b.diesAt > 0.0)
            bodyJson += ",\"diesAt\": " + std::to_string(b.diesAt);
        // Пластина: контур в местных координатах (метры)
        if (!b.poly.empty()) {
            bodyJson += ",\"poly\": [";
            for (size_t j = 0; j < b.poly.size(); ++j) {
                std::snprintf(buf, sizeof(buf), "%s[%.10g,%.10g]",
                              j ? "," : "", b.poly[j].x, b.poly[j].y);
                bodyJson += buf;
            }
            bodyJson += "]";
        }
        bodyJson += "}";
        f += bodyJson;
        if (i + 1 < meta.bodies.size()) f += ",";
        f += "\n";
    }
    f += "],\n\"fields\": [\n";
    for (size_t i = 0; i < meta.fields.size(); ++i) {
        const auto& p = meta.fields[i];
        // value — фактическое (клампнутое) значение параметра.
        // choices — выбор подсцены (не пусто → UI рисует <select>).
        std::snprintf(buf, sizeof(buf),
                      "  {\"name\": \"%s\", \"label\": \"%s\", \"unit\": \"%s\", "
                      "\"min\": %.10g, \"max\": %.10g, \"step\": %.10g, "
                      "\"value\": %.10g, \"choices\": [",
                      esc(p.name).c_str(), esc(p.label).c_str(),
                      esc(p.unit).c_str(), p.min, p.max, p.step, p.value);
        f += buf;
        for (size_t q = 0; q < p.choices.size(); ++q) {
            f += "\"" + esc(p.choices[q]) + "\"" +
                 (q + 1 < p.choices.size() ? "," : "");
        }
        f += std::string("]}") +
             (i + 1 < meta.fields.size() ? "," : "") + "\n";
    }
    f += "],\n\"frames\": [\n";

    // Прогон: шаг как в PNG-демо, кадр каждые sampleEvery шагов.
    const int nBodies = static_cast<int>(world.bodies().size());
    const double E0 = meta.totalEnergy(world.bodies()); // энергия первого кадра
    const bool withRot = static_cast<bool>(meta.rotations);
    const bool withMoments = !meta.momentVecs.empty();
    long frameIdx = 0;
    double driftMax = 0.0;

    auto writeFrame = [&](double tt) {
        if (frameIdx) f += ",\n";
        std::snprintf(buf, sizeof(buf), "[%.6f,[", tt);
        f += buf;
        std::vector<double> rots;
        if (withRot && meta.rotations)
            rots = meta.rotations(world.bodies(), tt);
        for (int i = 0; i < nBodies; ++i) {
            const auto& b = world.bodies()[i];
            // Кадр приземления/причаливания: тело ниже земли рисуем на
            // уровне земли; при реке — зажимаем между берегами.
            double y = b.pos.y;
            if (meta.overlay == scenes::Overlay::Ground && y < 0.0) y = 0.0;
            if (meta.overlay == scenes::Overlay::River) {
                if (y < 0.0) y = 0.0;
                if (y > meta.riverWidth) y = meta.riverWidth;
            }
            if (i) f += ",";
            f += "[";
            pf(f, b.pos.x); f += ",";
            pf(f, y); f += ",";
            pf(f, b.vel.x); f += ",";
            pf(f, b.vel.y);
            // Статика: поворот тела (°, по часовой — плюс)
            if (withRot) {
                f += ",";
                pf(f, i < static_cast<int>(rots.size()) ? rots[i] : 0.0);
            }
            f += "]";
        }
        f += "],";
        const double E = meta.totalEnergy(world.bodies());
        driftMax = std::max(driftMax, std::abs(E - E0));
        pf(f, E);
        // Величины стрелок сил каталога (динамика): порядок = meta.forceVecs.
        if (!meta.forceVecs.empty()) {
            f += ",";
            std::vector<Vec2> vals;
            if (meta.forceValues) vals = meta.forceValues(world.bodies(), tt);
            f += "[";
            for (size_t i = 0; i < meta.forceVecs.size(); ++i) {
                if (i) f += ",";
                f += "[";
                if (i < vals.size()) {
                    pf(f, vals[i].x); f += ",";
                    pf(f, vals[i].y);
                } else {
                    f += "0,0";
                }
                f += "]";
            }
            f += "]";
        }
        // Статика: моменты каталога momentVecs (Н·м, +=по часовой)
        if (withMoments) {
            f += ",";
            std::vector<double> mv;
            if (meta.momentValues)
                mv = meta.momentValues(world.bodies(), tt);
            f += "[";
            for (size_t i = 0; i < meta.momentVecs.size(); ++i) {
                if (i) f += ",";
                pf(f, i < mv.size() ? mv[i] : 0.0);
            }
            f += "]";
        }
        // МКТ: значения каналов кадра (панель/подписи: p_изм и т.п.)
        if (!meta.frameLabels.empty()) {
            f += ",";
            std::vector<double> fv;
            if (meta.frameValues)
                fv = meta.frameValues(world.bodies(), tt);
            f += "[";
            for (size_t i = 0; i < meta.frameLabels.size(); ++i) {
                if (i) f += ",";
                pf(f, i < fv.size() ? fv[i] : 0.0);
            }
            f += "]";
        }
        f += "]";
        ++frameIdx;
    };

    double t = 0.0;
    bool stopped = false;
    long stepIdx = 0;      // счётчик шагов интегратора (не кадров!)
    long framesWritten = 0;
    // Шаг дискретизации кадров: из меты сцены (dt и sampleEvery согласованы
    // сборкой: 1/240·4 = 1/480·8 = 60 к/с). Внешний opts может только
    // увеличить прореживание (меньше кадров для офлайн-плеера).
    const int every = std::max(opts.sampleEvery, meta.sampleEvery);
    for (; t <= meta.duration + 1e-9 && !stopped; t += meta.dt) {
        // Программные тела сцены (лифт): сцена ведёт их по расписанию.
        if (meta.stepHook) meta.stepHook(world, t);
        if (meta.stopWhen && meta.stopWhen(world.bodies(), t)) {
            writeFrame(t); // кадр приземления
            ++framesWritten;
            stopped = true;
            break;
        }
        if (stepIdx % every == 0) {
            writeFrame(t);
            ++framesWritten;
        }
        world.step(meta.dt);
        ++stepIdx;
    }

    std::snprintf(buf, sizeof(buf),
                  "\n],\n\"E0\": %.10g,\n\"driftMax\": %.3e,\n\"nFrames\": %ld\n}\n",
                  E0, driftMax, framesWritten);
    f += buf;
    return f;
}

} // namespace phys
