// phys_engine: сборки сцен раздела «Динамика» (силы, законы Ньютона —
// по конспекту «Динамика теория»). Каждая тема конспекта — своя сцена:
// равнодействующая и проекции сил, III закон, закон Гука (соединения
// пружин), трение покоя/скольжения, наклонная плоскость, тело на теле,
// связанные тела (блок), вес тела (лифт), всемирное тяготение, спутники
// (первая космическая, Кеплер), поворот машины, вертикальная окружность
// (нить/стержень). Связи (нить, стержень, блок) реализованы честными
// силами натяжения — множителями Лагранжа: интегратор по-прежнему решает
// F = ma для каждого тела, связь лишь задаёт величину силы.
#include "phys/scenes.hpp"
#include "phys/forces.hpp"
#include <algorithm>
#include <numbers>
#include <cmath>
#include <cstdio>

namespace phys::scenes {

namespace {
// Те же помощники, что в scenes.cpp (уникальные для TU, чтобы не тянуть
// внутренности основного файла сборок).
inline double get(const std::map<std::string, double>& in,
                  const std::string& key, double def) {
    auto it = in.find(key);
    return it != in.end() ? it->second : def;
}

inline double clampTo(const ParamField& f, double v) {
    return std::clamp(v, f.min, f.max);
}

// Ускорение свободного падения сцен динамики (Земля, если не указано иное).
inline constexpr double kG = 9.81;
} // namespace

// ---------- Динамика: равнодействующая сил и II закон Ньютона ----------

SceneMeta buildNetForce(World& w, const NetForceParams& p) {
    // Тело на гладкой плоскости (трения нет): две постоянные силы под
    // углами к горизонту. Равнодействующая — векторная сумма, тело
    // разгоняется по её линии: a = F/m.
    const double a1 = p.a1Deg * std::numbers::pi / 180.0;
    const double a2 = p.a2Deg * std::numbers::pi / 180.0;
    const double Fx = p.F1 * std::cos(a1) + p.F2 * std::cos(a2);
    const double Fy = p.F1 * std::sin(a1) + p.F2 * std::sin(a2);
    const double Fres = std::sqrt(Fx * Fx + Fy * Fy);

    Body body;
    body.setMass(p.m);
    body.pos = {0.0, 0.0};
    body.radius = 0.9;
    w.addBody(body);
    w.setForces([Fx, Fy](std::vector<Body>& bs) {
        bs[0].applyForce({Fx, Fy});
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    // Авто-длительность: до выезда за 20 м от старта: t = √(2S/a).
    const double aMag = Fres / std::max(p.m, 0.05);
    const double tAuto = aMag > 1e-6 ? std::sqrt(2.0 * 20.0 / aMag) : 10.0;
    const double tEff = p.duration > 0.0 ? p.duration
                                          : std::min(tAuto + 0.3, 12.0);

    SceneMeta meta;
    meta.id = "net_force";
    meta.section = "dynamics";
    meta.title = "Равнодействующая сил";
    char sub[260];
    std::snprintf(sub, sizeof(sub),
                  "F₁ = %.1f Н под %.0f°, F₂ = %.1f Н под %.0f° → "
                  "F = √(Fx²+Fy²) = %.1f Н, a = F/m = %.1f м/с²",
                  p.F1, p.a1Deg, p.F2, p.a2Deg, Fres, aMag);
    meta.subtitle = sub;
    meta.notes = "F₁ и F₂ приложены к телу, жёлтая — их векторная сумма "
                 "(равнодействующая). Проекции складываются по осям "
                 "отдельно: Fx = F₁cosα₁ + F₂cosα₂, Fy = F₁sinα₁ + "
                 "F₂sinα₂, модуль — по Пифагору. Тело разгоняется по линии "
                 "равнодействующей. Разведите углы в стороны — силы "
                 "скомпенсируют друг друга.";
    meta.theory = "Равнодействующая сил — сила, оказывающая на тело "
                  "такое же действие, как все силы вместе взятые: "
                  "F⃗ = F₁⃗ + F₂⃗ + F₃⃗ + … Чтобы её найти, складывают "
                  "проекции всех сил на каждую ось отдельно, затем модуль "
                  "находят по теореме Пифагора: F = √(Fx² + Fy²). Если "
                  "сила перпендикулярна оси, её проекция на эту ось — "
                  "ноль; если угол прилежит к проекции на ось, в проекции "
                  "стоит косинус, на другую ось — синус того же угла. "
                  "По II закону Ньютона ускорение a⃗ = F⃗/m направлено по "
                  "равнодействующей.";
    meta.formulas = {
        {"Fx = F₁·cos α₁ + F₂·cos α₂", "сумма проекций на ось OX"},
        {"Fy = F₁·sin α₁ + F₂·sin α₂", "сумма проекций на ось OY"},
        {"F = √(Fx² + Fy²)", "модуль равнодействующей (Пифагор)"},
        {"a = F / m", "II закон Ньютона: ускорение по равнодействующей"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    // Без стрелки a: она направлена по F_рез (a = F/m) — легла бы точно
    // на жёлтую стрелку равнодействующей; направление видно из построения.
    meta.showVelocity = true;
    meta.bodies = {
        {"тело", p.m, 0.9, false, "#8cc8ff", "#3c78ff", "#32508c", false,
         "", 0.0},
    };
    meta.forceParallelogram = true;
    meta.axes = true;          // силы из начала координат
    meta.pathDimBody = 0;      // путь по линии равнодействующей
    meta.fields = {
        {"m", "масса тела", "кг", 0.5, 20.0, 0.1, p.m},
        {"F1", "сила F₁", "Н", 0.0, 40.0, 0.5, p.F1},
        {"a1Deg", "угол F₁ к горизонту", "°", -90.0, 90.0, 1.0, p.a1Deg},
        {"F2", "сила F₂", "Н", 0.0, 40.0, 0.5, p.F2},
        {"a2Deg", "угол F₂ к горизонту", "°", -90.0, 90.0, 1.0, p.a2Deg},
        {"duration", "длительность (0 — авто)", "с", 0, 15, 0.5, p.duration},
    };
    // Каталог стрелок сил: сами силы, их сумма; величины постоянны.
    meta.forceVecs = {
        {0, "F₁", "#ff6b6b"},
        {0, "F₂", "#6bb5ff"},
        {0, "F_рез", "#ffd166"},
    };
    const Vec2 f1 = {p.F1 * std::cos(a1), p.F1 * std::sin(a1)};
    const Vec2 f2 = {p.F2 * std::cos(a2), p.F2 * std::sin(a2)};
    meta.forceValues = [f1, f2](const std::vector<Body>&, double) {
        return std::vector<Vec2>{f1, f2, f1 + f2};
    };
    meta.totalEnergy = [](const std::vector<Body>& bs) {
        // Работа постоянной силы не сохраняется — как в сцене «разгон».
        return 0.5 * bs[0].mass * bs[0].vel.len2();
    };
    meta.stopWhen = [](const std::vector<Body>& bs, double) {
        return bs[0].pos.len() > 22.0; // выехали за рамку демонстрации
    };
    return meta;
}

NetForceParams makeNetForceParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildNetForce(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    NetForceParams p;
    p.m = field("m", get(in, "m", p.m));
    p.F1 = field("F1", get(in, "F1", p.F1));
    p.a1Deg = field("a1Deg", get(in, "a1Deg", p.a1Deg));
    p.F2 = field("F2", get(in, "F2", p.F2));
    p.a2Deg = field("a2Deg", get(in, "a2Deg", p.a2Deg));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------- Динамика: третий закон Ньютона ----------

SceneMeta buildThirdLaw(World& w, const ThirdLawParams& p) {
    // Две тележки, между ними взаимодействие (t < tPush): равные по
    // модулю противоположные силы. Ускорения a = F/m разные — тела
    // разъезжаются с разными скоростями, импульс взаимодействия
    // компенсируется: m₁v₁ = m₂v₂.
    Body left;
    left.setMass(p.m1);
    left.pos = {-0.9, 0.45}; // бруски касаются: полуширина 0.9 м
    left.vel = {0.0, 0.0};
    left.radius = 0.9;
    w.addBody(left);
    Body right;
    right.setMass(p.m2);
    right.pos = {0.9, 0.45};
    right.vel = {0.0, 0.0};
    right.radius = 0.9;
    w.addBody(right);

    const double F = p.F, dt = 1.0 / 240.0;
    // ForceFn не получает время: счётчик шагов внутри лямбды задаёт t
    // (погрешность ±1 шаг на прогон — на глаз незаметна).
    w.setForces([F, tPush = p.tPush, dt, step = 0L](
                    std::vector<Body>& bs) mutable {
        const double t = static_cast<double>(step++) * dt;
        if (t < tPush) {
            bs[0].applyForce({-F, 0.0}); // сила на левую со стороны правой
            bs[1].applyForce({F, 0.0}); // и наоборот — III закон
        }
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double a1 = p.F / p.m1, a2 = p.F / p.m2;
    // После разлёта тела движутся равномерно (I закон): интересен разгон
    // и немного равномерного хода.
    const double tAuto = p.tPush + 3.0;
    const double tEff = p.duration > 0.0 ? p.duration : tAuto;

    SceneMeta meta;
    meta.id = "third_law";
    meta.section = "dynamics";
    meta.title = "Третий закон Ньютона";
    char sub[220];
    std::snprintf(sub, sizeof(sub),
                  "F₁₂ = F₂₁ = %.1f Н · m₁ = %.1f кг, m₂ = %.1f кг → "
                  "a₁ = F/m₁ = %.1f, a₂ = F/m₂ = %.1f м/с²",
                  p.F, p.m1, p.m2, a1, a2);
    meta.subtitle = sub;
    meta.notes = "Красная и синяя стрелки — пара сил взаимодействия: "
                 "равные по модулю, противоположные по направлению, вдоль "
                 "одной прямой. Они приложены к РАЗНЫМ телам, поэтому не "
                 "уравновешивают друг друга — складывать можно только "
                 "силы, действующие на одно тело. Тележки разъезжаются с "
                 "разными ускорениями (a = F/m: у тяжёлой меньше), но "
                 "произведения m·v равны. После прекращения взаимодействия "
                 "обе едут равномерно — I закон Ньютона.";
    meta.theory = "Третий закон Ньютона: в ИСО тела действуют друг на "
                  "друга с силами, равными по модулю и противоположными по "
                  "направлению, лежащими на одной прямой и имеющими одну "
                  "физическую природу: F₁₂ = −F₂₁. Эти силы приложены к "
                  "разным телам и потому не могут уравновешивать друг "
                  "друга. Всякое взаимодействие парное: действие всегда "
                  "порождает противодействие. Поэтому трение, натяжение "
                  "нити, упругость всегда действуют на ОБА тела парой "
                  "равных сил — это видно в сценах «Тело на теле» и "
                  "«Связанные тела».";
    meta.formulas = {
        {"F₁₂ = −F₂₁", "III закон: пара сил взаимодействия"},
        {"a = F / m", "у каждой тележки своё ускорение"},
        {"m₁·v₁ = m₂·v₂", "после разлёта из покоя (импульс)"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    meta.showVelocity = true;
    meta.overlay = Overlay::Ground; // бруски стоят на полу
    meta.axes = true;
    meta.pathDimBody = 0;      // s₁ и s₂ — пути брусков после разлёта
    meta.pathDimBody2 = 1;
    meta.bodies = {
        {"брусок 1", p.m1, 0.9, false, "#ff9d9d", "#ff5252", "#7a2e2e", false,
         "block", 0.0},
        {"брусок 2", p.m2, 0.9, false, "#9dc4ff", "#3c78ff", "#2e4a7a", false,
         "block", 0.0},
    };
    meta.fields = {
        {"m1", "масса тележки 1", "кг", 0.5, 10.0, 0.1, p.m1},
        {"m2", "масса тележки 2", "кг", 0.5, 10.0, 0.1, p.m2},
        {"F", "сила взаимодействия", "Н", 0.5, 20.0, 0.5, p.F},
        {"tPush", "длительность взаимодействия", "с", 0.2, 3.0, 0.1, p.tPush},
        {"duration", "длительность (0 — авто)", "с", 0, 20, 0.5, p.duration},
    };
    meta.forceVecs = {
        {0, "F₂₁", "#ff5252"},
        {1, "F₁₂", "#3c78ff"},
    };
    meta.forceValues = [F, tPush = p.tPush](const std::vector<Body>&, double t) {
        if (t < tPush)
            return std::vector<Vec2>{{-F, 0.0}, {F, 0.0}};
        return std::vector<Vec2>{{0.0, 0.0}, {0.0, 0.0}};
    };
    meta.totalEnergy = [](const std::vector<Body>& bs) {
        return 0.5 * bs[0].mass * bs[0].vel.len2() +
               0.5 * bs[1].mass * bs[1].vel.len2();
    };
    meta.stopWhen = [](const std::vector<Body>& bs, double) {
        return std::abs(bs[0].pos.x) > 42.0 || std::abs(bs[1].pos.x) > 42.0;
    };
    return meta;
}

ThirdLawParams makeThirdLawParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildThirdLaw(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    ThirdLawParams p;
    p.m1 = field("m1", get(in, "m1", p.m1));
    p.m2 = field("m2", get(in, "m2", p.m2));
    p.F = field("F", get(in, "F", p.F));
    p.tPush = field("tPush", get(in, "tPush", p.tPush));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------- Динамика: сила упругости (закон Гука) ----------

SceneMeta buildHooke(World& w, const HookeParams& p) {
    // Груз на пружинах с якорями. Параллельно: две пружины с двух
    // якорей — жёсткости складываются (k = k₁ + k₂). Последовательно:
    // якорь — пружина₁ — лёгкий узел — пружина₂ — груз; жёсткости "
    // складываются обратно: 1/k = 1/k₁ + 1/k₂. Растяжение в равновесии
    // x = mg/k — у последовательного соединения заметно больше.
    // Высота подвеса 2.2 м: начало координат (0,0) — в кадре, оси x/y
    // сцены проходят через всю картинку (груз качается вокруг нуля)
    const double H = 2.2;
    const double len0 = 2.0;  // длина недеформированной пружины, м
    const double c = 0.25;     // демпфирование пружин, кг/с (затухание к равновесию)

    const bool series = p.conn == 1;
    Body груз;
    груз.setMass(p.m);
    груз.pos = {0.0, H - (series ? 2.0 * len0 : len0)}; // пружины недеформированы
    груз.radius = 0.30;
    w.addBody(груз);

    if (!series) {
        Body a1, a2;
        a1.setMass(0.0);
        a1.pos = {-0.25, H};
        a1.radius = 0.07;
        a2.setMass(0.0);
        a2.pos = {0.25, H};
        a2.radius = 0.07;
        w.addBody(a1);
        w.addBody(a2);
        w.setForces([k1 = p.k1, k2 = p.k2, c, len0, g = p.g](std::vector<Body>& bs) {
            forces::gravity(bs, 0.0, -g);
            forces::spring(bs, 0, 1, k1, len0, c);
            forces::spring(bs, 0, 2, k2, len0, c);
        });
    } else {
        Body node;
        node.setMass(0.1); // лёгкий узел стыка пружин
        node.pos = {0.0, H - len0};
        node.radius = 0.05;
        w.addBody(node);
        Body anchor;
        anchor.setMass(0.0);
        anchor.pos = {0.0, H};
        anchor.radius = 0.07;
        w.addBody(anchor);
        w.setForces([k1 = p.k1, k2 = p.k2, c, g = p.g, len0](std::vector<Body>& bs) {
            forces::gravity(bs, 0.0, -g);
            forces::spring(bs, 0, 1, k2, len0, c); // груз — узел
            forces::spring(bs, 1, 2, k1, len0, c); // узел — якорь
        });
    }
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double kEq = series ? p.k1 * p.k2 / (p.k1 + p.k2) : p.k1 + p.k2;
    const double xEq = p.m * p.g / kEq;
    const double period = 2.0 * std::numbers::pi * std::sqrt(p.m / kEq);
    const double tAuto = std::min(2.5 * period + 1.5, 20.0);
    const double tEff = p.duration > 0.0 ? p.duration : tAuto;

    SceneMeta meta;
    meta.id = "hooke";
    meta.section = "dynamics";
    meta.title = "Сила упругости (закон Гука)";
    char sub[280];
    if (series)
        std::snprintf(sub, sizeof(sub),
                      "последовательно: 1/k = 1/k₁ + 1/k₂ → k = %.1f Н/м · "
                      "x = mg/k = %.2f м (k₁=%.0f, k₂=%.0f, m=%.1f кг)",
                      kEq, xEq, p.k1, p.k2, p.m);
    else
        std::snprintf(sub, sizeof(sub),
                      "параллельно: k = k₁ + k₂ = %.1f Н/м · "
                      "x = mg/k = %.2f м (k₁=%.0f, k₂=%.0f, m=%.1f кг)",
                      kEq, xEq, p.k1, p.k2, p.m);
    meta.subtitle = sub;
    meta.notes = series
        ? "Пружины соединены последовательно: цепочка якорь — пружина₁ — "
          "узел — пружина₂ — груз. Узел встаёт так, что натяжение в обеих "
          "пружинах одинаково (T = mg), а растяжения разные: Δᵢ = T/kᵢ. "
          "Общая жёсткость МЕНЬШЕ мягкой пружины: 1/k = 1/k₁ + 1/k₂ — "
          "пружина «длиннее», тянется легче. Колебания затухают (вязкое "
          "демпфирование в пружинах), груз повисает на x = mg/k ниже "
          "недеформированной цепочки."
        : "Две пружины подвешены параллельно: обе тянут груз, жёсткости "
          "складываются: k = k₁ + k₂ — связка жёстче любой из пружин. "
          "Колебания затухают (вязкое демпфирование), груз повисает на "
          "x = mg/k. Сравните с последовательным соединением (conn = 1): "
          "та же пара пружин, а растяжение заметно больше — жёсткость "
          "меньше.";
    meta.theory = "При малых деформациях модуль силы упругости "
                  "пропорционален деформации: F_упр = k·x, где k — "
                  "жёсткость тела (Н/м), x — величина растяжения или "
                  "сжатия (модуль разности конечной и начальной длины). "
                  "Сила направлена против деформации. Это закон Гука. "
                  "Жёсткость — характеристика конкретного тела (материал "
                  "плюс форма и размеры), её не найти в таблицах: одна и "
                  "та же пружина сохраняет свою жёсткость при любых "
                  "растяжениях. При параллельном соединении пружин "
                  "жёсткости складываются: k = k₁ + k₂; при "
                  "последовательном складываются обратные величины: "
                  "1/k = 1/k₁ + 1/k₂. Пружина, проградуированная в "
                  "единицах силы, — динамометр: по её растяжению измеряют "
                  "силу (весы в сцене «Вес тела»)";
    meta.formulas = {
        {"F_упр = k·x", "закон Гука (x — деформация)"},
        {"k_пар = k₁ + k₂", "параллельное соединение пружин"},
        {"1/k_посл = 1/k₁ + 1/k₂", "последовательное соединение"},
        {"x_равн = mg / k", "растяжение под грузом в равновесии"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    if (series) {
        meta.springs = {{0, 1}, {1, 2}};
        meta.axes = true;
        meta.bodies = {
            {"груз", p.m, 0.30, false, "#7ce38b", "#28a745", "#2e6b3a", false,
             "block", 0.0},
            {"узел", 0.1, 0.05, false, "#e8e8e8", "#9aa4b8", "#9aa4b8", true, "", 0.0},
            {"якорь", 0.0, 0.07, true, "#9aa4b8", "#4a5568", "#9aa4b8", false, "", 0.0},
        };
    } else {
        meta.springs = {{0, 1}, {0, 2}};
        meta.axes = true;
        meta.bodies = {
            {"груз", p.m, 0.30, false, "#7ce38b", "#28a745", "#2e6b3a", false,
             "block", 0.0},
            {"якорь 1", 0.0, 0.07, true, "#9aa4b8", "#4a5568", "#9aa4b8", false, "", 0.0},
            {"якорь 2", 0.0, 0.07, true, "#9aa4b8", "#4a5568", "#9aa4b8", false, "", 0.0},
        };
    }
    meta.fields = {
        {"m", "масса груза", "кг", 0.1, 5.0, 0.1, p.m},
        {"k1", "жёсткость пружины 1", "Н/м", 1.0, 100.0, 0.5, p.k1},
        {"k2", "жёсткость пружины 2", "Н/м", 1.0, 100.0, 0.5, p.k2},
        {"conn", "0 — параллельно, 1 — последовательно", "", 0, 1, 1,
         static_cast<double>(p.conn)},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1, p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 30, 0.5, p.duration},
    };
    // Стрелки: mg вниз белым, сила упругости пружин вверх — красным,
    // как все приложенные силы (F в других сценах)
    meta.forceVecs = {
        {0, "mg", "#e8e8e8"},
        {0, "F_упр", "#ff6b6b"},
    };
    meta.forceValues = [series, k1 = p.k1, k2 = p.k2, m = p.m, g = p.g,
                        len0, H](const std::vector<Body>& bs, double) {
        const Body& b = bs[0];
        Vec2 fUp{0.0, 0.0};
        if (series) {
            // груз держит только нижняя пружина (узел — тело 1)
            Vec2 r = b.pos - bs[1].pos;
            const double d = r.len();
            if (d > 0) fUp = r * (-(d - len0) * k2 / d);
        } else {
            for (int i = 1; i <= 2; ++i) {
                Vec2 r = b.pos - bs[i].pos;
                const double d = r.len();
                if (d > 0) fUp += r * (-(d - len0) * (i == 1 ? k1 : k2) / d);
            }
        }
        return std::vector<Vec2>{{0.0, -m * g}, fUp};
    };
    meta.totalEnergy = [series, k1 = p.k1, k2 = p.k2, g = p.g, len0]
                       (const std::vector<Body>& bs) {
        auto pe = [&](int i, int j, double k) {
            Vec2 r = bs[j].pos - bs[i].pos;
            const double d = r.len();
            return 0.5 * k * (d - len0) * (d - len0);
        };
        double e = 0.0;
        if (series) e = pe(0, 1, k2) + pe(1, 2, k1);
        else e = pe(0, 1, k1) + pe(0, 2, k2);
        for (const auto& b : bs)
            e += 0.5 * b.mass * b.vel.len2() + b.mass * g * b.pos.y;
        return e;
    };
    return meta;
}

HookeParams makeHookeParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildHooke(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    HookeParams p;
    p.m = field("m", get(in, "m", p.m));
    p.k1 = field("k1", get(in, "k1", p.k1));
    p.k2 = field("k2", get(in, "k2", p.k2));
    p.conn = static_cast<int>(field("conn", get(in, "conn", p.conn)));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------- Динамика: трение покоя и скольжения ----------

SceneMeta buildFriction(World& w, const FrictionParams& p) {
    // Брусок на горизонтальном полу. Прилагаемая сила F постоянна и
    // действует под углом α к горизонту: Fx = F·cosα тянет вперёд,
    // Fy = F·sinα приподнимает — реакция опоры N = mg − F·sinα МЕНЬШЕ
    // mg. Пока Fx ≤ μN — трение покоя в точности компенсирует (брусок
    // стоит); после срыва — трение скольжения μN против движения.
    Body block;
    block.setMass(p.m);
    block.pos = {0.0, 0.45}; // полувысота бруска: стоит на полу
    block.radius = 0.9;
    w.addBody(block);

    const double ang = p.angleDeg * std::numbers::pi / 180.0;
    const double Fx = p.F * std::cos(ang);
    const double Fy = p.F * std::sin(ang);
    const double halfH = 0.45; // полувысота бруска: центр на этой высоте
    w.setForces([m = p.m, Fx, Fy, mu = p.mu, g = p.g, halfH]
                    (std::vector<Body>& bs) {
        Body& b = bs[0];
        const double N = std::max(0.0, m * g - Fy); // приподнимание!
        const bool contact = b.pos.y <= halfH + 1e-6;
        if (contact && N > 0.0) {
            if (b.vel.y < 0.0) b.vel.y = 0.0; // на полу не проваливаемся
            const double fMax = mu * N;
            const double vTh = 1e-4; // порог «покоя»
            if (std::abs(b.vel.x) <= vTh && Fx <= fMax) {
                b.vel.x = 0.0; // трение покоя держит: F_тр = Fx
            } else {
                const double dir = std::abs(b.vel.x) > vTh
                    ? (b.vel.x > 0.0 ? 1.0 : -1.0)
                    : (Fx >= 0.0 ? 1.0 : -1.0);
                b.applyForce({Fx - fMax * dir, 0.0});
            }
        } else {
            // F·sinα ≥ mg или в полёте: опоры нет — свободный полёт
            b.applyForce({Fx, Fy - m * g});
        }
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double N0 = p.m * p.g - Fy;
    const double fMax = p.mu * std::max(N0, 0.0);
    const bool rest = N0 > 0.0 && Fx <= fMax;
    const double aSlide = N0 > 0.0 ? (Fx - fMax) / p.m : Fx / p.m;
    const double tEff = p.duration > 0.0
        ? p.duration
        : (rest ? 3.0
                : std::min(std::sqrt(2.0 * 22.0 / std::max(aSlide, 0.1)) + 0.3,
                           12.0));

    SceneMeta meta;
    meta.id = "friction";
    meta.section = "dynamics";
    meta.title = "Трение покоя и скольжения";
    char sub[320];
    if (N0 <= 0.0)
        std::snprintf(sub, sizeof(sub),
                      "F·sinα = %.1f Н ≥ mg = %.1f Н — брусок ОТРЫВАЕТСЯ от "
                      "пола: уменьшите силу или угол",
                      Fy, p.m * p.g);
    else if (rest)
        std::snprintf(sub, sizeof(sub),
                      "α = %.0f°: N = mg − F·sinα = %.1f Н → μN = %.1f Н ≥ "
                      "F·cosα = %.1f Н → брусок ПОКОИТСЯ",
                      p.angleDeg, N0, fMax, Fx);
    else
        std::snprintf(sub, sizeof(sub),
                      "α = %.0f°: N = mg − F·sinα = %.1f Н → μN = %.1f Н; "
                      "a = (F·cosα − μN)/m = %.1f м/с²",
                      p.angleDeg, N0, fMax, aSlide);
    meta.subtitle = sub;
    meta.notes = "Красная F — под углом к горизонту: тянуть ВВЕРХ выгодно — "
                 "вертикальная часть F·sinα приподнимает брусок, реакция "
                 "опоры N = mg − F·sinα меньше, а с ней и трение μN. "
                 "Розовая F_тр до срыва РАВНА горизонтальной части "
                 "F·cosα — трение покоя компенсирует её, брусок стоит; "
                 "после срыва F_тр = μN и брусок разгоняется. Поставьте "
                 "угол 0° и сравните трение.";
    meta.theory = "Сухое трение при относительном покое тел — трение "
                  "покоя. Сила трения покоя всегда равна по величине "
                  "внешней вызывающей силе и направлена противоположно "
                  "ей; она не может превышать максимума F_тр.макс = μN, "
                  "где μ — коэффициент трения (безразмерный, обычно "
                  "меньше единицы), N — сила реакции опоры. Если внешняя "
                  "сила больше — возникает проскальзывание: силу трения "
                  "скольжения считают равной максимальному трению покоя, "
                  "она направлена против движения. Если в задаче просят "
                  "минимальную силу, с которой начинается движение, — "
                  "приравняйте её μN и положите ускорение нулём.";
    meta.formulas = {
        {"N = mg − F·sinα", "сила под углом приподнимает брусок"},
        {"F_тр.покоя = F·cosα", "пока F·cosα ≤ μN (брусок стоит)"},
        {"F_тр.ск = μN", "максимальное трение покоя = трение скольжения"},
        {"a = (F·cosα − μN) / m", "разгон после срыва"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    meta.overlay = Overlay::Ground;
    // Четыре стрелки сил — суть сцены; v/a есть в HUD, подписи не слипаются
    meta.axes = true;
    meta.pathDimBody = 0;      // путь бруска по ox
    meta.bodies = {
        {"брусок", p.m, 0.9, false, "#c9a06b", "#8a6238", "#5c4225", false,
         "block", 0.0},
    };
    meta.fields = {
        {"m", "масса бруска", "кг", 0.5, 10.0, 0.1, p.m},
        {"mu", "коэффициент трения μ", "", 0.0, 1.0, 0.01, p.mu},
        {"F", "прилагаемая сила", "Н", 0.0, 40.0, 0.5, p.F},
        {"angleDeg", "угол силы к горизонту", "°", 0.0, 75.0, 1.0, p.angleDeg},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1, p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 20, 0.5, p.duration},
    };
    meta.forceVecs = {
        {0, "F", "#ff6b6b"},
        {0, "F_тр", "#ff5fd0"},
        {0, "N", "#7ce38b"},
        {0, "mg", "#e8e8e8"},
    };
    meta.forceValues = [m = p.m, Fx, Fy, mu = p.mu, g = p.g]
                       (const std::vector<Body>& bs, double) {
        const Body& b = bs[0];
        const double N = std::max(0.0, m * g - Fy);
        // Отображаем то же, что решает физика: до срыва трение = Fx,
        // после — μN против движения (или против Fx при покое).
        const double fr = (std::abs(b.vel.x) <= 1e-4 && Fx <= mu * N)
            ? -Fx
            : -mu * N * ((std::abs(b.vel.x) > 1e-4)
                             ? (b.vel.x > 0.0 ? 1.0 : -1.0)
                             : (Fx >= 0.0 ? 1.0 : -1.0));
        return std::vector<Vec2>{{Fx, Fy}, {fr, 0.0},
                                  {0.0, N}, {0.0, -m * g}};
    };
    meta.totalEnergy = [g = p.g](const std::vector<Body>& bs) {
        // работа силы уходит в тепло; PE — от уровня пола
        return 0.5 * bs[0].mass * bs[0].vel.len2() +
               bs[0].mass * g * (bs[0].pos.y - 0.45);
    };
    meta.stopWhen = [](const std::vector<Body>& bs, double) {
        return bs[0].pos.x > 45.0; // выехали за рамку демонстрации
    };
    return meta;
}

FrictionParams makeFrictionParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildFriction(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    FrictionParams p;
    p.m = field("m", get(in, "m", p.m));
    p.mu = field("mu", get(in, "mu", p.mu));
    p.F = field("F", get(in, "F", p.F));
    p.angleDeg = field("angleDeg", get(in, "angleDeg", p.angleDeg));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------- Динамика: наклонная плоскость (проекции сил) ----------

SceneMeta buildIncline(World& w, const InclineParams& p) {
    // Брусок на наклонной плоскости. Сила тяжести — строго вниз (не
    // перпендикулярно плоскости!), N — перпендикулярно плоскости,
    // трение — вдоль. Если tgα ≤ μ — трение покоя удерживает брусок.
    const double ang = p.angleDeg * std::numbers::pi / 180.0;
    const Vec2 tHat{std::cos(ang), std::sin(ang)};     // вверх вдоль плоскости
    const Vec2 nHat{-std::sin(ang), std::cos(ang)};   // нормаль от плоскости
    const double planeLen = 16.0 / std::cos(ang);      // длина плоскости, м
    const double s0 = 0.88 * planeLen;                 // старт: 88% вверх

    Body block;
    block.setMass(p.m);
    // Центр — на полувысоте бруска НАД плоскостью: нижняя грань лежит
    // на линии; в поперечнике динамики нет (N гасит нормаль), брусок
    // скользит параллельно плоскости с постоянным смещением.
    block.pos = tHat * s0 + nHat * 0.45;
    block.radius = 0.9;
    w.addBody(block);

    const double N = p.m * p.g * std::cos(ang);
    const double drv = p.m * p.g * std::sin(ang); // скатывающая (проекция mg)
    const double fMax = p.mu * N;
    const bool rest = drv <= fMax; // tgα ≤ μ — брусок покоится
    w.setForces([tHat, nHat, N, drv, fMax, rest, g = p.g]
                    (std::vector<Body>& bs) {
        Body& b = bs[0];
        const double vA = b.vel.dot(tHat); // скорость вдоль плоскости
        if (rest && std::abs(vA) < 1e-4) {
            b.vel = {0.0, 0.0}; // трение покоя компенсирует скатывающую
        } else {
            // трение против движения (при покое с превышением — против
            // скатывающей): μN вверх по плоскости
            const double dir = std::abs(vA) > 1e-4 ? (vA > 0.0 ? 1.0 : -1.0)
                                                   : 1.0;
            b.applyForce(Vec2{0.0, -g * b.mass} + nHat * N -
                         tHat * (fMax * dir));
        }
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double aSlide = p.g * (std::sin(ang) - p.mu * std::cos(ang));
    // Авто: покой — 3 с показать; скольжение — до низа плоскости + запас.
    const double tSlide = aSlide > 0.05
        ? std::sqrt(2.0 * (s0 - 1.2) / aSlide) + 0.4 : 4.0;
    const double tEff = rest ? 3.0 : tSlide;

    SceneMeta meta;
    meta.id = "incline";
    meta.section = "dynamics";
    meta.title = "Наклонная плоскость";
    char sub[300];
    if (rest)
        std::snprintf(sub, sizeof(sub),
                      "α = %.0f°, μ = %.2f: tgα = %.2f ≤ μ → брусок ПОКОИТСЯ "
                      "(трение покоя %.1f Н ≥ скатывающая %.1f Н)",
                      p.angleDeg, p.mu, std::tan(ang), fMax, drv);
    else
        std::snprintf(sub, sizeof(sub),
                      "α = %.0f°, μ = %.2f → N = mg·cosα = %.1f Н, "
                      "F_скат = mg·sinα = %.1f Н, a = g(sinα − μcosα) = %.1f м/с²",
                      p.angleDeg, p.mu, N, drv, aSlide);
    meta.subtitle = sub;
    meta.notes = "Белая mg — строго вниз: сила тяжести перпендикулярна "
                 "ГОРИЗОНТУ, а не поверхности. Зелёная N — перпендикулярно "
                 "плоскости, розовое трение — вдоль неё. Оси: вдоль "
                 "плоскости и поперёк: mg·sinα − F_тр = ma, N = mg·cosα. "
                 "Поднимите μ выше tgα — брусок замрёт.";
    meta.theory = "На наклонной плоскости одну ось направляют вдоль "
                  "ускорения (вдоль плоскости), другую — перпендикулярно "
                  "ей. Важно: сила тяжести направлена строго вниз — "
                  "перпендикулярно горизонту, а не поверхности. В проекциях: "
                  "вдоль плоскости действует скатывающая mg·sinα, против "
                  "неё — трение μN; перпендикулярно плоскости сила реакции "
                  "опоры N = mg·cosα гасит нормальную составляющую. Пока "
                  "скатывающая не превышает максимального трения покоя "
                  "(tgα ≤ μ), брусок стоит на плоскости; иначе скользит вниз "
                  "с a = g(sinα − μ·cosα).";
    meta.formulas = {
        {"N = mg·cos α", "сила реакции опоры (ось ⊥ плоскости)"},
        {"F_скат = mg·sin α", "проекция тяжести на ось вдоль плоскости"},
        {"a = g(sin α − μ·cos α)", "скольжение вниз"},
        {"tg α ≤ μ", "условие покоя на плоскости"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    meta.overlay = Overlay::Ground;
    meta.inclineDeg = p.angleDeg;
    meta.inclineLen = 16.0;
    // Три стрелки сил + скорость — без стрелки a: подписи не слипаются
    meta.showVelocity = true;
    meta.axes = true;
    meta.pathDimBody = 0;      // путь вдоль плоскости
    // Оси — ОТНОСИТЕЛЬНО ПЛОСКОСТИ: +x вниз вдоль плоскости (по ходу
    // движения бруска, влево), +y — перпендикулярно, от поверхности.
    // Скорость и скатывающая получаются со знаком «+», трение — «−».
    meta.axesXDeg = p.angleDeg + 180.0;
    meta.axesYDeg = 90.0 + p.angleDeg;
    meta.bodies = {
        {"брусок", p.m, 0.9, false, "#c9a06b", "#8a6238", "#5c4225", false,
         "block", p.angleDeg},
    };
    meta.fields = {
        {"angleDeg", "угол плоскости α", "°", 5.0, 60.0, 1.0, p.angleDeg},
        {"mu", "коэффициент трения μ", "", 0.0, 1.2, 0.01, p.mu},
        {"m", "масса бруска", "кг", 0.5, 10.0, 0.1, p.m},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1, p.g},
    };
    meta.forceVecs = {
        {0, "mg", "#e8e8e8"},
        {0, "N", "#7ce38b"},
        {0, "F_тр", "#ff5fd0"},
    };
    meta.forceValues = [tHat, nHat, N, fMax, rest, m = p.m, g = p.g]
                       (const std::vector<Body>& bs, double) {
        const Body& b = bs[0];
        const double vA = b.vel.dot(tHat);
        // то же правило, что в физике: покой — трение = скатывающей
        const double fr = (rest && std::abs(vA) < 1e-4)
            ? m * g * std::abs(tHat.y) // = mg·sinα вверх по плоскости
            : fMax * (std::abs(vA) > 1e-4 ? (vA > 0.0 ? -1.0 : 1.0) : -1.0);
        return std::vector<Vec2>{
            {0.0, -m * g}, nHat * N, tHat * fr};
    };
    meta.totalEnergy = [m = p.m, g = p.g](const std::vector<Body>& bs) {
        return 0.5 * m * bs[0].vel.len2() + m * g * bs[0].pos.y;
    };
    meta.stopWhen = [tHat](const std::vector<Body>& bs, double) {
        return bs[0].pos.dot(tHat) < 0.8; // доехали до низа плоскости
    };
    return meta;
}

InclineParams makeInclineParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildIncline(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    InclineParams p;
    p.angleDeg = field("angleDeg", get(in, "angleDeg", p.angleDeg));
    p.mu = field("mu", get(in, "mu", p.mu));
    p.m = field("m", get(in, "m", p.m));
    p.g = field("g", get(in, "g", p.g));
    return p;
}

// ---------- Динамика: тело на теле (пары трения) ----------

SceneMeta buildStack(World& w, const StackParams& p) {
    // Брусок (сверху) на тележке (снизу), пол гладкий. Сила тянет брусок.
    // Трение между бруском и тележкой — ПАРА сил (III закон): пока его
    // хватает, тела едут вместе с a = F/(m₁+m₂); иначе брусок проскальзывает
    // вперёд. После съезда с тележки трение исчезает.
    Body top;
    top.setMass(p.m1);
    // Стартуем в ПРАВОЙ половине вида: у левого края подписи сил
    // зажимаются плашкой HUD (t/v/x/y) и наезжают друг на друга
    top.pos = {-2.0, 2.375}; // на тележке: её полувысота + своя полувысота
    top.radius = 0.75;
    w.addBody(top);
    Body cart;
    cart.setMass(p.m2);
    cart.pos = {-2.0, 1.0}; // полувысота тележки: стоит на полу
    cart.radius = 2.0;
    w.addBody(cart);

    const double fMax = p.mu * p.m1 * p.g; // N = m₁g — брусок давит на тележку
    const double halfCart = 2.0;          // полудлина тележки, м
    // Контакт: пока край бруска над тележкой. Тяга приложена к бруску
    // (forceOn = 0) или к тележке (forceOn = 1).
    w.setForces([m1 = p.m1, m2 = p.m2, F = p.F, fMax, halfCart,
                 onCart = (p.forceOn != 0), g = p.g](
                    std::vector<Body>& bs) {
        Body& b = bs[0]; // брусок
        Body& c = bs[1]; // тележка
        // Контакт кончается, только когда КРАЙ бруска сошёл с КРАЯ
        // тележки (полудлина тележки + полуширина бруска): до этого
        // опора ещё есть, брусок законно висит над краем. Если мерить
        // по центру бруска, он свисает за край и в начале падения
        // проваливается СКВОЗЬ тележку.
        if (std::abs(b.pos.x - c.pos.x) > halfCart + b.radius) {
            // съехал с тележки: брусок — свободный полёт (парабола);
            // тяга с тележки не исчезает — её тянут и без бруска
            b.applyForce({0.0, -b.mass * g});
            if (onCart) c.applyForce({F, 0.0});
            return;
        }
        const double vRel = b.vel.x - c.vel.x; // относительная скорость
        double dir; // куда скользит (или вот-вот скользнёт) брусок
        if (std::abs(vRel) < 1e-4) {
            // едем вместе? Хватит ли трения «пассажиру» — тому, кого
            // НЕ тянет сила: T = m_пасс·a_общ ≤ μm₁g
            const double mPas = onCart ? m1 : m2;
            const double T = mPas * F / (m1 + m2);
            if (std::abs(T) <= fMax) {
                // пара трения: пассажира вперёд, тянущего назад
                const double fB = onCart ? T : -T; // трение на брусок
                b.applyForce({(onCart ? 0.0 : F) + fB, 0.0});
                c.applyForce({(onCart ? F : 0.0) - fB, 0.0});
                return;
            }
            // тянут брусок — он рвётся вперёд; тянут тележку — брусок
            // отстаёт
            dir = onCart ? -1.0 : 1.0;
        } else {
            dir = vRel > 0.0 ? 1.0 : -1.0;
        }
        // проскальзывание: пара трения μm₁g навстречу скольжению
        const double fB = -fMax * dir; // трение на брусок
        b.applyForce({(onCart ? 0.0 : F) + fB, 0.0});
        c.applyForce({(onCart ? F : 0.0) - fB, 0.0});
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double aCommon = p.F / (p.m1 + p.m2);
    // порог скольжения: трения должно хватить «пассажиру». Тянут
    // брусок: F ≤ μm₁g(m₁+m₂)/m₂; тянут тележку: F ≤ μg(m₁+m₂)
    const bool onCart = p.forceOn != 0;
    const double thr = onCart ? fMax * (p.m1 + p.m2) / p.m1
                              : fMax * (p.m1 + p.m2) / p.m2;
    const bool slide = p.F > thr;

    SceneMeta meta;
    meta.id = "stack";
    meta.section = "dynamics";
    meta.title = "Тело на теле (пары трения)";
    char sub[380];
    if (!slide)
        std::snprintf(sub, sizeof(sub),
                      "F = %.1f Н ≤ %s = %.1f Н → едут вместе: "
                      "a = F/(m₁+m₂) = %.1f м/с²",
                      p.F, onCart ? "μg(m₁+m₂)" : "μm₁g(m₁+m₂)/m₂", thr,
                      aCommon);
    else if (onCart)
        std::snprintf(sub, sizeof(sub),
                      "F = %.1f Н > μg(m₁+m₂) = %.1f Н → тележка вырывается, "
                      "брусок отстаёт: a₁ = μg = %.1f, a₂ = (F−μm₁g)/m₂ = "
                      "%.1f м/с² — брусок падает СЗАДИ",
                      p.F, thr, fMax / p.m1, (p.F - fMax) / p.m2);
    else
        std::snprintf(sub, sizeof(sub),
                      "F = %.1f Н > μm₁g(m₁+m₂)/m₂ = %.1f Н → брусок "
                      "скользит ВПЕРЁД: a₁ = (F−μm₁g)/m₁ = %.1f, "
                      "a₂ = μm₁g/m₂ = %.1f м/с²",
                      p.F, thr, (p.F - fMax) / p.m1, fMax / p.m2);
    meta.subtitle = sub;
    meta.notes = "Розовые стрелки — та самая пара сил III закона: трение "
                 "на брусок и на тележку равны по модулю и направлены в "
                 "противоположные стороны. Зелёная N — реакция опоры "
                 "тележки: пока брусок на ней, N = m₁g уравновешивает вес; "
                 "съехал — опора исчезла, и N исчезла вместе с ней: в "
                 "полёте на брусок действует только вес. На тележке — "
                 "своя тройка: вес m₂g, фиолетовое давление бруска P₁ "
                 "(пара к зелёной N — III закон: брусок давит на тележку "
                 "с той же силой, с какой тележка держит его) и зелёная "
                 "N₂ у пола: пока брусок на тележке, пол несёт ОБА тела "
                 "(N₂ = m₁g + m₂g), после схода остаётся N₂ = m₂g — "
                 "стрелка N₂ укорачивается на глазах. Куда соскользнёт "
                 "брусок, зависит "
                 "от того, к чему приложена тяга (поле «тяга действует "
                 "на»). Тяга на брусок: его толкает сила, тележку — только "
                 "трение, и при F > μm₁g(m₁+m₂)/m₂ брусок проскальзывает "
                 "ВПЕРЁД и съезжает с переднего края. Тяга на тележку: "
                 "тележку тянет сила, брусок — только трение; при "
                 "F > μg(m₁+m₂) тележка вырывается вперёд, брусок отстаёт "
                 "и падает СЗАДИ, там, где тележка уже проехала. Уменьшите "
                 "F или увеличьте μ — тела поедут как одно целое. Пол под "
                 "тележкой гладкий (в общем случае на тележку действует "
                 "ещё трение от опоры — см. конспект).";
    meta.theory = "В задачах с телом на теле важно учесть: сила трения в "
                  "месте соприкосновения действует и на верхнее тело, и на "
                  "нижнее — силы трения возникают парами, направлены в "
                  "разные стороны и равны по величине (III закон Ньютона), "
                  "а определяется их максимум весом ВЕРХНЕГО тела: "
                  "F_тр.макс = μ·m₁g. Если нижнее тело тоже движется, на "
                  "него дополнительно действует трение со стороны опоры. "
                  "Записывают II закон для каждого тела отдельно, а связь "
                  "между ними даёт трение. Куда съезжает верхнее тело, "
                  "зависит от приложения тяги: тянут верхнее — оно уходит "
                  "вперёд; тянут нижнее — верхнее отстаёт и падает сзади.";
    meta.formulas = {
        {"F_тр.макс = μ·m₁g", "пара трения: N равна весу верхнего тела"},
        {"a = F / (m₁ + m₂)", "движение вместе (без проскальзывания)"},
        {"тяга на брусок: a₁ = (F − μm₁g)/m₁", "брусок скользит ВПЕРЁД"},
        {"тяга на тележку: a₂ = (F − μm₁g)/m₂", "тележка вырывается вперёд"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = 3.2;
    meta.sampleEvery = 4;
    meta.showVelocity = true;
    meta.overlay = Overlay::Ground; // тележка на полу
    meta.axes = true;
    meta.pathDimBody = 0;      // s₁ — полёт бруска (до земли)
    meta.pathDimBody2 = 1;     // s₂ — путь тележки
    // размерные s — ГОРИЗОНТАЛЬНО, ниже пола: вдоль параболы бруска
    // размерная линия пересекала сцену и мешала читать движение
    meta.pathDimBelow = true;
    meta.bodies = {
        {"брусок", p.m1, 0.75, false, "#c9a06b", "#8a6238", "#5c4225", false,
         "block", 0.0},
        {"тележка", p.m2, 2.0, false, "#9dc4ff", "#3c78ff", "#2e4a7a", false,
         "block", 0.0},
    };
    meta.fields = {
        {"m1", "масса бруска (верх)", "кг", 0.5, 10.0, 0.1, p.m1},
        {"m2", "масса тележки (низ)", "кг", 0.5, 10.0, 0.1, p.m2},
        {"mu", "трение брусок–тележка", "", 0.0, 1.0, 0.01, p.mu},
        {"F", "сила тяги", "Н", 0.0, 20.0, 0.5, p.F},
        {"forceOn", "тяга действует на (0 брусок / 1 тележка)", "", 0.0, 1.0,
         1.0, static_cast<double>(p.forceOn)},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1, p.g},
    };
    meta.forceVecs = {
        {p.forceOn != 0 ? 1 : 0, "F", "#ff6b6b"},
        {0, "F_тр", "#ff5fd0"},
        {1, "F_тр", "#ff5fd0"},
        {0, "N", "#7ce38b"},   // реакция опоры тележки: исчезает в полёте
        {0, "m₁g", "#e8e8e8"}, // вес бруска: и на тележке, и в полёте
        // Якоря — из МЕСТ КОНТАКТА (P₁ — верх тележки, N₂ — пол): иначе
        // три вертикальные стрелки тележки ложатся одна на другую
        {1, "P₁", "#b9a0ff", 0.35, 1.0},  // давление бруска: пара к N
        {1, "N₂", "#7ce38b", -0.35, -1.0}, // реакция пола под тележкой
        {1, "m₂g", "#e8e8e8"}, // вес тележки
    };
    meta.forceValues = [m1 = p.m1, m2 = p.m2, F = p.F, fMax, halfCart,
                        halfTop = 0.75, onCart = (p.forceOn != 0),
                        g = p.g](const std::vector<Body>& bs, double) {
        const Body& b = bs[0];
        const Body& c = bs[1];
        // Силы взаимодействия исчезают с картинки ТОЛЬКО когда край
        // бруска сошёл с края тележки — тем же условием, что в физике:
        // раньше брусок ещё касался тележки, а F_тр уже пропадала.
        if (std::abs(b.pos.x - c.pos.x) > halfCart + halfTop)
            // полёт: опоры нет — N и P₁ исчезают вместе с ней; пол несёт
            // уже только тележку: N₂ падает с (m₁+m₂)g до m₂g
            return std::vector<Vec2>{onCart ? Vec2{F, 0.0} : Vec2{0.0, 0.0},
                                     {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0},
                                     {0.0, -m1 * g},
                                     {0.0, 0.0}, {0.0, m2 * g}, {0.0, -m2 * g}};
        const double vRel = b.vel.x - c.vel.x;
        double fB; // трение на брусок: плюс — вперёд
        if (std::abs(vRel) < 1e-4) {
            const double mPas = onCart ? m1 : m2;
            const double T = mPas * F / (m1 + m2);
            if (std::abs(T) <= fMax)
                fB = onCart ? T : -T;       // едут вместе
            else
                fB = onCart ? fMax : -fMax; // вот-вот проскальзывает
        } else {
            fB = vRel > 0.0 ? -fMax : fMax;
        }
        // На бруске — полная вертикаль: вес m₁g вниз и реакция опоры
        // N = m₁g вверх. На тележке — вес m₂g, давление бруска
        // P₁ = m₁g (пара к N, III закон) и реакция пола N₂ = m₁g + m₂g:
        // пол несёт ОБА тела, пока брусок на тележке.
        return std::vector<Vec2>{{F, 0.0}, {fB, 0.0}, {-fB, 0.0},
                                 {0.0, m1 * g}, {0.0, -m1 * g},
                                 {0.0, -m1 * g},
                                 {0.0, (m1 + m2) * g},
                                 {0.0, -m2 * g}};
    };
    meta.totalEnergy = [m1 = p.m1, g = p.g](const std::vector<Body>& bs) {
        return 0.5 * bs[0].mass * bs[0].vel.len2() +
               0.5 * bs[1].mass * bs[1].vel.len2() +
               m1 * g * bs[0].pos.y; // + PE бруска (падение после схода)
    };
    meta.stopWhen = [](const std::vector<Body>& bs, double) {
        // брусок коснулся пола (полувысота 0.375) — конец полёта
        return bs[0].pos.y <= 0.40 || bs[0].pos.x > 38.0 || bs[1].pos.x > 38.0;
    };
    return meta;
}

StackParams makeStackParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildStack(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    StackParams p;
    p.m1 = field("m1", get(in, "m1", p.m1));
    p.m2 = field("m2", get(in, "m2", p.m2));
    p.mu = field("mu", get(in, "mu", p.mu));
    p.F = field("F", get(in, "F", p.F));
    p.forceOn = static_cast<int>(
        field("forceOn", get(in, "forceOn", p.forceOn)));
    p.g = field("g", get(in, "g", p.g));
    return p;
}

// ---------- Динамика: связанные тела (блок и нить) ----------

SceneMeta buildAtwood(World& w, const AtwoodParams& p) {
    // Брусок на столе, нить через идеальный блок на краю, груз висит.
    // Нить нерастяжима → ускорения равны по модулю; нить невесома, блок
    // без массы → натяжение одинаково по всей длине. Для каждого тела —
    // свой II закон; натяжение — множитель Лагранжа связи.
    const double H = 5.0;   // высота стола (столешница на y = H)
    Body block;             // брусок на столе
    block.setMass(p.m1);
    block.pos = {-4.6, H + 0.45}; // полувысота бруска над столешницей
    block.radius = 0.9;
    w.addBody(block);
    Body pulley;            // шкив на краю стола (ось — за торцом)
    pulley.setMass(0.0);
    // верх шкива — на высоте нити бруска (столешница + полувысота
    // бруска): нить касается только ВЕРХНЕЙ ПРАВОЙ четверти обода.
    // Ось на x = 0.8: обод от x = 0.38 — шкив не касается торца стола
    pulley.pos = {0.8, H + 0.45 - 0.42};
    pulley.radius = 0.50;
    w.addBody(pulley);
    Body load;              // висящий груз: под правой точкой обода —
    load.setMass(p.m2);     // нить через верхнюю четверть, груз правее торца
    load.pos = {1.22, H - 2.3};
    load.radius = 0.6;
    w.addBody(load);

    const double fMax = p.mu * p.m1 * p.g;
    // Натяжение из системы уравнений (для покоя и движения — своё):
    w.setForces([m1 = p.m1, m2 = p.m2, fMax, g = p.g](std::vector<Body>& bs) {
        Body& b = bs[0]; // брусок (+x — к блоку)
        Body& l = bs[2]; // груз (вниз −y)
        const double v = b.vel.x; // нить: v бруска = |v| груза (вниз)
        const bool atRest = std::abs(v) < 1e-4;
        double a, T;
        if (atRest && m2 * g <= fMax) {
            a = 0.0;      // трение покоя держит систему
            T = m2 * g;
        } else {
            a = (m2 * g - fMax) / (m1 + m2);
            T = m2 * (g - a);
        }
        // Трение на брусок: покой — компенсирует T; скольжение — μN
        // против движения (при старте скольжения — против силы).
        const double fr = (atRest && a == 0.0)
            ? -T
            : -fMax * (atRest ? 1.0 : (v > 0.0 ? 1.0 : -1.0));
        b.applyForce({T + fr, 0.0});
        l.applyForce({0.0, T - m2 * g});
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double aRun = (p.m2 * p.g - fMax) / (p.m1 + p.m2);
    const double T = p.m2 * (p.g - aRun);
    const bool rest = p.m2 * p.g <= fMax;
    const double drop = (H - 2.3) - 0.6; // до пола от старта груза
    const double tFall = aRun > 0.05 ? std::sqrt(2.0 * drop / aRun) : 3.0;

    SceneMeta meta;
    meta.id = "atwood";
    meta.section = "dynamics";
    meta.title = "Связанные тела (блок и нить)";
    char sub[320];
    if (rest)
        std::snprintf(sub, sizeof(sub),
                      "m₂g = %.1f Н ≤ μm₁g = %.1f Н → система ПОКОИТСЯ "
                      "(натяжение T = m₂g = %.1f Н)",
                      p.m2 * kG, fMax, p.m2 * kG);
    else
        std::snprintf(sub, sizeof(sub),
                      "a = (m₂g − μm₁g)/(m₁+m₂) = %.2f м/с², "
                      "T = m₂(g−a) = %.1f Н (m₁=%.1f, m₂=%.1f, μ=%.2f)",
                      aRun, T, p.m1, p.m2, p.mu);
    meta.subtitle = sub;
    meta.notes = "Жёлтые T — натяжение: одинаково у бруска и груза (нить "
                 "невесома, блок идеален). Белая m₁g и зелёная N — вес "
                 "бруска и реакция стола: по вертикали брусок в "
                 "равновесии, N = m₁g. Нить нерастяжима: ускорения равны "
                 "по модулю. Брусок: T − F_тр = m₁a; груз: m₂g − T = m₂a; "
                 "a = (m₂g − μm₁g)/(m₁+m₂). Поднимите μ так, чтобы "
                 "μm₁g ≥ m₂g — система остановится.";
    meta.theory = "Алгоритм задач со связанными телами: сделать рисунок; "
                  "записать второй закон Ньютона для каждого тела в "
                  "отдельности; если нить нерастяжима — ускорения всех тел "
                  "одинаковы по модулю; если нить невесома, блок не имеет "
                  "массы и трения в оси нет — сила натяжения одинакова в "
                  "любой точке нити. Сила натяжения направлена вдоль нити "
                  "от тела. Здесь на брусок вдоль стола тянет T и тормозит "
                  "трение μm₁g, на груз — вниз m₂g и вверх T: нить "
                  "«передаёт» взаимодействие через блок.";
    meta.formulas = {
        {"T − F_тр = m₁a", "II закон для бруска на столе"},
        {"m₂g − T = m₂a", "II закон для висящего груза"},
        {"a = (m₂g − μm₁g)/(m₁+m₂)", "ускорение системы"},
        {"T = m₂(g − a)", "натяжение нити"},
        {"m₂g ≤ μm₁g", "условие покоя (трение покоя держит)"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = rest ? 3.0 : tFall + 0.35;
    meta.sampleEvery = 4;
    meta.overlay = Overlay::Ground;
    meta.tableH = H;
    meta.axes = true;
    meta.pathDimBody = 0;      // путь бруска по столу
    meta.pathDimBody2 = 2;     // h — ВЕРТИКАЛЬНЫЙ путь груза вниз
    meta.pathDimName2 = "h";   // груз идёт вниз — путь обозначают h
    // Шесть стрелок сил без v — подписи не слипаются (v есть в HUD)
    meta.ropes = {{0, 1}, {1, 2}};
    meta.bodies = {
        {"брусок", p.m1, 0.9, false, "#c9a06b", "#8a6238", "#5c4225", false,
         "block", 0.0},
        {"блок", 0.0, 0.42, true, "#9aa4b8", "#4a5568", "#9aa4b8", false,
         "pulley", 0.0},
        {"груз", p.m2, 0.6, false, "#7ce38b", "#28a745", "#2e6b3a", false,
         "block", 0.0},
    };
    meta.fields = {
        {"m1", "масса бруска на столе", "кг", 0.5, 10.0, 0.1, p.m1},
        {"m2", "масса висящего груза", "кг", 0.5, 10.0, 0.1, p.m2},
        {"mu", "трение бруска о стол", "", 0.0, 1.0, 0.01, p.mu},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1, p.g},
    };
    meta.forceVecs = {
        {0, "T", "#ffd166"},
        {0, "F_тр", "#ff5fd0"},
        {0, "N", "#7ce38b"},   // реакция стола: брусок не проваливается
        {0, "m₁g", "#e8e8e8"}, // вес бруска — верхнего тела
        {2, "T", "#ffd166"},
        {2, "m₂g", "#e8e8e8"},
    };
    meta.forceValues = [m1 = p.m1, m2 = p.m2, fMax, g = p.g]
                       (const std::vector<Body>& bs, double) {
        const Body& b = bs[0];
        const double v = b.vel.x;
        const bool atRest = std::abs(v) < 1e-4;
        double a, T;
        if (atRest && m2 * g <= fMax) {
            a = 0.0; T = m2 * g;
        } else {
            a = (m2 * g - fMax) / (m1 + m2);
            T = m2 * (g - a);
        }
        const double fr = (atRest && a == 0.0)
            ? -T
            : -fMax * (atRest ? 1.0 : (v > 0.0 ? 1.0 : -1.0));
        // вертикаль бруска уравновешена: N = m₁g (он едет по столу,
        // не проваливаясь и не подпрыгивая)
        return std::vector<Vec2>{{T, 0.0}, {fr, 0.0},
                                 {0.0, m1 * g}, {0.0, -m1 * g},
                                 {0.0, T}, {0.0, -m2 * g}};
    };
    meta.totalEnergy = [m2 = p.m2, g = p.g](const std::vector<Body>& bs) {
        return 0.5 * bs[0].mass * bs[0].vel.len2() +
               0.5 * bs[2].mass * bs[2].vel.len2() + m2 * g * bs[2].pos.y;
    };
    meta.stopWhen = [](const std::vector<Body>& bs, double) {
        return bs[2].pos.y < 0.55; // груз коснулся пола
    };
    return meta;
}

AtwoodParams makeAtwoodParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildAtwood(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    AtwoodParams p;
    p.m1 = field("m1", get(in, "m1", p.m1));
    p.m2 = field("m2", get(in, "m2", p.m2));
    p.mu = field("mu", get(in, "mu", p.mu));
    p.g = field("g", get(in, "g", p.g));
    return p;
}

// ---------- Динамика: вес тела (лифт) ----------

SceneMeta buildElevator(World& w, const ElevatorParams& p) {
    // Груз на пружинных весах в кабине лифта. Кабина — статичное тело,
    // её ведёт stepHook по программе: покой → разгон a → равномерно →
    // торможение −a → покой. Вес P = k·x читается по пружине:
    // P = m(g + a) при разгоне вверх, P = m(g − a) при спуске,
    // при a = g вниз — невесомость (пружина недеформирована).
    // старт кабины: пол на уровне y = 0 — ось x проходит в кадре
    // (весь размах кадра тот же: 0..14.1 м)
    const double y0 = 3.6;
    const double xCab = 1.2; // x кабины: СДВИНУТА с оси y (см. ниже)
    const double len0 = 0.6; // длина недеформированной пружины, м
    const double c = 8.0;    // демпфирование весов, кг/с (весы быстро успокаиваются)

    // Кабину СДВИГАЕМ с оси y (x = 0 → 1.2): ось больше не проходит сквозь
    // кабину, и подпись P, поднимающаяся с кабиной, не чиркает по
    // подписи оси у верхней кромки (физика — только по вертикали)
    Body load;
    load.setMass(p.m);
    load.pos = {xCab, y0 - len0};
    load.radius = 0.35;
    w.addBody(load);
    Body cab;
    cab.setMass(0.0);
    cab.pos = {xCab, y0};
    cab.radius = 1.1;
    w.addBody(cab);

    const double k = p.k;
    w.setForces([k, c, g = p.g](std::vector<Body>& bs) {
        forces::gravity(bs, 0.0, -g);
        forces::spring(bs, 0, 1, k, 0.6, c); // груз — кабина (весы)
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    // Программа кабины — по выбранной подсцене (выбор слева):
    // пауза 0.5 с → разгон tAcc → равномерно → [торможение] → покой.
    // «покой» — весь прогон P = mg; «разгон» — акцент на P = m(g+a);
    // «равномерно» — короткий разгон, почти весь прогон cruise
    // (P = mg); «торможение» — cruise до t = 4, затем −a (P < mg).
    const double acc = p.a;
    const double tAcc = p.phase == 1 ? 1.5 : 0.7;
    const double tCruise = p.phase == 3 ? 4.0 : 1e9;
    struct Program {
        double a, tAcc, tCruise;
        // y и v кабины от времени (кусочно-квадратичная скорость)
        void at(double t, double& y, double& v) const {
            const double t0 = 0.5;
            if (t < t0 || tAcc <= 0.0) { y = 0.0; v = 0.0; return; }
            const double t1 = t0 + tAcc;
            const double v2 = a * tAcc;
            if (t < t1) {
                const double s = t - t0;
                y = 0.5 * a * s * s; v = a * s; return;
            }
            const double y1 = 0.5 * a * tAcc * tAcc;
            if (t < tCruise) { y = y1 + v2 * (t - t1); v = v2; return; }
            const double y2 = y1 + v2 * (tCruise - t1);
            const double s = t - tCruise;
            if (s < v2 / a) {
                y = y2 + v2 * s - 0.5 * a * s * s; v = v2 - a * s;
            } else {
                const double s0 = v2 / a;
                y = y2 + v2 * s0 - 0.5 * a * s0 * s0;
                v = 0.0;
            }
        }
    };
    const Program prog{p.phase == 0 ? 0.0 : acc, tAcc, tCruise};
    const double tEnd = 8.0;

    SceneMeta meta;
    meta.id = "elevator";
    meta.section = "dynamics";
    meta.title = "Вес тела (лифт)";
    meta.stepHook = [prog, y0, xCab, half = 0.6](World& world, double t) {
        double y = 0.0, v = 0.0;
        prog.at(t, y, v);
        world.body(1).pos = {xCab, y0 + y};
        world.body(1).vel = {0.0, v};
    };

    const double P0 = p.m * p.g;
    const double Pup = p.m * (p.g + std::abs(acc));
    const double kOver = Pup / P0;
    const char* phName = p.phase == 0 ? "покой"
                       : p.phase == 1 ? "разгон вверх"
                       : p.phase == 2 ? "равномерно"
                                     : "торможение";
    char sub[300];
    std::snprintf(sub, sizeof(sub),
                  "m = %.1f кг, a = %.1f м/с² · стадия «%s»: P₀ = mg = "
                  "%.1f Н; при разгоне P = m(g+a) = %.1f Н (перегрузка "
                  "%.2f); при торможении P = m(g−a)",
                  p.m, std::abs(acc), phName, P0,
                  p.m * (p.g + std::abs(acc)), kOver);
    meta.subtitle = sub;
    meta.notes = "Стадии кабины выбираются слева: «покой» — вес P₀ = mg; "
                 "«разгон» — перегрузка: P = m(g+a) (пружина весов "
                 "растянута сильнее, жёлтая стрелка длиннее); "
                 "«равномерно» — как ни быстро едем, P = mg; "
                 "«торможение» — потеря веса: P = m(g−a), при a → g — "
                 "невесомость. Поставьте a = −g: кабина падает свободно, "
                 "пружина сжимается, P = 0. Вес не рисуют — рисуют "
                 "равную ему силу упругости.";
    meta.formulas = {
        {"P = m(g + a)", "вес при ускорении опоры вверх (перегрузка)"},
        {"P = m(g − a)", "вес при ускорении вниз"},
        {"P = 0 при a = g", "невесомость (свободное падение)"},
        {"k = P / P₀", "перегрузка (безразмерная), P₀ = mg"},
        {"P = F_упр = k·x", "вес по показанию пружинных весов"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = tEnd;
    meta.sampleEvery = 4;
    meta.springs = {{0, 1}};
    // Две стрелки (P и mg) без v — подписи не слипаются
    meta.axes = true;
    meta.bodies = {
        {"груз", p.m, 0.5, false, "#7ce38b", "#28a745", "#2e6b3a", false,
         "block", 0.0},
        // кабина: pos — ПОТОЛОК, короб 4.8×3.6 м висит ниже, трос вверх
        {"кабина", 0.0, 2.4, true, "#9aa4b8", "#4a5568", "#9aa4b8", false,
         "cabin", 0.0},
    };
    meta.hudValues = {{"phase", double(p.phase)}};
    meta.fields = {
        {"phase", "стадия кабины", "", 0, 3, 1, double(p.phase),
         {"покой: P = mg", "разгон: P = m(g+a)", "равномерно: P = mg",
          "торможение: P = m(g−a)"}},
        {"m", "масса груза", "кг", 0.5, 10.0, 0.1, p.m},
        {"a", "ускорение лифта (−g — невесом.)", "м/с²", -9.81, 6.0, 0.1, p.a},
        {"k", "жёсткость весов", "Н/м", 10.0, 300.0, 1.0, p.k},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1, p.g},
    };
    meta.forceVecs = {
        // метка КОРОТКАЯ: широкая «P = F_упр = +78.5 Н» не могла
        // уйти вбок от линии mg и уезжала вверх под подпись оси y
        {0, "P", "#ffd166"},
        {0, "mg", "#e8e8e8"},
    };
    meta.forceValues = [k, len0, g = p.g](const std::vector<Body>& bs, double) {
        // Сила упругости пружины на груз (реакция весов = −вес).
        Vec2 r = bs[0].pos - bs[1].pos;
        const double d = r.len();
        Vec2 fUp = d > 0.0 ? r * (-(d - len0) * k / d) : Vec2{};
        return std::vector<Vec2>{fUp, {0.0, -bs[0].mass * g}};
    };
    meta.totalEnergy = [k, len0, g = p.g](const std::vector<Body>& bs) {
        const Body& b = bs[0];
        Vec2 r = b.pos - bs[1].pos;
        const double d = r.len();
        return 0.5 * b.mass * b.vel.len2() + b.mass * g * b.pos.y +
               0.5 * k * (d - len0) * (d - len0);
    };
    return meta;
}

ElevatorParams makeElevatorParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildElevator(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    ElevatorParams p;
    p.phase = (int)field("phase", get(in, "phase", p.phase));
    p.m = field("m", get(in, "m", p.m));
    p.a = field("a", get(in, "a", p.a));
    p.k = field("k", get(in, "k", p.k));
    p.g = field("g", get(in, "g", p.g));
    return p;
}

// ---------- Динамика: закон всемирного тяготения ----------

SceneMeta buildGrav(World& w, const GravParams& p) {
    // Планета (шар радиуса R) и пробное тело на высоте h над поверхностью.
    // F = G·M·m/r² — сила растёт по мере приближения: ускорение у
    // поверхности g = GM/R², на высоте g_h = gR²/(R+h)².
    const double R = 4.0;   // радиус планеты, м (масштаб сцены)
    Body body;
    body.setMass(p.m);
    body.pos = {0.0, R + p.h};
    body.radius = 0.6;
    w.addBody(body);
    Body planet;
    planet.setMass(0.0);   // планета неподвижна (M ≫ m)
    planet.pos = {0.0, 0.0};
    planet.radius = R;
    w.addBody(planet);

    const double GM = p.g * R * R; // G = 1: ускорение у поверхности = g
    w.setForces([GM, m = p.m](std::vector<Body>& bs) {
        Vec2 r = bs[1].pos - bs[0].pos; // от тела к планете
        const double d2 = r.len2();
        if (d2 > 1e-9) bs[0].applyForce(r * (GM * m / d2 / std::sqrt(d2)));
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double r0 = R + p.h;
    const double gS = GM / (R * R);
    const double vImp = std::sqrt(2.0 * GM * (1.0 / R - 1.0 / r0));
    // Время свободного падения с r0 до поверхности (точная формула
    // радиального падения: усиление g по мере приближения учтено).
    const double x = R / r0;
    const double tFall = x < 1.0
        ? std::sqrt(r0 * r0 * r0 / (2.0 * GM)) *
          (std::acos(std::sqrt(x)) + std::sqrt(x * (1.0 - x)))
        : 0.0;
    const double tEff = std::max(tFall + 0.4, 1.5);

    SceneMeta meta;
    meta.id = "gravitation";
    meta.section = "dynamics";
    meta.title = "Закон всемирного тяготения";
    char sub[340];
    std::snprintf(sub, sizeof(sub),
                  "R = %.0f м, g = %.1f м/с² (GM = gR² = %.0f); на старте "
                  "r₀ = R + h = %.1f м: g_h = gR²/r₀² = %.1f м/с²; "
                  "v у поверхности = √(2GM(1/R − 1/r₀)) = %.1f м/с",
                  R, p.g, GM, r0, gS * R * R / (r0 * r0), vImp);
    meta.subtitle = sub;
    meta.notes = "Красная стрелка F — сила притяжения: тело падает, r "
                 "уменьшается, сила растёт как 1/r² — стрелка ускорения g "
                 "удлиняется по мере приближения к планете. Сравните "
                 "ускорение у поверхности (g = GM/R²) и на старте "
                 "(g_h = gR²/(R+h)²): уже на высоте в один радиус "
                 "притяжение вчетверо слабее. Сила тяжести — проявление "
                 "закона всемирного тяготения: mg = GMm/R².";
    meta.theory = "Все тела притягиваются друг к другу с силами, прямо "
                  "пропорциональными их массам и обратно пропорциональными "
                  "квадрату расстояния: F = G·M·m/r². Запись справедлива "
                  "для материальных точек, шаров и сфер (r — между "
                  "центрами). G — гравитационная постоянная, одинакова "
                  "для всех тел в природе: G = 6,67·10⁻¹¹ Н·м²/кг². Одно "
                  "из проявлений — сила тяжести: mg = GMm/R², "
                  "g = GM/R² — ускорение свободного падения у поверхности. "
                  "На высоте h над поверхностью g_h = GM/(R+h)² = "
                  "gR²/(R+h)² — притяжение ослабевает как квадрат радиуса "
                  "орбиты.";
    meta.formulas = {
        {"F = G·M·m / r²", "закон всемирного тяготения"},
        {"G = 6,67·10⁻¹¹ Н·м²/кг²", "гравитационная постоянная"},
        {"g = GM / R²", "ускорение у поверхности планеты"},
        {"g_h = gR² / (R+h)²", "на высоте h над поверхностью"},
        {"v = √(2GM(1/R − 1/r₀))", "скорость падения с высоты (энергия)"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    meta.showVelocity = true;
    meta.showAccel = true;
    meta.accelSymbol = "g";
    meta.bodies = {
        {"тело", p.m, 0.6, false, "#8cc8ff", "#3c78ff", "#32508c", false, "", 0.0},
        {"планета", GM, R, true, "#c9a06b", "#8a6238", "#9aa4b8", false, "", 0.0},
    };
    meta.fields = {
        {"g", "ускорение у поверхности", "м/с²", 1.0, 25.0, 0.1, p.g},
        {"m", "масса тела", "кг", 0.5, 10.0, 0.1, p.m},
        {"h", "высота старта над поверхностью", "м", 4.0, 40.0, 0.5, p.h},
    };
    meta.forceVecs = {
        {0, "F", "#ff6b6b"},
    };
    meta.forceValues = [GM, m = p.m](const std::vector<Body>& bs, double) {
        Vec2 r = bs[1].pos - bs[0].pos;
        const double d = r.len();
        Vec2 f = d > 1e-9 ? r * (GM * m / (d * d * d)) : Vec2{};
        return std::vector<Vec2>{f};
    };
    meta.totalEnergy = [GM, m = p.m](const std::vector<Body>& bs) {
        Vec2 r = bs[1].pos - bs[0].pos;
        return 0.5 * m * bs[0].vel.len2() - GM * m / r.len();
    };
    meta.stopWhen = [R](const std::vector<Body>& bs, double) {
        return (bs[0].pos - bs[1].pos).len() <= R + 0.55; // коснулись планеты
    };
    return meta;
}

GravParams makeGravParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildGrav(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    GravParams p;
    p.g = field("g", get(in, "g", p.g));
    p.m = field("m", get(in, "m", p.m));
    p.h = field("h", get(in, "h", p.h));
    return p;
}

// ---------- Динамика: спутники (первая космическая, Кеплер) ----------

SceneMeta buildOrbit(World& w, const OrbitParams& p) {
    // Спутник на круговой орбите: v = √(GM/r) (на нулевой высоте — первая
    // космическая v₁ = √(gR)). vf < 1 — эллипс с падением к поверхности,
    // vf > 1 — вытянутый эллипс. Период — III закон Кеплера: T ∝ r^3/2.
    const double R = 6.0;   // радиус планеты, м
    const double GM = 200.0; // масштаб сцены: g = GM/R² ≈ 5.6 м/с²
    const double r = R * (1.0 + p.hR);
    const double vCirc = std::sqrt(GM / r);
    const double v = p.vf * vCirc;

    Body sat;
    sat.setMass(1.0);
    sat.pos = {r, 0.0};
    sat.vel = {0.0, v}; // по касательной — против часовой стрелки
    sat.radius = 0.35;
    w.addBody(sat);
    Body planet;
    planet.setMass(0.0);
    planet.pos = {0.0, 0.0};
    planet.radius = R;
    w.addBody(planet);

    w.setForces([GM](std::vector<Body>& bs) {
        Vec2 r = bs[1].pos - bs[0].pos;
        const double d2 = r.len2();
        if (d2 > 1e-9)
            bs[0].applyForce(r * (GM / d2 / std::sqrt(d2)));
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    // Полуось из вис-вива: 1/a = 2/r − v²/GM; период Кеплера T = 2π√(a³/GM).
    const double invA = 2.0 / r - v * v / GM;
    const double a = invA > 1e-9 ? 1.0 / invA : r;      // связанная орбита
    const double T = 2.0 * std::numbers::pi * std::sqrt(a * a * a / GM);
    const double tEff = std::min(1.15 * T, 45.0);
    const double gS = GM / (R * R);
    const double v1 = std::sqrt(gS * R); // первая космическая (h = 0)

    SceneMeta meta;
    meta.id = "orbit";
    meta.section = "dynamics";
    meta.title = "Спутники (первая космическая)";
    char sub[340];
    std::snprintf(sub, sizeof(sub),
                  "r = %.1f м: v_круг = √(GM/r) = %.2f м/с, сейчас v = %.2f "
                  "(×%.2f); T = 2π√(r³/GM) = %.1f с; h = 0 → v₁ = √(gR) = %.2f м/с",
                  r, vCirc, v, p.vf, T, v1);
    meta.subtitle = sub;
    meta.notes = p.vf > 0.99 && p.vf < 1.01
        ? "Круговая орбита: притяжение — центростремительная сила, "
          "GMm/r² = mv²/r → v = √(GM/r). Спутник непрерывно «падает» на "
          "планету, но скорость так велика, что кривизна траектории "
          "совпадает с кривизной планеты. На нулевой высоте это первая "
          "космическая скорость v₁ = √(gR). Уменьшите vf — эллипс "
          "сожмётся и спутник упадёт на поверхность; увеличьте — "
          "вытянутый эллипс с медленным апогеем."
        : p.vf < 0.99
        ? "Скорость меньше круговой: эллипс с падением к планете — "
          "траектория не замыкается на круг, спутник снижается к "
          "поверхности и «падает»: так выглядит недостаток скорости "
          "для орбиты (первая космическая не достигнута)."
        : "Скорость больше круговой: вытянутый эллипс — в апогее далеко "
          "от планеты спутник движется медленно, в перигее быстро. "
          "Период растёт быстрее радиуса: T² ∝ a³ (III закон Кеплера).";
    meta.theory = "Движение спутника — свободное падение: отличие от "
                  "снаряда лишь в том, что скорость так велика, что радиус "
                  "кривизны траектории равен радиусу планеты. Для круговой "
                  "орбиты тяготение играет роль центростремительной силы: "
                  "GMm/r² = mv²/r → v = √(GM/r) = √(gR²/(R+h)). На нулевой "
                  "высоте это первая космическая скорость v₁ = √(gR) "
                  "(для Земли ≈ 7,9 км/с). Период обращения по III закону "
                  "Кеплера: T = 2π√(r³/GM), т.е. T² ∝ r³ — периоды двух "
                  "спутников относятся как кубы радиусов: "
                  "T₁²/T₂² = R₁³/R₂³. Орбита радиусом ≈ 6,6R_Земли имеет "
                  "период 24 часа (геостационарная): спутник «висит» над "
                  "точкой экватора — это используют в космической радиосвязи.";
    meta.formulas = {
        {"v = √(GM/r) = √(gR²/(R+h))", "круговая орбита на высоте h"},
        {"v₁ = √(gR)", "первая космическая (h = 0)"},
        {"T = 2π√(r³/GM)", "период обращения (Кеплер)"},
        {"T₁²/T₂² = R₁³/R₂³", "III закон Кеплера"},
        {"r = 6,6·R_З → T = 24 ч", "геостационарная орбита"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 480.0; // быстрая близкая орбита — шаг вдвое мельче
    meta.duration = tEff;
    meta.sampleEvery = 8;
    meta.showVelocity = true;
    meta.accelSymbol = "g";
    // Пунктирное кольцо радиуса старта: «плановая» круговая орбита —
    // при vf ≠ 1 траектория (эллипс) отходит от кольца.
    meta.overlay = Overlay::CircleAxes;
    meta.circleCenterX = 0.0;
    meta.circleCenterY = 0.0;
    meta.circleRadius = r;
    meta.bodies = {
        {"спутник", 1.0, 0.35, false, "#8cc8ff", "#3c78ff", "#32508c", false, "", 0.0},
        {"планета", 0.0, R, true, "#c9a06b", "#8a6238", "#9aa4b8", false,
         "", 0.0},
    };
    meta.fields = {
        {"hR", "высота старта (в радиусах R)", "R", 0.0, 3.0, 0.05, p.hR},
        {"vf", "скорость (× круговая)", "", 0.55, 1.3, 0.05, p.vf},
    };
    meta.forceVecs = {
        {0, "F", "#ff6b6b"},
    };
    meta.forceValues = [GM](const std::vector<Body>& bs, double) {
        Vec2 r = bs[1].pos - bs[0].pos;
        const double d = r.len();
        Vec2 f = d > 1e-9 ? r * (GM / (d * d * d)) : Vec2{};
        return std::vector<Vec2>{f};
    };
    meta.totalEnergy = [GM](const std::vector<Body>& bs) {
        Vec2 r = bs[1].pos - bs[0].pos;
        return 0.5 * bs[0].mass * bs[0].vel.len2() - GM * bs[0].mass / r.len();
    };
    meta.stopWhen = [R](const std::vector<Body>& bs, double) {
        return (bs[0].pos - bs[1].pos).len() <= R + 0.3; // упал на планету
    };
    return meta;
}

OrbitParams makeOrbitParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildOrbit(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    OrbitParams p;
    p.hR = field("hR", get(in, "hR", p.hR));
    p.vf = field("vf", get(in, "vf", p.vf));
    return p;
}

// ---------- Динамика: поворот машины ----------

SceneMeta buildCarTurn(World& w, const CarTurnParams& p) {
    // Машина проходит поворот радиуса R со скоростью v. Держит на
    // траектории трение покоя шин — оно направлено К ЦЕНТРУ (помогает
    // поворачивать, а не против поворота — частая ошибка!). Пока
    // mv²/R ≤ μmg — точная центростремительная, иначе сцепление срывает и
    // машину уносит наружу по касательной (трение скольжения гасит
    // боковой дрейф).
    Body car;
    car.setMass(1000.0);
    car.pos = {p.R, 0.0};
    car.vel = {0.0, p.v}; // против часовой стрелки
    car.radius = 1.1;
    w.addBody(car);

    const double m = car.mass;
    const double g = kG;
    const double mu = p.mu, R = p.R;
    const bool holds = p.v * p.v / R <= mu * g;
    const double v0sq = p.v * p.v; // на круге скорость по модулю постоянна
    w.setForces([m, g, mu, R, holds, v0sq, broken = false](
                    std::vector<Body>& bs) mutable {
        Body& c = bs[0];
        const double rad = std::max(c.pos.len(), 1e-6);
        Vec2 rHat = c.pos / rad;          // наружу от центра
        if (holds && !broken) {
            // точная центростремительная (v по модулю постоянна → сила
            // зависит только от позиции: симплектичность сохраняется)
            c.applyForce(-rHat * (m * v0sq / R));
        } else {
            // срыв: трение скольжения гасит радиальный дрейф наружу
            const double vRad = c.vel.dot(rHat);
            if (std::abs(vRad) > 1e-4)
                c.applyForce(-rHat * (mu * m * g * (vRad > 0 ? 1.0 : -1.0)));
        }
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double vMax = std::sqrt(mu * g * R);
    const double aNeed = p.v * p.v / R;
    const double tEff = holds
        ? std::min(1.25 * 2.0 * std::numbers::pi * R / p.v, 30.0)
        : 6.0;

    SceneMeta meta;
    meta.id = "car_turn";
    meta.section = "dynamics";
    meta.title = "Поворот машины (трение)";
    char sub[340];
    if (holds)
        std::snprintf(sub, sizeof(sub),
                      "R = %.0f м, v = %.1f м/с: нужно v²/R = %.1f м/с² ≤ "
                      "μg = %.1f — ДЕРЖИТ; v_max = √(μgR) = %.1f м/с",
                      R, p.v, aNeed, mu * g, vMax);
    else
        std::snprintf(sub, sizeof(sub),
                      "R = %.0f м, v = %.1f м/с: нужно v²/R = %.1f м/с² > "
                      "μg = %.1f — ЗОНОС НАРУЖУ; v_max = √(μgR) = %.1f м/с",
                      R, p.v, aNeed, mu * g, vMax);
    meta.subtitle = sub;
    meta.notes = holds
        ? "Розовая стрелка F_тр направлена К ЦЕНТРУ окружности — "
          "именно трение шин о дорогу держит машину на повороте "
          "(ошибка: считать, что трение мешает повороту — оно его "
          "создаёт). Требуется центростремительная mv²/R, шины могут "
          "дать не больше μmg: пока v ≤ √(μgR), машина идёт по кругу. "
          "Снизьте μ или поднимите v — и начнётся занос."
        : "Сцепления не хватает: трение покоя не может дать нужную "
          "центростремительную mv²/R > μmg. Сцепление срывается — машину "
          "уносит наружу по касательной: трение скольжения шин лишь "
          "тормозит боковой дрейф. Увеличьте μ (сухой асфальт) или "
          "снизьте скорость до v_max = √(μgR) — поворот снова будет "
          "держаться.";
    meta.theory = "Если тело движется по твёрдой горизонтальной "
                  "поверхности по окружности (автомобиль проходит "
                  "поворот), силой, удерживающей тело на траектории, "
                  "является сила трения. При этом она направлена в "
                  "сторону поворота, к центру окружности, а не против "
                  "поворота (наиболее частая ошибка) — она помогает "
                  "машине поворачивать. Максимальное трение покоя шин "
                  "μmg ограничивает центростремительную силу: mv²/R ≤ "
                  "μmg, откуда максимальная скорость на повороте "
                  "v_max = √(μgR) — не зависит от массы машины. Одну ось "
                  "выбирают по центростремительному ускорению (к центру), "
                  "вторую — перпендикулярно ей.";
    meta.formulas = {
        {"a_ц = v² / R", "центростремительное ускорение на повороте"},
        {"m·v²/R ≤ μmg", "трение покоя шин держит поворот"},
        {"v_max = √(μgR)", "максимальная скорость без заноса"},
        {"a_n = v²/R = ω²R = vω", "центростремительное ускорение"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    meta.showVelocity = true;
    meta.overlay = Overlay::CircleAxes;
    meta.circleCenterX = 0.0;
    meta.circleCenterY = 0.0;
    meta.circleRadius = R;
    meta.bodies = {
        {"машина", m, 1.1, false, "#ffb347", "#ff7b00", "#8c5a1e", false,
         "", 0.0},
    };
    meta.fields = {
        {"R", "радиус поворота", "м", 4.0, 30.0, 0.5, p.R},
        {"v", "скорость машины", "м/с", 2.0, 15.0, 0.5, p.v},
        {"mu", "сцепление шин μ", "", 0.1, 1.0, 0.05, p.mu},
    };
    meta.forceVecs = {
        {0, "F_тр", "#ff5fd0"},
    };
    meta.forceValues = [m, g, mu, R, v0sq](const std::vector<Body>& bs, double) {
        const Body& c = bs[0];
        const double rad = std::max(c.pos.len(), 1e-6);
        Vec2 rHat = c.pos / rad;
        // к центру: пока держит — ровно требуемая mv²/R, после срыва —
        // трение скольжения μmg против бокового дрейфа наружу
        const double f = std::min(m * v0sq / R, mu * m * g);
        const double vRadOut = c.vel.dot(rHat);
        Vec2 dir = vRadOut < -1e-4 ? rHat : -rHat; // трение к центру дуги
        return std::vector<Vec2>{dir * f};
    };
    meta.totalEnergy = [](const std::vector<Body>& bs) {
        return 0.5 * bs[0].mass * bs[0].vel.len2();
    };
    return meta;
}

CarTurnParams makeCarTurnParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildCarTurn(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    CarTurnParams p;
    p.R = field("R", get(in, "R", p.R));
    p.v = field("v", get(in, "v", p.v));
    p.mu = field("mu", get(in, "mu", p.mu));
    return p;
}

// ---------- Динамика: вертикальная окружность (нить/стержень) ----------

SceneMeta buildVertCircle(World& w, const VertCircleParams& p) {
    // Тело вращается в вертикальной плоскости на нити (только
    // растяжение: при T < 0 провисает — свободное падение) или на
    // стержне (может и подпирать: T любого знака). Натяжение —
    // множитель Лагранжа связи: T = m·v²/R − m·g_in, где g_in —
    // проекция тяжести на направление к центру.
    Body body;
    body.setMass(1.0);
    body.pos = {0.0, -p.R};            // нижняя точка окружности
    body.vel = {p.v0, 0.0};            // разгон против часовой стрелки
    body.radius = 0.35;
    w.addBody(body);
    Body axis;
    axis.setMass(0.0);
    axis.pos = {0.0, 0.0};
    axis.radius = 0.12;
    w.addBody(axis);

    const bool rod = p.link == 1;
    const double R = p.R, g = kG;
    // Квадрат скорости на окружности — из закона сохранения энергии: он
    // зависит только от высоты, поэтому сила натяжения — функция позиции,
    // и Верле сохраняет энергию (сила по текущей скорости ломала бы
    // симплектичность: v² в формуле и полушаговая скорость расходились).
    const double v0sq = p.v0 * p.v0;
    const auto speedSq = [v0sq, g, R](const Body& b) {
        return v0sq - 2.0 * g * (b.pos.y + R);
    };
    w.setForces([rod, R, g, speedSq](std::vector<Body>& bs) {
        Body& b = bs[0];
        b.applyForce({0.0, -g * b.mass}); // тяжесть
        const double rad = std::max(b.pos.len(), 0.3 * R);
        Vec2 rHat = b.pos / rad;
        Vec2 inward = -rHat;
        const double gIn = g * rHat.y; // проекция g на направление К центру
        // Требуемая центростремительная m·v²/R; натяжение доводит до неё
        double T = b.mass * speedSq(b) / R - b.mass * gIn;
        if (rod) {
            b.applyForce(inward * T); // стержень: любой знак
        } else if (T > 0.0 && rad >= R - 0.02) {
            // нить натянута: только растяжение, только у границы радиуса
            b.applyForce(inward * T);
        }
        // T ≤ 0 у нити — провисание: тело свободно падает (только mg)
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double vTop2 = p.v0 * p.v0 - 4.0 * g * R;
    const double vMinFull = std::sqrt(5.0 * g * R); // нить: v_низ ≥ √(5gR)
    const double vMinRod = std::sqrt(4.0 * g * R); // стержень: √(4gR)
    const bool full = vTop2 >= (rod ? 0.0 : g * R);
    const double vAvg = std::max((p.v0 + std::sqrt(std::max(vTop2, 0.0))) / 2.0, 0.5);
    const double tEff = full
        ? std::min(2.2 * 2.0 * std::numbers::pi * R / vAvg, 30.0)
        : 4.0;

    SceneMeta meta;
    meta.id = "vert_circle";
    meta.section = "dynamics";
    meta.title = "Вертикальная окружность (нить/стержень)";
    char sub[340];
    std::snprintf(sub, sizeof(sub),
                  "R = %.1f м, v₀ = %.1f м/с (%s): полный оборот, если "
                  "v₀ ≥ √(%sgR) = %.1f м/с; сейчас v²_верх = v₀²−4gR = %.0f "
                  "м²/с²%s",
                  R, p.v0, rod ? "стержень" : "нить", rod ? "4" : "5",
                  rod ? vMinRod : vMinFull, vTop2,
                  full ? "" : (rod ? " — не хватит даже стержню" : " — нить провиснет"));
    meta.subtitle = sub;
    meta.notes = rod
        ? "Стержень умеет и подпирать: наверху скорость может быть около "
          "нуля — полный оборот уже при v₀ ≥ √(4gR). Жёлтая T — натяжение "
          "стержня: наверху при малой скорости разворачивается наружу."
        : "Нить только тянет к центру: наверху нужен запас v² ≥ gR — "
          "иначе нить провиснет и тело полетит по параболе. Полный оборот "
          "на нити: v₀ ≥ √(5gR). Поставьте меньше — тело сорвётся внутрь "
          "кольца.";
    meta.theory = "При движении по окружности тело имеет "
                  "центростремительное ускорение a_n = v²/R = ω²R = vω, "
                  "направленное к центру; одну ось выбирают по нему. "
                  "Вращение в вертикальной плоскости на нити и на стержне "
                  "различаются: нить испытывает только деформацию "
                  "растяжения — сила упругости нити всегда направлена к "
                  "центру, поэтому в верхней точке скорость обязана "
                  "удовлетворять mv²/R ≥ mg (v ≥ √(gR)), иначе нить "
                  "провиснет и тело полетит как снаряд. Стержень может и "
                  "сжиматься: сила упругости стержня направлена как к "
                  "центру, так и от него — в верхней точке скорость может "
                  "быть нулевой. Поэтому минимальная скорость в нижней "
                  "точке для полного оборота: √(5gR) на нити и √(4gR) на "
                  "стержне (закон сохранения энергии: v²_верх = v₀² − 4gR).";
    meta.formulas = {
        {"a_n = v²/R = ω²R = vω", "центростремительное ускорение"},
        {"T_низ = mv²/R + mg", "натяжение в нижней точке"},
        {"T_верх = mv²/R − mg", "натяжение в верхней точке"},
        {"v_верх ≥ √(gR)", "условие натянутой нити наверху"},
        {"v₀ ≥ √(5gR) / √(4gR)", "полный оборот: нить / стержень"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 480.0; // быстрая нижняя точка — мельче шаг
    meta.duration = tEff;
    meta.sampleEvery = 8;
    meta.showVelocity = true;
    meta.showAccel = true;
    meta.overlay = Overlay::CircleAxes;
    meta.circleCenterX = 0.0;
    meta.circleCenterY = 0.0;
    meta.circleRadius = R;
    meta.ropes = {{1, 0}};
    meta.bodies = {
        {"тело", 1.0, 0.35, false, "#7ce38b", "#28a745", "#2e6b3a", false,
         "", 0.0},
        {"ось", 0.0, 0.12, true, "#9aa4b8", "#4a5568", "#9aa4b8", false,
         "", 0.0},
    };
    meta.fields = {
        {"R", "радиус окружности", "м", 1.0, 5.0, 0.1, p.R},
        {"v0", "скорость в нижней точке", "м/с", 2.0, 16.0, 0.5, p.v0},
        {"link", "0 — нить, 1 — стержень", "", 0, 1, 1,
         static_cast<double>(p.link)},
    };
    meta.forceVecs = {
        {0, "T", "#ffd166"},
        {0, "mg", "#e8e8e8"},
    };
    meta.forceValues = [rod, R, g, speedSq](const std::vector<Body>& bs, double) {
        const Body& b = bs[0];
        const double rad = std::max(b.pos.len(), 0.3 * R);
        Vec2 rHat = b.pos / rad;
        Vec2 inward = -rHat;
        const double gIn = g * rHat.y;
        double T = b.mass * speedSq(b) / R - b.mass * gIn;
        if (!rod && (T <= 0.0 || rad < R - 0.02)) T = 0.0; // провисание
        return std::vector<Vec2>{inward * T, {0.0, -b.mass * g}};
    };
    meta.totalEnergy = [g](const std::vector<Body>& bs) {
        return 0.5 * bs[0].mass * bs[0].vel.len2() +
               bs[0].mass * g * bs[0].pos.y;
    };
    return meta;
}

VertCircleParams makeVertCircleParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildVertCircle(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    VertCircleParams p;
    p.R = field("R", get(in, "R", p.R));
    p.v0 = field("v0", get(in, "v0", p.v0));
    p.link = static_cast<int>(field("link", get(in, "link", p.link)));
    return p;
}

} // namespace phys::scenes


