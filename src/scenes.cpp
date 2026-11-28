// physengine: реализации сборок сцен (см. scenes.hpp).
#include "phys/scenes.hpp"
#include "phys/forces.hpp"
#include <algorithm>
#include <numbers>
#include <cmath>
#include <cstdio>

namespace phys::scenes {

namespace {
// Гравитационная постоянная в условных единицах масштаба задачи.
inline constexpr double G = 1.0;

// Потенциальная энергия пары тел (для HUD и записи).
inline double pairPotential(const std::vector<Body>& bodies) {
    if (bodies.size() < 2) return 0.0;
    Vec2 r = bodies[1].pos - bodies[0].pos;
    return -G * bodies[0].mass * bodies[1].mass / r.len();
}

// Значение ключа карты или дефолт.
inline double get(const std::map<std::string, double>& in,
                  const std::string& key, double def) {
    auto it = in.find(key);
    return it != in.end() ? it->second : def;
}

// Кламп по диапазону поля формы.
inline double clampTo(const ParamField& f, double v) {
    return std::clamp(v, f.min, f.max);
}
} // namespace

// ---------------- Двойная звезда ----------------

SceneMeta buildBinaryStars(World& w, const StarsParams& p) {
    // Начальные условия: тела на оси X, скорости — по круговой орбите
    // вокруг центра масс, умноженной на vFactor (1 = круговая).
    // omega² = G(m1+m2)/a³, v_i = omega·r_i (см. тест «Двойная звезда»).
    const double mSum = p.m1 + p.m2;
    const double r1 = p.separation * p.m2 / mSum;
    const double r2 = p.separation * p.m1 / mSum;
    const double omega = std::sqrt(G * mSum / (p.separation * p.separation * p.separation));
    const double period = 2.0 * std::numbers::pi / omega;

    Body a, b;
    a.setMass(p.m1);
    a.pos = {-r1, 0.0};
    a.vel = {0.0, -omega * r1 * p.vFactor};
    a.radius = 0.28;
    b.setMass(p.m2);
    b.pos = {r2, 0.0};
    b.vel = {0.0, omega * r2 * p.vFactor};
    b.radius = 0.20;
    w.addBody(a);
    w.addBody(b);

    w.setForces([](std::vector<Body>& bodies) {
        if (bodies.size() < 2) return;
        Vec2 r = bodies[1].pos - bodies[0].pos;
        double d = r.len();
        if (d == 0.0) return;
        Vec2 f = r.normalized() * (G * bodies[0].mass * bodies[1].mass / (d * d));
        bodies[0].applyForce(f);
        bodies[1].applyForce(-f);
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    SceneMeta meta;
    meta.id = "stars";
    meta.title = "Двойная звезда";
    char sub[160];
    std::snprintf(sub, sizeof(sub),
                  "F = G·M·m/r² · m₁=%.1f m₂=%.1f a=%.1f · v=%.2f·v_кр · Verlet",
                  p.m1, p.m2, p.separation, p.vFactor);
    meta.subtitle = sub;
    meta.notes = p.vFactor == 1.0
        ? "Круговые орбиты вокруг центра масс. Полная энергия постоянна — "
          "Verlet симплектический и энергию не накапливает."
        : "Скорость отличается от круговой: орбиты стали эллиптическими. "
          "Следите за скоростью в периболе/апоастре и за постоянством "
          "полной энергии (обмен E ↔ U на эллипсе, сумма неизменна).";
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    // Эллипс длиннее круга: длительность растёт с эксцентриситетом.
    const double T = period * (0.55 + 0.75 * std::abs(1.0 - p.vFactor));
    meta.duration = p.duration > 0.0 ? p.duration : 1.15 * T;
    meta.sampleEvery = 4;
    meta.bodies = {
        {"звезда A", p.m1, 0.28, false, "#ffd678", "#ff9628", "#7a5a28"},
        {"звезда B", p.m2, 0.20, false, "#8cc8ff", "#3c78ff", "#32508c"},
    };
    meta.fields = {
        {"m1", "масса звезды A", "усл. ед.", 0.5, 10, 0.1, p.m1},
        {"m2", "масса звезды B", "усл. ед.", 0.5, 10, 0.1, p.m2},
        {"separation", "расстояние между звёздами", "м", 1.0, 10, 0.1, p.separation},
        {"vFactor", "начальная скорость (× круговой)", "", 0.2, 1.35, 0.01, p.vFactor},
        {"duration", "длительность (0 = авто)", "с", 0, 120, 1, p.duration},
    };
    meta.totalEnergy = [](const std::vector<Body>& bs) {
        double e = 0.0;
        for (const auto& body : bs) e += 0.5 * body.mass * body.vel.len2();
        return e + pairPotential(bs);
    };
    return meta;
}

StarsParams makeStarsParams(const std::map<std::string, double>& in) {
    // Диапазоны те же, что в buildBinaryStars: собираем дефолтную сцену
    // и клампим по её полям (единственный источник истин — сборка).
    World w;
    const auto def = buildBinaryStars(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    StarsParams p;
    p.m1 = field("m1", get(in, "m1", p.m1));
    p.m2 = field("m2", get(in, "m2", p.m2));
    p.separation = field("separation", get(in, "separation", p.separation));
    p.vFactor = field("vFactor", get(in, "vFactor", p.vFactor));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------------- Пружинный осциллятор ----------------

SceneMeta buildOscillator(World& w, const OscParams& p) {
    // Якорь — неподвижное тело (масса 0 → invMass 0): рисуем, но не двигаем.
    Body body;
    body.setMass(p.mass);
    body.pos = {p.x0, 0.0};
    body.vel = {p.v0, 0.0};
    body.radius = 0.12;
    w.addBody(body);

    Body anchor;
    anchor.setMass(0.0);
    anchor.pos = {0.0, 0.0};
    anchor.radius = 0.07;
    w.addBody(anchor);

    const double k = p.k, c = p.damping;
    w.setForces([k, c](std::vector<Body>& bodies) {
        forces::spring(bodies, 0, 1, k, 0.0, c);
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double omega0 = std::sqrt(p.k / p.mass);
    const double period = 2.0 * std::numbers::pi / omega0;

    SceneMeta meta;
    meta.id = "oscillator";
    meta.title = "Пружинный осциллятор";
    char sub[160];
    std::snprintf(sub, sizeof(sub),
                  "F = −k·x − c·v · k=%.1f Н/м m=%.1f кг x₀=%.1f м v₀=%.1f м/с c=%.2f",
                  p.k, p.mass, p.x0, p.v0, p.damping);
    meta.subtitle = sub;
    meta.notes = p.damping > 0.0
        ? "Затухающие колебания: амплитуда падает по экспоненте, энергия "
          "уходит в среду (сила −c·v всегда против скорости). График E(t) "
          "— экспоненциальный спад."
        : "Свободные гармонические колебания: след — отрезок, энергия "
          "перекачивается между кинетической и потенциальной, полная "
          "постоянна. Период T = 2π·√(m/k).";
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    // Затухание растягивает интересный диапазон: берём больше периодов.
    const int nPeriods = p.damping > 0.0 ? 8 : 3;
    meta.duration = p.duration > 0.0 ? p.duration : nPeriods * period;
    meta.sampleEvery = 4;
    meta.springs = {{0, 1}};
    meta.bodies = {
        {"груз", p.mass, 0.12, false, "#7ce38b", "#28a745", "#2e6b3a"},
        {"якорь", 0.0, 0.07, true, "#9aa4b8", "#4a5568", "#9aa4b8"},
    };
    meta.fields = {
        {"mass", "масса груза", "кг", 0.1, 10, 0.1, p.mass},
        {"k", "жёсткость пружины", "Н/м", 0.1, 50, 0.1, p.k},
        {"x0", "начальное смещение", "м", -3.0, 3.0, 0.05, p.x0},
        {"v0", "начальная скорость", "м/с", -10.0, 10.0, 0.1, p.v0},
        {"damping", "вязкое затухание c", "кг/с", 0.0, 5.0, 0.05, p.damping},
        {"duration", "длительность (0 = авто)", "с", 0, 120, 1, p.duration},
    };
    meta.totalEnergy = [k](const std::vector<Body>& bs) {
        const Body& b = bs[0];
        return 0.5 * b.mass * b.vel.len2() + 0.5 * k * b.pos.len2();
    };
    return meta;
}

OscParams makeOscParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildOscillator(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    OscParams p;
    p.mass = field("mass", get(in, "mass", p.mass));
    p.k = field("k", get(in, "k", p.k));
    p.x0 = field("x0", get(in, "x0", p.x0));
    p.v0 = field("v0", get(in, "v0", p.v0));
    p.damping = field("damping", get(in, "damping", p.damping));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------------- Баллистика ----------------

SceneMeta buildBallistics(World& w, const BalParams& p) {
    Body ball;
    ball.setMass(p.mass);
    ball.radius = 0.0366;
    ball.pos = {0.0, p.height};
    const double ang = p.angleDeg * std::numbers::pi / 180.0;
    ball.vel = {p.v0 * std::cos(ang), p.v0 * std::sin(ang)};
    w.addBody(ball);

    const double k2 = p.k2, g = p.g;
    w.setForces([k2, g](std::vector<Body>& bodies) {
        forces::gravity(bodies, 0.0, -g);
        forces::dragQuadratic(bodies, k2);
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    SceneMeta meta;
    meta.id = "ballistics";
    meta.title = "Баллистика с сопротивлением";
    char sub[200];
    std::snprintf(sub, sizeof(sub),
                  "F = m·g − k₂·|v|·v · мяч %.0f г · v₀=%.1f м/с · %.0f° · h₀=%.1f м · g=%.2f · k₂=%.5f",
                  p.mass * 1000, p.v0, p.angleDeg, p.height, p.g, p.k2);
    meta.subtitle = sub;
    meta.notes = p.k2 > 0.0
        ? "Траектория асимметрична: спуск круче подъёма, скорость на спуске "
          "меньше стартовой (энергия рассеивается сопротивлением). Попробуйте "
          "k₂ = 0 — получится симметричная парабола, или g = 1.62 — бросок "
          "на Луне."
        : "Идеальная парабола без сопротивления: симметричный подъём и "
          "спуск, полная энергия сохраняется.";
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = p.duration > 0.0 ? p.duration : 30.0; // стоп по земле
    meta.sampleEvery = 4;
    meta.hasGround = true;
    meta.bodies = {
        {"мяч", p.mass, 0.0366, false, "#ffb347", "#ff7b00", "#8c5a1e"},
    };
    meta.fields = {
        {"mass", "масса снаряда", "кг", 0.01, 5.0, 0.01, p.mass},
        {"v0", "начальная скорость", "м/с", 1.0, 100.0, 0.5, p.v0},
        {"angleDeg", "угол броска", "°", 1.0, 89.0, 1.0, p.angleDeg},
        {"height", "высота броска", "м", 0.0, 100.0, 0.1, p.height},
        {"k2", "сопротивление k₂", "кг/м", 0.0, 0.01, 0.00005, p.k2},
        {"g", "ускорение свободного падения", "м/с²", 0.5, 25.0, 0.01, p.g},
        {"duration", "длительность (0 = авто)", "с", 0, 30, 1, p.duration},
    };
    meta.totalEnergy = [g](const std::vector<Body>& bs) {
        const Body& b = bs[0];
        return 0.5 * b.mass * b.vel.len2() + b.mass * g * b.pos.y;
    };
    meta.stopWhen = [](const std::vector<Body>& bs, double) {
        return bs[0].pos.y <= 0.0; // снаряд коснулся земли — прогон закончен
    };
    return meta;
}

BalParams makeBalParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildBallistics(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    BalParams p;
    p.mass = field("mass", get(in, "mass", p.mass));
    p.v0 = field("v0", get(in, "v0", p.v0));
    p.angleDeg = field("angleDeg", get(in, "angleDeg", p.angleDeg));
    p.height = field("height", get(in, "height", p.height));
    p.k2 = field("k2", get(in, "k2", p.k2));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------------- Диспетчер ----------------

bool buildScene(const std::string& id, const std::map<std::string, double>& params,
                World& world, SceneMeta& meta) {
    if (id == "stars") {
        meta = buildBinaryStars(world, makeStarsParams(params));
    } else if (id == "oscillator") {
        meta = buildOscillator(world, makeOscParams(params));
    } else if (id == "ballistics") {
        meta = buildBallistics(world, makeBalParams(params));
    } else {
        return false;
    }
    return true;
}

} // namespace phys::scenes
