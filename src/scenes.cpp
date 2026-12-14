// phys_engine: реализации сборок сцен (см. scenes.hpp).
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

// ---------------- Кинематика: равномерное движение ----------------

SceneMeta buildUniform(World& w, const UniformParams& p) {
    Body car;
    car.setMass(1000.0);
    car.pos = {0.0, 0.5};
    car.vel = {p.v0, 0.0};
    car.radius = 0.0; // радиус авто: из скорости (см. ниже)
    w.addBody(car);
    // Никаких сил: равномерное прямолинейное движение (I закон Ньютона).
    w.setForces([](std::vector<Body>&) {});
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    SceneMeta meta;
    meta.id = "uniform";
    meta.section = "kinematics";
    meta.title = "Равномерное движение";
    // Длительность участка — явное поле; в подписи сразу расчёт пути:
    // учитель видит, что длительность задаётся числом, и чему равен L
    char sub[160];
    std::snprintf(sub, sizeof(sub),
                  "v = %.1f м/с, t = %.1f с → L = v·t = %.1f м",
                  p.v0, p.duration, std::abs(p.v0) * p.duration);
    meta.subtitle = sub;
    meta.notes = "Тело движется по прямой с постоянной скоростью: за равные "
                 "промежутки времени — одинаковые перемещения. След — прямая, "
                 "стрелка скорости не меняется ни по модулю, ни по направлению.";
    meta.theory = "Равномерным называют движение с постоянной скоростью. "
                  "Пройденный путь прямо пропорционален времени. Путь L — "
                  "скаляр (длина траектории), перемещение — вектор из "
                  "начальной точки в конечную; при прямолинейном движении "
                  "без разворотов их модули равны.";
    meta.formulas = {
        {"L = v·t", "L — путь, м; v — скорость, м/с; t — время, с"},
        {"x = x₀ + vₓt", "координата при равномерном движении вдоль OX"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = std::max(p.duration, 0.5); // t задано полем (≥ 1 с)
    meta.sampleEvery = 4;
    meta.showVelocity = true;
    meta.bodies = {
        {"тело", 1000.0, 0.9, false, "#7ce38b", "#28a745", "#2e6b3a", false, "", 0.0},
    };
    meta.fields = {
        {"v0", "скорость", "м/с", -40.0, 40.0, 0.5, p.v0},
        {"duration", "длительность участка", "с", 1.0, 60.0, 0.5, p.duration},
        // Связанное поле: L = v·t (форма обновляет его с сервера; ввод
        // L пересчитывает t = L/|v| на клиенте — см. buildForm)
        {"L", "путь", "м", 0.5, 2400.0, 5.0, std::abs(p.v0) * p.duration},
    };
    meta.totalEnergy = [](const std::vector<Body>& bs) {
        return 0.5 * bs[0].mass * bs[0].vel.len2();
    };
    return meta;
}

UniformParams makeUniformParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildUniform(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    UniformParams p;
    p.v0 = field("v0", get(in, "v0", p.v0));
    p.duration = field("duration", get(in, "duration", p.duration));
    // Прямой вызов /simulate с путём вместо времени: t = L/|v|. Форма
    // всегда присылает и длительность — она в приоритете.
    if (!in.count("duration") && in.count("L")) {
        const double v = std::abs(p.v0);
        if (v > 0.5)
            p.duration = field("duration",
                               field("L", get(in, "L", 0.0)) / v);
    }
    return p;
}

// ---------------- Кинематика: средняя скорость пути ----------------

SceneMeta buildAvgSpeed(World& w, const AvgSpeedParams& p) {
    // Два последовательных участка, расписание по ВРЕМЕНИ: t₁ секунд со
    // скоростью v₁, пауза, затем t₂ секунд со скоростью v₂. Длины
    // выводятся: S₁ = v₁t₁, S₂ = v₂t₂; граница — на конце 1-го участка.
    // Классика ЦТ: средняя скорость НЕ равна среднему арифметическому
    // (равна ему только при равных ВРЕМЕНАХ участков).
    Body car;
    car.setMass(1000.0);
    car.pos = {0.0, 0.5};
    car.radius = 0.9;
    w.addBody(car);

    // Часы фазы — mutable-состояние лямбды (ForceFn = std::function:
    // копия замыкания живёт в World, состояние тикает между шагами).
    // Раньше фазу хранили в pos.y тела — на паузе машина «всплывала»
    // вверх на длительность паузы.
    const double v1 = p.v1, v2 = p.v2, t1 = p.t1, t2 = p.t2,
                 pause = p.pause;
    w.setForces([v1, v2, t1, t2, pause, clk = 0.0](std::vector<Body>& bodies) mutable {
        Body& b = bodies[0];
        clk += 1.0 / 240.0; // dt шага = meta.dt
        double target;
        if (clk < t1)                    target = v1; // 1-й участок
        else if (clk < t1 + pause)       target = 0.0; // пауза
        else if (clk < t1 + pause + t2)  target = v2; // 2-й участок
        else                             target = 0.0; // доехали: стоим
        // Скорость меняем РЕЗКО, скачком: расписание v₁ → 0 → v₂ → 0 —
        // идеализация участками, на графике v(t) нужна ступенька.
        b.vel.x = target;
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double s1 = v1 * t1, s2 = v2 * t2;
    const double tTotal = t1 + pause + t2;
    const double vAvg = (s1 + s2) / tTotal;

    SceneMeta meta;
    meta.id = "avg_speed";
    meta.section = "kinematics";
    meta.title = "Средняя скорость";
    char sub[200];
    std::snprintf(sub, sizeof(sub),
                  "S = v₁t₁ + v₂t₂ = %.0f м, t_общ = %.1f с → "
                  "v_ср = S/t_общ = %.2f м/с", s1 + s2, tTotal, vAvg);
    meta.subtitle = sub;
    meta.notes = "Два участка по времени: t₁ секунд со скоростью v₁, "
                 "затем (с паузой или без) t₂ секунд со скоростью v₂. "
                 "Средняя скорость пути — весь путь ко ВСЕМУ времени "
                 "(включая паузу). При равных ВРЕМЕНАХ участков она равна "
                 "среднему арифметическому, при равных ПУТЯХ — меньше.";
    meta.theory = "Средняя скорость пути — отношение всего пройденного "
                  "пути ко всему времени движения (включая остановки!). "
                  "Средняя скорость перемещения — модуль перемещения, "
                  "делённый на всё время. Для участков, заданных временем: "
                  "v_ср = (v₁t₁ + v₂t₂)/(t₁ + t₂) — среднее, взвешенное "
                  "временем; для равных путей сворачивается в гармоническое "
                  "среднее 2v₁v₂/(v₁ + v₂).";
    meta.formulas = {
        {"v_ср.пути = L_общ / t_общ", "весь путь, делённый на всё время"},
        {"v_ср = (v₁t₁ + v₂t₂) / (t₁ + t₂)", "участки, заданные временем"},
        {"v_ср = 2v₁v₂ / (v₁ + v₂)", "два равных участка пути (гармоническое среднее)"},
        {"|v_ср.перем| = |s_общ| / t_общ", "средняя скорость перемещения"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = 1.15 * tTotal + 1.0; // хвост — секунда покоя в конце
    meta.sampleEvery = 4;
    meta.showVelocity = true;
    // Граница участков на конце 1-го: видно, где v₁ сменяется паузой и v₂
    meta.markers = { {s1, "граница участков (x = S₁ = v₁t₁)"} };
    meta.bodies = {
        {"тело", 1000.0, 0.9, false, "#ffb347", "#ff7b00", "#8c5a1e", false, "", 0.0},
    };
    meta.fields = {
        {"v1", "скорость на 1-м участке", "м/с", 1.0, 40.0, 0.5, p.v1},
        {"t1", "длительность 1-го участка", "с", 0.5, 60.0, 0.5, p.t1},
        {"v2", "скорость на 2-м участке", "м/с", 1.0, 40.0, 0.5, p.v2},
        {"t2", "длительность 2-го участка", "с", 0.5, 60.0, 0.5, p.t2},
        {"pause", "остановка между участками", "с", 0.0, 60.0, 1.0, p.pause},
    };
    meta.totalEnergy = [](const std::vector<Body>& bs) {
        return 0.5 * bs[0].mass * bs[0].vel.len2();
    };
    return meta;
}

AvgSpeedParams makeAvgSpeedParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildAvgSpeed(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    AvgSpeedParams p;
    p.v1 = field("v1", get(in, "v1", p.v1));
    p.v2 = field("v2", get(in, "v2", p.v2));
    p.t1 = field("t1", get(in, "t1", p.t1));
    p.t2 = field("t2", get(in, "t2", p.t2));
    p.pause = field("pause", get(in, "pause", p.pause));
    return p;
}

// ---------------- Кинематика: равноускоренное движение ----------------

SceneMeta buildAccel(World& w, const AccelParams& p) {
    Body car;
    car.setMass(1000.0);
    car.pos = {0.0, 0.5};
    car.vel = {p.v0, 0.0};
    car.radius = 0.9;
    w.addBody(car);
    // Постоянная горизонтальная сила → постоянное ускорение a = F/m.
    w.setForces([a = p.a](std::vector<Body>& bodies) {
        bodies[0].applyForce(Vec2{a * bodies[0].mass, 0.0});
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    // Остановка (если a против v): t_ост = -v0/a; путь торможения v0²/(2|a|).
    const double tStop = (p.a != 0.0 && p.v0 * p.a < 0.0) ? -p.v0 / p.a : 0.0;
    // Эффективная длительность: ЯВНОЕ поле t («сколько длится разгон»)
    // или авто по физике — разгон до |v₀|+10 м/с либо до разворота.
    const double vRef = std::max(std::abs(p.v0) + 10.0, 10.0);
    const double tAuto = p.a != 0.0 ? 2.0 * vRef / std::abs(p.a)
                                    : 2.0 * std::abs(p.v0) + 12.0;
    const double tEff = p.duration > 0.0 ? p.duration
                    : std::max({12.0, tStop * 2.4 + 2.0, tAuto * 0.8});

    SceneMeta meta;
    meta.id = "accel";
    meta.section = "kinematics";
    meta.title = "Равноускоренное движение";
    char sub[220];
    // В подписи — длительность и рассчитанный путь: t видно и при авто
    std::snprintf(sub, sizeof(sub),
                  "v₀ = %.1f м/с, a = %.2f м/с² · t = %.1f с → "
                  "S = v₀t + at²/2 = %.1f м",
                  p.v0, p.a, tEff, p.v0 * tEff + 0.5 * p.a * tEff * tEff);
    meta.subtitle = sub;
    meta.notes = "Скорость меняется линейно, путь — квадратично. Стрелка "
                 "скорости растёт/убывает равномерно, стрелка ускорения "
                 "постоянна. Если a направлено против v₀ — тело "
                 "остановится (t = v₀/a), затем развернётся и поедет "
                 "назад: путь и перемещение начнут различаться.";
    meta.theory = "Равноускоренное движение — движение с постоянным "
                  "ускорением. Ускорение a = (v − v₀)/t показывает, как "
                  "быстро меняется скорость. Если a и v₀ противоположны — "
                  "движение равнозамедленное до остановки, затем тело "
                  "разворачивается. Средняя скорость при равноускоренном "
                  "движении — среднее арифметическое начальной и конечной.";
    meta.formulas = {
        {"a = (v − v₀) / t", "определение ускорения, м/с²"},
        {"v = v₀ + at", "скорость от времени"},
        {"S = v₀t + at²/2", "перемещение (путь, если без разворота)"},
        {"S = (v² − v₀²) / (2a)", "путь без времени"},
        {"S = ((v + v₀)/2)·t", "через среднюю скорость"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    meta.showVelocity = true;
    meta.showAccel = true;
    meta.bodies = {
        {"тело", 1000.0, 0.9, false, "#8cc8ff", "#3c78ff", "#32508c", false, "", 0.0},
    };
    meta.fields = {
        {"v0", "начальная скорость", "м/с", -40.0, 40.0, 0.5, p.v0},
        {"a", "ускорение", "м/с²", -10.0, 10.0, 0.1, p.a},
        {"duration", "длительность, с (0 — авто)", "с", 0, 60, 0.5, p.duration},
        // Связанное поле: S = v₀t + at²/2 (следует за t/v₀/a; ввод S
        // решает квадратное уравнение — см. buildForm и makeAccelParams)
        {"S", "путь", "м", 0.5, 5000.0, 5.0,
         p.v0 * tEff + 0.5 * p.a * tEff * tEff},
    };
    meta.totalEnergy = [](const std::vector<Body>& bs) {
        // Работа внешней силы не сохраняет E — в HUD это видно и полезно.
        return 0.5 * bs[0].mass * bs[0].vel.len2();
    };
    return meta;
}

AccelParams makeAccelParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildAccel(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    AccelParams p;
    p.v0 = field("v0", get(in, "v0", p.v0));
    p.a = field("a", get(in, "a", p.a));
    p.duration = field("duration", get(in, "duration", p.duration));
    // Прямой вызов /simulate с путём вместо времени: первое достижение
    // S из S = v₀t + at²/2 → t = (−v₀ + √(v₀² + 2aS))/a; при a ≈ 0 —
    // равномерное t = S/|v₀|. Форма всегда присылает длительность —
    // она в приоритете.
    if (!in.count("duration") && in.count("S")) {
        const double S = field("S", get(in, "S", 0.0));
        double t = -1.0;
        if (std::abs(p.a) > 1e-9) {
            const double disc = p.v0 * p.v0 + 2.0 * p.a * S;
            if (disc >= 0.0) t = (-p.v0 + std::sqrt(disc)) / p.a;
        } else if (std::abs(p.v0) > 0.5) {
            t = S / std::abs(p.v0);
        }
        if (t > 0.0) p.duration = field("duration", t);
    }
    return p;
}

// ---------------- Кинематика: равнозамедленное движение ----------------

SceneMeta buildDecel(World& w, const DecelParams& p) {
    // Тело едет вправо с v₀, постоянная сила назад тормозит его.
    // При v = 0 сила ВЫКЛЮЧАЕТСЯ: чистое торможение без разворота
    // (в отличие от сцены accel, где тело разворачивается).
    Body car;
    car.setMass(1000.0);
    car.pos = {0.0, 0.5};
    car.vel = {p.v0, 0.0};
    car.radius = 0.9;
    w.addBody(car);
    w.setForces([a = p.a](std::vector<Body>& bodies) {
        Body& b = bodies[0];
        // сила действует, только пока тело ещё движется вперёд
        if (b.vel.x > 1e-6)
            b.applyForce(Vec2{-a * b.mass, 0.0});
        else
            b.vel.x = 0.0; // после остановки стоим (трение покоя)
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double tStop = p.v0 / p.a;          // время торможения
    const double sStop = p.v0 * p.v0 / (2.0 * p.a); // тормозной путь

    SceneMeta meta;
    meta.id = "decel";
    meta.section = "kinematics";
    meta.title = "Равнозамедленное движение";
    char sub[220];
    std::snprintf(sub, sizeof(sub),
                  "v₀ = %.1f м/с, a = %.1f м/с² · t_ост = v₀/a ≈ %.1f с, "
                  "S_торм = v₀²/(2a) ≈ %.1f м",
                  p.v0, p.a, tStop, sStop);
    meta.subtitle = sub;
    meta.notes = "Ускорение направлено ПРОТИВ скорости: модуль скорости "
                 "равномерно падает до нуля. В момент t_ост = v₀/a тело "
                 "останавливается — дальше стоит (сила выключена, трение "
                 "покоя). Тормозной путь растёт как КВАДРАТ скорости: "
                 "вдвое быстрее ехал — вчетверо длиннее тормозишь.";
    meta.theory = "Равнозамедленное движение — частный случай "
                  "равноускоренного: вектор ускорения противоположен "
                  "вектору скорости. Скорость убывает линейно "
                  "v = v₀ − at, путь растёт квадратично S = v₀t − at²/2. "
                  "Время остановки t_ост = v₀/a, тормозной путь "
                  "S = v₀²/(2a). Знак ускорения в формулах — против "
                  "направления движения, поэтому «минус» в проекции.";
    meta.formulas = {
        {"v = v₀ − at", "скорость при торможении (a против v₀)"},
        {"S = v₀t − at²/2", "путь до момента t"},
        {"t_ост = v₀ / a", "время до полной остановки"},
        {"S_торм = v₀² / (2a)", "тормозной путь"},
        {"S_торм = v² / (2a)", "общий вид: путь зависит от квадрата скорости"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = tStop + 3.0;   // торможение + пауза «стоит»
    meta.sampleEvery = 4;
    meta.showVelocity = true;
    meta.showAccel = true;
    // маркер: точка остановки
    meta.markers = { {sStop, "остановка: S = v₀²/(2a)"} };
    meta.bodies = {
        {"тело", 1000.0, 0.9, false, "#8cc8ff", "#3c78ff", "#32508c", false, "", 0.0},
    };
    meta.fields = {
        {"v0", "начальная скорость", "м/с", 1.0, 60.0, 0.5, p.v0},
        {"a", "тормозное ускорение", "м/с²", 0.5, 20.0, 0.1, p.a},
    };
    meta.totalEnergy = [](const std::vector<Body>& bs) {
        return 0.5 * bs[0].mass * bs[0].vel.len2();
    };
    return meta;
}

DecelParams makeDecelParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildDecel(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    DecelParams p;
    p.v0 = field("v0", get(in, "v0", p.v0));
    p.a = field("a", get(in, "a", p.a));
    return p;
}

// ---------------- Кинематика: движение с разворотом ----------------

SceneMeta buildUTurn(World& w, const UTurnParams& p) {
    // Тормозим против v₀, НО сила НЕ выключается: после остановки
    // тело разгоняется НАЗАД той же силой. v(t) = v₀ − at линейно
    // на всём отрезке, x(t) — парабола с вершиной в точке разворота.
    Body car;
    car.setMass(1000.0);
    car.pos = {0.0, 0.5};
    car.vel = {p.v0, 0.0};
    car.radius = 0.9;
    w.addBody(car);
    w.setForces([a = p.a](std::vector<Body>& bodies) {
        bodies[0].applyForce(Vec2{-a * bodies[0].mass, 0.0});
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double tTurn = p.v0 / p.a;   // момент разворота
    const double xTurn = p.v0 * p.v0 / (2.0 * p.a); // точка разворота
    const double tBack = p.v0 / p.a;   // возврат в старт (симметрия)

    SceneMeta meta;
    meta.id = "uturn";
    meta.section = "kinematics";
    meta.title = "Движение с разворотом";
    char sub[240];
    std::snprintf(sub, sizeof(sub),
                  "v₀ = %.1f м/с, a = %.1f м/с² · разворот при t = v₀/a "
                  "≈ %.1f с, x_max ≈ %.1f м, возврат в 0 при t ≈ %.1f с",
                  p.v0, p.a, tTurn, xTurn, 2.0 * tBack);
    meta.subtitle = sub;
    meta.notes = "Сила не выключается: тело тормозит, на мгновение "
                 "останавливается (t = v₀/a) и разгоняется НАЗАД. "
                 "Скорость проходит ноль, а путь продолжает расти — "
                 "ПОСЛЕ разворота путь и перемещение различаются: "
                 "путь — вся длина следа, перемещение — отрезок от "
                 "старта (и может стать отрицательным!).";
    meta.theory = "Если ускорение постоянно и противоположно начальной "
                  "скорости, движение распадается на два этапа: "
                  "равнозамедленное до остановки и равноускоренное из "
                  "состояния покоя в обратную сторону. Формула "
                  "v = v₀ − at работает на ВСЁМ отрезке (v меняет знак), "
                  "а x(t) = v₀t − at²/2 — парабола. В точке разворота "
                  "скорость нулевая, но ускорение НЕ равно нулю — тело "
                  "не «отдыхает», а сразу начинает движение назад.";
    meta.formulas = {
        {"v = v₀ − at", "скорость на всём отрезке (после разворота v < 0)"},
        {"x = v₀t − at²/2", "координата: парабола с вершиной в развороте"},
        {"t_разв = v₀ / a", "момент разворота (v = 0)"},
        {"x_max = v₀² / (2a)", "максимальное удаление от старта"},
        {"t_возвр = 2v₀ / a", "возврат в точку старта"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    // авто-длительность: разворот + возврат в старт + 1 с запаса.
    // Раньше разгоняли назад до |v₀| (2·tTurn+2·tBack+2): хвост назад
    // получался в ~10 раз длиннее пути до разворота — сам разворот
    // сжимался в ~9% кадра. Теперь путь до разворота занимает
    // большую часть кадра, а возврат в старт всё равно виден.
    const double tAuto = 2.0 * tTurn + 1.0;
    meta.duration = p.duration > 0.0 ? p.duration : tAuto;
    meta.sampleEvery = 4;
    meta.showVelocity = true;
    meta.showAccel = true;
    // маркеры: точка разворота и старт (возврат)
    meta.markers = { {xTurn, "точка разворота: x_max = v₀²/(2a)"},
                      {0.0, "старт / возврат"} };
    meta.bodies = {
        {"тело", 1000.0, 0.9, false, "#c9a1ff", "#8a4fff", "#4a2d8c", false, "", 0.0},
    };
    meta.fields = {
        {"v0", "начальная скорость", "м/с", 1.0, 60.0, 0.5, p.v0},
        {"a", "ускорение (против v₀)", "м/с²", 0.5, 20.0, 0.1, p.a},
        {"duration", "длительность (0 = авто)", "с", 0, 60, 1, p.duration},
    };
    meta.totalEnergy = [](const std::vector<Body>& bs) {
        return 0.5 * bs[0].mass * bs[0].vel.len2();
    };
    return meta;
}

UTurnParams makeUTurnParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildUTurn(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    UTurnParams p;
    p.v0 = field("v0", get(in, "v0", p.v0));
    p.a = field("a", get(in, "a", p.a));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------------- Кинематика: свободное падение ----------------

SceneMeta buildFreeFall(World& w, const FreeFallParams& p) {
    Body ball;
    ball.setMass(1.0);
    ball.pos = {0.0, p.height};
    ball.vel = {0.0, p.v0};
    ball.radius = 0.3;
    w.addBody(ball);
    w.setForces([g = p.g](std::vector<Body>& bodies) {
        forces::gravity(bodies, 0.0, -g);
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    // Аналитика (для подписи): время падения и скорость удара.
    // h + v0·t - g·t²/2 = 0 → t = (v0 + √(v0² + 2gh))/g (v0 вверх — минус).
    const double disc = p.v0 * p.v0 + 2.0 * p.g * p.height;
    const double tFall = p.v0 <= 0.0
        ? (-p.v0 + std::sqrt(std::max(disc, 0.0))) / p.g
        : (p.v0 + std::sqrt(std::max(disc, 0.0))) / p.g; // после подъёма
    const double vHit = std::sqrt(std::max(2.0 * p.g * p.height + p.v0 * p.v0, 0.0));

    SceneMeta meta;
    meta.id = "free_fall";
    meta.section = "kinematics";
    meta.title = "Свободное падение";
    char sub[240];
    // h с десятыми: шаг слайдера 0.5 м — «h = 20.5 м», без округления
    std::snprintf(sub, sizeof(sub),
                  "h = %.1f м, v₀ = %.1f м/с · t_пад ≈ %.2f с, v_удара ≈ %.1f м/с",
                  p.height, p.v0, tFall, vHit);
    meta.subtitle = sub;
    meta.notes = "Все тела падают с одинаковым ускорением g — масса не "
                 "влияет (проверьте: меняйте высоту, смотрите время). "
                 "При v₀ > 0 тело сначала поднимается (h_max = v₀²/2g), "
                 "затем падает. Скорость растёт линейно, высота — "
                 "квадратично.";
    meta.theory = "Свободное падение — движение под действием только "
                  "силы тяжести с ускорением g ≈ 9,8 м/с² для всех тел. "
                  "Это равноускоренное движение по вертикали: те же "
                  "формулы, что для равноускоренного, с заменой a → g "
                  "(ось OY вверх, проекция ускорения отрицательна). "
                  "Время подъёма равно времени спуска с той же высоты.";
    meta.formulas = {
        {"h = gt²/2", "высота падения без начальной скорости"},
        {"v = √(2gh)", "скорость удара о землю"},
        {"t_пад = √(2h/g)", "время падения с высоты h"},
        {"h_max = v₀²/(2g)", "максимальная высота подъёма"},
        {"t_под = v₀/g, t_пол = 2v₀/g", "время подъёма и полного полёта"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 480.0; // падение быстрее — шаг мельче
    meta.duration = tFall * 1.06 + 0.15;
    meta.sampleEvery = 8; // 60 к/с при dt=1/480
    meta.overlay = Overlay::Ground;
    meta.showVelocity = true;
    meta.showAccel = true;
    meta.accelSymbol = "g"; // ускорение свободного падения, не "a"
    meta.bodies = {
        {"тело", 1.0, 0.3, false, "#ffb347", "#ff7b00", "#8c5a1e", false, "", 0.0},
    };
    meta.fields = {
        // высота от 0: классика — тело бросают С ЗЕМЛИ (h = 0, v₀ > 0),
        // минимум 1 м не давал это показать («высота не менялась»
        // при попытке убрать её в ноль)
        {"height", "высота", "м", 0.0, 200.0, 0.5, p.height},
        {"v0", "начальная скорость (+ вверх)", "м/с", -30.0, 50.0, 0.5, p.v0},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.01, p.g},
    };
    meta.totalEnergy = [g = p.g](const std::vector<Body>& bs) {
        const Body& b = bs[0];
        return 0.5 * b.mass * b.vel.len2() + b.mass * g * b.pos.y;
    };
    // t > 0: при h = 0 (бросок с земли) стартовое y = 0 — без защиты
    // от t прогон останавливался бы на первом же кадре
    meta.stopWhen = [](const std::vector<Body>& bs, double t) {
        return t > 0.0 && bs[0].pos.y <= 0.0;
    };
    return meta;
}

FreeFallParams makeFreeFallParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildFreeFall(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    FreeFallParams p;
    p.height = field("height", get(in, "height", p.height));
    p.v0 = field("v0", get(in, "v0", p.v0));
    p.g = field("g", get(in, "g", p.g));
    return p;
}

// ---------------- Кинематика: горизонтальный бросок ----------------

SceneMeta buildHorizThrow(World& w, const HorizThrowParams& p) {
    Body ball;
    ball.setMass(0.2);
    ball.pos = {0.0, p.height};
    ball.vel = {p.v0, 0.0};
    ball.radius = 0.15;
    w.addBody(ball);
    w.setForces([g = p.g](std::vector<Body>& bodies) {
        forces::gravity(bodies, 0.0, -g);
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double tFall = std::sqrt(2.0 * p.height / p.g);
    const double range = p.v0 * tFall;

    SceneMeta meta;
    meta.id = "horiz_throw";
    meta.section = "kinematics";
    meta.title = "Горизонтальный бросок";
    char sub[240];
    std::snprintf(sub, sizeof(sub),
                  "v₀ = %.1f м/с, h = %.0f м · S = v₀√(2h/g) ≈ %.1f м",
                  p.v0, p.height, range);
    meta.subtitle = sub;
    meta.notes = "Движение раскладывается на два независимых: равномерное "
                 "по OX (vₓ = v₀ не меняется) и равноускоренное по OY "
                 "(v_y = gt). Время падения зависит ТОЛЬКО от высоты — "
                 "меняйте v₀ и убедитесь: тело падает за одно и то же "
                 "время, меняется лишь дальность. Траектория — парабола.";
    meta.theory = "Горизонтальный бросок — сложение равномерного движения "
                  "вдоль OX и свободного падения вдоль OY. Горизонтальная "
                  "составляющая скорости постоянна, вертикальная растёт "
                  "линейно: v_y = gt. Полная скорость — по теореме "
                  "Пифагора, направлена по касательной к параболе.";
    meta.formulas = {
        {"t_пад = √(2h/g)", "время падения (не зависит от v₀!)"},
        {"S = v₀·t = v₀√(2h/g)", "дальность полёта"},
        {"v_y = gt", "вертикальная составляющая скорости"},
        {"v = √(v₀² + (gt)²)", "полная скорость в момент t"},
        {"tg α = gt / v₀", "угол скорости с горизонтом"},
        {"y = H − gt²/2", "высота в момент t (H — высота броска)"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 480.0;
    meta.duration = tFall * 1.05 + 0.1;
    meta.sampleEvery = 8;
    meta.overlay = Overlay::Ground;
    meta.showVelocity = true;
    meta.launchV0 = p.v0;      // метка v₀ у точки старта (горизонтально)
    meta.launchAngleDeg = 0.0;
    meta.showAccel = true;
    meta.accelSymbol = "g"; // ускорение свободного падения, не "a"
    meta.bodies = {
        {"снаряд", 0.2, 0.15, false, "#ffb347", "#ff7b00", "#8c5a1e", false, "", 0.0},
    };
    meta.fields = {
        {"v0", "горизонтальная скорость", "м/с", 1.0, 60.0, 0.5, p.v0},
        {"height", "высота броска", "м", 1.0, 100.0, 0.5, p.height},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.01, p.g},
    };
    meta.totalEnergy = [g = p.g](const std::vector<Body>& bs) {
        const Body& b = bs[0];
        return 0.5 * b.mass * b.vel.len2() + b.mass * g * b.pos.y;
    };
    meta.stopWhen = [](const std::vector<Body>& bs, double) {
        return bs[0].pos.y <= 0.0;
    };
    return meta;
}

HorizThrowParams makeHorizThrowParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildHorizThrow(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    HorizThrowParams p;
    p.v0 = field("v0", get(in, "v0", p.v0));
    p.height = field("height", get(in, "height", p.height));
    p.g = field("g", get(in, "g", p.g));
    return p;
}

// ---------------- Кинематика: бросок под углом к горизонту ----------------

SceneMeta buildAngledThrow(World& w, const AngledThrowParams& p) {
    Body ball;
    ball.setMass(0.2);
    ball.pos = {0.0, 0.0};
    const double ang = p.angleDeg * std::numbers::pi / 180.0;
    ball.vel = {p.v0 * std::cos(ang), p.v0 * std::sin(ang)};
    ball.radius = 0.15;
    w.addBody(ball);
    w.setForces([g = p.g](std::vector<Body>& bodies) {
        forces::gravity(bodies, 0.0, -g);
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double tFlight = 2.0 * p.v0 * std::sin(ang) / p.g;
    const double range = p.v0 * p.v0 * std::sin(2.0 * ang) / p.g;
    const double hMax = (p.v0 * std::sin(ang)) * (p.v0 * std::sin(ang)) / (2.0 * p.g);

    SceneMeta meta;
    meta.id = "angled_throw";
    meta.section = "kinematics";
    meta.title = "Бросок под углом";
    char sub[280];
    std::snprintf(sub, sizeof(sub),
                  "v₀ = %.1f м/с, α = %.0f° · S = v₀²sin2α/g ≈ %.1f м, h_max ≈ %.1f м",
                  p.v0, p.angleDeg, range, hMax);
    meta.subtitle = sub;
    meta.notes = "С земли на землю: траектория — симметричная парабола. "
                 "Подъём и спуск длятся одинаково, скорость в вершине "
                 "минимальна (только vₓ = v₀·cos α). Меняйте угол: "
                 "максимальная дальность при 45°, углы 30° и 60° дают "
                 "одинаковую дальность (sin 2α равен).";
    meta.theory = "Бросок под углом раскладывается на равномерное "
                  "движение по OX (vₓ = v₀·cos α) и равноускоренное по OY "
                  "(v₀y = v₀·sin α, затем g). В наивысшей точке v_y = 0, "
                  "скорость равна горизонтальной составляющей. Дальность "
                  "максимальна при α = 45°; для углов α и 90°−α дальность "
                  "одинакова, но высота и время полёта различны.";
    meta.formulas = {
        {"S = v₀²·sin(2α) / g", "дальность полёта (с земли на землю)"},
        {"h_max = (v₀·sin α)² / (2g)", "максимальная высота подъёма"},
        {"t_под = v₀·sin α / g", "время подъёма"},
        {"t_пол = 2v₀·sin α / g", "полное время полёта"},
        {"v_min = v₀·cos α", "скорость в наивысшей точке"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 480.0;
    meta.duration = tFlight * 1.05 + 0.1;
    meta.sampleEvery = 8;
    meta.overlay = Overlay::Ground;
    meta.showVelocity = true;
    meta.showAccel = true;
    meta.launchV0 = p.v0;        // вектор v₀ и дуга угла α у старта
    meta.launchAngleDeg = p.angleDeg;
    meta.accelSymbol = "g"; // ускорение свободного падения, не "a"
    meta.bodies = {
        {"снаряд", 0.2, 0.15, false, "#ffb347", "#ff7b00", "#8c5a1e", false, "", 0.0},
    };
    meta.fields = {
        {"v0", "начальная скорость", "м/с", 1.0, 80.0, 0.5, p.v0},
        {"angleDeg", "угол к горизонту", "°", 5.0, 85.0, 1.0, p.angleDeg},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.01, p.g},
    };
    meta.totalEnergy = [g = p.g](const std::vector<Body>& bs) {
        const Body& b = bs[0];
        return 0.5 * b.mass * b.vel.len2() + b.mass * g * b.pos.y;
    };
    meta.stopWhen = [](const std::vector<Body>& bs, double t) {
        return t > 0.05 && bs[0].pos.y <= 0.0;
    };
    return meta;
}

AngledThrowParams makeAngledThrowParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildAngledThrow(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    AngledThrowParams p;
    p.v0 = field("v0", get(in, "v0", p.v0));
    p.angleDeg = field("angleDeg", get(in, "angleDeg", p.angleDeg));
    p.g = field("g", get(in, "g", p.g));
    return p;
}

// ---------------- Кинематика: сложение скоростей (река) ----------------

SceneMeta buildRiverCrossing(World& w, const RiverCrossingParams& p) {
    // Лодка стартует с нижнего берега (y=0), река течёт вдоль OX.
    // Курс лодки: boatAngle от OX (90° — строго поперёк реки).
    Body boat;
    boat.setMass(200.0);
    boat.pos = {0.0, 0.0};
    const double ang = p.boatAngleDeg * std::numbers::pi / 180.0;
    // Скорость лодки ОТНОСИТЕЛЬНО ВОДЫ + скорость течения (перенос).
    const Vec2 vRel = {p.boatSpeed * std::cos(ang), p.boatSpeed * std::sin(ang)};
    const Vec2 vDrift = {p.current, 0.0};
    boat.vel = vRel + vDrift;
    boat.radius = 1.2;
    w.addBody(boat);
    // Сила не нужна: скорость постоянна (вода «унесла» — движение равномерно).
    w.setForces([](std::vector<Body>&) {});
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double tCross = p.boatSpeed * std::sin(ang) != 0.0
        ? p.width / (p.boatSpeed * std::sin(ang)) : 60.0;
    const double drift = p.current * tCross;

    SceneMeta meta;
    meta.id = "river_crossing";
    meta.section = "kinematics";
    meta.title = "Сложение скоростей";
    char sub[280];
    std::snprintf(sub, sizeof(sub),
                  "v_абс = v_отн + v_теч · переправа ≈ %.1f с, снос ≈ %.0f м",
                  tCross, drift);
    meta.subtitle = sub;
    meta.notes = "Классический закон сложения скоростей: скорость лодки "
                 "относительно берега — векторная сумма скорости лодки "
                 "относительно воды и скорости течения. При курсе 90° "
                 "(поперёк) лодку сносит вниз по течению; чтобы приплыть "
                 "напротив старта, курс надо держать против течения. "
                 "Минимальное время переправы — курс строго поперёк.";
    meta.theory = "Скорость относительна: она зависит от системы отсчёта. "
                  "Классический закон сложения скоростей: скорость тела "
                  "в неподвижной системе (берег) равна векторной сумме "
                  "скорости тела в подвижной системе (вода) и скорости "
                  "самой подвижной системы (течение). Траектория зависит "
                  "от выбора системы отсчёта: относительно воды лодка "
                  "идёт по курсу, относительно берега — по диагонали.";
    meta.formulas = {
        {"v_абс = v_отн + v_пер", "закон сложения скоростей (векторно!)"},
        {"t_пер = d / (v_л·sin β)", "время переправы (d — ширина, β — курс)"},
        {"снос = v_теч·t_пер", "смещение вдоль берега за переправу"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = tCross * 1.15 + 0.5;
    meta.sampleEvery = 4;
    meta.overlay = Overlay::River;
    meta.riverWidth = p.width;
    // Векторы не рисуем по одному: UI строит разложение v_отн + v_теч
    // = v_абс с параллелограммом (см. drawRiverVectors).
    meta.bodies = {
        {"лодка", 200.0, 1.2, false, "#7ce38b", "#28a745", "#2e6b3a", false, "", 0.0},
    };
    meta.fields = {
        {"boatSpeed", "скорость лодки (отн. воды)", "м/с", 0.5, 15.0, 0.1, p.boatSpeed},
        {"boatAngleDeg", "курс лодки (90° — поперёк)", "°", 20.0, 160.0, 5.0, p.boatAngleDeg},
        {"current", "скорость течения", "м/с", 0.0, 10.0, 0.1, p.current},
        {"width", "ширина реки", "м", 10.0, 300.0, 5.0, p.width},
    };
    meta.totalEnergy = [](const std::vector<Body>& bs) {
        return 0.5 * bs[0].mass * bs[0].vel.len2();
    };
    meta.stopWhen = [width = p.width](const std::vector<Body>& bs, double) {
        return bs[0].pos.y >= width; // доплыли до противоположного берега
    };
    return meta;
}

RiverCrossingParams makeRiverCrossingParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildRiverCrossing(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    RiverCrossingParams p;
    p.boatSpeed = field("boatSpeed", get(in, "boatSpeed", p.boatSpeed));
    p.boatAngleDeg = field("boatAngleDeg", get(in, "boatAngleDeg", p.boatAngleDeg));
    p.current = field("current", get(in, "current", p.current));
    p.width = field("width", get(in, "width", p.width));
    return p;
}

// ---------------- Кинематика: движение по окружности ----------------

SceneMeta buildCircular(World& w, const CircularParams& p) {
    // Тело на круговой орбите: центростремительная сила через пружину
    // к центру не совсем честна (жёсткость), поэтому используем силу,
    // всегда направленную к центру с нужным модулем F = m·v²/R.
    // Проще и точнее: скорость по модулю постоянна, поворачиваем её
    // аналитически? Нет — движок должен считать силой. Используем
    // «стержневую» силу: F = -k·(r - R·r̂)... это пружина. Для равномерности
    // нужен точный баланс. Практичный подход: сила F = m·ω²·(-pos),
    // где ω = 2π/T — даёт точную окружность при любом dt (гармонический
    // осциллятор 2D с круговой траекторией при подходящих НУ).
    const double omega = 2.0 * std::numbers::pi / p.period;
    Body sat;
    sat.setMass(1.0);
    sat.pos = {p.radius, 0.0};
    sat.vel = {0.0, omega * p.radius}; // круговая орбита при этой силе
    sat.radius = 0.4;
    w.addBody(sat);
    w.setForces([omega](std::vector<Body>& bodies) {
        // F = -m·ω²·r — центральная сила: равномерное движение по окружности.
        for (auto& b : bodies)
            b.applyForce(-b.pos * (b.mass * omega * omega));
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double v = omega * p.radius;
    const double aC = omega * omega * p.radius;

    SceneMeta meta;
    meta.id = "circular";
    meta.section = "kinematics";
    meta.title = "Движение по окружности";
    char sub[280];
    std::snprintf(sub, sizeof(sub),
                  "R = %.1f м, T = %.1f с · v = 2πR/T ≈ %.2f м/с, a = v²/R ≈ %.2f м/с²",
                  p.radius, p.period, v, aC);
    meta.subtitle = sub;
    meta.notes = "Скорость по модулю постоянна, но меняется по "
                 "направлению — движение УСКОРЕННОЕ. Ускорение "
                 "(центростремительное) направлено к центру, его модуль "
                 "постоянен. Период и частота взаимообратны: T·ν = 1. "
                 "Увеличьте T при том же R — скорость и ускорение упадут.";
    meta.theory = "Равномерное движение по окружности — движение с "
                  "постоянной по модулю скоростью, направление которой "
                  "меняется непрерывно (по касательной). Ускорение "
                  "центростремительное: к центру, a = v²/R = ω²R. Период T — "
                  "время одного оборота, частота ν = 1/T — обороты в "
                  "секунду (Гц). Угловая скорость ω = 2π/T связана с "
                  "линейной: v = ωR.";
    meta.formulas = {
        {"T = t/N, ν = N/t, T·ν = 1", "период и частота (N оборотов за t)"},
        {"v = 2πR/T = 2πνR", "линейная скорость"},
        {"ω = 2π/T = 2πν", "угловая скорость, рад/с"},
        {"v = ωR", "связь линейной и угловой скорости"},
        {"l = φR", "длина дуги (φ в радианах!)"},
        {"a = v²/R = ω²R = vω", "центростремительное ускорение"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 480.0;
    meta.duration = p.period * p.turns;
    meta.sampleEvery = 8;
    meta.overlay = Overlay::CircleAxes;
    meta.circleCenterX = 0.0;   // сила F = -m·ω²·r — центр в нуле
    meta.circleCenterY = 0.0;
    meta.circleRadius = p.radius;
    meta.showVelocity = true;
    meta.showAccel = true;
    meta.bodies = {
        {"тело", 1.0, 0.4, false, "#8cc8ff", "#3c78ff", "#32508c", false, "", 0.0},
    };
    meta.fields = {
        {"radius", "радиус окружности", "м", 1.0, 30.0, 0.5, p.radius},
        {"period", "период обращения", "с", 1.0, 30.0, 0.5, p.period},
        {"turns", "число оборотов", "", 0.5, 5.0, 0.1, p.turns},
    };
    meta.totalEnergy = [omega](const std::vector<Body>& bs) {
        const Body& b = bs[0];
        // Гармонический потенциал: E = ½m·v² + ½m·ω²·r²
        return 0.5 * b.mass * b.vel.len2() +
               0.5 * b.mass * omega * omega * b.pos.len2();
    };
    return meta;
}

CircularParams makeCircularParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildCircular(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    CircularParams p;
    p.radius = field("radius", get(in, "radius", p.radius));
    p.period = field("period", get(in, "period", p.period));
    p.turns = field("turns", get(in, "turns", p.turns));
    return p;
}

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
    meta.section = "mechanics";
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
    meta.theory = "Два тела обращаются вокруг общего центра масс под "
                  "действием гравитации F = G·M·m/r². Круговая орбита — "
                  "баланс гравитации и центростремительного ускорения: "
                  "v²/r = G·m_другого/r². Если скорость отличается от "
                  "круговой, орбита становится эллипсом (I закон Кеплера).";
    meta.formulas = {
        {"F = G·M·m/r²", "закон всемирного тяготения"},
        {"v_кр = √(G·(m₁+m₂)/a)", "круговая скорость (a — расстояние)"},
        {"ω² = G(m₁+m₂)/a³", "III закон Кеплера для круговых орбит"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    // Эллипс длиннее круга: длительность растёт с эксцентриситетом.
    const double T = period * (0.55 + 0.75 * std::abs(1.0 - p.vFactor));
    meta.duration = p.duration > 0.0 ? p.duration : 1.15 * T;
    meta.sampleEvery = 4;
    meta.bodies = {
        {"звезда A", p.m1, 0.28, false, "#ffd678", "#ff9628", "#7a5a28", false, "", 0.0},
        {"звезда B", p.m2, 0.20, false, "#8cc8ff", "#3c78ff", "#32508c", false, "", 0.0},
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
    meta.section = "mechanics";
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
    meta.theory = "Груз на пружине — гармонический осциллятор. Сила "
                  "упругости F = −k·x возвращает тело к положению "
                  "равновесия, период T = 2π·√(m/k) не зависит от "
                  "амплитуды. Вязкое трение −c·v превращает колебания в "
                  "затухающие: амплитуда падает по экспоненте, энергия "
                  "уходит в среду.";
    meta.formulas = {
        {"F = −k·x", "закон Гука (сила упругости)"},
        {"T = 2π·√(m/k)", "период колебаний"},
        {"ω₀ = √(k/m)", "циклическая частота"},
        {"E = mv²/2 + kx²/2", "полная энергия (без затухания постоянна)"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    // Затухание растягивает интересный диапазон: берём больше периодов.
    const int nPeriods = p.damping > 0.0 ? 8 : 3;
    meta.duration = p.duration > 0.0 ? p.duration : nPeriods * period;
    meta.sampleEvery = 4;
    meta.springs = {{0, 1}};
    meta.bodies = {
        {"груз", p.mass, 0.12, false, "#7ce38b", "#28a745", "#2e6b3a", false, "", 0.0},
        {"якорь", 0.0, 0.07, true, "#9aa4b8", "#4a5568", "#9aa4b8", false, "", 0.0},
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
    meta.section = "mechanics";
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
    meta.theory = "Бросок с сопротивлением воздуха: сила F = −k₂·|v|·v "
                  "растёт как квадрат скорости, поэтому спуск круче "
                  "подъёма и скорость падения меньше стартовой. При "
                  "k₂ = 0 получается идеальная парабола из темы «Бросок "
                  "под углом» — сравните траектории.";
    meta.formulas = {
        {"F_сопр = −k₂·|v|·v", "квадратичное сопротивление"},
        {"S = v₀²·sin(2α)/g", "дальность без сопротивления (для сравнения)"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = p.duration > 0.0 ? p.duration : 30.0; // стоп по земле
    meta.sampleEvery = 4;
    meta.overlay = Overlay::Ground;
    meta.bodies = {
        {"мяч", p.mass, 0.0366, false, "#ffb347", "#ff7b00", "#8c5a1e", false, "", 0.0},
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
    if (id == "uniform") {
        meta = buildUniform(world, makeUniformParams(params));
    } else if (id == "avg_speed") {
        meta = buildAvgSpeed(world, makeAvgSpeedParams(params));
    } else if (id == "accel") {
        meta = buildAccel(world, makeAccelParams(params));
    } else if (id == "decel") {
        meta = buildDecel(world, makeDecelParams(params));
    } else if (id == "uturn") {
        meta = buildUTurn(world, makeUTurnParams(params));
    } else if (id == "free_fall") {
        meta = buildFreeFall(world, makeFreeFallParams(params));
    } else if (id == "horiz_throw") {
        meta = buildHorizThrow(world, makeHorizThrowParams(params));
    } else if (id == "angled_throw") {
        meta = buildAngledThrow(world, makeAngledThrowParams(params));
    } else if (id == "river_crossing") {
        meta = buildRiverCrossing(world, makeRiverCrossingParams(params));
    } else if (id == "circular") {
        meta = buildCircular(world, makeCircularParams(params));
    } else if (id == "net_force") {
        meta = buildNetForce(world, makeNetForceParams(params));
    } else if (id == "third_law") {
        meta = buildThirdLaw(world, makeThirdLawParams(params));
    } else if (id == "hooke") {
        meta = buildHooke(world, makeHookeParams(params));
    } else if (id == "friction") {
        meta = buildFriction(world, makeFrictionParams(params));
    } else if (id == "incline") {
        meta = buildIncline(world, makeInclineParams(params));
    } else if (id == "stack") {
        meta = buildStack(world, makeStackParams(params));
    } else if (id == "atwood") {
        meta = buildAtwood(world, makeAtwoodParams(params));
    } else if (id == "elevator") {
        meta = buildElevator(world, makeElevatorParams(params));
    } else if (id == "gravitation") {
        meta = buildGrav(world, makeGravParams(params));
    } else if (id == "orbit") {
        meta = buildOrbit(world, makeOrbitParams(params));
    } else if (id == "car_turn") {
        meta = buildCarTurn(world, makeCarTurnParams(params));
    } else if (id == "vert_circle") {
        meta = buildVertCircle(world, makeVertCircleParams(params));
    } else if (id == "equilibrium") {
        meta = buildEquilibrium(world, makeEquilibriumParams(params));
    } else if (id == "force_balance") {
        meta = buildForceBalance(world, makeForceBalanceParams(params));
    } else if (id == "moment") {
        meta = buildMoment(world, makeMomentParams(params));
    } else if (id == "levers") {
        meta = buildLever(world, makeLeverParams(params));
    } else if (id == "fixed_pulley") {
        meta = buildFixedPulley(world, makeFixedPulleyParams(params));
    } else if (id == "movable_pulley") {
        meta = buildMovablePulley(world, makeMovablePulleyParams(params));
    } else if (id == "incline_hold") {
        meta = buildInclineHold(world, makeInclineHoldParams(params));
    } else if (id == "com_beam") {
        meta = buildComBeam(world, makeComBeamParams(params));
    } else if (id == "com_plate") {
        meta = buildComPlate(world, makeComPlateParams(params));
    } else if (id == "pappus") {
        meta = buildPappus(world, makePappusParams(params));
    } else if (id == "bent_rod") {
        meta = buildBentRod(world, makeBentRodParams(params));
    } else if (id == "snow_shoes") {
        meta = buildSnowShoes(world, makeSnowShoesParams(params));
    } else if (id == "hydro_pressure") {
        meta = buildHydroPressure(world, makeHydroPressureParams(params));
    } else if (id == "vessels") {
        meta = buildVessels(world, makeVesselsParams(params));
    } else if (id == "press") {
        meta = buildPress(world, makePressParams(params));
    } else if (id == "archimedes") {
        meta = buildArchimedes(world, makeArchimedesParams(params));
    } else if (id == "float_block") {
        meta = buildFloatBlock(world, makeFloatParams(params));
    } else if (id == "float_liquids") {
        meta = buildFloatLiquids(world, makeFloatLiquidsParams(params));
    } else if (id == "float_conditions") {
        meta = buildFloatCond(world, makeFloatCondParams(params));
    } else if (id == "td_capacity") {
        meta = buildTdCapacity(world, makeTdCapacityParams(params));
    } else if (id == "td_phases") {
        meta = buildTdPhases(world, makeTdPhasesParams(params));
    } else if (id == "td_balance") {
        meta = buildTdBalance(world, makeTdBalanceParams(params));
    } else if (id == "td_mech_heat") {
        meta = buildTdMechHeat(world, makeTdMechHeatParams(params));
    } else if (id == "td_first_law") {
        meta = buildTdFirstLaw(world, makeTdFirstLawParams(params));
    } else if (id == "td_adiabat") {
        meta = buildTdAdiabat(world, makeTdAdiabatParams(params));
    } else if (id == "td_cycle") {
        meta = buildTdCycle(world, makeTdCycleParams(params));
    } else if (id == "td_second") {
        meta = buildTdSecond(world, makeTdSecondParams(params));
    } else if (id == "el_coulomb") {
        meta = buildElCoulomb(world, makeElCoulombParams(params));
    } else if (id == "el_contact") {
        meta = buildElContact(world, makeElContactParams(params));
    } else if (id == "el_field") {
        meta = buildElField(world, makeElFieldParams(params));
    } else if (id == "el_uniform") {
        meta = buildElUniform(world, makeElUniformParams(params));
    } else if (id == "el_energy") {
        meta = buildElEnergy(world, makeElEnergyParams(params));
    } else if (id == "el_battery") {
        meta = buildElBattery(world, makeElBatteryParams(params));
    } else if (id == "el_sphere") {
        meta = buildElSphere(world, makeElSphereParams(params));
    } else if (id == "mg_ampere") {
        meta = buildMgAmpere(world, makeMgAmpereParams(params));
    } else if (id == "mg_coil") {
        meta = buildMgCoil(world, makeMgCoilParams(params));
    } else if (id == "mg_lorentz") {
        meta = buildMgLorentz(world, makeMgLorentzParams(params));
    } else if (id == "mg_field") {
        meta = buildMgField(world, makeMgFieldParams(params));
    } else if (id == "mg_wires") {
        meta = buildMgWires(world, makeMgWiresParams(params));
    } else if (id == "mg_flux") {
        meta = buildMgFlux(world, makeMgFluxParams(params));
    } else if (id == "mg_rod") {
        meta = buildMgRod(world, makeMgRodParams(params));
    } else if (id == "mg_rl") {
        meta = buildMgRl(world, makeMgRlParams(params));
    } else if (id == "mg_lenz") {
        meta = buildMgLenz(world, makeMgLenzParams(params));
    } else if (id == "osc_harm") {
        meta = buildOscHarm(world, makeOscHarmParams(params));
    } else if (id == "osc_pendulum") {
        meta = buildOscPendulum(world, makeOscPendulumParams(params));
    } else if (id == "osc_spring") {
        meta = buildOscSpring(world, makeOscSpringParams(params));
    } else if (id == "osc_wave") {
        meta = buildOscWave(world, makeOscWaveParams(params));
    } else if (id == "osc_lc") {
        meta = buildOscLc(world, makeOscLcParams(params));
    } else if (id == "osc_ac") {
        meta = buildOscAc(world, makeOscAcParams(params));
    } else if (id == "osc_xc") {
        meta = buildOscXc(world, makeOscXcParams(params));
    } else if (id == "osc_trans") {
        meta = buildOscTrans(world, makeOscTransParams(params));
    } else if (id == "osc_em") {
        meta = buildOscEm(world, makeOscEmParams(params));
    } else if (id == "opt_light") {
        meta = buildOptLight(world, makeOptLightParams(params));
    } else if (id == "opt_young") {
        meta = buildOptYoung(world, makeOptYoungParams(params));
    } else if (id == "opt_grating") {
        meta = buildOptGrating(world, makeOptGratingParams(params));
    } else if (id == "opt_geom") {
        meta = buildOptGeom(world, makeOptGeomParams(params));
    } else if (id == "opt_lens") {
        meta = buildOptLens(world, makeOptLensParams(params));
    } else if (id == "qn_sto_time") {
        meta = buildQnStoTime(world, makeQnStoTimeParams(params));
    } else if (id == "qn_sto_vel") {
        meta = buildQnStoVel(world, makeQnStoVelParams(params));
    } else if (id == "qn_sto_mass") {
        meta = buildQnStoMass(world, makeQnStoMassParams(params));
    } else if (id == "qn_photon") {
        meta = buildQnPhoton(world, makeQnPhotonParams(params));
    } else if (id == "qn_photo") {
        meta = buildQnPhoto(world, makeQnPhotoParams(params));
    } else if (id == "qn_bohr") {
        meta = buildQnBohr(world, makeQnBohrParams(params));
    } else if (id == "qn_nucleus") {
        meta = buildQnNucleus(world, makeQnNucleusParams(params));
    } else if (id == "qn_decay") {
        meta = buildQnDecay(world, makeQnDecayParams(params));
    } else if (id == "qn_react") {
        meta = buildQnReact(world, makeQnReactParams(params));
    } else if (id == "dc_current") {
        meta = buildDcCurrent(world, makeDcCurrentParams(params));
    } else if (id == "dc_density") {
        meta = buildDcDensity(world, makeDcDensityParams(params));
    } else if (id == "dc_resistance") {
        meta = buildDcResistance(world, makeDcResistanceParams(params));
    } else if (id == "dc_ohm") {
        meta = buildDcOhm(world, makeDcOhmParams(params));
    } else if (id == "dc_series") {
        meta = buildDcSeries(world, makeDcSeriesParams(params));
    } else if (id == "dc_parallel") {
        meta = buildDcParallel(world, makeDcParallelParams(params));
    } else if (id == "dc_full") {
        meta = buildDcFull(world, makeDcFullParams(params));
    } else if (id == "dc_batteries") {
        meta = buildDcBatteries(world, makeDcBatteriesParams(params));
    } else if (id == "dc_joule") {
        meta = buildDcJoule(world, makeDcJouleParams(params));
    } else if (id == "dc_balance") {
        meta = buildDcBalance(world, makeDcBalanceParams(params));
    } else if (id == "dc_electrolysis") {
        meta = buildDcElectrolysis(
            world, makeDcElectrolysisParams(params));
    } else if (id == "dc_gas") {
        meta = buildDcGas(world, makeDcGasParams(params));
    } else if (id == "dc_vacuum") {
        meta = buildDcVacuum(world, makeDcVacuumParams(params));
    } else if (id == "dc_meters") {
        meta = buildDcMeters(world, makeDcMetersParams(params));
    } else if (id == "stars") {
        meta = buildBinaryStars(world, makeStarsParams(params));
    } else if (id == "oscillator") {
        meta = buildOscillator(world, makeOscParams(params));
    } else if (id == "ballistics") {
        meta = buildBallistics(world, makeBalParams(params));
    } else if (id == "momentum_basics") {
        meta = buildMomentumBasics(world, makeMomentumBasicsParams(params));
    } else if (id == "impulse_force") {
        meta = buildImpulseForce(world, makeImpulseForceParams(params));
    } else if (id == "elastic_wall") {
        meta = buildElasticWall(world, makeElasticWallParams(params));
    } else if (id == "elastic_collision") {
        meta = buildElasticCollision(
            world, makeElasticCollisionParams(params));
    } else if (id == "inelastic_collision") {
        meta = buildInelasticCollision(
            world, makeInelasticCollisionParams(params));
    } else if (id == "momentum_projection") {
        meta = buildMomentumProjection(
            world, makeMomentumProjectionParams(params));
    } else if (id == "momentum_vector") {
        meta = buildMomentumVector(
            world, makeMomentumVectorParams(params));
    } else if (id == "work_force") {
        meta = buildWorkForce(world, makeWorkForceParams(params));
    } else if (id == "work_area") {
        meta = buildWorkArea(world, makeWorkAreaParams(params));
    } else if (id == "power_motion") {
        meta = buildPowerMotion(world, makePowerMotionParams(params));
    } else if (id == "kinetic_stop") {
        meta = buildKineticStop(world, makeKineticStopParams(params));
    } else if (id == "potential_gravity") {
        meta = buildPotentialGravity(
            world, makePotentialGravityParams(params));
    } else if (id == "energy_hill") {
        meta = buildEnergyHill(world, makeEnergyHillParams(params));
    } else if (id == "spring_gun") {
        meta = buildSpringGun(world, makeSpringGunParams(params));
    } else if (id == "efficiency_incline") {
        meta = buildEfficiencyIncline(
            world, makeEfficiencyInclineParams(params));
    } else if (id == "gas_pressure") {
        meta = buildGasPressure(world, makeGasPressureParams(params));
    } else if (id == "gas_mkt_eq") {
        meta = buildGasMktEq(world, makeGasMktEqParams(params));
    } else if (id == "gas_temperature") {
        meta = buildGasTemperature(
            world, makeGasTemperatureParams(params));
    } else if (id == "gas_isotherm") {
        meta = buildGasIsotherm(world, makeGasIsothermParams(params));
    } else if (id == "gas_isobar") {
        meta = buildGasIsobar(world, makeGasIsobarParams(params));
    } else if (id == "gas_isochor") {
        meta = buildGasIsochor(world, makeGasIsochorParams(params));
    } else if (id == "gas_dalton") {
        meta = buildGasDalton(world, makeGasDaltonParams(params));
    } else {
        return false;
    }
    return true;
}

} // namespace phys::scenes
