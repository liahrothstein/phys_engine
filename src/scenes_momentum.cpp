// phys_engine: сборки сцен раздела «Импульс» — импульс тела p = mv,
// импульс силы FΔt = Δp, абсолютно упругий удар о стенку (угол падения
// равен углу отражения), центральное упругое столкновение (ЗСИ + ЗСЭ),
// абсолютно неупругий удар (автосцепка, потери на деформацию), сохранение
// ПРОЕКЦИИ импульса (камень падает на тележку) и векторный метод ЗСИ
// (разрыв снаряда, треугольник импульсов). Теория — educon.by, «Импульс».
// Все сцены — точная кинематика в stepHook (кусочно-аналитические
// траектории из законов сохранения, без численного интегрирования).
#include "phys/scenes.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

namespace phys::scenes {
namespace {

constexpr double kPi = std::numbers::pi;

double get(const std::map<std::string, double>& in, const char* name,
           double def) {
    const auto it = in.find(name);
    return it == in.end() ? def : it->second;
}

double clampTo(const ParamField& f, double v) {
    return std::min(std::max(v, f.min), f.max);
}

// Палитра раздела: тела и стрелки импульсов. p⃗ — синие/оранжевые по телу,
// суммарный импульс Σp — жёлтый, потери/передача Δp — красный.
constexpr const char* kBody1 = "#5aa8e8"; // голубой (тело 1)
constexpr const char* kBody2 = "#ffb347"; // оранжевый (тело 2)
constexpr const char* kHalo1 = "#5aa8e8", *kHalo2 = "#ffb347";
constexpr const char* kTrail1 = "#5aa8e8", *kTrail2 = "#ffb347";
constexpr const char* kGrey = "#8a94a6";

} // namespace

// == Импульс тела p = mv: одинаковая скорость, разные массы ==
// Две тележки едут рядом без внешних сил: p⃗ = mv⃗ у каждой, стрелки
// импульсов по длине пропорциональны массе (при равной v тяжёлая —
// вдвое длиннее). Общий импульс системы — векторная сумма.
SceneMeta buildMomentumBasics(World& w, const MomentumBasicsParams& p) {
    const double p1 = p.m1 * p.v1, p2 = p.m2 * p.v2;
    const double P = p1 + p2;               // Σp — постоянна ВСЕГДА
    const double dur = p.duration > 0.0 ? p.duration : 4.0;
    const double rCart = 0.28; // брусок-тележка: длина 0.56, высота 0.28
    const double x1_0 = -1.8, x2_0 = -0.6; // тележка 2 (тяжёлая) впереди
    // Догоняет ли задняя первую: если v1 > v2 — упругий удар при
    // контакте граней (иначе тележки «проходили сквозь» друг друга)
    const double gap0 = x2_0 - x1_0 - 2.0 * rCart; // зазор между гранями
    const double vRel = p.v1 - p.v2;
    const bool hits = vRel > 1e-9 && gap0 > 0.0;
    const double tC = hits ? gap0 / vRel : -1.0;  // -1 — не столкнутся
    const double mSum = p.m1 + p.m2;
    const double u1 = hits
        ? ((p.m1 - p.m2) * p.v1 + 2.0 * p.m2 * p.v2) / mSum : p.v1;
    const double u2 = hits
        ? ((p.m2 - p.m1) * p.v2 + 2.0 * p.m1 * p.v1) / mSum : p.v2;

    Body b1, b2;
    b1.setMass(0.0); // тележки ведёт stepHook (равномерное движение)
    b1.pos = {x1_0, rCart / 2.0};
    w.addBody(b1);
    b2.setMass(0.0);
    b2.pos = {x2_0, rCart / 2.0};
    w.addBody(b2);
    // Индексы: 0 — лёгкая тележка (сзади), 1 — тяжёлая (спереди).

    SceneMeta meta;
    meta.stepHook = [v1 = p.v1, v2 = p.v2, u1, u2, tC, x1_0, x2_0, rCart]
                    (World& world, double t) {
        const bool noHit = tC <= 0.0;   // не догоняет — просто едут
        const double hit = noHit ? t : std::min(t, tC);
        const double back = noHit ? 0.0 : std::max(0.0, t - tC);
        const double w1 = noHit ? v1 : (t < tC ? v1 : u1);
        const double w2 = noHit ? v2 : (t < tC ? v2 : u2);
        world.body(0).pos = {x1_0 + v1 * hit + u1 * back, rCart / 2.0};
        world.body(1).pos = {x2_0 + v2 * hit + u2 * back, rCart / 2.0};
        world.body(0).vel = {w1, 0.0};
        world.body(1).vel = {w2, 0.0};
    };

    meta.id = "momentum_basics";
    meta.section = "momentum";
    meta.title = "Импульс тела p = mv";
    char sub[512];
    if (hits) {
        std::snprintf(sub, sizeof(sub),
                      "p₁ = m₁v₁ = %.1f·%.1f = %.1f · p₂ = m₂v₂ = %.1f·%.1f "
                      "= %.1f кг·м/с · Σp = %.1f = const; при v₁ > v₂ "
                      "задняя ДОГОНЯЕТ: упругий удар при t = %.2f с → "
                      "u₁ = %.2f, u₂ = %.2f м/с (Σp и E — сохраняются)",
                      p.m1, p.v1, p1, p.m2, p.v2, p2, P, tC, u1, u2);
    } else {
        std::snprintf(sub, sizeof(sub),
                      "p₁ = m₁v₁ = %.1f·%.1f = %.1f кг·м/с · p₂ = m₂v₂ = "
                      "%.1f·%.1f = %.1f кг·м/с · система: p = p₁ + p₂ = "
                      "%.1f кг·м/с (нет внешних сил — импульсы постоянны)",
                      p.m1, p.v1, p1, p.m2, p.v2, p2, P);
    }
    meta.subtitle = sub;
    meta.notes = "Обе тележки едут с ОДИНАКОВОЙ скоростью, но массы "
                 "разные: у тяжёлой импульс вдвое больше — стрелка p₂ "
                 "длиннее. Если сделать заднюю тележку БЫСТРЕЕ (v₁ > v₂) — "
                 "она догонит: упругий удар перераспределит импульсы "
                 "(внутренние силы!), но их СУММА сохранится. "
                 "Направление каждого импульса совпадает со скоростью.";
    meta.theory = "Импульсом (количеством движения) тела называют "
                  "векторную величину — количественную характеристику "
                  "поступательного движения: p⃗ = mv⃗. Направление "
                  "импульса совпадает с направлением скорости, единица "
                  "измерения — кг·м/с. Общий импульс системы тел равен "
                  "векторной сумме импульсов всех тел: p⃗ = p⃗₁ + p⃗₂ + … "
                  "Изменение импульса одного тела — векторная разность "
                  "конечного и начального: Δp⃗ = p⃗к − p⃗н. Пока внешних "
                  "сил нет, скорость постоянна — значит, и импульс "
                  "каждого тела и их сумма неизменны.";
    meta.formulas = {
        {"p⃗ = mv⃗", "импульс тела: масса × скорость, кг·м/с"},
        {"p⃗ = p⃗₁ + p⃗₂ + …", "общий импульс системы — векторная сумма"},
        {"Δp⃗ = p⃗к − p⃗н", "изменение импульса (векторная разность)"},
        {"F⃗ = Δp⃗/Δt", "II закон Ньютона в импульсной форме"},
    };
    meta.integrator = "step-hook (равномерное движение)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.overlay = Overlay::Ground;
    meta.bodies = {
        {"тележка m₁", p.m1, rCart, true, kBody1, kHalo1, kTrail1,
         false, "block", 0.0},
        {"тележка m₂", p.m2, rCart, true, kBody2, kHalo2, kTrail2,
         false, "block", 0.0},
    };
    meta.fields = {
        {"m1", "масса лёгкой тележки m₁", "кг", 0.5, 10.0, 0.5, p.m1},
        {"v1", "скорость тележки 1 v₁", "м/с", 0.5, 5.0, 0.1, p.v1},
        {"m2", "масса тяжёлой тележки m₂", "кг", 0.5, 10.0, 0.5, p.m2},
        {"v2", "скорость тележки 2 v₂", "м/с", 0.5, 5.0, 0.1, p.v2},
        {"duration", "длительность (0 — авто)", "с", 0, 12, 0.5,
         p.duration},
    };
    meta.hudValues = {
        {"m1", p.m1}, {"v1", p.v1}, {"p1", p1},
        {"m2", p.m2}, {"v2", p.v2}, {"p2", p2},
        {"P", P}, {"g", 9.81},
        {"tc", tC}, {"u1", u1}, {"u2", u2},
    };
    meta.totalEnergy = [m1 = p.m1, m2 = p.m2](const std::vector<Body>& bs) {
        double e = 0.0;
        if (bs.size() > 1)
            e = 0.5 * m1 * bs[0].vel.len2() + 0.5 * m2 * bs[1].vel.len2();
        return e;
    };
    return meta;
}

// == Импульс силы: FΔt = Δp ==
// Постоянная сила F действует τ секунд: a = F/m, p(t) = Ft растёт
// линейно (наклон графика p(t) = F!). После τ — свободный ход: p = const.
SceneMeta buildImpulseForce(World& w, const ImpulseForceParams& p) {
    const double a = p.F / p.m;              // ускорение, м/с²
    const double pEnd = p.F * p.tau;         // Δp = F·τ, кг·м/с
    const double dur = p.duration > 0.0 ? p.duration : p.tau + 1.0;
    const double rCart = 0.28;
    const double x0 = -2.9;

    Body b;
    b.setMass(0.0); // тележку ведёт stepHook (точная кинематика)
    b.pos = {x0, rCart / 2.0};
    w.addBody(b);
    // Индекс: 0 — тележка.

    SceneMeta meta;
    meta.stepHook = [a, tau = p.tau, x0, rCart](World& world, double t) {
        const double tt = std::min(t, tau);
        const double v = a * tt;              // v = at (потом v = aτ)
        const double x = x0 + 0.5 * a * tt * tt + a * tau * std::max(0.0, t - tau);
        world.body(0).pos = {x, rCart / 2.0};
        world.body(0).vel = {v, 0.0};
    };

    meta.id = "impulse_force";
    meta.section = "momentum";
    meta.title = "Импульс силы FΔt = Δp";
    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "F = %.1f Н действует τ = %.1f с на m = %.1f кг: "
                  "a = F/m = %.2f м/с², v(τ) = %.1f м/с, Δp = F·τ = "
                  "%.1f кг·м/с; после τ сила снята — p = const",
                  p.F, p.tau, p.m, a, a * p.tau, pEnd);
    meta.subtitle = sub;
    meta.notes = "Пока сила действует, импульс растёт ЛИНЕЙНО: "
                 "p(t) = Ft — наклон графика равен силе. График v(t) "
                 "тоже линейный. После снятия силы (t > τ) тележка едет "
                 "равномерно: импульс постоянен Δp = 0.";
    meta.theory = "Второй закон Ньютона в импульсной форме: F⃗ = Δp⃗/Δt — "
                  "сила равна скорости изменения импульса. Отсюда "
                  "изменение импульса равно импульсу силы: Δp = FΔt. "
                  "Пока внешняя сила равна нулю (или силы "
                  "скомпенсированы), Δp = 0 — импульс тела сохраняется. "
                  "При постоянной силе импульс растёт линейно: p(t) = Ft, "
                  "а наклон графика p(t) численно равен силе. Тот же "
                  "закон в форме F = ma даёт v = at — графики v(t) и "
                  "p(t) = mv(t) подобны.";
    meta.formulas = {
        {"F⃗ = Δp⃗/Δt", "II закон Ньютона в импульсной форме"},
        {"Δp = FΔt", "импульс силы = изменение импульса"},
        {"p(t) = Ft", "при постоянной силе — линейный рост"},
        {"F = 0 ⇒ Δp = 0", "нет внешних сил — импульс сохраняется"},
    };
    meta.integrator = "step-hook (точная кинематика)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.overlay = Overlay::Ground;
    meta.bodies = {
        {"тележка m", p.m, rCart, true, kBody1, kHalo1, kTrail1,
         false, "block", 0.0},
    };
    meta.fields = {
        {"m", "масса тележки m", "кг", 0.5, 10.0, 0.5, p.m},
        {"F", "постоянная сила F", "Н", 0.5, 10.0, 0.5, p.F},
        {"tau", "время действия силы τ", "с", 1.0, 4.0, 0.25, p.tau},
        {"duration", "длительность (0 — авто)", "с", 0, 12, 0.5,
         p.duration},
    };
    meta.hudValues = {
        {"m", p.m}, {"F", p.F}, {"tau", p.tau}, {"a", a},
        {"vEnd", a * p.tau}, {"pEnd", pEnd},
    };
    meta.totalEnergy = [m = p.m](const std::vector<Body>& bs) {
        return bs.empty() ? 0.0 : 0.5 * m * bs[0].vel.len2();
    };
    return meta;
}

// == Абсолютно упругий удар о закреплённую стенку ==
// Шар летит под углом α к нормали стенки: |v| и |p| не меняются,
// зеркальное отражение (α пад = α отр), стенке передан Δp = 2mv·cosα.
SceneMeta buildElasticWall(World& w, const ElasticWallParams& p) {
    const double alpha = p.alphaDeg * kPi / 180.0;
    const double vx = p.v * std::cos(alpha);  // к стенке (вправо)
    const double vy = p.v * std::sin(alpha);  // вверх
    const double r = 0.12;                    // шар
    const double x0 = -2.6, y0 = -0.6;
    const double xw = 2.6;                    // стенка (рисует UI)
    const double tHit = (xw - r - x0) / vx;   // момент удара
    const double dp = 2.0 * p.m * p.v * std::cos(alpha); // стенке
    const double dur = p.duration > 0.0 ? p.duration : tHit + 1.3;

    Body ball, pin;
    ball.setMass(0.0); // шар ведёт stepHook
    ball.pos = {x0, y0};
    w.addBody(ball);
    pin.setMass(0.0);  // точка-стержень на стенке: держит рамку кадра
    pin.pos = {xw, 2.4};
    w.addBody(pin);
    // Индексы: 0 — шар, 1 — стержень стенки (неподвижен).

    SceneMeta meta;
    meta.stepHook = [vx, vy, tHit, x0, y0, xw, r]
                    (World& world, double t) {
        const double tt = std::min(t, tHit);
        const double x = x0 + vx * tt;
        const double y = y0 + vy * tt;
        const double back = std::max(0.0, t - tHit);
        world.body(0).pos = {x - vx * back, y + vy * back};
        world.body(0).vel = {t < tHit ? vx : -vx, vy};
    };

    meta.id = "elastic_wall";
    meta.section = "momentum";
    meta.title = "Упругий удар о стенку";
    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "m = %.1f кг, v = %.1f м/с под углом α = %.0f° к "
                  "нормали: |p| = mv = %.1f кг·м/с СОХРАНЯЕТСЯ, "
                  "αпад = αотр = %.0f°, стенке передан Δp = 2mv·cosα = "
                  "%.1f кг·м/с",
                  p.m, p.v, p.alphaDeg, p.m * p.v, p.alphaDeg, dp);
    meta.subtitle = sub;
    meta.notes = "Модуль скорости и импульса при ударе не меняется — "
                 "меняется только направление: угол падения равен углу "
                 "отражения. Векторная ЖЕ разность не равна нулю: стенка "
                 "забрала Δp = 2mv·cosα (красная стрелка внутрь стенки) — "
                 "по III закону стенка получила такой же удар от шара.";
    meta.theory = "Абсолютно упругий удар — абстрактная модель "
                  "соударения, при которой не учитываются потери энергии "
                  "на трение и деформацию. При упругом ударе о "
                  "закреплённую поверхность скорость объекта после удара "
                  "по модулю равна скорости до удара — величина импульса "
                  "не меняется, меняется только направление: угол падения "
                  "равен углу отражения. Переданный стенке импульс — "
                  "векторная разность Δp⃗ = p⃗к − p⃗н; по модулю при угле "
                  "α к нормали Δp = 2mv·cosα.";
    meta.formulas = {
        {"|p⃗к| = |p⃗н|", "упругий удар: модуль импульса сохраняется"},
        {"αпад = αотр", "зеркальное отражение от стенки"},
        {"Δp = 2mv·cosα", "импульс, переданный стенке"},
    };
    meta.integrator = "step-hook (зеркальное отражение)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.bodies = {
        {"шар m", p.m, r, true, kBody1, kHalo1, kTrail1, false, "", 0.0},
        {"стенка", 0.0, 0.04, true, kGrey, kGrey, kGrey, true, "", 0.0},
    };
    meta.fields = {
        {"m", "масса шара m", "кг", 0.1, 2.0, 0.1, p.m},
        {"v", "скорость шара v", "м/с", 1.0, 8.0, 0.25, p.v},
        {"alphaDeg", "угол к нормали стенки α", "°", 10.0, 40.0, 1.0,
         p.alphaDeg},
        {"duration", "длительность (0 — авто)", "с", 0, 8, 0.5,
         p.duration},
    };
    meta.hudValues = {
        {"m", p.m}, {"v", p.v}, {"alpha", p.alphaDeg},
        {"pIn", p.m * p.v}, {"dp", dp}, {"xw", xw}, {"tHit", tHit},
        {"yHit", y0 + vy * tHit},
    };
    meta.totalEnergy = [m = p.m](const std::vector<Body>& bs) {
        return bs.empty() ? 0.0 : 0.5 * m * bs[0].vel.len2();
    };
    return meta;
}

// == Центральное абсолютно упругое столкновение двух шаров ==
// v₁ > v₂: шар 1 догоняет шар 2. После удара (точные формулы упругого
// столкновения): u₁ = ((m₁−m₂)v₁+2m₂v₂)/(m₁+m₂), u₂ — симметрично.
// При m₁ = m₂ шары ОБМЕНИВАЮЮТСЯ скоростями (бильярд).
SceneMeta buildElasticCollision(World& w, const ElasticCollisionParams& p) {
    const double mSum = p.m1 + p.m2;
    const double u1 =
        ((p.m1 - p.m2) * p.v1 + 2.0 * p.m2 * p.v2) / mSum;
    const double u2 =
        ((p.m2 - p.m1) * p.v2 + 2.0 * p.m1 * p.v1) / mSum;
    const double P = p.m1 * p.v1 + p.m2 * p.v2;    // ЗСИ: до = после
    const double E0 = 0.5 * p.m1 * p.v1 * p.v1 + 0.5 * p.m2 * p.v2 * p.v2;
    const double E1 = 0.5 * p.m1 * u1 * u1 + 0.5 * p.m2 * u2 * u2;
    // размеры ∝ √m — на плоской картинке ПЛОЩАДЬ фигуры ∝ массе
    // (кубический корень давал лишь 1.6× при 4× массы — глаз не читал;
    // идея пользователя: тяжелее — видимо КРУПНЕЕ, не «равный шарик»)
    const double kR = 0.15 / std::sqrt(2.0);  // база: m = 2 кг → r = 0.15
    const double r1 = kR * std::sqrt(p.m1), r2 = kR * std::sqrt(p.m2);
    const double x1_0 = -2.2, x2_0 = 0.8;
    // Столкновение: центры сблизились на r1 + r2 (v₁ > v₂ — догоняет)
    const double gap0 = x2_0 - x1_0 - r1 - r2;
    const double vRel = p.v1 - p.v2;
    const double tC = vRel > 1e-9 ? gap0 / vRel : 1e9; // не догонит → ∞
    const double dur = p.duration > 0.0 ? p.duration : 2.9;

    Body b1, b2;
    b1.setMass(0.0); // шары ведёт stepHook
    b1.pos = {x1_0, 0.0};
    w.addBody(b1);
    b2.setMass(0.0);
    b2.pos = {x2_0, 0.0};
    w.addBody(b2);
    // Индексы: 0 — шар 1 (m₁, догоняет), 1 — шар 2 (m₂).

    SceneMeta meta;
    meta.stepHook = [v1 = p.v1, v2 = p.v2, u1, u2, tC, x1_0, x2_0]
                    (World& world, double t) {
        const double tHit = std::min(t, tC);
        const double back = std::max(0.0, t - tC);
        world.body(0).pos = {x1_0 + v1 * tHit + u1 * back, 0.0};
        world.body(1).pos = {x2_0 + v2 * tHit + u2 * back, 0.0};
        world.body(0).vel = {t < tC ? v1 : u1, 0.0};
        world.body(1).vel = {t < tC ? v2 : u2, 0.0};
    };

    meta.id = "elastic_collision";
    meta.section = "momentum";
    meta.title = "Упругое столкновение шаров";
    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "m₁ = %.1f кг (v₁ = %.1f) догоняет m₂ = %.1f кг "
                  "(v₂ = %.1f): после u₁ = %.2f, u₂ = %.2f м/с; "
                  "ЗСИ: %.1f = %.1f кг·м/с, ЗСЭ: E = %.1f Дж = %.1f Дж",
                  p.m1, p.v1, p.m2, p.v2, u1, u2, P,
                  p.m1 * u1 + p.m2 * u2, E0, E1);
    meta.subtitle = sub;
    meta.notes = "При РАВНЫХ массах упругий удар обменивает скорости "
                 "(бильярд: шар 1 останавливается, шар 2 уезжает с его "
                 "скоростью). При неравных тяжёлый почти не теряет "
                 "скорости, лёгкий резко ускоряется — сравни с ползунками "
                 "масс. Импульс и кинетическая энергия системы ДО и ПОСЛЕ "
                 "одинаковы (замкнутая система) — графики p₁, p₂ меняются, "
                 "сумма Σp постоянна. Размеры шаров ∝ √m (площадь ∝ "
                 "массе): тяжелее — крупнее, поменяй массу ползунком.";
    meta.theory = "Абсолютно упругий удар — модель соударения без "
                  "потерь энергии на трение и деформацию. В замкнутой "
                  "системе из двух шаров выполняются ОБА закона: "
                  "сохранение импульса m₁v₁ + m₂v₂ = m₁u₁ + m₂u₂ и "
                  "сохранение кинетической энергии. Решая систему, "
                  "получаем скорости после центрального удара: "
                  "u₁ = ((m₁−m₂)v₁ + 2m₂v₂)/(m₁+m₂), u₂ = ((m₂−m₁)v₂ + "
                  "2m₁v₁)/(m₁+m₂). Частный случай: при равных массах "
                  "шары просто обмениваются скоростями; при ударе о "
                  "очень тяжёлый (закреплённый) шар лёгкий отскакивает "
                  "назад с удвоенной скоростью сближения.";
    meta.formulas = {
        {"m₁v₁ + m₂v₂ = m₁u₁ + m₂u₂", "закон сохранения импульса (ЗСИ)"},
        {"m₁v₁²/2 + m₂v₂²/2 = m₁u₁²/2 + m₂u²/2", "закон сохранения "
         "энергии (ЗСЭ)"},
        {"u₁ = ((m₁−m₂)v₁+2m₂v₂)/(m₁+m₂)", "скорость первого после удара"},
        {"m₁ = m₂ ⇒ u₁ = v₂, u₂ = v₁", "равные массы — обмен скоростями"},
    };
    meta.integrator = "step-hook (формулы упругого удара)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.bodies = {
        {"шар m₁", p.m1, r1, true, kBody1, kHalo1, kTrail1, false, "", 0.0},
        {"шар m₂", p.m2, r2, true, kBody2, kHalo2, kTrail2, false, "", 0.0},
    };
    meta.fields = {
        {"m1", "масса шара 1 m₁", "кг", 0.5, 8.0, 0.5, p.m1},
        {"v1", "скорость шара 1 v₁", "м/с", 0.5, 6.0, 0.1, p.v1},
        {"m2", "масса шара 2 m₂", "кг", 0.5, 8.0, 0.5, p.m2},
        {"v2", "скорость шара 2 v₂", "м/с", 0.0, 4.0, 0.1, p.v2},
        {"duration", "длительность (0 — авто)", "с", 0, 8, 0.5,
         p.duration},
    };
    meta.hudValues = {
        {"m1", p.m1}, {"v1", p.v1}, {"m2", p.m2}, {"v2", p.v2},
        {"u1", u1}, {"u2", u2}, {"tc", tC}, {"P", P}, {"E0", E0},
        {"E1", E1},
    };
    meta.totalEnergy = [m1 = p.m1, m2 = p.m2](const std::vector<Body>& bs) {
        if (bs.size() < 2) return 0.0;
        return 0.5 * m1 * bs[0].vel.len2() + 0.5 * m2 * bs[1].vel.len2();
    };
    return meta;
}

// == Абсолютно неупругий удар (автосцепка) ==
// Вагон 1 догоняет вагон 2, срабатывает автосцепка — дальше едут ВМЕСТЕ:
// u = (m₁v₁ + m₂v₂)/(m₁ + m₂). Импульс сохраняется, кинетическая
// энергия ЧАСТИЧНО теряется на деформацию: ΔE = m₁m₂(v₁−v₂)²/2(m₁+m₂).
SceneMeta buildInelasticCollision(
    World& w, const InelasticCollisionParams& p) {
    const double mSum = p.m1 + p.m2;
    const double u = (p.m1 * p.v1 + p.m2 * p.v2) / mSum; // ЗСИ: вместе
    const double P = p.m1 * p.v1 + p.m2 * p.v2;          // до = после
    const double E0 = 0.5 * p.m1 * p.v1 * p.v1 + 0.5 * p.m2 * p.v2 * p.v2;
    const double E1 = 0.5 * mSum * u * u;                 // после сцепки
    const double dE = E0 - E1;                            // деформация
    // размеры ∝ √m (площадь бруска на экране ∝ массе): тяжёлый вагон
    // длиннее и выше; база: m = 2 кг → полудлина 0.24 (высота = полудлина)
    const double kR = 0.24 / std::sqrt(2.0);
    const double r1 = kR * std::sqrt(p.m1), r2 = kR * std::sqrt(p.m2);
    const double kGap = 0.12; // зазор автосцепки между вагонами, м
    const double x1_0 = -2.2, x2_0 = 0.4;
    // Сцепка: контакт — когда зазор между КРАЯМИ равен kGap (сомкнулась)
    const double gap0 = x2_0 - r2 - kGap - r1 - x1_0;
    const double vRel = p.v1 - p.v2;
    const double tC = vRel > 1e-9 ? gap0 / vRel : 1e9; // не догонит → ∞
    const double dur = p.duration > 0.0 ? p.duration : 2.6;

    Body b1, b2;
    b1.setMass(0.0); // вагоны ведёт stepHook
    b1.pos = {x1_0, r1 / 2.0};
    w.addBody(b1);
    b2.setMass(0.0);
    b2.pos = {x2_0, r2 / 2.0};
    w.addBody(b2);
    // Индексы: 0 — вагон 1 (m₁, догоняет), 1 — вагон 2 (m₂).

    SceneMeta meta;
    meta.stepHook = [v1 = p.v1, v2 = p.v2, u, tC, x1_0, x2_0, r1, r2]
                    (World& world, double t) {
        const double tHit = std::min(t, tC);
        const double back = std::max(0.0, t - tC);
        // до сцепки — каждый равномерно, после — пара едет вместе (u);
        // при t = tC расстояние центров ровно r1 + kGap + r2 (сомкнута)
        const double cx1 = x1_0 + v1 * tHit + u * back;
        const double cx2 = x2_0 + v2 * tHit + u * back;
        world.body(0).pos = {cx1, r1 / 2.0};
        world.body(1).pos = {cx2, r2 / 2.0};
        world.body(0).vel = {t < tC ? v1 : u, 0.0};
        world.body(1).vel = {t < tC ? v2 : u, 0.0};
    };


    meta.id = "inelastic_collision";
    meta.section = "momentum";
    meta.title = "Неупругий удар (сцепка)";
    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "m₁ = %.1f кг (v₁ = %.1f) догоняет m₂ = %.1f кг "
                  "(v₂ = %.1f): сцепка! u = (m₁v₁+m₂v₂)/(m₁+m₂) = %.2f "
                  "м/с; ЗСИ: %.1f = %.1f кг·м/с, но E: %.1f → %.1f Дж "
                  "(ΔE = %.1f Дж — деформация)",
                  p.m1, p.v1, p.m2, p.v2, u, P, mSum * u, E0, E1, dE);
    meta.subtitle = sub;
    meta.notes = "После автосцепки вагоны едут ВМЕСТЕ с общей скоростью "
                 "u: импульс системы сохранился (график Σp — плоский), "
                 "а кинетическая энергия УПАЛА: часть превратилась в "
                 "деформацию и тепло (график E — ступенька вниз). "
                 "Импульс сохраняется при ЛЮБОМ ударе, энергия — только "
                 "при упругом. Размеры вагонов ∝ √m (площадь ∝ "
                 "массе): тяжёлый — длиннее и выше.";
    meta.theory = "Абсолютно неупругий удар — удар, в результате "
                  "которого тела соединяются и продолжают движение как "
                  "единое тело (пластилиновый шарик, вагоны с "
                  "автосцепкой). Сохраняется импульс: m₁v₁ + m₂v₂ = "
                  "(m₁+m₂)u, откуда u = (m₁v₁+m₂v₂)/(m₁+m₂). "
                  "Кинетическая энергия при этом ЧАСТИЧНО теряется — "
                  "переходит в деформацию и нагрев: ΔE = E₀ − E₁ = "
                  "m₁m₂(v₁−v₂)²/2(m₁+m₂). Если тело слипается с "
                  "неподвижным (v₂ = 0), доля потерь = m₂/(m₁+m₂): "
                  "наезжание на тяжёлый вагон теряет больше энергии.";
    meta.formulas = {
        {"m₁v₁ + m₂v₂ = (m₁+m₂)u", "ЗСИ: после сцепки — одно тело"},
        {"u = (m₁v₁+m₂v₂)/(m₁+m₂)", "общая скорость после сцепки"},
        {"ΔE = m₁m₂(v₁−v₂)²/2(m₁+m₂)", "потери на деформацию (тепло)"},
    };
    meta.integrator = "step-hook (сцепка — точная формула)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.overlay = Overlay::Ground;
    meta.bodies = {
        {"вагон m₁", p.m1, r1, true, kBody1, kHalo1, kTrail1,
         false, "block", 0.0},
        {"вагон m₂", p.m2, r2, true, kBody2, kHalo2, kTrail2,
         false, "block", 0.0},
    };
    meta.fields = {
        {"m1", "масса вагона 1 m₁", "кг", 0.5, 10.0, 0.5, p.m1},
        {"v1", "скорость вагона 1 v₁", "м/с", 0.5, 6.0, 0.1, p.v1},
        {"m2", "масса вагона 2 m₂", "кг", 0.5, 10.0, 0.5, p.m2},
        {"v2", "скорость вагона 2 v₂", "м/с", 0.0, 4.0, 0.1, p.v2},
        {"duration", "длительность (0 — авто)", "с", 0, 8, 0.5,
         p.duration},
    };
    meta.hudValues = {
        {"m1", p.m1}, {"v1", p.v1}, {"m2", p.m2}, {"v2", p.v2},
        {"u", u}, {"tc", tC}, {"P", P}, {"E0", E0}, {"E1", E1},
        {"dE", dE}, {"gap", r1 + kGap + r2},
    };
    meta.totalEnergy = [m1 = p.m1, m2 = p.m2](const std::vector<Body>& bs) {
        if (bs.size() < 2) return 0.0;
        return 0.5 * m1 * bs[0].vel.len2() + 0.5 * m2 * bs[1].vel.len2();
    };
    return meta;
}

// == Сохранение ПРОЕКЦИИ импульса: камень падает на тележку ==
// Тележка едет равномерно, камень падает сверху и прилипает. Вдоль
// оси x внешних сил нет (N и mg — вертикальные) — проекция импульса
// на ось x сохраняется: Mv = (M+m)u. Сам вектор импульса НЕ
// сохраняется (mg меняет p_y) — сохраняется только проекция!
SceneMeta buildMomentumProjection(
    World& w, const MomentumProjectionParams& p) {
    const double g = 9.81;
    // размеры ∝ √m (площадь ∝ массе): тележка тяжелее камня — и
    // заметно крупнее; базы: M = 3 кг → 0.24, m = 0.5 кг → 0.12
    const double kC = 0.24 / std::sqrt(3.0), kS = 0.12 / std::sqrt(0.5);
    const double rC = kC * std::sqrt(p.M);  // тележка-брусок
    const double rS = kS * std::sqrt(p.m);  // камень-шар
    const double tC = 0.6;    // момент падения камня на тележку, с
    const double x0 = -2.6;  // старт тележки
    const double xc = x0 + p.v * tC;      // x тележки в момент tC
    const double yTop = rC;               // верх тележки
    const double y0S = yTop + 0.5 * g * tC * tC; // высота старта камня
    const double u = p.M * p.v / (p.M + p.m);    // после прилипания
    const double px0 = p.M * p.v;                // p_x до = после
    const double dur = p.duration > 0.0 ? p.duration : 3.0;

    Body cart, stone;
    cart.setMass(0.0); // пару ведёт stepHook
    cart.pos = {x0, rC / 2.0};
    w.addBody(cart);
    stone.setMass(0.0);
    stone.pos = {xc, y0S};
    w.addBody(stone);
    // Индексы: 0 — тележка M, 1 — камень m.

    SceneMeta meta;
    meta.stepHook = [M = p.M, m = p.m, v = p.v, u, g, tC, x0, xc,
                     y0S, rC, rS](World& world, double t) {
        if (t < tC) {
            world.body(0).pos = {x0 + v * t, rC / 2.0};
            world.body(0).vel = {v, 0.0};
            world.body(1).pos = {xc, y0S - 0.5 * g * t * t};
            world.body(1).vel = {0.0, -g * t};
        } else {
            const double back = t - tC;
            world.body(0).pos = {xc + u * back, rC / 2.0};
            world.body(0).vel = {u, 0.0};
            world.body(1).pos = {xc + u * back, rC + rS};
            world.body(1).vel = {u, 0.0};
        }
    };

    meta.id = "momentum_projection";
    meta.section = "momentum";
    meta.title = "Проекция импульса";
    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "тележка M = %.1f кг (v = %.1f м/с), камень m = %.1f кг "
                  "падает сверху: F_x = 0 ⇒ p_x = const: Mv = (M+m)u = "
                  "%.2f = %.2f кг·м/с — тележка ЗАМЕДЛИЛАСЬ; вертикаль "
                  "p_y НЕ сохраняется (mg, N)",
                  p.M, p.v, p.m, px0, (p.M + p.m) * u);
    meta.subtitle = sub;
    meta.notes = "Камень падает ВЕРТИКАЛЬНО — его p_x = 0. При ударе "
                 "внешние силы (N, mg) вертикальны, вдоль оси x их "
                 "нет: проекция импульса на ось x сохраняется — Mv = "
                 "(M+m)u. Полный вектор импульса НЕ сохраняется: "
                 "вертикальную часть p_y камня погасил стол (сила N). "
                 "Ось выбирают ВДОЛЬ поверхности движения — там "
                 "проекция силы ноль. Размеры тел ∝ √m (площадь ∝ "
                 "массе): тележка тяжелее камня — и крупнее.";
    meta.theory = "Если на тело действует сила, его импульс не "
                  "сохраняется. Но всегда можно выбрать ось так, чтобы "
                  "проекция силы на эту ось равнялась нулю — тогда "
                  "проекция импульса на эту ось сохраняется: F_x = 0 ⇒ "
                  "p_x = const. Как правило, эту ось выбирают вдоль "
                  "поверхности, по которой движется тело: нормальная "
                  "реакция N и сила тяжести mg перпендикулярны ей, а "
                  "ударные силы при слипании — внутренние. При "
                  "неупругом падении вертикально летящего тела на "
                  "тележку: Mv = (M+m)u — тележка замедляется, хотя "
                  "полный вектор импульса и энергия не сохраняются.";
    meta.formulas = {
        {"F_x = 0 ⇒ p_x = const", "нет проекции внешних сил — проекция "
         "импульса сохраняется"},
        {"Mv = (M+m)u", "камень (p_x = 0) прилип к тележке"},
        {"ось — вдоль поверхности", "реакция опоры ⊥ оси, проекция N "
         "на ось = 0"},
    };
    meta.integrator = "step-hook (парабола падения + слипание)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.overlay = Overlay::Ground;
    meta.bodies = {
        {"тележка M", p.M, rC, true, kBody1, kHalo1, kTrail1,
         false, "block", 0.0},
        {"камень m", p.m, rS, true, kBody2, kHalo2, kTrail2,
         false, "", 0.0},
    };
    meta.fields = {
        {"M", "масса тележки M", "кг", 1.0, 10.0, 0.5, p.M},
        {"m", "масса камня m", "кг", 0.1, 2.0, 0.1, p.m},
        {"v", "скорость тележки v", "м/с", 0.5, 4.0, 0.1, p.v},
        {"duration", "длительность (0 — авто)", "с", 0, 8, 0.5,
         p.duration},
    };
    meta.hudValues = {
        {"M", p.M}, {"m", p.m}, {"v", p.v}, {"u", u},
        {"px", px0}, {"tc", tC}, {"g", g},
    };
    meta.totalEnergy = [M = p.M, m = p.m, g, y0S, tC]
                       (const std::vector<Body>& bs) {
        if (bs.size() < 2) return 0.0;
        // кинетическая + запас высоты камня (до прилипания)
        const double ke = 0.5 * M * bs[0].vel.len2()
                        + 0.5 * m * bs[1].vel.len2();
        const double h = std::max(0.0, bs[1].pos.y - 0.24);
        (void)tC; (void)y0S;
        return ke + m * g * h;
    };
    return meta;
}

// == Векторный метод ЗСИ: разрыв снаряда на два осколка ==
// «Снаряд» (два осколка вперёд до разрыва) летит со скоростью v;
// разрыв — внутренние силы, ЗСИ: p⃗ = p⃗₁ + p⃗₂. Осколки разлетаются
// симметрично ±θ: p₁ = p₂ = P/(2cosθ) — три вектора образуют
// треугольник импульсов (теорема косинусов для модулей).
SceneMeta buildMomentumVector(World& w, const MomentumVectorParams& p) {
    const double theta = p.thetaDeg * kPi / 180.0;
    const double M = p.m1 + p.m2 + p.m3;      // снаряд = сумма осколков
    const double P = M * p.v;                 // импульс снаряда
    // Разлёт: лёгким по четверти импульса в проекции x (±a·tanθ по y),
    // тяжёлому — остаток (P/2 > 0 всегда): Σp = P по построению.
    const double a = P / 4.0, b = a * std::tan(theta);
    const double p1x = a, p1y = b;            // лёгкий 1: вверх-вперёд
    const double p2x = a, p2y = -b;           // лёгкий 2: вниз-вперёд
    const double p3x = P - 2.0 * a, p3y = 0.0; // тяжёлый: вперёд
    const double p1m = std::hypot(p1x, p1y), p2m = p1m, p3m = p3x;
    const double u1x = p1x / p.m1, u1y = p1y / p.m1;
    const double u2x = p2x / p.m2, u2y = p2y / p.m2;
    const double u3x = p3x / p.m3, u3y = 0.0;
    const double E0 = 0.5 * M * p.v * p.v;    // энергия снаряда
    // после разрыва энергия ВЫРОСЛА (взрыв перевёл энергию взрывчатки
    // в кинетическую) — импульс при этом строго сохранился
    const double E1 = 0.5 * (p.m1 * (u1x * u1x + u1y * u1y)
                            + p.m2 * (u2x * u2x + u2y * u2y)
                            + p.m3 * u3x * u3x);
    // размеры ∝ √m (площадь ∝ массе): тяжёлый осколок крупнее лёгких,
    // снаряд (в нём все три осколка) — крупнее каждого из них
    const double kR = 0.08;                    // база: осколок 1 кг
    const double r1 = kR * std::sqrt(p.m1), r2 = kR * std::sqrt(p.m2);
    const double r3 = kR * std::sqrt(p.m3);
    const double rP = kR * std::sqrt(M);       // снаряд = m₁ + m₂ + m₃
    const double tB = 1.1;                     // момент разрыва, с
    const double x0 = -1.9, y0 = 1.0;          // старт снаряда
    const double xb = x0 + p.v * tB;           // точка разрыва
    const double dur = p.duration > 0.0 ? p.duration : 2.3;

    Body shell, f1, f2, f3;
    shell.setMass(0.0); // тела ведёт stepHook
    shell.pos = {x0, y0};
    w.addBody(shell);
    f1.setMass(0.0);
    f1.pos = {xb, y0};  // осколки до разрыва «сидят» в точке разрыва
    w.addBody(f1);
    f2.setMass(0.0);
    f2.pos = {xb, y0};
    w.addBody(f2);
    f3.setMass(0.0);
    f3.pos = {xb, y0};
    w.addBody(f3);
    // Индексы: 0 — снаряд (исчезает в tB), 1-3 — осколки (рождаются в tB).

    SceneMeta meta;
    meta.stepHook = [v = p.v, u1x, u1y, u2x, u2y, u3x, tB, x0, xb, y0]
                    (World& world, double t) {
        if (t < tB) {
            // снаряд летит один; осколки ещё не родились (стоят на месте)
            world.body(0).pos = {x0 + v * t, y0};
            world.body(0).vel = {v, 0.0};
            for (int i = 1; i <= 3; ++i) {
                world.body(i).pos = {xb, y0};
                world.body(i).vel = {0.0, 0.0};
            }
        } else {
            // снаряд «исчез» (diesAt): заморожен в точке разрыва,
            // нулевая скорость — чтобы графики p(t) оставались честными;
            // осколки разлетаются из точки разрыва
            const double back = t - tB;
            world.body(0).pos = {xb, y0};
            world.body(0).vel = {0.0, 0.0};
            world.body(1).pos = {xb + u1x * back, y0 + u1y * back};
            world.body(1).vel = {u1x, u1y};
            world.body(2).pos = {xb + u2x * back, y0 + u2y * back};
            world.body(2).vel = {u2x, u2y};
            world.body(3).pos = {xb + u3x * back, y0};
            world.body(3).vel = {u3x, 0.0};
        }
    };

    meta.id = "momentum_vector";
    meta.section = "momentum";
    meta.title = "Векторный метод ЗСИ";
    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "снаряд (M = %.1f кг, v = %.1f м/с) разрывается на ТРИ "
                  "осколка: p = Mv = %.1f = p₁ + p₂ + p₃ кг·м/с; лёгкие "
                  "(m₁ = m₂ = %.1f) — ±%.0f° к горизонту, тяжёлый "
                  "(m₃ = %.1f) — вперёд; роза векторов из точки взрыва "
                  "(E: %.1f → %.1f Дж — взрыв добавил кинетическую)",
                  M, p.v, P, p.m1, p.thetaDeg, p.m3, E0, E1);
    meta.subtitle = sub;
    // заметки КОРОТКИЕ: блок #notes — оверлей поверх низа канвы,
    // длинный текст поднимал его до стрелки суммы розы (VLM-ревью)
    meta.notes = "Разрыв — внутренние силы: суммарный импульс НЕ "
                 "меняется, а кинетическая энергия ВЫРОСЛА за счёт "
                 "взрывчатки. Роза векторов: p₁ + p₂ + p₃ = p снаряда "
                 "ДО разрыва. Размеры осколков ∝ √m (площадь ∝ массе): "
                 "тяжёлый m₃ — крупнее лёгких.";
    meta.theory = "Если тела движутся не вдоль одной прямой, ЗСИ "
                  "расписывают по координатным осям. Решение проще "
                  "векторным методом: векторная сумма импульсов после "
                  "разрыва (удара) равна импульсу до — при разрыве "
                  "снаряда на три осколка p⃗ = p⃗₁ + p⃗₂ + p⃗₃, а по "
                  "осям: Mv = m₁u₁ₓ + m₂u₂ₓ + m₃u₃ₓ и 0 = m₁u₁ᵧ + "
                  "m₂u₂ᵧ + m₃u₃ᵧ. Векторы складывают правилом "
                  "многоугольника: каждое следующее слагаемое "
                  "откладывают из конца предыдущего; замыкающая (от "
                  "начала к концу цепочки) — сумма. На рисунке — РОЗА "
                  "ВЕКТОРОВ: слагаемые отложены из одной точки взрыва, "
                  "а их сумма (светлая стрелка) показывает, что разлёт "
                  "не изменил суммарный импульс. Для ДВУХ тел "
                  "многоугольник вырождается в треугольник импульсов, "
                  "модули в котором связывает теорема косинусов; к ней "
                  "добавляют закон сохранения энергии и решают систему. "
                  "При взрыве энергия НЕ сохраняется (растёт за счёт "
                  "химической энергии взрывчатки) — работает только ЗСИ.";
    meta.formulas = {
        {"p⃗ = p⃗₁ + p⃗₂ + p⃗₃", "роза векторов из точки взрыва: "
         "сумма = импульсу снаряда до разрыва"},
        {"Mv = m₁u₁ₓ + m₂u₂ₓ + m₃u₃ₓ", "ЗСИ по оси x"},
        {"0 = m₁u₁ᵧ + m₂u₂ᵧ + m₃u₃ᵧ", "ЗСИ по оси y (снаряд летел "
         "горизонтально)"},
        {"P² = p₁² + p₂² + 2p₁p₂cos(θ₁+θ₂)", "теорема косинусов (два тела)"},
    };
    meta.integrator = "step-hook (разрыв — точный ЗСИ)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.bodies = {
        {"снаряд M", M, rP, true, "#ffd166", "#ffd166", "#ffd166",
         false, "", 0.0},
        {"осколок m₁", p.m1, r1, true, kBody1, kHalo1, kTrail1,
         false, "", 0.0},
        {"осколок m₂", p.m2, r2, true, kBody2, kHalo2, kTrail2,
         false, "", 0.0},
        {"осколок m₃", p.m3, r3, true, "#7ce38b", "#7ce38b", "#7ce38b",
         false, "", 0.0},
    };
    // снаряд исчезает в tB; осколки рождаются в tB (bornAt/diesAt)
    meta.bodies[0].diesAt = tB;
    meta.bodies[1].bornAt = tB;
    meta.bodies[2].bornAt = tB;
    meta.bodies[3].bornAt = tB;
    meta.fields = {
        {"m1", "масса лёгкого осколка 1 m₁", "кг", 0.5, 4.0, 0.25, p.m1},
        {"m2", "масса лёгкого осколка 2 m₂", "кг", 0.5, 4.0, 0.25, p.m2},
        {"m3", "масса тяжёлого осколка m₃", "кг", 0.5, 8.0, 0.25, p.m3},
        {"v", "скорость снаряда v", "м/с", 1.0, 5.0, 0.1, p.v},
        {"thetaDeg", "угол разлёта лёгких θ", "°", 15.0, 45.0, 1.0,
         p.thetaDeg},
        {"duration", "длительность (0 — авто)", "с", 0, 8, 0.5,
         p.duration},
    };
    meta.hudValues = {
        {"M", M}, {"v", p.v}, {"P", P},
        {"p1", p1m}, {"p2", p2m}, {"p3", p3m},
        {"p1x", p1x}, {"p1y", p1y},
        {"p2x", p2x}, {"p2y", p2y},
        {"p3x", p3x}, {"p3y", p3y},
        {"theta", p.thetaDeg}, {"tb", tB}, {"xb", xb}, {"yb", y0},
        {"u1x", u1x}, {"u1y", u1y},
        {"u2x", u2x}, {"u2y", u2y},
        {"u3x", u3x}, {"u3y", u3y},
        {"E0", E0}, {"E1", E1},
    };
    meta.totalEnergy = [M, m1 = p.m1, m2 = p.m2, m3 = p.m3]
                       (const std::vector<Body>& bs) {
        if (bs.size() < 4) return 0.0;
        return 0.5 * (M * bs[0].vel.len2() + m1 * bs[1].vel.len2()
                      + m2 * bs[2].vel.len2() + m3 * bs[3].vel.len2());
    };
    return meta;
}

// ---- Значения формы → параметры (клампится по meta.fields сборки) ----

MomentumBasicsParams makeMomentumBasicsParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildMomentumBasics(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    MomentumBasicsParams p;
    p.m1 = field("m1", get(in, "m1", p.m1));
    p.v1 = field("v1", get(in, "v1", p.v1));
    p.m2 = field("m2", get(in, "m2", p.m2));
    p.v2 = field("v2", get(in, "v2", p.v2));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

ImpulseForceParams makeImpulseForceParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildImpulseForce(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    ImpulseForceParams p;
    p.m = field("m", get(in, "m", p.m));
    p.F = field("F", get(in, "F", p.F));
    p.tau = field("tau", get(in, "tau", p.tau));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

ElasticWallParams makeElasticWallParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildElasticWall(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    ElasticWallParams p;
    p.m = field("m", get(in, "m", p.m));
    p.v = field("v", get(in, "v", p.v));
    p.alphaDeg = field("alphaDeg", get(in, "alphaDeg", p.alphaDeg));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

ElasticCollisionParams makeElasticCollisionParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildElasticCollision(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    ElasticCollisionParams p;
    p.m1 = field("m1", get(in, "m1", p.m1));
    p.v1 = field("v1", get(in, "v1", p.v1));
    p.m2 = field("m2", get(in, "m2", p.m2));
    p.v2 = field("v2", get(in, "v2", p.v2));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

InelasticCollisionParams makeInelasticCollisionParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildInelasticCollision(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    InelasticCollisionParams p;
    p.m1 = field("m1", get(in, "m1", p.m1));
    p.v1 = field("v1", get(in, "v1", p.v1));
    p.m2 = field("m2", get(in, "m2", p.m2));
    p.v2 = field("v2", get(in, "v2", p.v2));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

MomentumProjectionParams makeMomentumProjectionParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildMomentumProjection(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    MomentumProjectionParams p;
    p.M = field("M", get(in, "M", p.M));
    p.m = field("m", get(in, "m", p.m));
    p.v = field("v", get(in, "v", p.v));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

MomentumVectorParams makeMomentumVectorParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildMomentumVector(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    MomentumVectorParams p;
    p.m1 = field("m1", get(in, "m1", p.m1));
    p.m2 = field("m2", get(in, "m2", p.m2));
    p.m3 = field("m3", get(in, "m3", p.m3));
    p.v = field("v", get(in, "v", p.v));
    p.thetaDeg = field("thetaDeg", get(in, "thetaDeg", p.thetaDeg));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

} // namespace phys::scenes

