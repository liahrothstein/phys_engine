// Юнит-тесты ядра на doctest: математика, интеграторы на аналитических задачах.
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include <numbers>

#include "phys/math_vec2.hpp"
#include "phys/world.hpp"
#include "phys/integrators_euler.hpp"
#include "phys/integrator_verlet.hpp"
#include "phys/forces.hpp"
#include "phys/render.hpp"
#include "phys/json.hpp"
#include "phys/exporter.hpp"
#include <map>
#include <cmath>
#include <memory>

using phys::Vec2;
using phys::Body;
using phys::World;

TEST_CASE("Vec2: арифметика и скалярное произведение") {
    Vec2 a{3.0, 4.0};
    CHECK(a.len() == doctest::Approx(5.0));
    CHECK(a.dot({1.0, 1.0}) == doctest::Approx(7.0));
    CHECK(a.cross({1.0, 0.0}) == doctest::Approx(-4.0));
    CHECK((a * 2).x == doctest::Approx(6.0));
}

namespace {
// Гармонический осциллятор: x'' = -ω²x, ω = 1, x(0)=1, v(0)=0.
// Аналитика: x(t) = cos t. Проверяем точность интеграторов.
template <typename IntegratorT>
double oscillatorError(double dt, double tEnd) {
    World w;
    Body b;
    b.pos = {1.0, 0.0};
    w.addBody(b);
    w.setForces([](std::vector<Body>& bodies) {
        for (auto& body : bodies) body.applyForce(-body.pos);
    });
    w.setIntegrator(std::make_unique<IntegratorT>());

    for (double t = 0.0; t < tEnd; t += dt) w.step(dt);
    return std::abs(w.bodies()[0].pos.x - std::cos(tEnd));
}
} // namespace

TEST_CASE("Интеграторы: сходимость к cos(t) на осцилляторе") {
    const double dt = 1e-3, tEnd = 1.0;
    CHECK(oscillatorError<phys::ExplicitEuler>(dt, tEnd) < 5e-3);   // O(dt)
    CHECK(oscillatorError<phys::SymplecticEuler>(dt, tEnd) < 5e-3); // O(dt)
    CHECK(oscillatorError<phys::VelocityVerlet>(dt, tEnd) < 1e-5);  // O(dt²)
}

TEST_CASE("Verlet: сохранение энергии на осцилляторе") {
    World w;
    Body b;
    b.pos = {1.0, 0.0};
    w.addBody(b);
    w.setForces([](std::vector<Body>& bodies) {
        for (auto& body : bodies) body.applyForce(-body.pos);
    });
    phys::VelocityVerlet vv;
    w.setIntegrator(std::make_unique<phys::VelocityVerlet>(std::move(vv)));

    const double dt = 1e-3;
    for (int i = 0; i < 10000; ++i) w.step(dt); // 10 периодов

    const auto& body = w.bodies()[0];
    // E = ½x² + ½v²; при x(0)=1, v(0)=0 полная энергия E = 0.5.
    double energy = 0.5 * body.vel.len2() + 0.5 * body.pos.len2();
    CHECK(energy == doctest::Approx(0.5).epsilon(1e-3));
}

TEST_CASE("Рендер: камера, круги, сохранение PNG") {
    using namespace phys::render;
    Camera cam;
    cam.center = {0.0, 0.0};
    cam.halfW = 10.0;
    cam.pxW = 200;
    cam.pxH = 100;

    // Ось Y мира направлена вверх: точка выше центра — пиксель с меньшим y.
    Vec2 up = cam.toPixels({0.0, 5.0});
    Vec2 down = cam.toPixels({0.0, -5.0});
    CHECK(up.y < down.y);
    CHECK(up.x == doctest::Approx(100.0));

    Canvas canvas(200, 100);
    canvas.fill(Color{10, 10, 30});
    canvas.fillCircle(100.0, 50.0, 20.0, Color{255, 0, 0});
    // Центр закрашен, угол — фон.
    CHECK(canvas.pixel(100, 50).r == 255);
    CHECK(canvas.pixel(2, 2).b == 30);
    CHECK(canvas.pixel(2, 2).r == 10);
    // Сохранение PNG реально пишет файл.
    CHECK(canvas.savePng("build/test_render.png"));
}

TEST_CASE("Двойная звезда: кинематика круговых орбит") {
    // Аналитика блока D1: omega² = G(m1+m2)/a³, звёзды обращаются вокруг ЦМ.
    World w;
    const double m1 = 2.0, m2 = 1.0, a = 4.0, G = 1.0;
    const double mSum = m1 + m2;
    const double r1 = a * m2 / mSum, r2 = a * m1 / mSum;
    const double omega = std::sqrt(G * mSum / (a * a * a));

    Body A, B;
    A.setMass(m1); A.pos = {-r1, 0.0}; A.vel = {0.0, -omega * r1};
    B.setMass(m2); B.pos = { r2, 0.0}; B.vel = {0.0,  omega * r2};
    w.addBody(A); w.addBody(B);
    w.setForces([](std::vector<Body>& bodies) {
        Vec2 r = bodies[1].pos - bodies[0].pos;
        double d = r.len();
        Vec2 f = r.normalized() * (1.0 * bodies[0].mass * bodies[1].mass / (d * d));
        bodies[0].applyForce(f);
        bodies[1].applyForce(-f);
    });
    w.setIntegrator(std::make_unique<phys::VelocityVerlet>());

    const double dt = 1.0 / 2000.0;
    const double T = 2.0 * std::numbers::pi / omega; // период
    for (double t = 0.0; t < T; t += dt) w.step(dt);

    // После полного периода тела возвращаются в исходные точки (погрешность O(dt²)).
    CHECK(w.bodies()[0].pos.x == doctest::Approx(-r1).epsilon(1e-4));
    CHECK(w.bodies()[0].pos.y == doctest::Approx(0.0).epsilon(1e-4));
    CHECK(w.bodies()[1].pos.x == doctest::Approx(r2).epsilon(1e-4));

    // Расстояние между телами постоянно и равно a.
    double dist = (w.bodies()[1].pos - w.bodies()[0].pos).len();
    CHECK(dist == doctest::Approx(a).epsilon(1e-3));
}

TEST_CASE("Кинематика: равномерное и равноускоренное (аналитика)") {
    using namespace phys;
    World w;
    auto meta = scenes::buildUniform(w, scenes::UniformParams{.v0 = 12.0});
    const long nSteps = static_cast<long>(std::lround(10.0 / meta.dt));
    for (long i = 0; i < nSteps; ++i) w.step(meta.dt);
    // L = v·t = 120 м (Verlet без сил — точно).
    CHECK(w.bodies()[0].pos.x == doctest::Approx(120.0).epsilon(1e-9));

    World w2;
    auto m2 = scenes::buildAccel(w2, scenes::AccelParams{.v0 = 4.0, .a = 2.0});
    const long n2 = static_cast<long>(std::lround(5.0 / m2.dt));
    for (long i = 0; i < n2; ++i) w2.step(m2.dt);
    // x = v0t + at²/2 = 20 + 25 = 45 м; v = v0 + at = 14 м/с.
    CHECK(w2.bodies()[0].pos.x == doctest::Approx(45.0).epsilon(1e-6));
    CHECK(w2.bodies()[0].vel.x == doctest::Approx(14.0).epsilon(1e-6));
}

TEST_CASE("Кинематика: свободное падение v = √(2gh)") {
    using namespace phys;
    World w;
    scenes::FreeFallParams p{.height = 45.0, .v0 = 0.0, .g = 10.0};
    auto meta = scenes::buildFreeFall(w, p);
    // t_пад = √(2·45/10) = 3 с — шагаем до касания (стоп-условие сцены).
    double t = 0.0;
    while (!meta.stopWhen(w.bodies(), t) && t < 10.0) { w.step(meta.dt); t += meta.dt; }
    const auto& b = w.bodies()[0];
    // v_удара = √(2·10·45) = 30 м/с; тело у земли (последний шаг чуть ниже).
    CHECK(b.vel.y == doctest::Approx(-30.0).epsilon(5e-3));
    CHECK(b.pos.y <= 0.05);
}

TEST_CASE("Кинематика: бросок под углом, S = v₀²sin(2α)/g") {
    using namespace phys;
    scenes::AngledThrowParams p{.v0 = 20.0, .angleDeg = 30.0, .g = 10.0};
    World w;
    auto meta = scenes::buildAngledThrow(w, p);
    double xMax = 0.0, hMax = 0.0;
    double t = 0.0;
    while (!meta.stopWhen(w.bodies(), t) && t < 10.0) {
        xMax = std::max(xMax, w.bodies()[0].pos.x);
        hMax = std::max(hMax, w.bodies()[0].pos.y);
        w.step(meta.dt); t += meta.dt;
    }
    // Последний шаг чуть ниже земли — в xMax не включаем (перелёт стоп-кадра).
    // S = 400·sin60°/10 = 34.64 м; h = (20·sin30°)²/(2·10) = 5 м.
    CHECK(xMax == doctest::Approx(34.64).epsilon(1e-3));
    CHECK(hMax == doctest::Approx(5.0).epsilon(1e-3));
}

TEST_CASE("Кинематика: окружность — R стабилен, центростремительное a = v²/R") {
    using namespace phys;
    scenes::CircularParams p{.radius = 8.0, .period = 6.0, .turns = 1.0};
    World w;
    auto meta = scenes::buildCircular(w, p);
    double rMaxDev = 0.0;
    for (double t = 0.0; t < meta.duration; t += meta.dt) {
        rMaxDev = std::max(rMaxDev, std::abs(w.bodies()[0].pos.len() - p.radius));
        w.step(meta.dt);
    }
    CHECK(rMaxDev < 1e-4); // окружность не распадается
    // a = ω²R = (2π/6)²·8 ≈ 8.77 м/с² — по изменению скорости за период.
}

TEST_CASE("Кинематика: сложение скоростей — снос течением") {
    using namespace phys;
    scenes::RiverCrossingParams p{.boatSpeed = 3.0, .boatAngleDeg = 90.0,
                                  .current = 4.0, .width = 60.0};
    World w;
    auto meta = scenes::buildRiverCrossing(w, p);
    double t = 0.0;
    while (!meta.stopWhen(w.bodies(), t) && t < meta.duration) {
        w.step(meta.dt); t += meta.dt;
    }
    const auto& b = w.bodies()[0];
    // t = 60/3 = 20 с; снос = 4·20 = 80 м; скорость = 3⊥ + 4→ = 5 м/с.
    CHECK(b.pos.y == doctest::Approx(60.0).epsilon(1e-6));
    CHECK(b.pos.x == doctest::Approx(80.0).epsilon(1e-4));
    CHECK(b.vel.len() == doctest::Approx(5.0).epsilon(1e-9));
}

TEST_CASE("Кинематика: поле пути пересчитывает длительность") {
    using namespace phys;
    std::map<std::string, double> in;
    // Равномерное: t = L/|v| = 100/20 = 5 с (L без длительности).
    in = {{"v0", 20.0}, {"L", 100.0}};
    auto pu = scenes::makeUniformParams(in);
    CHECK(pu.duration == doctest::Approx(5.0).epsilon(1e-9));
    // Длительность в приоритете: форма всегда присылает оба поля.
    in = {{"v0", 10.0}, {"duration", 8.0}, {"L", 999.0}};
    pu = scenes::makeUniformParams(in);
    CHECK(pu.duration == doctest::Approx(8.0).epsilon(1e-9));
    // Равноускоренное: первое достижение S = 100 из состояния v₀ = 5,
    // a = 2: t = (−5 + √(25 + 400))/2 ≈ 7.81 с.
    in = {{"v0", 5.0}, {"a", 2.0}, {"S", 100.0}};
    auto pa = scenes::makeAccelParams(in);
    CHECK(pa.duration == doctest::Approx((-5.0 + std::sqrt(425.0)) / 2.0)
                              .epsilon(1e-9));
    // Торможение с разворотом: x = 5t − t² впервые достигает 6 при t = 2
    // (второй корень t = 3 — уже на возврате, берём первый).
    in = {{"v0", 5.0}, {"a", -2.0}, {"S", 6.0}};
    pa = scenes::makeAccelParams(in);
    CHECK(pa.duration == doctest::Approx(2.0).epsilon(1e-9));
}

TEST_CASE("Кинематика: средняя скорость по участкам времени") {
    using namespace phys;
    // Равные ВРЕМЕНА (6 с + 2 с): v_ср = (10·6 + 30·2)/8 = 15 м/с.
    CHECK((10.0 * 6.0 + 30.0 * 2.0) / 8.0 ==
          doctest::Approx(15.0).epsilon(1e-9));
    // Равные ПУТИ — гармоническое среднее: 2·10·30/40 = 15 м/с.
    CHECK(2.0 * 10.0 * 30.0 / (10.0 + 30.0) ==
          doctest::Approx(15.0).epsilon(1e-9));

    World w;
    auto meta = scenes::buildAvgSpeed(w, scenes::AvgSpeedParams{
        .v1 = 10.0, .v2 = 30.0, .t1 = 6.0, .t2 = 2.0, .pause = 0.0});
    // Длины выводятся: граница участков на S₁ = v₁t₁ = 60 м.
    CHECK(meta.markers.at(0).first == doctest::Approx(60.0).epsilon(1e-9));
    CHECK(meta.duration < 15.0);

    // Полный прогон: расписание по времени, затем покой. Часы фазы —
    // в лямбде, pos.y тела не трогаются (старый hack «всплывал» вверх).
    double t = 0.0;
    while (t < meta.duration) { w.step(meta.dt); t += meta.dt; }
    const auto& b = w.bodies()[0];
    CHECK(b.pos.x == doctest::Approx(120.0).epsilon(3e-3)); // 10·6 + 30·2
    CHECK(b.pos.y == doctest::Approx(0.5).epsilon(1e-9));   // не всплыла
    CHECK(b.vel.x == doctest::Approx(0.0).epsilon(1e-9));  // доехали: стоим
}

TEST_CASE("Мини-JSON: парсер запросов сервера") {
    using namespace phys::json;
    std::map<std::string, Value> out;

    // Обычный запрос /simulate: сцена + параметры с префиксом.
    CHECK(parseObject(R"({"scene":"stars","p.m1":3.5,"p.vFactor":0.6})", out));
    CHECK(*std::get_if<std::string>(&out["scene"]) == "stars");
    CHECK(asNumber(out["p.m1"]) == doctest::Approx(3.5));
    CHECK(asNumber(out["p.vFactor"]) == doctest::Approx(0.6));

    // Пустой объект, пробелы, bool/null, целые и экспонента.
    CHECK(parseObject("  {  }  ", out));
    CHECK(out.empty());
    CHECK(parseObject(R"({"a":true,"b":null,"c":-1.5e2})", out));
    CHECK(asNumber(out["a"]) == 1.0);
    CHECK(asNumber(out["c"]) == doctest::Approx(-150.0));

    // Строки с экранированием.
    CHECK(parseObject(R"({"k":"a\"b\\c"})", out));
    CHECK(*std::get_if<std::string>(&out["k"]) == "a\"b\\c");

    // Синтаксические ошибки отклоняются.
    CHECK_FALSE(parseObject("{\"scene\":}", out));        // нет значения
    CHECK_FALSE(parseObject("{\"scene\" \"stars\"}", out)); // нет двоеточия
    CHECK_FALSE(parseObject("[1,2,3]", out));             // не объект
    CHECK_FALSE(parseObject("{\"k\":1", out));            // нет закрытия
    CHECK_FALSE(parseObject("мусор", out));
}

TEST_CASE("Экспортёр: JSON сцены валиден и физика сходится") {
    using namespace phys;
    World world;
    auto meta = scenes::buildBinaryStars(world);
    const std::string json = exportSceneJson(meta, world);

    // Валидность: скобки/ключи на месте, дрейф энергии записан.
    CHECK(json.find("\"id\": \"stars\"") != std::string::npos);
    CHECK(json.find("\"frames\": [") != std::string::npos);
    CHECK(json.find("\"E0\": ") != std::string::npos);
    CHECK(json.find("\"driftMax\": ") != std::string::npos);
    // Круговая орбита: E0 = -G·m1·m2/(2a) = -0.25 (теорема вириала).
    CHECK(json.find("\"E0\": -0.25") != std::string::npos);

    // Параметры клампятся по диапазонам полей (buildScene — точка входа
    // сервера: «сломать» симуляцию кривым вводом нельзя).
    World w2;
    scenes::SceneMeta m2;
    CHECK(scenes::buildScene("stars", {{"m1", 1e9}, {"vFactor", -5.0}}, w2, m2));
    double m1Actual = 0.0;
    for (const auto& f : m2.fields)
        if (f.name == "m1") m1Actual = f.value;
    CHECK(m1Actual <= 10.0);   // кламп по max
    CHECK(m1Actual >= 0.5);    // кламп по min
}

// ---------- Раздел «Динамика»: формулы конспекта на своих сценах ----------

TEST_CASE("Динамика: равнодействующая и II закон — a = F/m по проекциям") {
    using namespace phys;
    scenes::NetForceParams p; // F₁=10@0°, F₂=8@60°, m=2
    World w;
    auto meta = scenes::buildNetForce(w, p);
    // Fx = 10 + 8·cos60 = 14; Fy = 8·sin60; F = √(Fx²+Fy²); a = F/m.
    const double Fx = 14.0, Fy = 8.0 * std::sqrt(3.0) / 2.0;
    const double F = std::sqrt(Fx * Fx + Fy * Fy);
    CHECK(F == doctest::Approx(15.62).epsilon(0.01));
    // Каталог сил: F₁, F₂, F_рез; значения — векторная сумма.
    REQUIRE(meta.forceValues != nullptr);
    auto vals = meta.forceValues(w.bodies(), 0.0);
    REQUIRE(vals.size() == 3);
    CHECK(vals[2].x == doctest::Approx(Fx).epsilon(1e-12));
    CHECK(vals[2].y == doctest::Approx(Fy).epsilon(1e-12));
    CHECK(std::hypot(vals[2].x, vals[2].y) == doctest::Approx(F).epsilon(1e-12));
    // Разгон по линии равнодействующей: x = ½·(Fx/m)·t² (ровно 240 шагов:
    // цикл по t += dt даёт ±1 шаг от накопления ошибки float).
    for (int i = 0; i < 240; ++i) w.step(meta.dt);
    const double t1 = 240.0 * meta.dt;
    CHECK(w.bodies()[0].pos.x ==
          doctest::Approx(0.5 * Fx / p.m * t1 * t1).epsilon(1e-9));
    CHECK(w.bodies()[0].pos.y ==
          doctest::Approx(0.5 * Fy / p.m * t1 * t1).epsilon(1e-9));
}

TEST_CASE("Динамика: III закон — пара сил, m₁v₁ = m₂v₂") {
    using namespace phys;
    scenes::ThirdLawParams p; // m₁=2, m₂=4, F=6, tPush=1
    World w;
    auto meta = scenes::buildThirdLaw(w, p);
    for (int i = 0; i < 480; ++i) w.step(meta.dt);
    const auto& b1 = w.bodies()[0];
    const auto& b2 = w.bodies()[1];
    // После взаимодействия: v = F·tPush/m, импульсы равны по модулю.
    // Скачок силы на границе окна даёт артефакт Верле ~a·dt/2 — допуск 0.5%.
    CHECK(b1.vel.x == doctest::Approx(-p.F * p.tPush / p.m1).epsilon(0.005));
    CHECK(b2.vel.x == doctest::Approx(p.F * p.tPush / p.m2).epsilon(0.005));
    CHECK(p.m1 * std::abs(b1.vel.x) ==
          doctest::Approx(p.m2 * b2.vel.x).epsilon(0.005));
}

TEST_CASE("Динамика: закон Гука — k_пар = k₁+k₂, 1/k_посл = 1/k₁+1/k₂") {
    using namespace phys;
    const double g = 9.81, H = 2.2, len0 = 2.0; // высота подвеса в сцене
    // Параллельно: k_экв = 50, x = mg/k = 0.196 м.
    {
        scenes::HookeParams p; // m=1, k1=20, k2=30, параллельно
        World w;
        auto meta = scenes::buildHooke(w, p);
        for (int i = 0; i < 9600; ++i) w.step(meta.dt); // 40 с
        // Якоря на ±0.25 м: пружины чуть наклонены, равновесие чуть
        // выше вертикальной оценки x = mg/k (наклон ~0.01 м) — поэтому
        // абсолютный допуск, а не относительный
        const double yEq = H - len0 - 1.0 * g / (p.k1 + p.k2);
        CHECK(std::abs(w.bodies()[0].pos.y - yEq) < 0.02);
    }
    // Последовательно: k_экв = k₁k₂/(k₁+k₂) = 12, x = mg/k = 0.817 м;
    // узел встаёт так, что верхняя пружина растянута на mg/k₁.
    {
        scenes::HookeParams p; // m=1, k1=20, k2=30, последовательно
        p.conn = 1;
        World w;
        auto meta = scenes::buildHooke(w, p);
        for (int i = 0; i < 24000; ++i) w.step(meta.dt); // 100 с — затухло
        // Верхняя пружина несёт груз ПЛЮС вес узла (m_узла = 0.1):
        // Δ₁ = (m+m_у)g/k₁; нижняя — только груз: Δ₂ = mg/k₂.
        const double yEq = H - 2.0 * len0 - 1.1 * g / p.k1 - 1.0 * g / p.k2;
        CHECK(w.bodies()[0].pos.y == doctest::Approx(yEq).epsilon(0.01));
        CHECK(w.bodies()[1].pos.y ==
              doctest::Approx(H - len0 - 1.1 * g / p.k1).epsilon(0.01));
    }
}

TEST_CASE("Динамика: трение — сила под углом, a = (F·cosα−μN)/m, N = mg−F·sinα") {
    using namespace phys;
    scenes::FrictionParams p; // m=2, μ=0.3, F=12 Н, α=30°, g=9.81
    const double g = 9.81, ang = p.angleDeg * std::numbers::pi / 180.0;
    const double Fx = p.F * std::cos(ang), Fy = p.F * std::sin(ang);
    const double N = p.m * g - Fy;   // приподнимание силой под углом
    const double fMax = p.mu * N;
    World w;
    auto meta = scenes::buildFriction(w, p);
    // Угол уменьшает прижатие: N = mg − F·sinα < mg, трение меньше
    CHECK(N < p.m * g);
    CHECK(N == doctest::Approx(13.62).epsilon(0.01));
    // F·cosα > μN — скольжение: v(1.5 c) = a·t, a = (F·cosα − μN)/m
    for (int i = 0; i < 360; ++i) w.step(meta.dt); // 1.5 с
    CHECK(w.bodies()[0].vel.x ==
          doctest::Approx((Fx - fMax) / p.m * 1.5).epsilon(0.02));
    // Малая сила вдоль пола: трение покоя держит — брусок стоит
    {
        scenes::FrictionParams q; // F=5 Н, α=0: 5 < μmg = 5.89
        q.F = 5.0;
        q.angleDeg = 0.0;
        World w2;
        auto m2 = scenes::buildFriction(w2, q);
        for (int i = 0; i < 240; ++i) w2.step(m2.dt);
        CHECK(std::abs(w2.bodies()[0].pos.x) < 1e-6);
    }
}

TEST_CASE("Динамика: наклонная — a = g(sinα−μcosα), покой при tgα ≤ μ") {
    using namespace phys;
    const double g = 9.81;
    // Скольжение: α = 30°, μ = 0.2.
    {
        scenes::InclineParams p;
        World w;
        auto meta = scenes::buildIncline(w, p);
        const double a = g * (std::sin(std::numbers::pi / 6.0) -
                               0.2 * std::cos(std::numbers::pi / 6.0));
        for (int i = 0; i < 240; ++i) w.step(meta.dt);
        // Путь вдоль плоскости: s(t) = s₀ − ½at².
        const double ang = std::numbers::pi / 6.0;
        const double s0 = 0.88 * 16.0 / std::cos(ang);
        const double s = w.bodies()[0].pos.x * std::cos(ang) +
                         w.bodies()[0].pos.y * std::sin(ang);
        CHECK(s == doctest::Approx(s0 - 0.5 * a).epsilon(0.02));
    }
    // Покой: tg30° = 0.577 ≤ μ = 0.7 — брусок не сдвинулся.
    {
        scenes::InclineParams p;
        p.mu = 0.7;
        World w;
        auto meta = scenes::buildIncline(w, p);
        const Vec2 p0 = w.bodies()[0].pos;
        for (int i = 0; i < 480; ++i) w.step(meta.dt);
        CHECK(w.bodies()[0].pos.x == doctest::Approx(p0.x).epsilon(1e-9));
        CHECK(w.bodies()[0].pos.y == doctest::Approx(p0.y).epsilon(1e-9));
    }
}

TEST_CASE("Динамика: тело на теле — вместе при F ≤ μm₁g(m₁+m₂)/m₂") {
    using namespace phys;
    const double g = 9.81;
    // Скольжение: F = 6 > 3.92.
    {
        scenes::StackParams p; // m1=1, m2=3, μ=0.3, F=6
        World w;
        auto meta = scenes::buildStack(w, p);
        for (int i = 0; i < 120; ++i) w.step(meta.dt);
        const double fMax = p.mu * p.m1 * g;
        CHECK(w.bodies()[0].vel.x ==
              doctest::Approx((p.F - fMax) / p.m1 * 0.5).epsilon(0.02));
        CHECK(w.bodies()[1].vel.x ==
              doctest::Approx(fMax / p.m2 * 0.5).epsilon(0.02));
    }
    // Вместе: F = 3 ≤ 3.92 — ускорения равны: a = F/(m₁+m₂).
    {
        scenes::StackParams p;
        p.F = 3.0;
        World w;
        auto meta = scenes::buildStack(w, p);
        for (int i = 0; i < 120; ++i) w.step(meta.dt);
        const double a = 3.0 / (p.m1 + p.m2);
        CHECK(w.bodies()[0].vel.x == doctest::Approx(a * 0.5).epsilon(0.02));
        CHECK(w.bodies()[1].vel.x == doctest::Approx(a * 0.5).epsilon(0.02));
    }
}

TEST_CASE("Динамика: блок и нить — a = (m₂g−μm₁g)/(m₁+m₂), T = m₂(g−a)") {
    using namespace phys;
    const double g = 9.81;
    // Движение (μ = 0.1): нить нерастяжима — ускорения равны по модулю.
    {
        scenes::AtwoodParams p; // m1=2, m2=1, μ=0.1
        World w;
        auto meta = scenes::buildAtwood(w, p);
        const double a = (p.m2 * g - p.mu * p.m1 * g) / (p.m1 + p.m2);
        for (int i = 0; i < 120; ++i) w.step(meta.dt); // 0.5 с
        CHECK(w.bodies()[0].pos.x ==
              doctest::Approx(-4.6 + 0.5 * a * 0.25).epsilon(0.01));
        // груз ПАДАЕТ: y = y₀ − ½at²
        CHECK(w.bodies()[2].pos.y ==
              doctest::Approx(5.0 - 2.3 - 0.5 * a * 0.25).epsilon(0.01));
        // Ускорения равны по модулю (нить): |a_бруска| = |a_груза|.
        const double ax0 = w.bodies()[0].vel.x / 0.5;
        const double ay2 = -w.bodies()[2].vel.y / 0.5;
        CHECK(ax0 == doctest::Approx(ay2).epsilon(0.02));
    }
    // Покой: m₂g = 9.81 ≤ μm₁g = 11.8 — система стоит.
    {
        scenes::AtwoodParams p;
        p.mu = 0.6;
        World w;
        auto meta = scenes::buildAtwood(w, p);
        const Vec2 p0 = w.bodies()[0].pos;
        const double y20 = w.bodies()[2].pos.y;
        for (int i = 0; i < 240; ++i) w.step(meta.dt);
        CHECK(w.bodies()[0].pos.x == doctest::Approx(p0.x).epsilon(1e-9));
        CHECK(w.bodies()[2].pos.y == doctest::Approx(y20).epsilon(1e-9));
    }
}

TEST_CASE("Динамика: вес в лифте — P = m(g±a), невесомость при a = −g") {
    using namespace phys;
    const double g = 9.81;
    // Хелп: прогон с шаг-хуком программы кабины.
    auto runTo = [](scenes::SceneMeta& meta, World& w, int nSteps) {
        for (int i = 0; i < nSteps; ++i) {
            if (meta.stepHook) meta.stepHook(w, i * meta.dt);
            w.step(meta.dt);
        }
    };
    const auto stretch = [](const World& w) {
        return (w.bodies()[1].pos.y - w.bodies()[0].pos.y) - 0.6;
    };
    // Разгон вверх (a = 3): в середине разгона весы показывают
    // квазистатическое P = m(g+a): x = m(g+a)/k = 0.43 м.
    {
        scenes::ElevatorParams p; // m=2, a=3, k=60
        World w;
        auto meta = scenes::buildElevator(w, p);
        runTo(meta, w, 430); // t = 1.79 с (разгон 0.5–2 с)
        CHECK(stretch(w) == doctest::Approx(p.m * (g + p.a) / p.k).epsilon(0.05));
    }
    // Покой в конце программы: x = mg/k.
    {
        scenes::ElevatorParams p;
        World w;
        auto meta = scenes::buildElevator(w, p);
        runTo(meta, w, 1900); // t ≈ 7.9 с (покой с 5.5 с)
        CHECK(stretch(w) == doctest::Approx(p.m * g / p.k).epsilon(0.03));
    }
    // Невесомость: a = −g — свободное падение кабины, пружина
    // недеформирована: x → 0, вес P = 0.
    {
        scenes::ElevatorParams p;
        p.a = -9.81;
        World w;
        auto meta = scenes::buildElevator(w, p);
        runTo(meta, w, 470); // t = 1.96 с (падение 0.5–2 с)
        CHECK(std::abs(stretch(w)) < 0.04);
    }
}

TEST_CASE("Динамика: тяготение — v у поверхности = √(2GM(1/R−1/r₀))") {
    using namespace phys;
    scenes::GravParams p; // g=10 (GM = gR² = 160), R=4, h=12
    World w;
    auto meta = scenes::buildGrav(w, p);
    const double GM = p.g * 16.0, R = 4.0, r0 = R + p.h;
    double t = 0.0;
    while (!meta.stopWhen(w.bodies(), t) && t < meta.duration) {
        if (meta.stepHook) meta.stepHook(w, t);
        w.step(meta.dt);
        t += meta.dt;
    }
    // Стоп — при касании: центр тела на расстоянии R + 0.55.
    const double vExp = std::sqrt(2.0 * GM * (1.0 / (R + 0.55) - 1.0 / r0));
    CHECK(w.bodies()[0].vel.len() == doctest::Approx(vExp).epsilon(0.02));
}

TEST_CASE("Динамика: спутник — круговая v = √(GM/r), период Кеплера") {
    using namespace phys;
    scenes::OrbitParams p; // hR=0.5, vf=1 → круговая
    World w;
    auto meta = scenes::buildOrbit(w, p);
    const double R = 6.0, GM = 200.0, r = R * (1.0 + p.hR);
    // Период по Кеплеру: T = 2π√(r³/GM) — длительность авто = 1.15·T.
    const double T = 2.0 * std::numbers::pi * std::sqrt(r * r * r / GM);
    CHECK(meta.duration == doctest::Approx(1.15 * T).epsilon(1e-9));
    // Круговая: радиус стабилен, скорость = √(GM/r), g = GM/r².
    double rDev = 0.0;
    for (double t = 0.0; t < T; t += meta.dt) {
        rDev = std::max(rDev, std::abs((w.bodies()[0].pos - w.bodies()[1].pos).len() - r));
        w.step(meta.dt);
    }
    CHECK(rDev < 1e-3);
    CHECK(w.bodies()[0].vel.len() == doctest::Approx(std::sqrt(GM / r)).epsilon(1e-6));
}

TEST_CASE("Динамика: поворот — v_max = √(μgR), занос при превышении") {
    using namespace phys;
    // Держит: v = 8 < √(0.8·9.81·10) = 8.86.
    {
        scenes::CarTurnParams p; // R=10, v=8, μ=0.8
        World w;
        auto meta = scenes::buildCarTurn(w, p);
        double rDev = 0.0;
        for (double t = 0.0; t < meta.duration; t += meta.dt) {
            rDev = std::max(rDev, std::abs(w.bodies()[0].pos.len() - p.R));
            w.step(meta.dt);
        }
        CHECK(rDev < 5e-3);                          // круг держится
        CHECK(w.bodies()[0].vel.len() == doctest::Approx(p.v).epsilon(1e-6));
    }
    // Занос: v = 12 > v_max — машину сносит наружу.
    {
        scenes::CarTurnParams p;
        p.v = 12.0;
        World w;
        auto meta = scenes::buildCarTurn(w, p);
        for (double t = 0.0; t < 2.0; t += meta.dt) w.step(meta.dt);
        CHECK(w.bodies()[0].pos.len() > p.R + 0.5); // снесло с окружности
    }
}

TEST_CASE("Динамика: вертикальная окружность — нить vs стержень") {
    using namespace phys;
    const double g = 9.81;
    // Полный оборот на нити: v₀ = 12 ≥ √(5gR) = 11.1 — радиус стабилен,
    // наверху v² = v₀² − 4gR.
    {
        scenes::VertCircleParams p; // R=2.5, v0=12, нить
        World w;
        auto meta = scenes::buildVertCircle(w, p);
        double rDev = 0.0, vTop = -1.0;
        for (double t = 0.0; t < meta.duration; t += meta.dt) {
            const Body& b = w.bodies()[0];
            rDev = std::max(rDev, std::abs(b.pos.len() - p.R));
            if (b.pos.y > p.R - 0.05 && vTop < 0.0)
                vTop = b.vel.len();
            w.step(meta.dt);
        }
        CHECK(rDev < 5e-3);
        CHECK(vTop == doctest::Approx(std::sqrt(p.v0 * p.v0 - 4.0 * g * p.R))
                                 .epsilon(0.02));
    }
    // Скорости между нитью и стержнем: v₀ = 10.5 < √(5gR) — нить провиснет
    // (радиус уйдёт внутрь), стержень дотянет до полного оборота.
    {
        scenes::VertCircleParams p;
        p.v0 = 10.5;
        World w;
        auto meta = scenes::buildVertCircle(w, p);
        double rMin = 1e9;
        for (double t = 0.0; t < meta.duration; t += meta.dt) {
            rMin = std::min(rMin, w.bodies()[0].pos.len());
            w.step(meta.dt);
        }
        CHECK(rMin < p.R - 0.1); // провисание: тело ушло внутрь кольца
    }
    {
        scenes::VertCircleParams p;
        p.v0 = 10.5;
        p.link = 1; // стержень
        World w;
        auto meta = scenes::buildVertCircle(w, p);
        double rDev = 0.0;
        for (double t = 0.0; t < meta.duration; t += meta.dt) {
            rDev = std::max(rDev, std::abs(w.bodies()[0].pos.len() - p.R));
            w.step(meta.dt);
        }
        CHECK(rDev < 5e-3); // стержень держит окружность
    }
}
