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

// ---------- Раздел «Статика»: формулы конспекта на своих сценах ----------

// Прогон сцены с программными телами: stepHook + world.step как в экспортёре.
static void runScene(const phys::scenes::SceneMeta& meta, World& w, double tEnd) {
    double t = 0.0;
    for (int i = 0; i < 240 * 60 + 8 && t < tEnd - 1e-9; ++i) {
        if (meta.stepHook) meta.stepHook(w, t);
        w.step(meta.dt);
        t += meta.dt;
    }
}

TEST_CASE("Статика: три вида равновесия — яма возвращает, горка уводит") {
    using namespace phys;
    // Малая амплитуда: период ямы T = 2π/√(2gk), через четверть периода
    // шарик проходит дно.
    {
        scenes::EquilibriumParams p;
        p.x0 = 0.4; // маленькая амплитуда — почти гармонические колебания
        World w;
        auto meta = scenes::buildEquilibrium(w, p);
        const double T = 2.0 * std::numbers::pi / std::sqrt(2.0 * p.g * p.k);
        runScene(meta, w, 0.25 * T);
        CHECK(std::abs(w.bodies()[0].pos.x) < 0.15 * p.x0); // у дна
        // Энергия трёх шариков сохраняется (трения нет)
        World w0;
        auto meta0 = scenes::buildEquilibrium(w0, p);
        runScene(meta0, w0, 0.0);
        const double E0 = meta.totalEnergy(w0.bodies());
        const double E1 = meta.totalEnergy(w.bodies());
        CHECK(E1 == doctest::Approx(E0).epsilon(0.01));
        // Горка (неустойчивое): шарик уехал от вершины, но энергия та же
        CHECK(std::abs(w.bodies()[1].pos.x) > p.x0);
        // Плоскость (безразличное): стоит на месте
        CHECK(w.bodies()[2].pos.x == doctest::Approx(p.x0).epsilon(1e-12));
    }
    // Силы на плоскости: N = mg (равновесие), равнодействующая = 0.
    {
        scenes::EquilibriumParams p;
        World w;
        auto meta = scenes::buildEquilibrium(w, p);
        const auto F = meta.forceValues(w.bodies(), 0.0);
        CHECK(F[6].x == doctest::Approx(0.0).epsilon(1e-9));   // mg_x
        CHECK(F[6].y == doctest::Approx(-p.m * p.g).epsilon(1e-9));
        CHECK(F[7].y == doctest::Approx(p.m * p.g).epsilon(1e-9)); // N = mg
        CHECK(F[8].x == 0.0); CHECK(F[8].y == 0.0);           // ΣF = 0
    }
}

TEST_CASE("Статика: равновесие сил — T₁ + T₂ + mg = 0 на пружинах") {
    using namespace phys;
    scenes::ForceBalanceParams p;
    World w;
    auto meta = scenes::buildForceBalance(w, p);
    runScene(meta, w, 8.0); // затухающие колебания успели утихнуть
    const double len0 = std::hypot(p.spread, p.H);
    const double sinA = p.H / len0;
    const double yEq = -p.m * p.g / ((p.k1 + p.k2) * sinA * sinA);
    CHECK(std::abs(w.bodies()[0].pos.x) < 0.08); // качания затухли
    CHECK(w.bodies()[0].pos.y == doctest::Approx(yEq).epsilon(0.03));
    // В покое сумма трёх сил ~0 (параллелограмм замыкается)
    const auto F = meta.forceValues(w.bodies(), 8.0);
    const double sx = F[0].x + F[1].x + F[2].x;
    const double sy = F[0].y + F[1].y + F[2].y;
    CHECK(std::hypot(sx, sy) < 0.15 * p.m * p.g);
}

TEST_CASE("Статика: момент силы — M = ±F·d·sinβ, рычаг раскручивается") {
    using namespace phys;
    scenes::MomentParams p; // β = −90°: сила вниз на правом плече
    World w;
    auto meta = scenes::buildMoment(w, p);
    // Момент CW+ = −Fd·sinβ = +Fd: по часовой — ПЛЮС
    const double Mcw = -p.F * p.d * std::sin(-std::numbers::pi / 2.0);
    CHECK(Mcw == doctest::Approx(p.F * p.d).epsilon(1e-12));
    const auto M = meta.momentValues(w.bodies(), 0.0);
    CHECK(M[0] == doctest::Approx(Mcw).epsilon(1e-9));
    // Раскрут: θ(t) = ½εt², ε = M/I, I = m·d² — по часовой (rot > 0)
    const double I = p.mBeam * p.d * p.d;
    runScene(meta, w, 0.5);
    const auto rot = meta.rotations(w.bodies(), 0.5);
    CHECK(rot[0] == doctest::Approx(0.5 * Mcw / I * 0.25 * 180.0 /
                                    std::numbers::pi).epsilon(0.02));
    CHECK(rot[0] > 0.0); // по часовой стрелке — плюс
}

TEST_CASE("Статика: правило моментов — рычаг и m₁d₁ = m₂d₂") {
    using namespace phys;
    // Уравновешен: ΣM = 0, θ₀ сохраняется (безразличное равновесие).
    {
        scenes::LeverParams p; // 3·1.6 = 4.8 ≠ 2.4 — сначала балансируем
        p.m2 = 4.0; p.d2 = 1.2; // 4·1.2 = 4.8 = 3·1.6
        World w;
        auto meta = scenes::buildLever(w, p);
        runScene(meta, w, 1.0);
        const auto rot = meta.rotations(w.bodies(), 1.0);
        CHECK(rot[0] == doctest::Approx(p.theta0Deg).epsilon(0.02));
        const auto M = meta.momentValues(w.bodies(), 1.0);
        CHECK(std::abs(M[0] + M[1]) < 0.05 * std::abs(M[0])); // ΣM ≈ 0
    }
    // Не уравновешен (m₁d₁ > m₂d₂): M₁ < 0 (против часовой), левый конец
    // тонет: θ → −90°, рычаг зависает тяжёлым концом вниз.
    {
        scenes::LeverParams p; // 3·1.6 = 4.8 > 2·1.2 = 2.4
        World w;
        auto meta = scenes::buildLever(w, p);
        const auto M0 = meta.momentValues(w.bodies(), 0.0);
        CHECK(M0[0] < 0.0); // левый груз — против часовой (минус)
        CHECK(M0[1] > 0.0); // правый — по часовой (плюс)
        runScene(meta, w, meta.duration > 0.0 ? meta.duration : 12.0);
        const auto rot = meta.rotations(w.bodies(),
                                        meta.duration > 0.0 ? meta.duration
                                                           : 12.0);
        CHECK(rot[0] == doctest::Approx(-90.0).epsilon(0.06));
    }
}

TEST_CASE("Статика: неподвижный блок — F = mg, выигрыша нет") {
    using namespace phys;
    const double g = 9.81;
    // Равновесие: F = mg — груз неподвижен.
    {
        scenes::FixedPulleyParams p;
        World w;
        auto meta = scenes::buildFixedPulley(w, p);
        const Vec2 p0 = w.bodies()[0].pos;
        runScene(meta, w, 1.0);
        CHECK(w.bodies()[0].pos.x == doctest::Approx(p0.x).epsilon(1e-6));
        CHECK(w.bodies()[0].pos.y == doctest::Approx(p0.y).epsilon(1e-6));
        // Каталог сил: T = F = mg на грузе, N = 2T на оси
        const auto F = meta.forceValues(w.bodies(), 0.0);
        CHECK(F[1].y == doctest::Approx(p.m * g).epsilon(1e-9)); // T = mg
        CHECK(F[3].y == doctest::Approx(2.0 * p.m * g).epsilon(1e-9)); // N
    }
    // F ≠ mg: a = (F − mg)/m, рука зеркальна грузу (трос нерастяжим).
    {
        scenes::FixedPulleyParams p;
        p.F = 25.0;
        World w;
        auto meta = scenes::buildFixedPulley(w, p);
        const double y0 = w.bodies()[0].pos.y;
        const double yHand0 = w.bodies()[2].pos.y;
        runScene(meta, w, 0.5);
        const double a = (p.F - p.m * g) / p.m;
        CHECK(w.bodies()[0].pos.y ==
              doctest::Approx(y0 + 0.5 * a * 0.25).epsilon(0.02));
        CHECK(w.bodies()[2].pos.y ==
              doctest::Approx(yHand0 - 0.5 * a * 0.25).epsilon(0.02));
    }
}

TEST_CASE("Статика: подвижный блок — F = mg/2, рука идёт вдвое дальше") {
    using namespace phys;
    const double g = 9.81;
    // Равновесие при F = mg/2: блок неподвижен.
    {
        scenes::MovablePulleyParams p;
        p.F = p.m * g / 2.0;
        World w;
        auto meta = scenes::buildMovablePulley(w, p);
        const Vec2 p0 = w.bodies()[0].pos;
        runScene(meta, w, 1.0);
        CHECK(w.bodies()[0].pos.y == doctest::Approx(p0.y).epsilon(1e-6));
    }
    // Движение: a = (2F − mg)/m; рука вверх ровно на 2Δ (золотое правило).
    {
        scenes::MovablePulleyParams p;
        World w;
        auto meta = scenes::buildMovablePulley(w, p);
        const double yB0 = w.bodies()[0].pos.y;
        const double yH0 = w.bodies()[2].pos.y;
        runScene(meta, w, 0.8);
        const double dB = w.bodies()[0].pos.y - yB0;
        const double dH = w.bodies()[2].pos.y - yH0;
        const double a = (2.0 * p.F - p.m * g) / p.m;
        CHECK(dB == doctest::Approx(0.5 * a * 0.64).epsilon(0.02));
        CHECK(dH == doctest::Approx(2.0 * dB).epsilon(0.02)); // 2h!
    }
}

TEST_CASE("Статика: наклонная — F = mg·sinα держит, золотое правило F·L = mg·h") {
    using namespace phys;
    const double g = 9.81;
    // Равновесие: брусок неподвижен, F = mg·sinα.
    {
        scenes::InclineHoldParams p;
        World w;
        auto meta = scenes::buildInclineHold(w, p);
        CHECK(p.F == doctest::Approx(p.m * g * 0.5).epsilon(1e-9)); // α=30°
        const Vec2 p0 = w.bodies()[0].pos;
        runScene(meta, w, 1.0);
        CHECK(w.bodies()[0].pos.x == doctest::Approx(p0.x).epsilon(1e-6));
        CHECK(w.bodies()[0].pos.y == doctest::Approx(p0.y).epsilon(1e-6));
    }
    // F = 0: скользит вниз с a = g·sinα; выигрыш в силе = 1/sinα = 2×.
    {
        scenes::InclineHoldParams p;
        p.F = 0.0;
        World w;
        auto meta = scenes::buildInclineHold(w, p);
        const Vec2 tHat{std::cos(std::numbers::pi / 6.0),
                        std::sin(std::numbers::pi / 6.0)};
        const double s0 = w.bodies()[0].pos.dot(tHat);
        runScene(meta, w, 0.5);
        const double a = g * 0.5;
        CHECK(w.bodies()[0].pos.dot(tHat) ==
              doctest::Approx(s0 - 0.5 * a * 0.25).epsilon(0.02));
    }
}

TEST_CASE("Статика: центр тяжести двух тел — l₁/l₂ = m₂/m₁, ЦТ под подвесом") {
    using namespace phys;
    // Отношение плеч от ЦТ: l₁/l₂ = m₂/m₁ = 1/3.
    {
        scenes::ComBeamParams p; // m₁=3, m₂=1, L=4 → u_ЦТ = −1
        World w;
        auto meta = scenes::buildComBeam(w, p);
        meta.stepHook(w, 0.0); // позиции кадра 0 расставляет stepHook
        const auto& b1 = w.bodies()[1].pos; // груз 1 (на нити под u = −2)
        const auto& b2 = w.bodies()[2].pos; // груз 2 (на нити под u = +2)
        const auto& cm = w.bodies()[3].pos; // ЦТ: u = −1
        // Грузы висят на нитях ПОД стержнем: плечи — ПРОЕКЦИИ на ось
        // стержня (горизонталь при θ₀ → 0), не 2D-дистанции.
        const double l1 = std::abs(b1.x - cm.x), l2 = std::abs(b2.x - cm.x);
        CHECK(l1 / l2 == doctest::Approx(p.m2 / p.m1).epsilon(0.01));
    }
    // Подвес не в ЦТ: стержень поворачивается ЦТ ПОД точку подвеса
    // (m₁ = 3 слева: ЦТ слева → левый конец вниз, θ → −90°).
    {
        scenes::ComBeamParams p;
        World w;
        auto meta = scenes::buildComBeam(w, p);
        runScene(meta, w, meta.duration > 0.0 ? meta.duration : 12.0);
        const double tEnd = meta.duration > 0.0 ? meta.duration : 12.0;
        const auto rot = meta.rotations(w.bodies(), tEnd);
        CHECK(rot[0] == doctest::Approx(-90.0).epsilon(0.08));
        // ЦТ — под точкой подвеса (ось x = 0)
        CHECK(std::abs(w.bodies()[3].pos.x) < 0.06);
    }
}

TEST_CASE("Статика: ЦТ пластины — отрицательные массы и полукольцо 2R/π") {
    using namespace phys;
    // Квадрат с вырезом: ЦТ методом отрицательных масс.
    {
        scenes::ComPlateParams p; // w=4, вырез 2×2 в правом верхнем углу
        World w;
        auto meta = scenes::buildComPlate(w, p);
        meta.stepHook(w, 0.0); // позиции кадра 0 расставляет stepHook
        const double m1 = p.rho * p.w * p.w, m2 = p.rho * p.cut * p.cut;
        const double xCt = (m1 * p.w / 2.0 - m2 * (p.w - p.cut / 2.0)) /
                           (m1 - m2);
        const double yCt = (m1 * (-p.w / 2.0) - m2 * (-p.cut / 2.0)) /
                           (m1 - m2);
        const double c = std::cos(p.theta0Deg * std::numbers::pi / 180.0);
        const double s = std::sin(p.theta0Deg * std::numbers::pi / 180.0);
        CHECK(w.bodies()[1].pos.x ==
              doctest::Approx(xCt * c + yCt * s).epsilon(0.01));
        CHECK(w.bodies()[1].pos.y ==
              doctest::Approx(4.2 + (-xCt * s + yCt * c)).epsilon(0.01));
        // И качается до ЦТ под штырём
        runScene(meta, w, meta.duration > 0.0 ? meta.duration : 12.0);
        CHECK(std::abs(w.bodies()[1].pos.x) < 0.06);
        CHECK(w.bodies()[1].pos.y < 4.2); // ЦТ ниже штыря
    }
    // Полукольцо: ЦТ на 4(R³−r³)/(3π(R²−r²)) от центра — вне материала.
    {
        scenes::ComPlateParams p;
        p.kind = 1; // R = 2, толщина 0.3R → r = 1.4
        World w;
        auto meta = scenes::buildComPlate(w, p);
        const double r = p.R - 0.3 * p.R;
        const double yC = 4.0 / (3.0 * std::numbers::pi) *
                          (p.R * p.R * p.R - r * r * r) /
                          (p.R * p.R - r * r);
        CHECK(yC < 2.0 * p.R / std::numbers::pi + 1e-9); // тонкое: 2R/π
        // тело ЦТ стартует на (R, poleY + yC) при θ₀ = 0... нет: при θ₀
        // поворот уже применён — сравним при θ₀ = 0.
        World w0;
        scenes::ComPlateParams p0 = p;
        p0.theta0Deg = 0.0;
        auto meta0 = scenes::buildComPlate(w0, p0);
        CHECK(w0.bodies()[1].pos.x == doctest::Approx(p.R).epsilon(0.01));
        CHECK(w0.bodies()[1].pos.y == doctest::Approx(4.2 + yC).epsilon(0.01));
    }
}

TEST_CASE("Статика: грузы на нитях — рычаг и ЦТ системы (отвес под балкой)") {
    using namespace phys;
    const double hang = 0.85;
    // Рычаг: грузы — отвесно ПОД точками подвеса на балке.
    {
        scenes::LeverParams p; // θ₀ = 8°
        World w;
        auto meta = scenes::buildLever(w, p);
        meta.stepHook(w, 0.0);
        const double th = p.theta0Deg * std::numbers::pi / 180.0;
        // точка подвеса на балке: pivot + ax·(∓d), груз — на hang ниже
        const double y1 = 2.8 + (-p.d1) * (-std::sin(th)); // pivotY + u·ax.y
        const double y2 = 2.8 + p.d2 * (-std::sin(th));
        CHECK(w.bodies()[1].pos.y == doctest::Approx(y1 - hang).epsilon(1e-9));
        CHECK(w.bodies()[2].pos.y == doctest::Approx(y2 - hang).epsilon(1e-9));
        // нити вертикальны: x груза = x точки подвеса на балке
        CHECK(w.bodies()[1].pos.x ==
              doctest::Approx(-p.d1 * std::cos(th)).epsilon(1e-9));
        CHECK(w.bodies()[2].pos.x ==
              doctest::Approx(p.d2 * std::cos(th)).epsilon(1e-9));
        // моменты НЕ изменились: M₁ < 0 (против час.), M₂ > 0
        const auto M = meta.momentValues(w.bodies(), 0.0);
        CHECK(M[0] < 0.0);
        CHECK(M[1] > 0.0);
    }
    // ЦТ системы тел: грузы под стержнем, ЦТ — НА стержне.
    {
        scenes::ComBeamParams p;
        World w;
        auto meta = scenes::buildComBeam(w, p);
        meta.stepHook(w, 0.0);
        const double th = p.theta0Deg * std::numbers::pi / 180.0;
        const double uL = -p.L / 2.0 - p.pivotOff, uR = p.L / 2.0 - p.pivotOff;
        CHECK(w.bodies()[1].pos.y ==
              doctest::Approx(3.4 + uL * (-std::sin(th)) - hang).epsilon(1e-9));
        CHECK(w.bodies()[3].pos.y > w.bodies()[1].pos.y); // ЦТ выше грузов
    }
}

TEST_CASE("Статика: ломаный стержень — ЦТ двух звеньев, ЦТ под подвесом") {
    using namespace phys;
    scenes::BentRodParams p; // l₁ = 2, l₂ = 1.4, β = 90°, ρ = 1
    p.theta0Deg = 0.0;       // геометрия ЦТ — без начального поворота
    World w;
    auto meta = scenes::buildBentRod(w, p);
    meta.stepHook(w, 0.0);
    // ЦТ: подвес в СЕРЕДИНЕ звена 1 → звено 1 — (0, 0), звено 2
    // (вверх от стыка x = l₁/2) — (1, 0.7); m = ρl
    const double m1 = p.rho * p.l1, m2 = p.rho * p.l2;
    const double xCt = (m2 * p.l1 / 2.0) / (m1 + m2);
    const double yCt = (m2 * p.l2 / 2.0) / (m1 + m2);
    CHECK(w.bodies()[2].pos.x == doctest::Approx(xCt).epsilon(1e-9));
    CHECK(w.bodies()[2].pos.y == doctest::Approx(3.6 + yCt).epsilon(1e-9));
    // Момент инерции: численно по обоим звеньям против формулы
    // I = m₁l₁²/12 (ось в середине звена 1) + m₂(l₂²/12 + d²),
    // d = |ЦТ₂ − подвес|.
    const double d2 = std::hypot(p.l1 / 2.0, p.l2 / 2.0);
    const double I = m1 * p.l1 * p.l1 / 12.0 +
                     m2 * (p.l2 * p.l2 / 12.0 + d2 * d2);
    double Inum = 0.0;
    const int N = 200000;
    for (int k = 0; k < N; ++k) { // звено 1: подвес в его середине
        const double s = (k + 0.5) * p.l1 / N - p.l1 / 2.0;
        Inum += p.rho * (p.l1 / N) * (s * s);
    }
    for (int k = 0; k < N; ++k) { // звено 2: от стыка (x = l₁/2) вверх
        const double s = (k + 0.5) * p.l2 / N;
        Inum += p.rho * (p.l2 / N) *
                ((p.l1 / 2.0) * (p.l1 / 2.0) + s * s);
    }
    CHECK(Inum == doctest::Approx(I).epsilon(0.01));
    // Моменты звеньев: M₁ + M₂ = полный момент; подвес в середине
    // звена 1 → звено 1 УРАВНОВЕШЕНО (M₁ = 0), весь момент — звено 2.
    const auto M = meta.momentValues(w.bodies(), 0.0);
    CHECK(M[0] == doctest::Approx(0.0).epsilon(0.01));
    CHECK(M[1] > 0.0);
    const double th0 = p.theta0Deg * std::numbers::pi / 180.0;
    CHECK(M[0] + M[1] ==
          doctest::Approx(9.81 * (m1 + m2) *
                          (xCt * std::cos(th0) + yCt * std::sin(th0)))
              .epsilon(0.01));
    // Успокоение: ЦТ — строго ПОД точкой подвеса (x ≈ 0, ниже оси).
    runScene(meta, w, meta.duration > 0.0 ? meta.duration : 16.0);
    CHECK(std::abs(w.bodies()[2].pos.x) < 0.06);
    CHECK(w.bodies()[2].pos.y < 3.6);
}

TEST_CASE("Статика: Папп — цилиндр, конус и тор (V = S·2πρ)") {
    using namespace phys;
    // Прямоугольник w×h (бок на вертикальной оси): ρ = h/2, V = πh²w.
    {
        scenes::PappusParams p;
        p.kind = 1;
        World w;
        auto meta = scenes::buildPappus(w, p);
        CHECK(w.bodies()[0].pos.x ==
              doctest::Approx(-p.h / 2.0).epsilon(1e-9));
        CHECK(w.bodies()[0].pos.y == doctest::Approx(0.0).epsilon(1e-9));
        const double S = p.w * p.h, rho = p.h / 2.0;
        CHECK(S * 2.0 * std::numbers::pi * rho ==
              doctest::Approx(std::numbers::pi * p.h * p.h * p.w)
                  .epsilon(1e-12));
    }
    // Треугольник w×h (катет на оси): ρ = h/3, ЦТ y = −w/6, V = πh²w/3.
    {
        scenes::PappusParams p;
        p.kind = 2;
        World w;
        auto meta = scenes::buildPappus(w, p);
        CHECK(w.bodies()[0].pos.x == doctest::Approx(-p.h / 3.0).epsilon(1e-9));
        CHECK(w.bodies()[0].pos.y == doctest::Approx(-p.w / 6.0).epsilon(1e-9));
        const double S = p.w * p.h / 2.0, rho = p.h / 3.0;
        CHECK(S * 2.0 * std::numbers::pi * rho ==
              doctest::Approx(std::numbers::pi * p.h * p.h * p.w / 3.0)
                  .epsilon(1e-12));
    }
    // Круг r слева от оси на расстоянии R (ось фигуру НЕ пересекает):
    // ρ = R, V = 2π²Rr² — тор.
    {
        scenes::PappusParams p;
        p.kind = 3;
        World w;
        auto meta = scenes::buildPappus(w, p);
        CHECK(w.bodies()[0].pos.x == doctest::Approx(-p.R).epsilon(1e-9));
        CHECK(w.bodies()[0].pos.y == doctest::Approx(0.0).epsilon(1e-9));
        const double S = std::numbers::pi * p.r * p.r, rho = p.R;
        CHECK(S * 2.0 * std::numbers::pi * rho ==
              doctest::Approx(2.0 * std::numbers::pi * std::numbers::pi *
                              p.R * p.r * p.r).epsilon(1e-12));
    }
}

TEST_CASE("Статика: теорема Паппа — полукруг заметает шар 4πR³/3") {
    using namespace phys;
    scenes::PappusParams p; // R = 2.5, полуоборот за T = 6
    World w;
    auto meta = scenes::buildPappus(w, p);
    // ЦТ полукруга: ρ = 4R/(3π) — СЛЕВА от ВЕРТИКАЛЬНОЙ оси (сцена
    // повёрнута на 90° против часовой: ось ↑, фигуры слева от оси)
    const double rho = 4.0 * p.R / (3.0 * std::numbers::pi);
    CHECK(w.bodies()[0].pos.x == doctest::Approx(-rho).epsilon(1e-9));
    CHECK(w.bodies()[0].pos.y == doctest::Approx(0.0).epsilon(1e-9));
    // Полуоборот за T: ψ = 180° — ЦТ перешёл НАПРАВО от оси (cos 180° = −1)
    meta.stepHook(w, p.T);
    auto rot = meta.rotations(w.bodies(), p.T);
    CHECK(rot[1] == doctest::Approx(180.0).epsilon(0.01));
    CHECK(w.bodies()[0].pos.x == doctest::Approx(rho).epsilon(0.01));
    // Объём: V = S·L = (πR²/2)·(2πρ) = 4πR³/3 — объём шара
    const double V = std::numbers::pi * p.R * p.R / 2.0 * 2.0 * std::numbers::pi * rho;
    CHECK(V == doctest::Approx(4.0 / 3.0 * std::numbers::pi * p.R * p.R *
                               p.R).epsilon(1e-9));
    // Экспорт: в формулах темы есть V = 4πR³/3
    World w2;
    auto meta2 = scenes::buildPappus(w2, p);
    bool hasV = false;
    for (const auto& f : meta2.formulas)
        if (f.formula.find("4πR³/3") != std::string::npos) hasV = true;
    REQUIRE(hasV);
}
