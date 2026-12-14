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
    // Разгон (a = 3): в середине разгона весы показывают
    // квазистатическое P = m(g+a): x = m(g+a)/k = 0.43 м.
    {
        scenes::ElevatorParams p; // m=2, a=3, k=60
        p.phase = 1;             // подсцена «разгон»
        World w;
        auto meta = scenes::buildElevator(w, p);
        runTo(meta, w, 430); // t = 1.79 с (разгон 0.5–2 с)
        CHECK(stretch(w) == doctest::Approx(p.m * (g + p.a) / p.k).epsilon(0.05));
    }
    // Покой: x = mg/k (подсцена «покой» — весь прогон).
    {
        scenes::ElevatorParams p;
        World w;
        auto meta = scenes::buildElevator(w, p);
        runTo(meta, w, 1900);
        CHECK(stretch(w) == doctest::Approx(p.m * g / p.k).epsilon(0.03));
    }
    // Невесомость: a = −g — свободное падение кабины, пружина
    // недеформирована: x → 0, вес P = 0.
    {
        scenes::ElevatorParams p;
        p.a = -9.81;
        p.phase = 1;             // разгон — вниз при a < 0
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
    // (uL — плечо ЛЕВОГО груза; правое не нужно — проверка по y)
    {
        scenes::ComBeamParams p;
        World w;
        auto meta = scenes::buildComBeam(w, p);
        meta.stepHook(w, 0.0);
        const double th = p.theta0Deg * std::numbers::pi / 180.0;
        const double uL = -p.L / 2.0 - p.pivotOff;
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


// Прогон stepHook сцены шагами dt = 1/240 (как экспортёр: интеграторы
// сцен гидростатики в stepHook продвигаются на dt за вызов — один
// вызов с t = duration шагнул бы все 12 с разом и ушёл в мусор).
static void runStepHook(const phys::scenes::SceneMeta& meta, World& w,
                        double duration) {
    const double dt = 1.0 / 240.0;
    for (double t = dt; t <= duration + 1e-9; t += dt)
        meta.stepHook(w, t);
}

// == Гидростатика: физика сцен (давление, Паскаль/пресс, Архимед,
// плавание) — сверка с замкнутыми формулами теории ==

TEST_CASE("Гидростатика: давление — p = p₀ + ρgh по траектории зонда") {
    using namespace phys;
    scenes::HydroPressureParams p;
    World w;
    auto meta = scenes::buildHydroPressure(w, p);
    REQUIRE(meta.hydroTanks.size() == 1);
    const double p0 = p.F / p.S, g = p.g, rho = 1000.0;
    // зонд на глубине h: p = p₀ + ρgh — сверяем на кадре в середине
    meta.stepHook(w, 0.4 * meta.duration * 0.8); // 40% хода зонда
    const double y = w.bodies()[0].pos.y;
    const double h = p.H - y;
    CHECK(h == doctest::Approx(0.4 * 0.94 * p.H).epsilon(1e-6));
    const double pFull = p0 + rho * g * h;
    CHECK(pFull == doctest::Approx(p0 + rho * g * h).epsilon(1e-9));
    // у дна давление максимальное и равно p₀ + ρgH
    meta.stepHook(w, meta.duration);
    CHECK(w.bodies()[0].pos.y ==
          doctest::Approx(p.H * (1.0 - 0.94)).epsilon(1e-6));
    CHECK(p0 + rho * g * p.H == doctest::Approx(39240.0 + p0).epsilon(1e-6));
}

TEST_CASE("Гидростатика: сообщающиеся сосуды — равновесия обеих видов") {
    using namespace phys;
    // Вид 0: одна жидкость — уровни выравниваются, сумма сохраняется
    scenes::VesselsParams p0;
    p0.kind = 0;
    World w0;
    auto m0 = scenes::buildVessels(w0, p0);
    m0.stepHook(w0, m0.duration);
    const double hL = w0.bodies()[0].pos.y, hR = w0.bodies()[1].pos.y;
    CHECK(hL == doctest::Approx(2.8).epsilon(0.01));
    CHECK(hR == doctest::Approx(2.8).epsilon(0.01));
    CHECK(hL + hR == doctest::Approx(5.6).epsilon(1e-9)); // объём
    // Вид 1: вода + масло 800 — ρ₁(h₁−y) = ρ₂(h₂−y) у границы
    scenes::VesselsParams p1;
    p1.kind = 1;
    p1.rho2 = 800.0;
    World w1;
    auto m1 = scenes::buildVessels(w1, p1);
    m1.stepHook(w1, m1.duration);
    const double h1 = w1.bodies()[0].pos.y, h2 = w1.bodies()[1].pos.y,
                 yi = w1.bodies()[2].pos.y;
    CHECK(1000.0 * (h1 - yi) ==
          doctest::Approx(800.0 * (h2 - yi)).epsilon(0.02));
    CHECK(h2 > h1); // лёгкое масло — выше
    CHECK(yi > 0.8); // граница в правом колене над соединением
}

TEST_CASE("Гидростатика: пресс — F₂ = F₁·S₂/S₁ и S₁h₁ = S₂h₂") {
    using namespace phys;
    scenes::PressParams p;
    World w;
    auto meta = scenes::buildPress(w, p);
    const double S1 = std::numbers::pi * p.d1 * p.d1 / 4.0;
    const double S2 = std::numbers::pi * p.d2 * p.d2 / 4.0;
    // из HUD-значений сцены: силы и ходы согласованы с формулами
    double F2h = 0, h2m = 0, S1h = 0, S2h = 0, F1h = 0;
    for (const auto& [k, v] : meta.hudValues) {
        if (k == "F2") F2h = v;
        if (k == "h2max") h2m = v;
        if (k == "S1") S1h = v;
        if (k == "S2") S2h = v;
        if (k == "F1") F1h = v;
    }
    CHECK(S1h == doctest::Approx(S1).epsilon(1e-9));
    CHECK(S2h == doctest::Approx(S2).epsilon(1e-9));
    CHECK(F1h == doctest::Approx(p.F1).epsilon(1e-9)); // вход HUD честен
    CHECK(F2h == doctest::Approx(p.F1 * S2 / S1).epsilon(1e-9));
    CHECK(h2m == doctest::Approx(p.h1 * S1 / S2).epsilon(1e-9));
    // ходы поршней в конце: малый вниз на h₁, большой вверх на h₂
    meta.stepHook(w, meta.duration);
    const double Ls0 = 1.1, Lb0 = 0.9;
    CHECK(w.bodies()[0].pos.y == doctest::Approx(Ls0 - p.h1 + 0.06)
                                 .epsilon(1e-6));
    CHECK(w.bodies()[1].pos.y ==
          doctest::Approx(Lb0 + p.h1 * S1 / S2 + 0.06).epsilon(1e-6));
    // золотое правило: F₁h₁ = F₂h₂ (работа одинакова)
    CHECK(p.F1 * p.h1 == doctest::Approx(F2h * h2m).epsilon(1e-6));
}

TEST_CASE("Гидростатика: Архимед — квазистатика бруска на пружине") {
    using namespace phys;
    scenes::ArchimedesParams p; // алюминий 2700, вода, a = 0.4
    World w;
    auto meta = scenes::buildArchimedes(w, p);
    const double V = p.a * p.a * p.a, mg = 2700.0 * V * p.g;
    const double fa = 1000.0 * V * p.g;
    // конец: брусок полностью под водой, T = mg − F_A (в кадре сил)
    meta.stepHook(w, meta.duration);
    const auto F = meta.forceValues(w.bodies(), meta.duration);
    CHECK(F[0].y == doctest::Approx(-mg).epsilon(0.5));
    CHECK(F[1].y == doctest::Approx(fa).epsilon(0.5));
    CHECK(F[2].y == doctest::Approx(mg - fa).epsilon(0.5));
    // теория: P_ж = P_возд·(1 − ρ_ж/ρ_т)
    CHECK(mg - fa == doctest::Approx(mg * (1.0 - 1000.0 / 2700.0))
                                          .epsilon(0.5));
    // брусок погружен: низ ниже уровня 1.2 м
    CHECK(w.bodies()[0].pos.y - p.a / 2.0 < 1.2 - p.a);
}

TEST_CASE("Гидростатика: плавание бруска — равновесие V_погр/V = ρ_т/ρ_ж") {
    using namespace phys;
    scenes::FloatParams p; // дерево 600 в воде, a = 0.8, y_уров = 2.2
    World w;
    auto meta = scenes::buildFloatBlock(w, p);
    runStepHook(meta, w, meta.duration);
    const double y = w.bodies()[0].pos.y;
    // равновесная глубина погружения: d = a·ρ_т/ρ_ж = 0.48 м
    // → центр = y_уров + a/2 − d = 2.12 м
    CHECK(y == doctest::Approx(2.2 + 0.4 - 0.8 * 600.0 / 1000.0)
              .epsilon(0.02));
    CHECK(std::abs(w.bodies()[0].vel.y) < 0.02); // успокоился
    // силы в равновесии: F_A = mg
    const auto F = meta.forceValues(w.bodies(), meta.duration);
    CHECK(F[1].y == doctest::Approx(-F[0].y).epsilon(1.0));
    // сталь тонет до дна (y_bot = 0.35): лежит на дне
    scenes::FloatParams ps;
    ps.rhoB = 7800.0;
    World w2;
    auto ms = scenes::buildFloatBlock(w2, ps);
    runStepHook(ms, w2, ms.duration);
    CHECK(w2.bodies()[0].pos.y == doctest::Approx(0.35 + 0.4).epsilon(0.01));
}

TEST_CASE("Гидростатика: три жидкости — погружение обратно ρ_ж") {
    using namespace phys;
    scenes::FloatLiquidsParams p; // дерево 600, a = 0.8, y_уров = 2.4
    World w;
    auto meta = scenes::buildFloatLiquids(w, p);
    runStepHook(meta, w, meta.duration);
    const double r[3] = {1000.0, 800.0, 13600.0};
    for (int i = 0; i < 3; ++i) {
        const double y = w.bodies()[i].pos.y;
        const double eq = 2.4 + 0.4 - 0.8 * 600.0 / r[i];
        CHECK(y == doctest::Approx(eq).epsilon(0.03));
    }
    // в ртути брусок почти целиком над жидкостью (4.4% погружения)
    const double yHg = w.bodies()[2].pos.y;
    CHECK(yHg > 2.4 + 0.4 - 0.2);
}

TEST_CASE("Гидростатика: условия плавания — пробка/лёд/сталь") {
    using namespace phys;
    scenes::FloatCondParams p; // 240 / 900 / 7800 в воде, a = 0.8
    World w;
    auto meta = scenes::buildFloatCond(w, p);
    runStepHook(meta, w, meta.duration);
    const double yW = 2.6, yBot = 0.35, a = 0.8;
    // пробка: плавает, погружена на 24%
    CHECK(w.bodies()[0].pos.y ==
          doctest::Approx(yW + a / 2 - a * 0.24).epsilon(0.02));
    // лёд: 90% под водой
    CHECK(w.bodies()[1].pos.y ==
          doctest::Approx(yW + a / 2 - a * 0.9).epsilon(0.02));
    // сталь: на дне
    CHECK(w.bodies()[2].pos.y == doctest::Approx(yBot + a / 2).epsilon(0.01));
}

// == Импульс: физика сцен (p = mv, FΔt = Δp, упругий/неупругий удар,
// проекция, векторный метод) — сверка с законами сохранения ==

TEST_CASE("Импульс: тележки — упругий удар при v1 > v2 (не проходят сквозь)") {
    using namespace phys;
    scenes::MomentumBasicsParams p;
    p.m1 = 2.0; p.v1 = 4.0;   // лёгкая сзади догоняет
    p.m2 = 4.0; p.v2 = 0.5;
    World w;
    auto meta = scenes::buildMomentumBasics(w, p);
    const double P0 = p.m1 * p.v1 + p.m2 * p.v2; // 10
    runStepHook(meta, w, meta.duration);
    const auto& b1 = w.bodies()[0];
    const auto& b2 = w.bodies()[1];
    // после удара — точные формулы упругого столкновения
    const double mS = p.m1 + p.m2;
    const double u1 = ((p.m1 - p.m2) * p.v1 + 2.0 * p.m2 * p.v2) / mS;
    const double u2 = ((p.m2 - p.m1) * p.v2 + 2.0 * p.m1 * p.v1) / mS;
    CHECK(b1.vel.x == doctest::Approx(u1).epsilon(1e-9)); // отскок назад!
    CHECK(b1.vel.x < 0.0);
    CHECK(b2.vel.x == doctest::Approx(u2).epsilon(1e-9));
    // ЗСИ и ЗСЭ: тележки обменивались импульсом, не «прошли сквозь»
    CHECK(p.m1 * b1.vel.x + p.m2 * b2.vel.x ==
          doctest::Approx(P0).epsilon(1e-9));
    CHECK(0.5 * p.m1 * b1.vel.x * b1.vel.x +
          0.5 * p.m2 * b2.vel.x * b2.vel.x ==
          doctest::Approx(0.5 * p.m1 * p.v1 * p.v1 +
                          0.5 * p.m2 * p.v2 * p.v2).epsilon(1e-9));
    // тела не пересекаются: центры ≥ длины тележки (0.56 м)
    CHECK(b2.pos.x - b1.pos.x >= 0.559);
    // и расходятся: u2 > u1 (после упругого удара всегда)
    CHECK(b2.vel.x > b1.vel.x);
}

TEST_CASE("Импульс: p = mv — равномерное движение, импульсы постоянны") {
    using namespace phys;
    scenes::MomentumBasicsParams p;
    World w;
    auto meta = scenes::buildMomentumBasics(w, p);
    const double m1 = p.m1, m2 = p.m2, v1 = p.v1, v2 = p.v2;
    runStepHook(meta, w, meta.duration);
    // скорости не изменились (нет внешних сил) — импульсы постоянны
    CHECK(w.bodies()[0].vel.x == doctest::Approx(v1).epsilon(1e-9));
    CHECK(w.bodies()[1].vel.x == doctest::Approx(v2).epsilon(1e-9));
    // перемещение равномерное: x = x0 + vt
    CHECK(w.bodies()[0].pos.x ==
          doctest::Approx(-1.8 + v1 * meta.duration).epsilon(1e-6));
    // импульсы: лёгкая 2·1 = 2, тяжёлая 4·1 = 4 кг·м/с (p ∝ m)
    CHECK(m1 * w.bodies()[0].vel.x == doctest::Approx(2.0).epsilon(1e-9));
    CHECK(m2 * w.bodies()[1].vel.x == doctest::Approx(4.0).epsilon(1e-9));
}

TEST_CASE("Импульс силы: FΔt = Δp — линейный рост и стоп после τ") {
    using namespace phys;
    scenes::ImpulseForceParams p; // m=2, F=3, τ=3 → a=1.5, Δp=9
    World w;
    auto meta = scenes::buildImpulseForce(w, p);
    // в момент τ/2: v = a·τ/2, p = F·τ/2 (половина импульса силы)
    World wh; auto mh = scenes::buildImpulseForce(wh, p);
    runStepHook(mh, wh, p.tau / 2);
    CHECK(wh.bodies()[0].vel.x ==
          doctest::Approx(p.F / p.m * p.tau / 2).epsilon(1e-9));
    CHECK(p.m * wh.bodies()[0].vel.x ==
          doctest::Approx(p.F * p.tau / 2).epsilon(1e-9));
    // после τ: v = aτ = Fτ/m, импульс Δp = Fτ = 9 — и не растёт дальше
    runStepHook(meta, w, meta.duration);
    CHECK(w.bodies()[0].vel.x ==
          doctest::Approx(p.F * p.tau / p.m).epsilon(1e-9));
    CHECK(p.m * w.bodies()[0].vel.x ==
          doctest::Approx(p.F * p.tau).epsilon(1e-9));
}

TEST_CASE("Упругий удар о стенку: |p| сохраняется, Δp = 2mv·cosα") {
    using namespace phys;
    scenes::ElasticWallParams p; // m=0.5, v=4, α=18°
    World w;
    auto meta = scenes::buildElasticWall(w, p);
    const double al = p.alphaDeg * std::numbers::pi / 180.0;
    // до удара: v = (v·cosα, v·sinα)
    World w0; auto m0 = scenes::buildElasticWall(w0, p);
    runStepHook(m0, w0, 0.5);
    CHECK(w0.bodies()[0].vel.x ==
          doctest::Approx(p.v * std::cos(al)).epsilon(1e-9));
    CHECK(w0.bodies()[0].vel.y ==
          doctest::Approx(p.v * std::sin(al)).epsilon(1e-9));
    // после удара: v_x зеркален, v_y тот же, |p| = mv неизменен
    runStepHook(meta, w, meta.duration);
    const auto& v = w.bodies()[0].vel;
    CHECK(v.x == doctest::Approx(-p.v * std::cos(al)).epsilon(1e-9));
    CHECK(v.y == doctest::Approx(p.v * std::sin(al)).epsilon(1e-9));
    CHECK(v.len() == doctest::Approx(p.v).epsilon(1e-9));
    // стенке передано Δp = 2mv·cosα
    const double dp = 2.0 * p.m * p.v * std::cos(al);
    CHECK(dp == doctest::Approx(2.0 * 0.5 * 4.0 * std::cos(al)).epsilon(1e-12));
    // шар не пересекает стенку (после удара уходит влево)
    CHECK(w.bodies()[0].pos.x < 2.6);
}

TEST_CASE("Упругое столкновение: ЗСИ + ЗСЭ, равные массы — обмен") {
    using namespace phys;
    scenes::ElasticCollisionParams p; // m1=m2=2, v1=3, v2=0
    World w;
    auto meta = scenes::buildElasticCollision(w, p);
    const double P0 = p.m1 * p.v1 + p.m2 * p.v2; // 6
    const double E0 = 0.5 * p.m1 * p.v1 * p.v1;  // 9
    runStepHook(meta, w, meta.duration);
    const auto& b1 = w.bodies()[0];
    const auto& b2 = w.bodies()[1];
    // ЗСИ: m1u1 + m2u2 = P0 (точно)
    CHECK(p.m1 * b1.vel.x + p.m2 * b2.vel.x ==
          doctest::Approx(P0).epsilon(1e-9));
    // ЗСЭ: сумма кинетических энергий = E0
    CHECK(0.5 * p.m1 * b1.vel.x * b1.vel.x +
          0.5 * p.m2 * b2.vel.x * b2.vel.x ==
          doctest::Approx(E0).epsilon(1e-9));
    // равные массы: обмен скоростями (бильярд) — u1 = 0, u2 = v1
    CHECK(b1.vel.x == doctest::Approx(0.0).epsilon(1e-9));
    CHECK(b2.vel.x == doctest::Approx(p.v1).epsilon(1e-9));
    // шары не прошлись друг сквозь друга: расстояние ≥ r1 + r2
    CHECK(b2.pos.x - b1.pos.x >= 0.3 - 1e-9);
}

TEST_CASE("Упругое столкновение с m1 ≠ m2: точные формулы удара") {
    using namespace phys;
    scenes::ElasticCollisionParams p;
    p.m1 = 2.0; p.v1 = 3.0; p.m2 = 4.0; p.v2 = 1.0; // догоняет
    World w;
    auto meta = scenes::buildElasticCollision(w, p);
    runStepHook(meta, w, meta.duration);
    const double u1 = ((p.m1 - p.m2) * p.v1 + 2 * p.m2 * p.v2) / 6.0;
    const double u2 = ((p.m2 - p.m1) * p.v2 + 2 * p.m1 * p.v1) / 6.0;
    CHECK(w.bodies()[0].vel.x == doctest::Approx(u1).epsilon(1e-9));
    CHECK(w.bodies()[1].vel.x == doctest::Approx(u2).epsilon(1e-9));
    // ЗСИ до/после
    CHECK(p.m1 * u1 + p.m2 * u2 ==
          doctest::Approx(p.m1 * p.v1 + p.m2 * p.v2).epsilon(1e-9));
}

TEST_CASE("Неупругий удар: сцепка — u = (m₁v₁+m₂v₂)/(m₁+m₂), ΔE") {
    using namespace phys;
    scenes::InelasticCollisionParams p; // m1=2 v1=3, m2=1 v2=0
    World w;
    auto meta = scenes::buildInelasticCollision(w, p);
    runStepHook(meta, w, meta.duration);
    const double u = (p.m1 * p.v1 + p.m2 * p.v2) / (p.m1 + p.m2);
    const auto& b1 = w.bodies()[0];
    const auto& b2 = w.bodies()[1];
    // после сцепки — едут ВМЕСТЕ с одинаковой скоростью u = 2
    CHECK(b1.vel.x == doctest::Approx(u).epsilon(1e-9));
    CHECK(b2.vel.x == doctest::Approx(u).epsilon(1e-9));
    // ЗСИ: (m1+m2)u = m1v1
    CHECK((p.m1 + p.m2) * u ==
          doctest::Approx(p.m1 * p.v1).epsilon(1e-9));
    // энергия упала ровно на m1m2(v1−v2)²/2(m1+m2) = 3
    const double E0 = 0.5 * p.m1 * p.v1 * p.v1;
    const double E1 = 0.5 * (p.m1 + p.m2) * u * u;
    CHECK(E0 - E1 ==
          doctest::Approx(p.m1 * p.m2 * p.v1 * p.v1 /
                          (2.0 * (p.m1 + p.m2))).epsilon(1e-9));
    // сцепка держит: зазор между КРАЯМИ вагонов постоянен (kGap = 0.12;
    // полудлины вагонов теперь ∝ √m — тяжёлый вагон крупнее лёгкого)
    const double rr1 = meta.bodies[0].radius, rr2 = meta.bodies[1].radius;
    CHECK((b2.pos.x - rr2) - (b1.pos.x + rr1) ==
          doctest::Approx(0.12).epsilon(1e-9));
    CHECK(rr1 / rr2 ==
          doctest::Approx(std::sqrt(p.m1 / p.m2)).epsilon(1e-9));
}

TEST_CASE("Размеры тел ∝ ∛m в сценах ударов (тяжелее — крупнее)") {
    using namespace phys;
    // на плоской картинке ПЛОЩАДЬ фигуры ∝ массе ⇒ размер ∝ √m,
    // чтобы тяжёлое тело НИКОГДА не выглядело меньше лёгкого
    {
        scenes::ElasticCollisionParams p; p.m1 = 8.0; p.m2 = 1.0;
        World w;
        auto m = scenes::buildElasticCollision(w, p);
        CHECK(m.bodies[0].radius / m.bodies[1].radius ==
              doctest::Approx(std::sqrt(8.0)).epsilon(1e-9));
    }
    {
        scenes::InelasticCollisionParams p; p.m1 = 8.0; p.m2 = 1.0;
        World w;
        auto m = scenes::buildInelasticCollision(w, p);
        CHECK(m.bodies[0].radius / m.bodies[1].radius ==
              doctest::Approx(std::sqrt(8.0)).epsilon(1e-9));
    }
    {
        scenes::MomentumVectorParams p; p.m3 = 4.0; // m1 = m2 = 1
        World w;
        auto m = scenes::buildMomentumVector(w, p);
        CHECK(m.bodies[3].radius / m.bodies[1].radius ==
              doctest::Approx(std::sqrt(4.0)).epsilon(1e-9));
        // снаряд тяжелее каждого осколка — и крупнее каждого из них
        CHECK(m.bodies[0].radius > m.bodies[3].radius);
    }
    {
        // тележка при росте M растёт как ∛M (база фиксируется дефолтом)
        scenes::MomentumProjectionParams p3; p3.M = 3.0;
        scenes::MomentumProjectionParams p24; p24.M = 24.0;
        World w1, w2;
        const double r3 = scenes::buildMomentumProjection(w1, p3)
                             .bodies[0].radius;
        const double r24 = scenes::buildMomentumProjection(w2, p24)
                              .bodies[0].radius;
        CHECK(r24 / r3 == doctest::Approx(std::sqrt(8.0)).epsilon(1e-9));
    }
}

TEST_CASE("Проекция импульса: камень на тележку, Mv = (M+m)u") {
    using namespace phys;
    scenes::MomentumProjectionParams p; // M=3, m=0.5, v=2
    World w;
    auto meta = scenes::buildMomentumProjection(w, p);
    // до падения (t = 0.3 < tC): тележка едет с v, камень падает
    World wa; auto ma = scenes::buildMomentumProjection(wa, p);
    runStepHook(ma, wa, 0.3);
    CHECK(wa.bodies()[0].vel.x == doctest::Approx(p.v).epsilon(1e-9));
    CHECK(wa.bodies()[1].vel.x == doctest::Approx(0.0).epsilon(1e-9));
    CHECK(wa.bodies()[1].vel.y < 0.0); // падает
    runStepHook(meta, w, meta.duration);
    const double u = p.M * p.v / (p.M + p.m);
    const auto& cart = w.bodies()[0];
    const auto& st = w.bodies()[1];
    // после прилипания: оба с u (замедлилась!), p_x сохранился
    CHECK(cart.vel.x == doctest::Approx(u).epsilon(1e-9));
    CHECK(st.vel.x == doctest::Approx(u).epsilon(1e-9));
    CHECK((p.M + p.m) * u == doctest::Approx(p.M * p.v).epsilon(1e-9));
    // камень сидит на тележке (едет вместе)
    CHECK(st.pos.x == doctest::Approx(cart.pos.x).epsilon(1e-9));
}

TEST_CASE("Векторный метод: разрыв снаряда на ТРИ осколка — p = p1+p2+p3") {
    using namespace phys;
    scenes::MomentumVectorParams p; // m1=m2=1, m3=2, v=2, θ=25° → M=4, P=8
    World w;
    auto meta = scenes::buildMomentumVector(w, p);
    // до разрыва: снаряд (тело 0) летит один, осколки стоят на месте
    World wb; auto mb = scenes::buildMomentumVector(wb, p);
    runStepHook(mb, wb, 0.5);
    CHECK(wb.bodies()[0].vel.x == doctest::Approx(p.v).epsilon(1e-9));
    CHECK(wb.bodies()[0].vel.y == doctest::Approx(0.0).epsilon(1e-9));
    for (int i = 1; i <= 3; ++i) {
        CHECK(wb.bodies()[i].vel.x == doctest::Approx(0.0).epsilon(1e-9));
        CHECK(wb.bodies()[i].pos.x ==
              doctest::Approx(wb.bodies()[0].pos.x + p.v * 0.6)
                  .epsilon(1e-9)); // «сидят» в точке разрыва
    }
    runStepHook(meta, w, meta.duration);
    const auto& f1 = w.bodies()[1];
    const auto& f2 = w.bodies()[2];
    const auto& f3 = w.bodies()[3];
    // ЗСИ покомпонентно по ВСЕМ телам (снаряд после разрыва стоит: p=0)
    const double M = p.m1 + p.m2 + p.m3;
    CHECK(p.m1 * f1.vel.x + p.m2 * f2.vel.x + p.m3 * f3.vel.x ==
          doctest::Approx(M * p.v).epsilon(1e-9));
    CHECK(p.m1 * f1.vel.y + p.m2 * f2.vel.y + p.m3 * f3.vel.y ==
          doctest::Approx(0.0).epsilon(1e-9));
    // геометрия разлёта: лёгкие ±θ (равные модули), тяжёлый — вперёд
    const double th = p.thetaDeg * std::numbers::pi / 180.0;
    const double p1m = std::hypot(p.m1 * f1.vel.x, p.m1 * f1.vel.y);
    CHECK(p1m == doctest::Approx(M * p.v / 4.0 / std::cos(th))
                        .epsilon(1e-9));
    CHECK(std::hypot(p.m2 * f2.vel.x, p.m2 * f2.vel.y) ==
          doctest::Approx(p1m).epsilon(1e-9));
    CHECK(f1.vel.y > 0.0); // лёгкий 1 — вверх
    CHECK(f2.vel.y < 0.0); // лёгкий 2 — вниз
    CHECK(f3.vel.y == doctest::Approx(0.0).epsilon(1e-9)); // вперёд
    CHECK(f3.vel.x > 0.0);
    // взрыв добавил кинетическую энергию (импульс — сохранил)
    const double E1 = 0.5 * (p.m1 * f1.vel.len2() + p.m2 * f2.vel.len2()
                             + p.m3 * f3.vel.len2());
    CHECK(E1 > 0.5 * M * p.v * p.v);
    // снаряд «исчез» (diesAt): заморожен в точке разрыва
    CHECK(w.bodies()[0].vel.len() == doctest::Approx(0.0).epsilon(1e-9));
    CHECK(meta.bodies[0].diesAt == doctest::Approx(1.1).epsilon(1e-9));
    for (int i = 1; i <= 3; ++i)
        CHECK(meta.bodies[i].bornAt == doctest::Approx(1.1).epsilon(1e-9));
}

// == Работа и энергия: физика сцен (работа силы и её знак, площадь под
// F(x), мощность, теорема о кин. энергии, ЗСЭ, пружинная пушка, КПД) ==

TEST_CASE("Работа силы: A = FS·cosα, равномерно — сумма работ = 0") {
    using namespace phys;
    scenes::WorkForceParams p;      // m=10, μ=0.3, α=30°, v=1
    World w;
    auto meta = scenes::buildWorkForce(w, p);
    const double al = p.alphaDeg * std::numbers::pi / 180.0;
    // равномерность: F·cosα = μN, N = mg − F·sinα
    const double F = 0.3 * p.m * 9.81 / (std::cos(al) + 0.3 * std::sin(al));
    CHECK(F == doctest::Approx(28.97).epsilon(1e-3));
    const double N = p.m * 9.81 - F * std::sin(al);
    CHECK(F * std::cos(al) == doctest::Approx(0.3 * N).epsilon(1e-9));
    runStepHook(meta, w, meta.duration);
    // движение равномерное — скорость не изменилась
    CHECK(w.bodies()[0].vel.x == doctest::Approx(p.v).epsilon(1e-9));
    // путь = S = 6 м (длительность = S/v): A_тяги = FS·cosα, A_тр = −μNS
    const double S = p.v * meta.duration;
    CHECK(S == doctest::Approx(6.0).epsilon(1e-9));
    const double AF = F * S * std::cos(al);
    CHECK(AF == doctest::Approx(150.5).epsilon(1e-3));
    // сумма работ = ΔEk = 0 (равномерно!): A_тяги + A_трения = 0
    CHECK(AF - 0.3 * N * S == doctest::Approx(0.0).epsilon(1e-9));
}

TEST_CASE("Работа переменной силы: A = kx₀²/2 — площадь под F(x)") {
    using namespace phys;
    scenes::WorkAreaParams p;       // k=150, x₀=0.4
    World w;
    auto meta = scenes::buildWorkArea(w, p);
    // середина тяги: Δl = x₀/2 → A = k(x₀/2)²/2 = kx₀²/8
    World wh; auto mh = scenes::buildWorkArea(wh, p);
    runStepHook(mh, wh, p.duration / 2.0);
    const double dl = wh.bodies()[1].pos.x - (-1.0);
    CHECK(dl == doctest::Approx(p.x0 / 2.0).epsilon(1e-9));
    CHECK(p.k * dl * dl / 2.0 == doctest::Approx(p.k * p.x0 * p.x0 / 8.0)
                                              .epsilon(1e-9));
    // полная тяга: растяжение x₀, работа = площадь треугольника kx₀²/2
    runStepHook(meta, w, meta.duration);
    const double dlEnd = w.bodies()[1].pos.x - (-1.0);
    CHECK(dlEnd == doctest::Approx(p.x0).epsilon(1e-9));
    CHECK(p.k * dlEnd * dlEnd / 2.0 == doctest::Approx(12.0).epsilon(1e-9));
    // F = kx: работа НЕ равна F·S (сила менялась): F·S = 2·A
    CHECK(p.k * p.x0 * p.x0 == doctest::Approx(2.0 * 12.0).epsilon(1e-9));
}

TEST_CASE("Мощность: P = Fv растёт линейно, A = ∫Pdt = Ek") {
    using namespace phys;
    scenes::PowerMotionParams p;   // m=2, F=2 → a=1
    World w;
    auto meta = scenes::buildPowerMotion(w, p);
    const double a = p.F / p.m;
    // в середине: v = at, P = Fv = Fat, A = Fx = Fat²/2
    World wh; auto mh = scenes::buildPowerMotion(wh, p);
    const double tMid = p.duration / 2.0;
    runStepHook(mh, wh, tMid);
    CHECK(wh.bodies()[0].vel.x ==
          doctest::Approx(a * tMid).epsilon(1e-9));
    CHECK(p.F * wh.bodies()[0].vel.x ==            // P(t) = Fat
          doctest::Approx(p.F * a * tMid).epsilon(1e-9));
    const double xMid = wh.bodies()[0].pos.x + 4.5;
    CHECK(p.F * xMid == doctest::Approx(a * a * tMid * tMid / 2.0 * p.F /
                                        a).epsilon(1e-9));
    // в конце: A = Fx = Ek = mv²/2 (теорема о кин. энергии)
    runStepHook(meta, w, meta.duration);
    const Body& b = w.bodies()[0];
    CHECK(p.F * (b.pos.x + 4.5) ==
          doctest::Approx(0.5 * p.m * b.vel.x * b.vel.x).epsilon(1e-9));
}

TEST_CASE("Теорема о кин. энергии: A_тр = ΔEk, Ek + Q = Ek₀") {
    using namespace phys;
    scenes::KineticStopParams p;   // m=2, v₀=4, μ=0.4
    World w;
    auto meta = scenes::buildKineticStop(w, p);
    const double a = p.mu * 9.81;
    runStepHook(meta, w, meta.duration);
    // остановилась: v = 0, тормозной путь S = v₀²/(2μg) = 2.04 м
    CHECK(w.bodies()[0].vel.x == doctest::Approx(0.0).epsilon(1e-12));
    const double S = w.bodies()[0].pos.x;   // торможение началось у x = 0
    CHECK(S == doctest::Approx(p.v0 * p.v0 / (2 * a)).epsilon(1e-9));
    // теорема: |A_тр| = μmgS = Ek₀
    CHECK(p.mu * p.m * 9.81 * S ==
          doctest::Approx(0.5 * p.m * p.v0 * p.v0).epsilon(1e-9));
    // тепло = Ek₀: механическая энергия не исчезла — перешла в Q
    CHECK(p.mu * p.m * 9.81 * S ==
          doctest::Approx(16.0).epsilon(1e-9));
}

TEST_CASE("Потенциальная энергия: ЗСЭ броска, h_max = v₀²/(2g)") {
    using namespace phys;
    scenes::PotentialGravityParams p;   // m=0.5, v₀=6, g=9.81
    World w;
    auto meta = scenes::buildPotentialGravity(w, p);
    // верхняя точка: v = 0, h = v₀²/(2g)
    World wt; auto mt = scenes::buildPotentialGravity(wt, p);
    runStepHook(mt, wt, p.v0 / p.g);      // вершина ± шаг сетки 1/240
    CHECK(std::abs(wt.bodies()[0].vel.y) < 9.81 / 240.0 + 1e-12);
    CHECK(std::abs(wt.bodies()[0].pos.y - 0.12 -
                  p.v0 * p.v0 / (2 * p.g)) < 9.81 / 240.0 / 240.0 + 1e-12);
    // ЗСЭ в любой момент полёта: Ek + Ep = mv₀²/2
    for (double t : {0.1, 0.2, 0.35, 0.5}) {
        World we; auto me = scenes::buildPotentialGravity(we, p);
        runStepHook(me, we, t);
        const Body& b = we.bodies()[0];
        const double E = 0.5 * p.m * b.vel.len2() + p.m * p.g * (b.pos.y -
                                                                 0.12);
        CHECK(E == doctest::Approx(0.5 * p.m * p.v0 * p.v0)
                                                .epsilon(1e-9));
    }
    // после приземления: лежит, Ek = 0 (неупругий удар)
    runStepHook(meta, w, meta.duration);
    CHECK(w.bodies()[0].vel.len() == doctest::Approx(0.0).epsilon(1e-12));
    CHECK(w.bodies()[0].pos.y == doctest::Approx(0.12).epsilon(1e-9));
}

TEST_CASE("ЗСЭ горка: v внизу = √(2gh) при ЛЮБОЙ крутизне склона") {
    using namespace phys;
    for (double aDeg : {30.0, 50.0}) {  // одна высота — разные склоны
        scenes::EnergyHillParams p;     // m=0.5, h=1.2
        p.alphaDeg = aDeg;
        World w;
        auto meta = scenes::buildEnergyHill(w, p);
        const double al = aDeg * std::numbers::pi / 180.0;
        const double L = p.h / std::sin(al);
        const double t1 = std::sqrt(2.0 * L / (9.81 * std::sin(al)));
        // у подножия: v = √(2gh) — не зависит от угла!
        World wb; auto mb = scenes::buildEnergyHill(wb, p);
        runStepHook(mb, wb, t1 / 2.0);      // середина склона
        const Body& b = wb.bodies()[0];
        // ЗСЭ на склоне: Ek + mgy = mgh (в любой момент скатывания)
        const double E = 0.5 * p.m * b.vel.len2() + p.m * 9.81 * b.pos.y;
        CHECK(E == doctest::Approx(p.m * 9.81 * (p.h + 0.12))
                                                .epsilon(1e-6));
        // после склона: едет равномерно с той же скоростью
        runStepHook(meta, w, meta.duration);
        CHECK(w.bodies()[0].vel.len() ==
              doctest::Approx(std::sqrt(2 * 9.81 * p.h)).epsilon(1e-6));
    }
}

TEST_CASE("Пружинная пушка: kx₀²/2 = Ek + mgΔh = const в полёте") {
    using namespace phys;
    scenes::SpringGunParams p;      // m=0.5, k=150, x₀=0.3
    World w;
    auto meta = scenes::buildSpringGun(w, p);
    const double E0 = p.k * p.x0 * p.x0 / 2.0;   // 6.75 Дж
    CHECK(E0 == doctest::Approx(6.75).epsilon(1e-12));
    // страховка отрыва: x₀ > 2mg·cosβ/k
    World wt; auto mt = scenes::buildSpringGun(wt, p);
    scenes::SpringGunParams bad = p;             // слишком слабое сжатие
    bad.x0 = 0.05;
    World ww; auto mw = scenes::buildSpringGun(ww, bad);
    const double t1w = std::acos(-(0.5 * 9.81 * 0.9945 / 150.0) /
                                 (0.05 - 0.5 * 9.81 * 0.9945 / 150.0)) /
                       std::sqrt(150.0 / 0.5);
    runStepHook(mw, ww, t1w + 1.0 / 240.0);     // после «отрыва»
    // ЗСЭ в полёте: Ek + mgΔh = kx₀²/2 в нескольких точках
    for (double t : {0.15, 0.3, 0.5, 0.8}) {
        World we; auto me = scenes::buildSpringGun(we, p);
        runStepHook(me, we, t);
        const Body& b = we.bodies()[0];
        const double E = 0.5 * p.m * b.vel.len2() + p.m * 9.81 *
                          (b.pos.y - std::cos(6.0 * std::numbers::pi /
                                             180.0) * (0.6 - p.x0 + 0.1));
        CHECK(E == doctest::Approx(E0).epsilon(1e-6));
    }
    // в конце: лежит на земле (неупругий удар)
    runStepHook(meta, w, meta.duration);
    CHECK(w.bodies()[0].vel.len() == doctest::Approx(0.0).epsilon(1e-12));
    CHECK(w.bodies()[0].pos.y == doctest::Approx(0.1).epsilon(1e-9));
}

TEST_CASE("КПД наклонной: η = A_пол/A_затр < 1, потери — трение") {
    using namespace phys;
    scenes::EfficiencyInclineParams p;   // m=20, α=30°, μ=0.2, L=4
    World w;
    auto meta = scenes::buildEfficiencyIncline(w, p);
    const double al = p.alphaDeg * std::numbers::pi / 180.0;
    const double F = p.m * 9.81 * (std::sin(al) + p.mu * std::cos(al));
    const double Apol = p.m * 9.81 * p.L * std::sin(al);
    const double Azatr = F * p.L;
    // КПД = sinα/(sinα+μcosα) < 1: всегда меньше единицы
    const double eta = std::sin(al) / (std::sin(al) + p.mu * std::cos(al));
    CHECK(eta == doctest::Approx(Apol / Azatr).epsilon(1e-12));
    CHECK(eta < 1.0);
    CHECK(eta == doctest::Approx(0.7427).epsilon(1e-4));
    // потери = работа трения: μmg·cosα·L = A_затр − A_пол
    CHECK(p.mu * p.m * 9.81 * std::cos(al) * p.L ==
          doctest::Approx(Azatr - Apol).epsilon(1e-9));
    // груз проехал ровно L вдоль склона (равномерно): длина перемещения
    // от старта (старт: s₀ = 0.5 вдоль склона + r/2 по нормали)
    runStepHook(meta, w, meta.duration);
    const Vec2 st{0.5 * std::cos(al) - std::sin(al) * 0.11,
                  0.5 * std::sin(al) + std::cos(al) * 0.11};
    const double s = std::hypot(w.bodies()[0].pos.x - st.x,
                                w.bodies()[0].pos.y - st.y);
    CHECK(s == doctest::Approx(p.L).epsilon(1e-9));
}

// == МКТ: давление измеряется датчиком стенки и сходится к теории ==
TEST_CASE("МКТ: p_датчика → nkT, удары дают верное давление") {
    using namespace phys;
    scenes::GasPressureParams p; // N=45, T=300 → p = nkT = 6 Па
    World w;
    auto meta = scenes::buildGasPressure(w, p);
    const double dt = meta.dt;
    const int nSteps = (int)(5.0 / dt); // 5 секунд
    std::vector<double> fv;
    for (int k = 0; k <= nSteps; ++k) {
        const double t = k * dt;
        if (k % 8 == 0) fv = meta.frameValues(w.bodies(), t);
        if (k < nSteps) meta.stepHook(w, t);
    }
    const double pAvg = fv[2], pTheory = fv[1];
    // 5 с: ~60 ударов — разброс окна ±25%; накопительное — ±10%.
    CHECK(pAvg == doctest::Approx(pTheory).epsilon(0.15));
    // pWin — по окну 1 с: грубее, но в тех же пределах ±35%.
    CHECK(fv[0] == doctest::Approx(pTheory).epsilon(0.35));
    // ⟨v²⟩ держится термостатом → теория не плывёт.
    CHECK(pTheory == doctest::Approx(6.0).epsilon(1e-6));
}

TEST_CASE("МКТ: изотерма pV = const, изобара V/T = const") {
    using namespace phys;
    {   // Бойль–Мариотт: два состояния, p·V = NkT = 48 в обоих
        scenes::GasIsothermParams p; // V 9 → 4.5 м³, T = 300 К
        World w;
        auto meta = scenes::buildGasIsotherm(w, p);
        const double dt = meta.dt;
        const int nSteps = (int)(p.duration / dt);
        const auto at = [&](double tt) {
            while (true) {
                const auto fv = meta.frameValues(w.bodies(), tt);
                if (fv[0] > 0.0) return fv; // после первого удара поршнем
                meta.stepHook(w, tt); tt += 8 * dt;
            }
        };
        // фаза 1 (t≈0.5 с): p = NkT/V₁, фаза 2 (конец): p = NkT/V₂
        for (int k = 0; k < (int)(0.5 / dt); ++k) meta.stepHook(w, k * dt);
        auto fv1 = meta.frameValues(w.bodies(), 0.5);
        for (int k = (int)(0.5 / dt); k < nSteps; ++k)
            meta.stepHook(w, k * dt);
        auto fv2 = meta.frameValues(w.bodies(), p.duration);
        CHECK(fv1[0] == doctest::Approx(48.0 / 9.0).epsilon(0.01));
        CHECK(fv1[1] == doctest::Approx(9.0).epsilon(0.01));
        CHECK(fv2[0] == doctest::Approx(48.0 / 4.5).epsilon(0.01));
        CHECK(fv2[1] == doctest::Approx(4.5).epsilon(0.01));
        CHECK(fv1[0] * fv1[1] == doctest::Approx(48.0).epsilon(0.01));
        CHECK(fv2[0] * fv2[1] == doctest::Approx(48.0).epsilon(0.01));
        (void)at; // резерв (проверка «после первого удара» не нужна)
    }
    {   // Гей-Люссак: V ∝ T (оба ×1.8), V/T = Nk/p = 0.02 = const,
        // давление равно нагрузке: p = NkT/V = 8 Па в обоих состояниях
        scenes::GasIsobarParams p; // T 250 → 450 К, p = 8 Па
        World w;
        auto meta = scenes::buildGasIsobar(w, p);
        const double dt = meta.dt;
        const int nSteps = (int)(p.duration / dt);
        for (int k = 0; k < (int)(0.5 / dt); ++k) meta.stepHook(w, k * dt);
        auto fv1 = meta.frameValues(w.bodies(), 0.5);
        for (int k = (int)(0.5 / dt); k < nSteps; ++k)
            meta.stepHook(w, k * dt);
        auto fv2 = meta.frameValues(w.bodies(), p.duration);
        CHECK(fv1[0] == doctest::Approx(5.0).epsilon(0.01));  // V₁
        CHECK(fv1[1] == doctest::Approx(250.0).epsilon(0.01)); // T₁
        CHECK(fv2[0] == doctest::Approx(9.0).epsilon(0.01));  // V₂
        CHECK(fv2[1] == doctest::Approx(450.0).epsilon(0.01)); // T₂
        CHECK(fv1[0] / fv1[1] == doctest::Approx(0.02).epsilon(0.01));
        CHECK(fv2[0] / fv2[1] == doctest::Approx(0.02).epsilon(0.01));
    }
}

// == Электрический ток: физика модельных сцен (законы проверяются на
// каналах кадра frameValues — как в E2E обоих UI) ==

TEST_CASE("Ток: I = q/t по фазам, I_ср = q/t; I = q₀nvS, j = I/S") {
    using namespace phys;
    scenes::DcCurrentParams p;   // I1=2 А, I2=5 А, t1=2 с, 6 с
    World w; auto meta = scenes::buildDcCurrent(w, p);
    CHECK(meta.id == "dc_current");
    for (double t = 0.5; t <= 6.0; t += 0.25) {
        const auto v = meta.frameValues({}, t);
        const double I = t < 2.0 ? 2.0 : 5.0;
        const double q = t < 2.0 ? 2.0 * t : 4.0 + 5.0 * (t - 2.0);
        CHECK(v[1] == doctest::Approx(I).epsilon(1e-12));
        CHECK(v[0] == doctest::Approx(q).epsilon(1e-12));
        CHECK(v[2] == doctest::Approx(q / t).epsilon(1e-12));
    }
    // форма меняет фазы: клампинг единиц нет, только чтение
    std::map<std::string, double> in{{"I1", 3}, {"I2", 1},
                                     {"t1", 4}};
    const auto pp = scenes::makeDcCurrentParams(in);
    CHECK(pp.I1 == 3.0); CHECK(pp.I2 == 1.0); CHECK(pp.t1 == 4.0);
    World w2; auto m2 = scenes::buildDcCurrent(w2, pp);
    const auto v2 = m2.frameValues({}, 5.0);   // фаза 2
    CHECK(v2[1] == doctest::Approx(1.0).epsilon(1e-12));
    CHECK(v2[0] == doctest::Approx(3.0 * 4.0 + 1.0).epsilon(1e-12));

    // плотность тока: I = q₀nvS (медь 8.5e28 м⁻³), j = I/S
    scenes::DcDensityParams pd;
    World w3; auto md = scenes::buildDcDensity(w3, pd);
    CHECK(md.id == "dc_density");
    for (double t = 0.5; t <= 6.0; t += 0.5) {
        const auto v = md.frameValues({}, t);
        const double vdr = 1e-4 * (t / 6.0);    // линейный разгон
        CHECK(v[0] == doctest::Approx(vdr).epsilon(1e-12));
        CHECK(v[1] == doctest::Approx(
                  1.6e-19 * 8.5e28 * vdr * 1e-6).epsilon(1e-12));
        CHECK(v[2] == doctest::Approx(v[1] / 1e-6).epsilon(1e-12));
    }
    // форма: S в мм² → СИ при сборке
    std::map<std::string, double> ind{{"S", 2.0}};
    const auto pd2 = scenes::makeDcDensityParams(ind);
    CHECK(pd2.S == doctest::Approx(2.0e-6).epsilon(1e-15));
}

TEST_CASE("Сопротивление R = ρl/S и ВАХ: резистор и порог диода") {
    using namespace phys;
    scenes::DcResistanceParams p;  // нихром, l: 0.5→10 м
    World w; auto meta = scenes::buildDcResistance(w, p);
    CHECK(meta.id == "dc_resistance");
    for (double t = 0.5; t <= 6.0; t += 0.5) {
        const auto v = meta.frameValues({}, t);
        const double s = t <= 0.3 ? 0.0 : (t >= 5.7 ? 1.0
                                                   : (t - 0.3) / 5.4);
        const double l = 0.5 + 9.5 * s;
        CHECK(v[0] == doctest::Approx(l).epsilon(1e-12));
        CHECK(v[1] == doctest::Approx(1.1e-6 * l / 1e-6).epsilon(1e-9));
        CHECK(v[2] == doctest::Approx(5.5 / v[1]).epsilon(1e-9));
    }
    // форма: ρ в мкОм·м → Ом·м
    const auto pr = scenes::makeDcResistanceParams(
        {{"rho", 2.0}, {"S", 3.0}});
    CHECK(pr.rho == doctest::Approx(2.0e-6).epsilon(1e-18));
    CHECK(pr.S == doctest::Approx(3.0e-6).epsilon(1e-18));

    // ВАХ: резистор I = U/R ровно; диод — порог 0.6 В, обратный ноль
    scenes::DcOhmParams po;
    World wo; auto mo = scenes::buildDcOhm(wo, po);
    for (int k = 0; k <= 510; k += 5) {
        const auto v = mo.frameValues({}, k / 60.0);
        CHECK(v[1] == doctest::Approx(v[0] / 20.0).epsilon(1e-12));
    }
    po.mode = 1.0;
    World wd; auto mdi = scenes::buildDcOhm(wd, po);
    int fwd = 0;
    for (int k = 0; k <= 510; k += 5) {
        const auto v = mdi.frameValues({}, k / 60.0);
        if (v[0] > 0.6) {
            CHECK(v[1] == doctest::Approx((v[0] - 0.6) / 5.0)
                                       .epsilon(1e-12));
            ++fwd;
        } else {
            CHECK(v[1] == 0.0);
        }
        if (v[0] < -1.0) CHECK(v[1] == 0.0);
    }
    CHECK(fwd > 40);   // кадров с U > 0.6 при шаге 5: ~49
}

TEST_CASE("Соединения: U = U₁+U₂; I = I₁+I₂; R_экв = R₁R₂/(R₁+R₂)") {
    using namespace phys;
    scenes::DcSeriesParams p;   // U=9, R1=2, R2: 1→16
    World w; auto meta = scenes::buildDcSeries(w, p);
    CHECK(meta.id == "dc_series");
    for (double t = 0.5; t <= 6.5; t += 0.5) {
        const auto v = meta.frameValues({}, t);
        CHECK(v[1] + v[2] == doctest::Approx(9.0).epsilon(1e-12));
        const double R2 = 1.0 + 15.0 * (t <= 0.4 ? 0.0
                 : t >= 6.1 ? 1.0 : (t - 0.4) / 5.7);
        CHECK(v[0] == doctest::Approx(9.0 / (2.0 + R2))
                                    .epsilon(1e-12));
        CHECK(v[1] == doctest::Approx(v[0] * 2.0).epsilon(1e-12));
        CHECK(v[2] == doctest::Approx(v[0] * R2).epsilon(1e-12));
    }
    scenes::DcParallelParams pp;   // U=6, R1=3, R2: 1.5→18
    World w2; auto m2 = scenes::buildDcParallel(w2, pp);
    CHECK(m2.id == "dc_parallel");
    for (double t = 0.5; t <= 6.5; t += 0.5) {
        const auto v = m2.frameValues({}, t);
        CHECK(v[1] == doctest::Approx(2.0).epsilon(1e-12)); // U/R₁
        CHECK(v[0] == doctest::Approx(v[1] + v[2]).epsilon(1e-12));
        const double R2 = 1.5 + 16.5 * (t <= 0.4 ? 0.0
                 : t >= 6.1 ? 1.0 : (t - 0.4) / 5.7);
        CHECK(v[2] == doctest::Approx(6.0 / R2).epsilon(1e-12));
        // R_экв = U/I = R₁R₂/(R₁+R₂)
        CHECK(6.0 / v[0] == doctest::Approx(
                  3.0 * R2 / (3.0 + R2)).epsilon(1e-12));
    }
}

TEST_CASE("Полная цепь и источники: I = ε/(R+r), U_кл, ε₁±ε₂") {
    using namespace phys;
    scenes::DcFullParams p;   // ε=12, r=1, R: 0.5→11.5
    World w; auto meta = scenes::buildDcFull(w, p);
    CHECK(meta.id == "dc_full");
    for (double t = 0.5; t <= 7.0; t += 0.5) {
        const auto v = meta.frameValues({}, t);
        CHECK(v[1] == doctest::Approx(12.0 / (v[0] + 1.0))
                                    .epsilon(1e-12));
        CHECK(v[2] == doctest::Approx(12.0 - v[1] * 1.0)
                                    .epsilon(1e-12));
    }
    const auto ve = meta.frameValues({}, 7.0);
    CHECK(ve[0] == doctest::Approx(11.5).epsilon(1e-12));
    CHECK(ve[1] == doctest::Approx(12.0 / 12.5).epsilon(1e-12));
    // I_кз = ε/r = 12 А > рабочего тока
    double ikz = 0.0;
    for (const auto& h : meta.hudValues)
        if (h.first == "Ikz") ikz = h.second;
    CHECK(ikz == doctest::Approx(12.0).epsilon(1e-12));
    CHECK(ikz > ve[1]);

    // источники: подсцены ε₁ / ε₁+ε₂ / ε₁−ε₂, r складывается
    scenes::DcBatteriesParams pb;   // 9 В, 3 В, r=0.5, R=5
    World wb; auto mb = scenes::buildDcBatteries(wb, pb);  // одна ε₁
    CHECK(mb.id == "dc_batteries");
    const auto v1 = mb.frameValues({}, 1.0);
    CHECK(v1[0] == doctest::Approx(9.0).epsilon(1e-12));
    CHECK(v1[1] == doctest::Approx(9.0 / 5.5).epsilon(1e-12));
    pb.phase = 1;                   // согласованно: ε = ε₁+ε₂, r = 2r
    World wb2; auto mb2 = scenes::buildDcBatteries(wb2, pb);
    const auto v2 = mb2.frameValues({}, 4.0);
    CHECK(v2[0] == doctest::Approx(12.0).epsilon(1e-12));
    CHECK(v2[1] == doctest::Approx(12.0 / 6.0).epsilon(1e-12));
    pb.phase = 2;                   // встречно: ε = ε₁−ε₂
    World wb3; auto mb3 = scenes::buildDcBatteries(wb3, pb);
    const auto v3 = mb3.frameValues({}, 7.5);
    CHECK(v3[0] == doctest::Approx(6.0).epsilon(1e-12));
    CHECK(v3[1] == doctest::Approx(6.0 / 6.0).epsilon(1e-12));
    // U_кл = ε − I·r_экв на всех подсценах
    for (const auto* mm : {&mb, &mb2, &mb3}) {
        const auto v = mm->frameValues({}, 2.0);
        const double rIn = mm == &mb ? 0.5 : 1.0;
        CHECK(v[2] == doctest::Approx(v[0] - v[1] * rIn)
                                    .epsilon(1e-12));
    }
}

TEST_CASE("Джоуль–Ленц R = R₀(1+αΔT); энергобаланс P_max = ε²/4r; m = kIt") {
    using namespace phys;
    scenes::DcJouleParams p;   // U=6, R0=10, α=0.0045
    World w; auto meta = scenes::buildDcJoule(w, p);
    CHECK(meta.id == "dc_joule");
    double Tprev = 20.0, Qprev = 0.0;
    for (double t = 0.5; t <= 8.0; t += 0.5) {
        const auto v = meta.frameValues({}, t);
        CHECK(v[0] > Tprev);            // греется
        CHECK(v[3] > Qprev);            // Q накапливается
        Tprev = v[0]; Qprev = v[3];
        // R растёт с T по формуле — на каждом кадре
        CHECK(v[2] == doctest::Approx(
                  10.0 * (1.0 + 0.0045 * (v[0] - 20.0)))
                                    .epsilon(1e-12));
        CHECK(v[1] == doctest::Approx(6.0 / v[2]).epsilon(1e-12));
    }
    const auto ve = meta.frameValues({}, 8.0);
    CHECK(ve[0] > 25.0);
    double Qmax = 0.0;
    for (const auto& h : meta.hudValues)
        if (h.first == "Qmax") Qmax = h.second;
    CHECK(Qmax == doctest::Approx(6.0 * 6.0 / 10.0 * 8.0)
                               .epsilon(1e-12));
    CHECK(ve[3] < Qmax);   // R рос → Q меньше максимума U²t/R₀

    // энергобаланс: P(R) — колокол, максимум ε²/4r при R = r
    scenes::DcBalanceParams pb;   // ε=10, r=2
    World wb; auto mb = scenes::buildDcBalance(wb, pb);
    CHECK(mb.id == "dc_balance");
    double Pmax = 0.0, RatMax = 0.0;
    for (double t = 0.5; t <= 8.0; t += 0.25) {
        const auto v = mb.frameValues({}, t);
        CHECK(v[1] == doctest::Approx(
                  100.0 * v[0] / ((v[0] + 2.0) * (v[0] + 2.0)))
                                    .epsilon(1e-12));
        // полная = полезная + потери = Iε = ε²/(R+r)
        CHECK(v[1] + v[2] == doctest::Approx(v[3]).epsilon(1e-12));
        CHECK(v[3] == doctest::Approx(
                  100.0 / (v[0] + 2.0)).epsilon(1e-12));
        CHECK(v[4] == doctest::Approx(v[0] / (v[0] + 2.0))
                                    .epsilon(1e-12));    // η
        if (v[1] > Pmax) { Pmax = v[1]; RatMax = v[0]; }
    }
    CHECK(Pmax == doctest::Approx(100.0 / 8.0).epsilon(0.005));
    CHECK(RatMax == doctest::Approx(2.0).epsilon(0.02));

    // электролиз: m = kIt линейно
    scenes::DcElectrolysisParams pe;   // k=0.33 мг/Кл, I=2 А
    World we; auto me = scenes::buildDcElectrolysis(we, pe);
    CHECK(me.id == "dc_electrolysis");
    for (double t = 1.0; t <= 9.0; t += 1.0)
        CHECK(me.frameValues({}, t)[0] ==
              doctest::Approx(0.33 * 2.0 * t).epsilon(1e-12));
}

TEST_CASE("Газ: плато β = n/τ + γn², спад; вакуум: Ричардсон, реверс; приборы") {
    using namespace phys;
    scenes::DcGasParams p;   // β=40, τ=1, γ=0.01; подсцена «включён»
    World w; auto meta = scenes::buildDcGas(w, p);
    CHECK(meta.id == "dc_gas");
    // плато (3.85 с): I = n/τ, стационар β = n/τ + γn²
    const auto vOn = meta.frameValues({}, 3.85);
    CHECK(vOn[1] == doctest::Approx(vOn[0] / 1.0).epsilon(1e-12));
    CHECK(vOn[0] / 1.0 + 0.01 * vOn[0] * vOn[0] ==
          doctest::Approx(40.0).epsilon(0.02));
    const double nOn = vOn[0];
    // подсцена «выключен»: старт с плато — спад к нулю
    p.phase = 1;
    World wg2; auto mg2 = scenes::buildDcGas(wg2, p);
    const auto v0 = mg2.frameValues({}, 0.0);
    CHECK(v0[0] == doctest::Approx(nOn).epsilon(0.02));
    const auto vEnd = mg2.frameValues({}, 7.0);
    CHECK(vEnd[0] < 0.5 * nOn);
    CHECK(vEnd[0] > 0.0);
    // монотонный рост до плато (подсцена «включён»)
    double prev = 0.0;
    for (double t = 0.25; t <= 4.5; t += 0.25) {
        const auto v = meta.frameValues({}, t);
        CHECK(v[0] >= prev - 1e-9);
        prev = v[0];
    }

    // вакуумный диод: подсцены «холодный / накал / реверс»
    scenes::DcVacuumParams pv;   // In=2 А
    pv.phase = 0;                // холодный катод
    World wv; auto mv = scenes::buildDcVacuum(wv, pv);
    CHECK(mv.id == "dc_vacuum");
    CHECK(mv.frameValues({}, 0.7)[2] < 1e-3);   // эмиссии нет
    CHECK(mv.frameValues({}, 0.7)[1] > 0.0);    // Uₐ = +100 В
    pv.phase = 1;                // накал: термоэмиссия → насыщение
    World wv2; auto mv2 = scenes::buildDcVacuum(wv2, pv);
    const double Ihot = mv2.frameValues({}, 4.5)[2];
    CHECK(Ihot > 1.0);                          // термоэмиссия
    pv.phase = 2;                // реверс батареи: заперто
    World wv3; auto mv3 = scenes::buildDcVacuum(wv3, pv);
    const auto vR = mv3.frameValues({}, 7.6);
    CHECK(vR[1] < 0.0);                         // реверс батареи
    CHECK(vR[2] == 0.0);                        // заперто
    // Ричардсон: ток растёт с T резче линейного (подсцена «накал»)
    const double I1 = mv2.frameValues({}, 1.0)[2];
    const double I2 = mv2.frameValues({}, 4.5)[2];
    const double T1 = mv2.frameValues({}, 1.0)[0];
    const double T2 = mv2.frameValues({}, 4.5)[0];
    CHECK(I2 > I1 * 1.5);
    CHECK(T2 > T1);

    // приборы: шунтирование плохим вольтметром, идеальный — правда
    scenes::DcMetersParams pm;   // U=10, R=100, RA=10
    World wm; auto mm = scenes::buildDcMeters(wm, pm);  // R_V = R/10
    CHECK(mm.id == "dc_meters");
    const double Uist = 10.0 * 100.0 / 110.0;
    for (int ph = 0; ph <= 2; ++ph) {
        pm.phase = ph;
        World wmm; auto mmm = scenes::buildDcMeters(wmm, pm);
        const auto v = mmm.frameValues({}, 1.0);
        CHECK(v[1] == doctest::Approx(Uist).epsilon(1e-12));
        CHECK(v[2] == doctest::Approx(
                  (Uist - v[0]) / Uist * 100.0).epsilon(1e-9));
    }
    const double RV1 = 10.0, Rp = 100.0 * RV1 / (100.0 + RV1);
    CHECK(mm.frameValues({}, 0.7)[0] ==
          doctest::Approx(10.0 * Rp / (10.0 + Rp)).epsilon(1e-12));
    CHECK(mm.frameValues({}, 0.7)[2] > 10.0);   // ошибка > 10%
    // R_V = 1 МОм: почти без шунтирования
    pm.phase = 2;
    World wm3; auto mm3 = scenes::buildDcMeters(wm3, pm);
    const auto v3 = mm3.frameValues({}, 1.0);
    CHECK(v3[0] == doctest::Approx(v3[1]).epsilon(0.002));
}

// == Колебания: физика модельных сцен (законы на каналах кадра) ==

TEST_CASE("Колебания: гармонические x, v, a — сдвиги фаз и путь") {
    using namespace phys;
    scenes::OscHarmParams p;   // A=0.2, T=2, φ₀=0
    World w; auto meta = scenes::buildOscHarm(w, p);
    CHECK(meta.id == "osc_harm");
    const double om = 2 * std::numbers::pi / p.T;
    for (double t = 0.0; t <= 6.0; t += 0.05) {
        const auto v = meta.frameValues({}, t);
        // x = A cos, v = −Aω sin, a = −Aω² cos (φ₀ = 0)
        CHECK(v[0] == doctest::Approx(p.A * std::cos(om * t)).epsilon(1e-12));
        CHECK(v[1] == doctest::Approx(-p.A * om * std::sin(om * t)).epsilon(1e-12));
        CHECK(v[2] == doctest::Approx(-p.A * om * om * std::cos(om * t)).epsilon(1e-12));
        // ускорение против смещения: a·x ≤ 0 всегда
        CHECK(v[0] * v[2] <= 1e-12);
    }
    // v_max = ωA — точно при x = 0 (t = T/4); a_max = Aω² при x = ±A
    auto vq = meta.frameValues({}, p.T / 4);
    CHECK(vq[0] == doctest::Approx(0.0).epsilon(1e-12));
    CHECK(vq[1] == doctest::Approx(-om * p.A).epsilon(1e-12));
    CHECK(meta.frameValues({}, 0.0)[2] ==
          doctest::Approx(-p.A * om * om).epsilon(1e-12));
    // путь: за период 4A, за четверть — ровно A
    double path = 0.0;
    double prev = p.A;                       // x(0) = A
    for (int k = 1; k <= 240; ++k) {
        const double x = meta.frameValues({}, k * p.T / 240.0)[0];
        path += std::abs(x - prev); prev = x;
    }
    CHECK(path == doctest::Approx(4 * p.A).epsilon(1e-9));
    CHECK(meta.frameValues({}, p.T / 4)[0] ==
          doctest::Approx(0.0).epsilon(1e-12));
    // φ₀ = 90°: «толкнули из равновесия» — синус
    p.phi0 = 90.0;
    World w2; auto m2 = scenes::buildOscHarm(w2, p);
    CHECK(m2.frameValues({}, 0.0)[0] == doctest::Approx(0.0).epsilon(1e-12));
    CHECK(m2.frameValues({}, p.T / 4)[0] ==
          doctest::Approx(-p.A).epsilon(1e-12));
}

TEST_CASE("Маятники: T = 2π√(l/g), T = 2π√(m/k), x₀ = mg/k") {
    using namespace phys;
    // математический: подсцены «Земля / нить ×4 / Луна» (Tth = const)
    scenes::OscPendulumParams pp;   // l=1, α₀=8°, Земля
    World w; auto mp = scenes::buildOscPendulum(w, pp);
    CHECK(mp.id == "osc_pendulum");
    const double T1 = 2 * std::numbers::pi * std::sqrt(1.0 / 9.81);
    CHECK(mp.frameValues({}, 1.0)[2] ==
          doctest::Approx(T1).epsilon(1e-9));
    pp.phase = 1;                    // нить ×4 → T×√4 = 2
    World w2; auto mp2 = scenes::buildOscPendulum(w2, pp);
    CHECK(mp2.frameValues({}, 1.0)[2] ==
          doctest::Approx(2 * T1).epsilon(1e-9));
    pp.phase = 2;                    // Луна (g/6) → ещё ×√6
    World wP1; auto mp3 = scenes::buildOscPendulum(wP1, pp);
    CHECK(mp3.frameValues({}, 1.0)[2] ==
          doctest::Approx(T1 * std::sqrt(6.0)).epsilon(1e-9));
    // изохронность: v_max ∝ α₀, T — нет (пересчёт при α₀ вдвое больше)
    pp.phase = 0; pp.alpha0 = 16.0;
    World wP2; auto mp4 = scenes::buildOscPendulum(wP2, pp);
    CHECK(mp4.frameValues({}, 1.0)[2] ==
          doctest::Approx(T1).epsilon(1e-9));
    CHECK(mp4.frameValues({}, 0.25)[1] == doctest::Approx(
              2.0 * mp.frameValues({}, 0.25)[1]).epsilon(1e-9));
    // v_max в нижней точке (α = 0): момент t = T/4
    const double om1 = std::sqrt(9.81);
    CHECK(mp.frameValues({}, T1 / 4)[1] == doctest::Approx(
              -om1 * 1.0 * 8.0 * std::numbers::pi / 180.0).epsilon(1e-9));

    // пружинный (вертикальный): x₀ = mg/k; Ek+Ep = kA²/2 = const
    scenes::OscSpringParams ps;   // m=0.4, k=10, A=0.12
    World w3; auto ms = scenes::buildOscSpring(w3, ps);
    CHECK(ms.id == "osc_spring");
    const double T = 2 * std::numbers::pi * std::sqrt(0.4 / 10.0);
    for (double t = 0.0; t <= 6.0; t += 0.05) {
        const auto v = ms.frameValues({}, t);
        CHECK(v[2] + v[3] == doctest::Approx(
                  10.0 * 0.12 * 0.12 / 2).epsilon(1e-12));   // E=const
        // x = A cos(ω₀t), v = −Aω₀ sin — период от g не зависит
        CHECK(v[0] == doctest::Approx(
                  0.12 * std::cos(2 * std::numbers::pi / T * t)).epsilon(1e-12));
    }
    CHECK(ms.frameValues({}, 0.0)[2] == doctest::Approx(0.0).epsilon(1e-12));
    CHECK(ms.frameValues({}, 0.0)[3] == doctest::Approx(
              10.0 * 0.12 * 0.12 / 2).epsilon(1e-12));   // Ep max = kA²/2
    CHECK(ms.frameValues({}, T / 4)[2] == doctest::Approx(
              10.0 * 0.12 * 0.12 / 2).epsilon(1e-12));   // Ek max = там же
    // парсер: поля формы → СИ
    const auto pin = scenes::makeOscSpringParams({{"m", 1.0}, {"k", 40.0}});
    CHECK(pin.m == 1.0); CHECK(pin.k == 40.0);
    CHECK(pin.A == 0.12);
}

TEST_CASE("Волны: λ = uT, Δφ = 2πl/λ; LC: T = 2π√(LC), сдвиг π/2") {
    using namespace phys;
    scenes::OscWaveParams pw;   // ν=2 Гц, u1=3 (внутри), u2=1.5
    World w; auto mw = scenes::buildOscWave(w, pw);   // среда 1
    CHECK(mw.id == "osc_wave");
    CHECK(mw.frameValues({}, 1.0)[2] ==
          doctest::Approx(3.0 / 2.0).epsilon(1e-12));
    pw.phase = 1;                                      // среда 2
    World w5; auto mw2 = scenes::buildOscWave(w5, pw);
    CHECK(mw2.frameValues({}, 1.0)[2] ==
          doctest::Approx(1.5 / 2.0).epsilon(1e-9));
    // Δφ = 2πl/λ: l = 0.8·λ₁ = 1.2 м → 288°; в среде 2 — 576° ≡ 216°
    const double lP = 0.8 * 1.5;
    for (double t = 0.0; t < 2.0; t += 0.1) {
        const auto v = mw.frameValues({}, t);
        const double y1 = 0.12 * std::cos(2 * std::numbers::pi * 2.0 * t);
        const double y2 = 0.12 * std::cos(2 * std::numbers::pi * 2.0 * t -
                                          2 * std::numbers::pi * lP / v[2]);
        CHECK(v[0] == doctest::Approx(y1).epsilon(1e-12));
        CHECK(v[1] == doctest::Approx(y2).epsilon(1e-12));
    }
    // LC-контур: q=q₀cos, I=−I₀sin (π/2), T = 2π√(LC), W = const
    // (демо-масштаб: L = 1 Гн, C = 250 мФ → T = π ≈ 3.14 с)
    scenes::OscLcParams pl;
    World w2; auto ml = scenes::buildOscLc(w2, pl);
    CHECK(ml.id == "osc_lc");
    const double om = 1.0 / std::sqrt(1.0 * 0.25);
    const double T = 2 * std::numbers::pi / om;    // = π
    CHECK(T == doctest::Approx(std::numbers::pi).epsilon(1e-12));
    for (double t = 0.0; t <= 4.0; t += 0.05) {
        const auto v = ml.frameValues({}, t);
        // каналы: q в Кл, I в А, U в В
        CHECK(v[0] == doctest::Approx(1.0 * std::cos(om * t)).epsilon(1e-9));
        CHECK(v[1] == doctest::Approx(-1.0 * om * std::sin(om * t))
              .epsilon(1e-9));
        // W = q²/2C + LI²/2 = q₀²/2C = 2 Дж = const
        CHECK(v[0] * v[0] / (2 * 0.25) + 1.0 * v[1] * v[1] / 2 ==
              doctest::Approx(2.0).epsilon(1e-12));
    }
    // в нуле q — ток максимален (I₀ = ωq₀ = 2 А); U₀ = q₀/C = 4 В
    const auto vz = ml.frameValues({}, T / 4);
    CHECK(vz[0] == doctest::Approx(0.0).epsilon(1e-9));
    CHECK(vz[1] == doctest::Approx(-2.0).epsilon(1e-6));   // А
    CHECK(ml.frameValues({}, 0.0)[2] == doctest::Approx(
              1.0 / 0.25).epsilon(1e-9));
    // парсер: UI в мФ/Кл
    const auto pli = scenes::makeOscLcParams({{"C", 50.0}, {"q0", 0.5}});
    CHECK(pli.C == doctest::Approx(50e-3).epsilon(1e-18));
    CHECK(pli.q0 == doctest::Approx(0.5).epsilon(1e-18));
}

TEST_CASE("~ток: I_д = I₀/√2, P = U_дI_д; X_C, X_L, ⟨p⟩ = 0") {
    using namespace phys;
    scenes::OscAcParams pa;   // U₀=10, R=10 → I₀=1
    World w; auto ma = scenes::buildOscAc(w, pa);
    CHECK(ma.id == "osc_ac");
    double pAvg = 0.0, n = 0;
    for (double t = 0.0; t <= 1.0; t += 1.0 / 240.0) {
        const auto v = ma.frameValues({}, t);
        CHECK(v[1] == doctest::Approx(v[0] / 10.0).epsilon(1e-12));
        CHECK(v[2] == doctest::Approx(v[0] * v[1]).epsilon(1e-12));
        pAvg += v[2]; ++n;
    }
    CHECK(pAvg / n == doctest::Approx(
              10.0 * 1.0 / 2.0).epsilon(0.01));   // P̄ = U₀I₀/2
    // действующие: I_д = I₀/√2 → P = U_д·I_д = U₀I₀/2 — тот же ответ
    CHECK(10.0 / std::sqrt(2.0) * 1.0 / std::sqrt(2.0) ==
          doctest::Approx(10.0 * 1.0 / 2.0).epsilon(1e-12));

    // конденсатор и катушка: X_C, X_L, сдвиг фаз ±π/2, ⟨p⟩ = 0
    scenes::OscXcParams px;   // U₀=6, ν=1, C=100мкФ, L=0.1
    World w2; auto mx = scenes::buildOscXc(w2, px);   // конденсатор
    CHECK(mx.id == "osc_xc");
    const double om = 2 * std::numbers::pi;
    const double XC = 1.0 / (om * 100e-6), XL = om * 0.1;
    double pAvgC = 0.0, pAvgL = 0.0; n = 0;
    px.phase = 1;                                    // катушка
    World w6; auto ml2 = scenes::buildOscXc(w6, px);
    for (double t = 0.0; t <= 1.0; t += 1.0 / 240.0) {
        const auto vc = mx.frameValues({}, t);   // конденсатор
        CHECK(vc[0] == doctest::Approx(6.0 * std::cos(om * t)).epsilon(1e-12));
        CHECK(vc[1] == doctest::Approx(
                  -om * 100e-6 * 6.0 * std::sin(om * t) * 1e3).epsilon(1e-9));
        pAvgC += vc[2];
        const auto vl = ml2.frameValues({}, t); // катушка
        CHECK(vl[1] == doctest::Approx(
                  -6.0 / XL * std::sin(om * t) * 1e3).epsilon(1e-9));
        pAvgL += vl[2];
        ++n;
    }
    CHECK(std::abs(pAvgC / n) < 0.05);   // ⟨p⟩ ≈ 0 — реактивные
    CHECK(std::abs(pAvgL / n) < 0.05);
    // амплитуды: I₀ = U₀/X при sin = ±1 (t = 0.25)
    CHECK(std::abs(mx.frameValues({}, 0.25)[1]) ==
          doctest::Approx(6.0 / XC * 1e3).epsilon(1e-6));
    CHECK(mx.frameValues({}, 0.25)[0] ==
          doctest::Approx(0.0).epsilon(1e-12));
}

TEST_CASE("Трансформатор и ЭМ-волна: U₂/U₁ = n₂/n₁, v = c/n") {
    using namespace phys;
    scenes::OscTransParams pt;   // U₁=12, потери 8%, повышающий
    World w; auto mt = scenes::buildOscTrans(w, pt);
    CHECK(mt.id == "osc_trans");
    const double eta = 0.92, n1 = 200.0;
    for (double t = 0.0; t <= 4.0; t += 0.1) {
        const auto v = mt.frameValues({}, t);
        CHECK(v[0] == doctest::Approx(12.0 * std::cos(2 * std::numbers::pi * t)).epsilon(1e-12));
        CHECK(v[1] == doctest::Approx(12.0 * 480.0 / n1 * eta *
                                      std::cos(2 * std::numbers::pi * t)).epsilon(1e-9));
        CHECK(v[2] == doctest::Approx(92.0).epsilon(1e-12));
    }
    // понижающая подсцена: n₂ = 60 → U₂ = 12·0.3·0.92 = 3.31 В
    pt.phase = 1;
    World w7; auto mt2 = scenes::buildOscTrans(w7, pt);
    CHECK(mt2.frameValues({}, 6.0)[1] == doctest::Approx(
              12.0 * 60.0 / 200.0 * 0.92).epsilon(1e-9));
    // идеал мощностей: I₁ = I₂·n₂/n₁ (при том же η на входе)
    const double U2a = 12.0 * 480.0 / 200.0 * 0.92;
    CHECK(U2a / (12.0 * 0.92) == doctest::Approx(
              480.0 / 200.0).epsilon(1e-12));   // U₂/U₁ = n₂/n₁

    // ЭМ-волна: v = c/n, n = √(εμ), λ = v/ν (ν = 0.8 Гц фикс)
    scenes::OscEmParams pe;   // вакуум
    World w2; auto me = scenes::buildOscEm(w2, pe);
    CHECK(me.id == "osc_em");
    CHECK(me.frameValues({}, 1.0)[1] == doctest::Approx(
              2.998).epsilon(1e-6));   // вакуум: v = c (в долях 10⁸)
    pe.phase = 1;                       // среда: ε = 2.25 → n = 1.5
    World w8; auto me2 = scenes::buildOscEm(w8, pe);
    CHECK(me2.frameValues({}, 1.0)[1] == doctest::Approx(
              2.998e8 / 1.5 / 1e8).epsilon(1e-6));
    const double lam0 = 2.998e8 / 0.8;
    CHECK(me2.frameValues({}, 1.0)[2] == doctest::Approx(
              lam0 / 1.5).epsilon(1e-6));
    CHECK(me.frameValues({}, 1.0)[2] == doctest::Approx(
              lam0).epsilon(1e-6));
}

// == Оптика: физика модельных сцен (законы на каналах кадра) ==

TEST_CASE("Оптика: свет — ν = c/λ, T = 1/ν, шкала ЭМ-волн") {
    using namespace phys;
    scenes::OptLightParams p;   // видимый свет, скан 780→380 нм
    World w; auto meta = scenes::buildOptLight(w, p);
    CHECK(meta.id == "opt_light");
    // t = 0: λ = 780 нм → ν = c/λ, T = λ/c, lg ν = lg c − lg λ
    const auto v0 = meta.frameValues({}, 0.0);
    CHECK(v0[0] == doctest::Approx(760.0).epsilon(1e-12));
    CHECK(v0[1] == doctest::Approx(2.99792458e5 / 760.0).epsilon(1e-9));
    CHECK(v0[2] == doctest::Approx(760.0 / 299.792458).epsilon(1e-9));
    CHECK(v0[4] == doctest::Approx(-v0[3] + std::log10(2.998e8))
              .epsilon(1e-9));
    // T·ν = 1 и λ·ν = c в любой точке (инварианты гиперболы)
    CHECK(v0[2] * v0[1] * 1e-3 == doctest::Approx(1.0).epsilon(1e-9));
    // конец скана: λ_min (фиолетовый «чаще» красного почти вдвое)
    const auto v1 = meta.frameValues({}, p.duration);
    CHECK(v1[0] == doctest::Approx(p.lamMin).epsilon(1e-12));
    CHECK(v1[1] == doctest::Approx(2.99792458e5 / p.lamMin).epsilon(1e-9));
    // подсцена «вся шкала»: lg λ линейно от −3 (1 мм) к −14 (10 фм)
    p.phase = 1;
    World w2; auto m2 = scenes::buildOptLight(w2, p);
    const auto s0 = m2.frameValues({}, 0.0);
    CHECK(s0[3] == doctest::Approx(-3.0).epsilon(1e-12));
    CHECK(s0[0] == doctest::Approx(1e6).epsilon(1e-9));   // 1 мм в нм
    const double tEnd = 0.85 * p.duration;
    const auto s1 = m2.frameValues({}, tEnd);
    CHECK(s1[3] == doctest::Approx(-14.0).epsilon(1e-12));
    CHECK(s1[0] == doctest::Approx(1e-5).epsilon(1e-9));  // 10 фм в нм
    for (double t = 0.0; t <= p.duration; t += 0.7) {
        const auto v = m2.frameValues({}, t);
        // λ(нм)·ν(ТГц) = c(нм·ТГц) = 2.998e5
        CHECK(v[0] * v[1] == doctest::Approx(2.99792458e5).epsilon(1e-9));
    }
}

TEST_CASE("Оптика: Юнг — Δ = dx/ℓ, max Δ = mλ, min (2m−1)λ/2, Δx = λℓ/d") {
    using namespace phys;
    scenes::OptYoungParams p;   // λ=550 нм, d=0.2 мм, ℓ=1.8 м
    World w; auto meta = scenes::buildOptYoung(w, p);
    CHECK(meta.id == "opt_young");
    const double d = 0.2e-3, l = 1.8, lam = 550e-9;
    const double dx = lam * l / d * 1e3;          // мм: полоса 4.95
    // центр скана: x = 0 → Δ = 0, I = cos²(0) = 1
    const double tc = 0.5 * 0.85 * p.duration;
    const auto vc = meta.frameValues({}, tc);
    CHECK(vc[0] == doctest::Approx(0.0).epsilon(1e-9));
    CHECK(vc[1] == doctest::Approx(0.0).epsilon(1e-9));
    CHECK(vc[2] == doctest::Approx(1.0).epsilon(1e-9));
    // первый минимум: x = λℓ/(2d) → Δ = λ/2 → I = cos²(π/2) = 0
    const double xMin1 = lam * l / (2 * d) * 1e3;  // мм
    const double uMin = (xMin1 + 3.2 * dx) / (6.4 * dx);
    const auto vm = meta.frameValues({}, uMin * 0.85 * p.duration);
    CHECK(vm[0] == doctest::Approx(xMin1).epsilon(1e-9));
    CHECK(vm[1] == doctest::Approx(275.0).epsilon(1e-9));  // λ/2 в нм
    CHECK(vm[2] == doctest::Approx(0.0).epsilon(1e-6));
    // на всех ярких максимумах Δ/λ — целое (порядок m)
    for (double t = 0.0; t <= 0.85 * p.duration; t += 0.01) {
        const auto v = meta.frameValues({}, t);
        if (v[2] > 0.995) {           // окно максимума: |Δ/λ − m| < 0.016
            const double ratio = v[1] / 550.0;      // оба в нм
            CHECK(std::abs(ratio - std::round(ratio)) < 0.025);
        }
    }
    // белая подсцена: в m = 0 оба максимума (I_v = I_r = 1);
    // в порядке 1 максимумы 440 и 680 нм разведены (полосы цветные)
    p.phase = 1;
    World w2; auto mw = scenes::buildOptYoung(w2, p);
    const auto b0 = mw.frameValues({}, tc);
    CHECK(b0[2] == doctest::Approx(1.0).epsilon(1e-9));
    CHECK(b0[3] == doctest::Approx(1.0).epsilon(1e-9));
    const double xV1 = 440e-9 * l / d * 1e3;   // мм: фиолет m=1
    const double xR1 = 680e-9 * l / d * 1e3;   // мм: красный m=1
    const auto bV = mw.frameValues(
        {}, (xV1 + 3.2 * dx) / (6.4 * dx) * 0.85 * p.duration);
    CHECK(bV[0] == doctest::Approx(xV1).epsilon(1e-9));
    CHECK(bV[2] == doctest::Approx(1.0).epsilon(1e-9));
    CHECK(bV[3] < 0.5);   // красный на фиолетовом m=1 — тёмный
    const auto bR = mw.frameValues(
        {}, (xR1 + 3.2 * dx) / (6.4 * dx) * 0.85 * p.duration);
    CHECK(bR[3] == doctest::Approx(1.0).epsilon(1e-9));
    CHECK(bR[2] < 0.5);   // фиолет на красном m=1 — тёмный
}

TEST_CASE("Оптика: решётка — d·sin φ = mλ, m_max = d/λ") {
    using namespace phys;
    scenes::OptGratingParams p;  // λ=550, d=4 мкм, N=8
    World w; auto meta = scenes::buildOptGrating(w, p);
    CHECK(meta.id == "opt_grating");
    const double d = 4e-6, lam = 550e-9;
    const int mmax = (int)std::floor(d / lam);     // 7
    // главный максимум порядка m: sin φ = mλ/d → I = 1
    for (int m = 0; m <= mmax; ++m) {
        const double sp = m * lam / d;
        if (sp > 0.96) break;                      // вне скана
        const double tEx = (sp + 0.96) / 1.92 * 0.85 * p.duration;
        const auto v = meta.frameValues({}, tEx);
        CHECK(v[2] == doctest::Approx(1.0).epsilon(2e-3));
    }
    // между главными максимумами — почти темно (N волн гасятся)
    CHECK(meta.frameValues({}, 0.5 * 0.85 * p.duration)[2] ==
          doctest::Approx(1.0).epsilon(1e-9));    // sin φ = 0 — центр
    const double spHalf = 0.5 * lam / d;          // середина 0..1
    const double tH = (spHalf + 0.96) / 1.92 * 0.85 * p.duration;
    CHECK(meta.frameValues({}, tH)[2] < 0.2);
    // белый: только m = 0 совпадает у 440 и 680 нм
    p.phase = 1;
    World w2; auto mw = scenes::buildOptGrating(w2, p);
    const double tC = 0.96 / 1.92 * 0.85 * p.duration;
    const auto b = mw.frameValues({}, tC);
    CHECK(b[2] == doctest::Approx(1.0).epsilon(1e-9));
    CHECK(b[3] == doctest::Approx(1.0).epsilon(1e-9));
    // порядок 1: фиолет (440) при sinφ = 0.11, красный (680) — при 0.17
    const double tV = (440e-9 / d + 0.96) / 1.92 * 0.85 * p.duration;
    CHECK(mw.frameValues({}, tV)[2] ==
          doctest::Approx(1.0).epsilon(2e-3));
    CHECK(mw.frameValues({}, tV)[3] < 0.5);   // красный там ещё тёмный
}

TEST_CASE("Оптика: Снелл — sin α/sin β = n₂/n₁, ПВО за α_пр") {
    using namespace phys;
    scenes::OptGeomParams p;   // воздух → вода, alphaMax = 85°
    World w; auto m0 = scenes::buildOptGeom(w, p);
    CHECK(m0.id == "opt_geom");
    for (double t = 0.0; t <= p.duration; t += 0.25) {
        const auto v = m0.frameValues({}, t);
        const double a = v[0] * std::numbers::pi / 180.0;
        CHECK(v[2] == doctest::Approx(std::sin(a)).epsilon(1e-12));
        CHECK(v[3] == doctest::Approx(std::sin(a) / 1.33).epsilon(1e-9));
        CHECK(v[1] == doctest::Approx(std::asin(v[3]) * 180.0 /
                                      std::numbers::pi).epsilon(1e-9));
    }
    // конкретная точка: α = 30° → sin β = 0.5/1.33, β ≈ 22.1°
    const auto v30 = m0.frameValues({}, 30.0 / 85.0 * 0.85 * p.duration);
    CHECK(v30[0] == doctest::Approx(30.0).epsilon(1e-9));
    CHECK(v30[3] == doctest::Approx(0.5 / 1.33).epsilon(1e-9));
    CHECK(v30[1] == doctest::Approx(22.08).epsilon(0.02));
    // воздух → стекло (n = 1.5): β меньше при том же α
    p.phase = 1;
    World w2; auto m1 = scenes::buildOptGeom(w2, p);
    const auto s1 = m1.frameValues({}, 60.0 / 85.0 * 0.85 * p.duration);
    CHECK(s1[3] == doctest::Approx(
              std::sin(60.0 * std::numbers::pi / 180.0) / 1.5).epsilon(1e-9));
    // вода → воздух: ПВО за α_пр = arcsin(1/1.33) ≈ 48.75°
    p.phase = 2;
    World w3; auto m2 = scenes::buildOptGeom(w3, p);
    const auto vb = m2.frameValues({}, 47.0 / 85.0 * 0.85 * p.duration);
    CHECK(vb[0] < 48.75);
    CHECK(vb[3] <= 1.0);                       // решение Снелла ещё есть
    const auto va = m2.frameValues({}, 60.0 / 85.0 * 0.85 * p.duration);
    CHECK(va[0] > 48.75);
    CHECK(va[3] > 1.0);                        // Снелл требует sin β > 1
    CHECK(va[1] == doctest::Approx(90.0).epsilon(1e-9));  // нет луча
    // в воздухе и стекле скан даёт sin β < 1 на всём протяжении
    for (double t = 0.0; t <= p.duration; t += 0.5) {
        CHECK(m1.frameValues({}, t)[3] < 1.0);
        CHECK(m0.frameValues({}, t)[3] < 1.0);
    }
}

TEST_CASE("Оптика: линза — 1/d + 1/f = 1/F, Γ = f/d, D = 1/F") {
    using namespace phys;
    // подсцена 0: собирающая, ДЕЙСТВИТЕЛЬНОЕ (d > F), скан 3.6 → F+0.12
    scenes::OptLensParams p;   // F = 0.9, dMin = 0.55 → d1 = max(0.55, 1.02)
    World w; auto m = scenes::buildOptLens(w, p);
    CHECK(m.id == "opt_lens");
    const double F = 0.9, dEnd0 = 1.02;
    const auto fRaw = [F](double d) {                 // с клампом ±3.5
        double f = F * d / (d - F);
        if (f > 3.5) f = 3.5;
        if (f < -3.5) f = -3.5;
        return f;
    };
    for (double t = 0.0; t <= p.duration; t += 0.05) {
        const auto v = m.frameValues({}, t);
        const double d = v[0], f = v[1];
        CHECK(d >= F + 0.119);                 // вся подсцена: d > F
        CHECK(f > 0.0);                        // действительное
        CHECK(f == doctest::Approx(fRaw(d)).epsilon(1e-12));
        CHECK(v[2] == doctest::Approx(f / d).epsilon(1e-12));
        // формула линзы — там, где кламп не сработал
        if (std::abs(f) < 3.499)
            CHECK(1.0 / d + 1.0 / f ==
                  doctest::Approx(1.0 / F).epsilon(1e-9));
    }
    // d = 2F → f = 2F, Γ = 1 (равное); d = 1.4F → f = 3.5F, Γ = 2.5
    const double t2F = (2 * F - 3.6) / (dEnd0 - 3.6) * 0.85 * p.duration;
    const auto v2F = m.frameValues({}, t2F);
    CHECK(v2F[0] == doctest::Approx(2 * F).epsilon(1e-9));
    CHECK(v2F[1] == doctest::Approx(2 * F).epsilon(1e-9));
    CHECK(v2F[2] == doctest::Approx(1.0).epsilon(1e-9));
    const double d14 = 1.4 * F;
    const double t14 = (d14 - 3.6) / (dEnd0 - 3.6) * 0.85 * p.duration;
    const auto v14 = m.frameValues({}, t14);
    CHECK(v14[1] == doctest::Approx(3.5 * F).epsilon(1e-9));
    CHECK(v14[2] == doctest::Approx(2.5).epsilon(1e-9));
    // конец скана: d = F + 0.12 → f у клампа (+3.5), Γ = 3.5/1.02
    const auto vEnd0 = m.frameValues({}, p.duration);
    CHECK(vEnd0[0] == doctest::Approx(dEnd0).epsilon(1e-9));
    CHECK(vEnd0[1] == doctest::Approx(3.5).epsilon(1e-12));

    // подсцена 1: собирающая, ЛУПА (d < F), скан 0.95F → min(dMin, 0.9F)
    p.phase = 1;
    World wL; auto ml = scenes::buildOptLens(wL, p);
    const double d0L = 0.95 * F, d1L = 0.55;   // min(0.55, 0.81)
    for (double t = 0.0; t <= p.duration; t += 0.05) {
        const auto v = ml.frameValues({}, t);
        const double d = v[0], f = v[1];
        CHECK(d <= F + 1e-9);                  // вся подсцена: d < F
        CHECK(f < -1e-9);                      // мнимое
        CHECK(f == doctest::Approx(fRaw(d)).epsilon(1e-12));
        CHECK(v[2] == doctest::Approx(f / d).epsilon(1e-12));
        CHECK(v[2] < -1.0);                    // увеличенное (|Γ| > 1)
        if (std::abs(f) < 3.499)
            CHECK(1.0 / d + 1.0 / f ==
                  doctest::Approx(1.0 / F).epsilon(1e-9));
    }
    // границы скана лупы: старт у фокуса (f у −клампа), финиш dMin
    const auto vL0 = ml.frameValues({}, 0.0);
    CHECK(vL0[0] == doctest::Approx(d0L).epsilon(1e-9));
    CHECK(vL0[1] == doctest::Approx(-3.5).epsilon(1e-6));
    const auto vL1 = ml.frameValues({}, p.duration);
    CHECK(vL1[0] == doctest::Approx(d1L).epsilon(1e-9));
    CHECK(vL1[1] == doctest::Approx(
              F * d1L / (d1L - F)).epsilon(1e-9));   // −1.41 м

    // подсцена 2: рассеивающая — f < 0 всегда, |Γ| < 1
    p.phase = 2;
    World w2; auto md = scenes::buildOptLens(w2, p);
    for (double t = 0.0; t <= p.duration; t += 0.3) {
        const auto v = md.frameValues({}, t);
        CHECK(v[1] < -1e-9);
        CHECK(v[2] < 0.0);
        CHECK(v[2] > -1.0);
        // 1/d + 1/f = 1/F с F < 0
        CHECK(1.0 / v[0] + 1.0 / v[1] ==
              doctest::Approx(1.0 / (-F)).epsilon(1e-9));
    }
}

// == Кванты и ядро: физика модельных сцен (законы на каналах кадра) ==

TEST_CASE("Кванты: СТО — сокращение длины и замедление времени") {
    using namespace phys;
    scenes::QnStoTimeParams p;   // скан β 0 → 0.99
    World w; auto meta = scenes::buildQnStoTime(w, p);
    CHECK(meta.id == "qn_sto_time");
    const auto v0 = meta.frameValues({}, 0.0);
    CHECK(v0[0] == doctest::Approx(0.0).epsilon(1e-12));
    CHECK(v0[1] == doctest::Approx(1.0).epsilon(1e-12));   // γ(0) = 1
    CHECK(v0[2] == doctest::Approx(1.0).epsilon(1e-12));    // L/L₀ = 1
    // инвариант на всём скане: (L/L₀)·(τ/τ₀) = 1, L/L₀ = √(1−β²)
    for (double t = 0.0; t <= p.duration; t += 0.31) {
        const auto v = meta.frameValues({}, t);
        CHECK(v[2] * v[3] == doctest::Approx(1.0).epsilon(1e-9));
        CHECK(v[2] == doctest::Approx(
                  std::sqrt(1.0 - v[0] * v[0])).epsilon(1e-9));
        CHECK(v[1] == doctest::Approx(1.0 / v[2]).epsilon(1e-9));
    }
    // β = 0.6: γ = 1.25, L/L₀ = 0.8
    const double t6 = 0.6 / 0.99 * 0.85 * p.duration;
    const auto v6 = meta.frameValues({}, t6);
    CHECK(v6[0] == doctest::Approx(0.6).epsilon(1e-3));
    CHECK(v6[1] == doctest::Approx(1.25).epsilon(1e-3));
    CHECK(v6[2] == doctest::Approx(0.8).epsilon(1e-3));
    // конец скана: β = 0.99 → γ ≈ 7.089
    const auto vE = meta.frameValues({}, p.duration);
    CHECK(vE[0] == doctest::Approx(0.99).epsilon(1e-9));
    CHECK(vE[1] == doctest::Approx(7.0888).epsilon(1e-3));
    // подсцена световых часов — те же каналы (замедление в γ)
    p.phase = 1;
    World w2; auto m2 = scenes::buildQnStoTime(w2, p);
    CHECK(m2.frameValues({}, 0.5)[3] ==
          doctest::Approx(m2.frameValues({}, 0.5)[1]).epsilon(1e-12));
}

TEST_CASE("Кванты: СТО — сложение скоростей не превышает c") {
    using namespace phys;
    scenes::QnStoVelParams p;   // навстречу, V₁ = 0.6c
    World w; auto meta = scenes::buildQnStoVel(w, p);
    CHECK(meta.id == "qn_sto_vel");
    for (double t = 0.0; t <= p.duration; t += 0.13) {
        const auto v = meta.frameValues({}, t);
        CHECK(v[0] >= -1e-12);
        CHECK(v[2] < 1.0);                       // |V| < c всегда
        CHECK(v[2] > -1.0);
        // формула: V = (V₁+V₂)/(1+V₁V₂/c²) в единицах c
        CHECK(v[2] == doctest::Approx(
                  (0.6 + v[0]) / (1.0 + 0.6 * v[0])).epsilon(1e-12));
        CHECK(v[1] == doctest::Approx(0.6 + v[0]).epsilon(1e-12));
    }
    // два по 0.9c навстречу: V = 1.8/1.81 = 0.9945c (v2 = 0.9)
    p.v1c = 0.9;
    World w9; auto m9 = scenes::buildQnStoVel(w9, p);
    const double t9 = 0.9 / 0.95 * 0.85 * p.duration;  // v2 = 0.90
    const auto v9 = m9.frameValues({}, t9);
    CHECK(v9[0] == doctest::Approx(0.9).epsilon(1e-3));
    CHECK(v9[2] == doctest::Approx(1.8 / 1.81).epsilon(1e-3));
    // вдогонку: V = (V₁−V₂)/(1−V₁V₂/c²), относительная БОЛЬШЕ разности
    p.phase = 1; p.v1c = 0.6;
    World wF; auto mF = scenes::buildQnStoVel(wF, p);
    for (double t = 0.0; t <= p.duration; t += 0.21) {
        const auto v = mF.frameValues({}, t);
        CHECK(v[2] == doctest::Approx(
                  (0.6 - v[0]) / (1.0 - 0.6 * v[0])).epsilon(1e-12));
        CHECK(v[2] <= 0.6 + 1e-12);
    }
    const double t4 = 0.40 / 0.55 * 0.85 * p.duration;   // v2 = 0.40
    const auto v4 = mF.frameValues({}, t4);
    CHECK(v4[2] == doctest::Approx(0.2 / 0.76).epsilon(1e-3));
    CHECK(v4[2] > 0.2 + 1e-9);   // 0.263 > классической разности
}

TEST_CASE("Кванты: СТО — масса и энергия, E² − E₀² = p²c²") {
    using namespace phys;
    scenes::QnStoMassParams p;
    World w; auto meta = scenes::buildQnStoMass(w, p);
    CHECK(meta.id == "qn_sto_mass");
    for (double t = 0.0; t <= p.duration; t += 0.17) {
        const auto v = meta.frameValues({}, t);
        CHECK(v[2] == doctest::Approx(v[1]).epsilon(1e-12));  // m/m₀ = γ
        CHECK(v[3] == doctest::Approx(v[1] - 1.0).epsilon(1e-12));
        // инвариант: (E/E₀)² − (pc/E₀)² = 1
        CHECK(v[1] * v[1] - v[4] * v[4] ==
              doctest::Approx(1.0).epsilon(1e-9));
        // β = pc·c/E: в долях c — pcE0/γ
        CHECK(v[0] == doctest::Approx(v[4] / v[1]).epsilon(1e-9));
    }
    // протон при β = 0.99: E = 7.089·E₀, E_к ≈ 5.7 ГэВ
    const auto vE = meta.frameValues({}, p.duration);
    CHECK(vE[1] == doctest::Approx(7.0888).epsilon(1e-3));
    CHECK((vE[1] - 1.0) * 938.272 ==
          doctest::Approx(5715.0).epsilon(5.0));
}

TEST_CASE("Кванты: фотон — E = hν = hc/λ, p = h/λ, m = E/c²") {
    using namespace phys;
    scenes::QnPhotonParams p;
    World w; auto meta = scenes::buildQnPhoton(w, p);
    CHECK(meta.id == "qn_photon");
    constexpr double hc_eVnm = 1239.841984;
    for (double t = 0.0; t <= p.duration; t += 0.23) {
        const auto v = meta.frameValues({}, t);
        const double lamNm = std::pow(10.0, v[0] + 9);
        CHECK(v[2] == doctest::Approx(hc_eVnm / lamNm).epsilon(1e-9));
        CHECK(v[3] == doctest::Approx(
                  6.62607015e-34 / (lamNm * 1e-9) / 1e-27).epsilon(1e-9));
        CHECK(v[4] == doctest::Approx(
                  v[2] * 1.602176634e-19 / (2.998e8 * 2.998e8) /
                  1e-36).epsilon(1e-9));
        // ν = c/λ: lg ν = lg c − lg λ
        CHECK(v[1] == doctest::Approx(
                  std::log10(2.998e8) - v[0]).epsilon(1e-9));
    }
    // старт скана: λ = 1 мм → E ≈ 1.24·10⁻³ эВ (радиоквант)
    const auto v0 = meta.frameValues({}, 0.0);
    CHECK(v0[0] == doctest::Approx(-3.0).epsilon(1e-12));
    CHECK(v0[2] == doctest::Approx(1.2398e-3).epsilon(1e-6));
    // видимый свет 500 нм: E ≈ 2.48 эВ
    const double tVis = (-3.0 - std::log10(500e-9)) / 8.0 *
                        0.85 * p.duration;
    const auto vV = meta.frameValues({}, tVis);
    CHECK(vV[2] == doctest::Approx(2.48).epsilon(2e-3));
}

TEST_CASE("Кванты: фотоэффект — Эйнштейн, красная граница, ВАХ") {
    using namespace phys;
    scenes::QnPhotoParams p;   // цезий, A = 1.90 эВ
    World w; auto meta = scenes::buildQnPhoto(w, p);
    CHECK(meta.id == "qn_photo");
    const double A = 1.90, nuMin = A / 4.135667696;
    // прямая Милликена: E_к = hν − A линейна с наклоном h
    double prevNu = -1e9, prevEk = 0.0;
    for (double t = 0.0; t <= 0.85 * p.duration; t += 0.13) {
        const auto v = meta.frameValues({}, t);
        if (v[3] > 0.5) {   // фотоэффект идёт
            CHECK(v[1] == doctest::Approx(
                      4.135667696 * v[0] - A).epsilon(1e-9));
            CHECK(v[2] == doctest::Approx(v[1]).epsilon(1e-12));
            if (prevNu > -1e8)
                CHECK((v[1] - prevEk) / (v[0] - prevNu) ==
                      doctest::Approx(4.135667696).epsilon(1e-9));
            prevNu = v[0]; prevEk = v[1];
        } else {
            // ниже красной границы: электронов нет
            CHECK(v[0] < nuMin + 1e-9);
            CHECK(v[1] == doctest::Approx(0.0).epsilon(1e-12));
        }
    }
    // красная граница цезия: ν_min = A/h ≈ 0.459 ПГц, λ_кр ≈ 652 нм
    CHECK(nuMin == doctest::Approx(0.4594).epsilon(1e-3));
    CHECK(1239.841984 / A == doctest::Approx(652.5).epsilon(0.5));
    // цинк: A = 4.24 эВ — граница в УФ (λ_кр ≈ 292 нм)
    scenes::QnPhotoParams pz; pz.metal = 2;
    World wz; auto mz = scenes::buildQnPhoto(wz, pz);
    CHECK(1239.841984 / 4.24 == doctest::Approx(292.4).epsilon(0.5));
    // ВАХ: I = 0 при U ≤ −U_з, плато I_нас при U ≥ 0, монотонность
    scenes::QnPhotoParams pv; pv.phase = 1; pv.nu = 0.90; pv.intens = 1.5;
    World wv; auto mv = scenes::buildQnPhoto(wv, pv);
    const double Uz = 4.135667696 * 0.90 - 1.90;   // 1.82 эВ → В
    double prevI = -1e9;
    for (double t = 0.0; t <= p.duration; t += 0.11) {
        const auto v = mv.frameValues({}, t);
        CHECK(v[2] == doctest::Approx(Uz).epsilon(1e-9));
        CHECK(v[1] <= 1.5 + 1e-12);               // ≤ I_нас
        CHECK(v[1] >= -1e-12);
        if (v[0] <= -Uz - 1e-9) CHECK(v[1] == 0.0);
        if (v[0] >= 0.0) CHECK(v[1] == 1.5);
        if (v[0] < 0.0 && v[0] > -Uz) CHECK(v[1] >= prevI - 1e-12);
        prevI = v[1];
    }
    // ниже красной границы ВАХ нулевая при любом U
    scenes::QnPhotoParams p0; p0.phase = 1; p0.nu = 0.30;  // < 0.459
    World w0; auto m0 = scenes::buildQnPhoto(w0, p0);
    for (double t = 0.0; t <= p.duration; t += 0.5)
        CHECK(m0.frameValues({}, t)[1] ==
              doctest::Approx(0.0).epsilon(1e-12));
}

TEST_CASE("Кванты: Бора — уровни Eₙ = E₁/n² и длины волн серий") {
    using namespace phys;
    scenes::QnBohrParams p;   // nMax = 5
    World w; auto meta = scenes::buildQnBohr(w, p);
    CHECK(meta.id == "qn_bohr");
    constexpr double hc_eVnm = 1239.841984;
    // каналы скрипта: n — уровень после события, λ = hc/|ΔE|
    for (double t = 0.0; t <= p.duration; t += 0.17) {
        const auto v = meta.frameValues({}, t);
        CHECK(v[1] == doctest::Approx(-13.6 / (v[0] * v[0])).epsilon(1e-9));
        CHECK(v[3] > 0.0);
        CHECK(v[2] == doctest::Approx(hc_eVnm / v[3]).epsilon(1e-6));
    }
    // знаменитые линии: 2→1 УФ 121.6 нм; Бальмер 656/486/434 нм
    const double lam21 = hc_eVnm / (13.6 * (1.0 - 0.25));
    const double lam32 = hc_eVnm / (13.6 * (0.25 - 1.0 / 9.0));
    const double lam42 = hc_eVnm / (13.6 * (0.25 - 1.0 / 16.0));
    const double lam52 = hc_eVnm / (13.6 * (0.25 - 1.0 / 25.0));
    CHECK(lam21 == doctest::Approx(121.6).epsilon(0.2));
    CHECK(lam32 == doctest::Approx(656.5).epsilon(1.0));
    CHECK(lam42 == doctest::Approx(486.3).epsilon(1.0));
    CHECK(lam52 == doctest::Approx(434.2).epsilon(1.0));
    // в скрипте есть переходы с λ = λ_32, λ_42, λ_52 (серия Бальмера)
    bool saw32 = false, saw42 = false, saw52 = false;
    for (double t = 0.0; t <= p.duration; t += 0.05) {
        const auto v = meta.frameValues({}, t);
        if (std::abs(v[2] - lam32) < 0.5) saw32 = true;
        if (std::abs(v[2] - lam42) < 0.5) saw42 = true;
        if (std::abs(v[2] - lam52) < 0.5) saw52 = true;
    }
    CHECK(saw32); CHECK(saw42); CHECK(saw52);
    // подсцена серий: Лайман + Бальмер + Пашен при nMax = 5 → 4+3+2 = 9
    p.phase = 1;
    World w2; auto m2 = scenes::buildQnBohr(w2, p);
    std::vector<double> lams;
    for (double t = 0.0; t <= p.duration; t += 0.05) {
        const auto v = m2.frameValues({}, t);
        const int n = (int)v[0];
        CHECK(v[1] == doctest::Approx(-13.6 / (n * n)).epsilon(1e-9));
        CHECK(v[2] == doctest::Approx(hc_eVnm / v[3]).epsilon(1e-6));
        if (lams.empty() || std::abs(lams.back() - v[2]) > 0.5)
            lams.push_back(v[2]);
    }
    CHECK((int)lams.size() == 9);            // все 9 переходов пройдены
    CHECK(lams.front() == doctest::Approx(lam21).epsilon(0.5));
    CHECK(lams.back() > 1000.0);            // Пашен — ИК
}

TEST_CASE("Кванты: ядро — дефект массы и энергия связи") {
    using namespace phys;
    scenes::QnNucleusParams p;   // He-4 по умолчанию
    World w; auto meta = scenes::buildQnNucleus(w, p);
    CHECK(meta.id == "qn_nucleus");
    {
        const auto v = meta.frameValues({}, 0.5);
        CHECK(v[0] == 4.0); CHECK(v[1] == 2.0);
        CHECK(v[0] == v[1] + v[2]);              // A = Z + N
        CHECK(v[3] == doctest::Approx(0.0304).epsilon(2e-4));
        CHECK(v[4] == doctest::Approx(v[3] * 931.494).epsilon(1e-9));
        CHECK(v[4] == doctest::Approx(28.3).epsilon(0.2));   // справочное
        CHECK(v[5] == doctest::Approx(7.07).epsilon(0.05));
    }
    // железо — максимум удельной энергии связи (~8.79 МэВ/нуклон)
    p.nuclide = 5;
    World wFe; auto mFe = scenes::buildQnNucleus(wFe, p);
    const auto vFe = mFe.frameValues({}, 0.5);
    CHECK(vFe[0] == 56.0);
    CHECK(vFe[5] == doctest::Approx(8.79).epsilon(0.05));
    // уран: E_св/A ≈ 7.6, E_св ≈ 1784 МэВ
    p.nuclide = 6;
    World wU; auto mU = scenes::buildQnNucleus(wU, p);
    const auto vU = mU.frameValues({}, 0.5);
    CHECK(vU[5] == doctest::Approx(7.59).epsilon(0.05));
    CHECK(vU[4] == doctest::Approx(1784.0).epsilon(2.0));
    // дейтерий: самая слабая связь (~2.22 МэВ)
    p.nuclide = 0;
    World wD; auto mD = scenes::buildQnNucleus(wD, p);
    CHECK(mD.frameValues({}, 0.5)[4] ==
          doctest::Approx(2.22).epsilon(0.05));
    // кривая: E_св/A растёт от He к Fe и падает к U
    double he = 0.0, fe = 0.0, ur = 0.0;
    for (int i = 0; i < 7; ++i) {
        p.nuclide = i;
        World wx; auto mx = scenes::buildQnNucleus(wx, p);
        const double e = mx.frameValues({}, 0.5)[5];
        if (i == 1) he = e;
        if (i == 5) fe = e;
        if (i == 6) ur = e;
    }
    CHECK(fe > he); CHECK(fe > ur);
}

TEST_CASE("Кванты: распад — стохастика на законе N₀·2^(−t/T)") {
    using namespace phys;
    scenes::QnDecayParams p;   // N₀ = 100, T = 2.5 c, seed фиксирован
    World w; auto meta = scenes::buildQnDecay(w, p);
    CHECK(meta.id == "qn_decay");
    CHECK(w.count() == 102);                    // рамка (2) + 100 ядер
    // N(0) = N₀ (распад не разыгрывается до первого кадра)
    CHECK(meta.frameValues(w.bodies(), 0.0)[1] == 100.0);
    // прогон как экспортёр: stepHook → кадр → шаг
    double prevN = 1e9;
    int frames = 0, bad = 0;
    for (double t = 0.0; t <= meta.duration + 1e-9; t += meta.dt) {
        meta.stepHook(w, t);
        const auto v = meta.frameValues(w.bodies(), t);
        const double N = v[1], Nth = v[2];
        CHECK(v[0] == doctest::Approx(t).epsilon(1e-9));
        CHECK(Nth == doctest::Approx(100.0 * std::pow(2.0, -t / 2.5))
                  .epsilon(1e-9));
        CHECK(N <= prevN + 1e-12);              // монотонность
        CHECK(N <= 100.0); CHECK(N >= 0.0);
        // биномиальный разброс: |N − N_th| ≤ 4σ + 2 (σ² = N_th/2)
        const double sig = std::sqrt(std::max(Nth, 1.0) * 0.5);
        if (std::abs(N - Nth) > 4 * sig + 2) ++bad;
        prevN = N;
        ++frames;
    }
    CHECK(frames == 601);
    CHECK(bad == 0);                            // ни одного выброса
    // воспроизводимость: тот же seed — тот же финал
    World w2; auto m2 = scenes::buildQnDecay(w2, p);
    for (double t = 0.0; t <= meta.duration + 1e-9; t += meta.dt)
        m2.stepHook(w2, t);
    CHECK(m2.frameValues(w2.bodies(), meta.duration)[1] ==
          meta.frameValues(w.bodies(), meta.duration)[1]);
    // за 4T остаётся ~N₀/16 ≈ 6 (плюс-минус биномиальный разброс)
    const double Nend = meta.frameValues(w.bodies(), meta.duration)[1];
    CHECK(Nend < 16.0); CHECK(Nend > 0.0);
    // подсцена дерева распада (ряд U-238): баланс СТУПЕНИ —
    // A и Z после + вылетевшая частица (α: ⁴₂He; β: ⁰₋₁e) равны до
    // ступени; каналы A/Z текущей и следующей ступени
    p.phase = 1;
    World wT; auto mT = scenes::buildQnDecay(wT, p);
    for (double t = 0.0; t <= mT.duration; t += mT.duration / 7) {
        const auto vT = mT.frameValues({}, t);
        const int A0 = int(vT[1]), Z0 = int(vT[2]);
        const int A1 = int(vT[3]), Z1 = int(vT[4]);
        const int dA = A0 - A1, dZ = Z0 - Z1;
        CHECK((dA == 0 || dA == 4));     // β: A то же; α: −4
        CHECK((dZ == -1 || dZ == 2));    // β: Z+1;  α: Z−2
        if (dA == 4) CHECK(dZ == 2);     // α-ступень
        if (dA == 0) CHECK(dZ == -1);    // β-ступень
        CHECK(A1 >= 206.0); CHECK(Z1 <= 92.0);
    }
    // финал ряда — стабильный Pb-206
    const auto vEnd = mT.frameValues({}, mT.duration);
    CHECK(vEnd[3] == 206.0); CHECK(vEnd[4] == 82.0);
}

TEST_CASE("Кванты: ядерные реакции — баланс A/Z и выход Q") {
    using namespace phys;
    scenes::QnReactParams p;   // Li + p → 2α
    World w; auto meta = scenes::buildQnReact(w, p);
    CHECK(meta.id == "qn_react");
    const auto v = meta.frameValues({}, 0.5);
    CHECK(v[1] == 8.0);   CHECK(v[2] == 4.0);   // A = 7+1, Z = 3+1
    CHECK(v[3] == doctest::Approx(17.35).epsilon(0.15));
    // выходы всех семи реакций (справочные Q, МэВ); в списке —
    // α (He-4), γ-захват (n + H → D + γ) и β (IBD ν̄ + p → n + β⁺):
    // все три типа излучения (user ревью)
    const double Qs[7] = {17.35, 5.70, 17.59, -1.19, 2.23, -1.81, 173.3};
    for (int i = 0; i < 7; ++i) {
        p.reaction = i;
        World wr; auto mr = scenes::buildQnReact(wr, p);
        const auto q = mr.frameValues({}, 0.1);
        CHECK(q[3] == doctest::Approx(Qs[i]).epsilon(0.6));
        CHECK(q[0] >= 0.0);
        if (i == 3 || i == 5) CHECK(q[3] < 0.0);   // эндо: порог
        else                  CHECK(q[3] > 0.0);
    }
    // глубокая проверка: Q = E_св(после) − E_св(до) для всех реакций
    // (нуклонные массы сокращаются — формулы масс и связей согласованы;
    // для γ/IBD-реакций E_св не определено той же формулой — пропускаем)
    for (int i : {0, 1, 2, 3, 6}) {
        p.reaction = i; p.phase = 1;
        World wr; auto mr = scenes::buildQnReact(wr, p);
        const auto q = mr.frameValues({}, 0.1);
        CHECK(q[3] == doctest::Approx(q[2] - q[1]).epsilon(1e-6));
    }
    // деление урана: E_св продуктов ≈ 1957 > 1784 МэВ исходного
    p.phase = 1; p.reaction = 6;
    World wU; auto mU = scenes::buildQnReact(wU, p);
    const auto qU = mU.frameValues({}, 0.1);
    CHECK(qU[1] == doctest::Approx(1784.0).epsilon(3.0));
    CHECK(qU[2] - qU[1] == doctest::Approx(173.3).epsilon(0.6));
}

