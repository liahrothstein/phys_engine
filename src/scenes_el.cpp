// phys_engine: сборки сцен раздела «Электростатика» — по конспекту
// educon.by (Электростатика) взято ВСЁ, что симулируется этой
// моделью: закон Кулона (с диэлектриком ε, 3-й закон Ньютона для
// пары зарядов), сохранение и квантование заряда при контакте
// проводников (электроны переносятся ПО ОДНОМУ: q = Ne) и
// заземление, напряжённость и принцип суперпозиции (пробный заряд
// в поле диполя: E = E₁ + E₂), движение заряда в однородном поле
// плоского конденсатора (E = U/d, работа A = qU, парабола),
// энергия заряжения конденсатора (W = q²/2C = qU/2 = CU²/2 —
// площадь под U(q)), соединения конденсаторов (параллельно/
// последовательно, C_экв и распределение q и U) и проводящая сфера
// (внутри E = 0, заряд — на поверхности, φ = kq/R внутри, снаружи —
// поле точечного заряда). НЕ симулируется здесь: силовые линии как
// материальные объекты (поле рисуется стрелками в UI), заземление
// Земли как резервуара — модель (заряд утекает до нуля).
//
// Две группы сцен:
//  - ДИНАМИЧЕСКИЕ (coulomb, field, uniform, sphere): настоящие
//    тела-заряды, кулоновские силы интегрируются в stepHook
//    (полу-неявный Эйлер, 240 Гц); графики — измерения с траектории.
//  - МОДЕЛЬНЫЕ (contact, energy, battery): заряды переносятся по
//    правилам (по одному электрону / по dq), вся физика — точные
//    формулы в frameValues; графики — «как в теории».
#include "phys/scenes.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace phys::scenes {
namespace {

// Значение ключа карты или дефолт.
inline double get(const std::map<std::string, double>& in,
                  const char* name, double def) {
    const auto it = in.find(name);
    return it == in.end() ? def : it->second;
}

constexpr double kElK = 9.0e9;   // k = 1/(4πε₀), Н·м²/Кл²
// смягчение кулоновского поля вблизи точечных зарядов (численная
// устойчивость: без него шаг 1/240 с не переживает пролёт близко)
constexpr double kSoft = 0.02;

// Маркер-декорация (как addBlock в scenes_td.cpp: тело без физики,
// позиция нужна только для рамки вида / рисунка UI).
inline void addMarker(World& w, SceneMeta& meta, Vec2 pos,
                      const char* label = "") {
    Body b;
    b.setMass(1.0);
    b.pos = pos;
    b.radius = 0.0;
    w.addBody(b);
    meta.bodies.push_back({label, 1.0, 0.01, true, "", "", "", false,
                           "block", 0.0});
}

} // namespace

// ===================== Закон Кулона =====================
// Два ОДНОИМЁННЫХ заряда (оба подвижные, равные массы): разлетаются,
// F = k·q₁·q₂/(ε·r²). Ключевые наблюдения: силы на заряды РАВНЫ и
// противонаправлены (3-й закон Ньютона — ЦМ стоит), F падает как
// 1/r², в среде с ε сила в ε раз меньше. Панель: измеренный путь на
// графике F(r) против пунктира-теории 1/r².
SceneMeta buildElCoulomb(World& w, const ElCoulombParams& p) {
    const double q1 = p.q1 * 1e-6, q2 = p.q2 * 1e-6,
                 m = p.m / 1000.0, eps = p.eps;
    // длительность — до вылета за кадр (пред-прогон теми же
    // формулами: шаг в builder и stepHook обязан совпадать)
    double x1 = 1.7, x2 = 3.1, v1 = 0.0, v2 = 0.0, tSim = 0.0;
    const double dt = 1.0 / 240.0;
    while (tSim < 8.0 && x1 > 0.15 && x2 < 4.65) {
        const double r2 = (x2 - x1) * (x2 - x1) + kSoft;
        const double F = kElK * q1 * q2 / (eps * r2);
        v1 -= F / m * dt; v2 += F / m * dt;
        x1 += v1 * dt;    x2 += v2 * dt;
        // разноимённые притягиваются: контакт → упругий обмен
        if (x2 - x1 < 0.20) {
            const double push = (0.20 - (x2 - x1)) * 0.5;
            x1 -= push; x2 += push;
            std::swap(v1, v2);
        }
        tSim += dt;
    }
    const double dur = p.duration > 0.0 ? p.duration
                                         : std::min(8.0, tSim + 0.4);

    SceneMeta meta;
    meta.id = "el_coulomb";
    meta.section = "el";
    meta.title = "Закон Кулона: F = kq₁q₂/(εr²)";
    char sub[190];
    std::snprintf(sub, sizeof(sub),
                  "q₁ = %.0f мкКл, q₂ = %.0f мкКл, m = %.0f г, ε = %.0f · "
                  "F₀ = %.2f Н при r₀ = 1.4 м · пада F ~ 1/r²",
                  p.q1, p.q2, p.m, p.eps,
                  kElK * q1 * q2 / (eps * (1.4 * 1.4 + kSoft)));
    meta.subtitle = sub;
    meta.notes = "Оба заряда подвижны и равной массы: силы на них "
                 "всегда РАВНЫ и противонаправлены (3-й закон Ньютона) "
                 "— центр масс стоит на месте, скорости растут "
                 "симметрично. Смотри панель: измеренная точка идёт "
                 "точно по пунктиру F = kq₁q₂/(εr²) — квадрат расстояния "
                 "в знаменателе. Поменяй ε (диэлектрик): сила падает в "
                 "ε раз при том же r. ЗНАКИ: поставь q₂ < 0 — "
                 "разноимённые ПРИТЯГИВАЮТСЯ (шары столкнутся и "
                 "разлетятся упруго — качели); q₁ < 0 и q₂ < 0 — "
                 "одноимённые минусовые, тоже отталкиваются: знак "
                 "силы даёт ПРОИЗВЕДЕНИЕ q₁q₂.";
    meta.theory = "Закон Кулона (1785): сила взаимодействия точечных "
                  "зарядов прямо пропорциональна произведению их "
                  "модулей и обратно пропорциональна квадрату "
                  "расстояния: F = k|q₁||q₂|/(εr²), k = 1/(4πε₀) = "
                  "9·10⁹ Н·м²/Кл². Сила направлена вдоль прямой, "
                  "соединяющей заряды. Диэлектрическая проницаемость ε "
                  "показывает, во сколько раз сила в среде меньше, "
                  "чем в вакууме: ε = F_вак/F_среда. Заряд любого тела "
                  "кратен элементарному: q = Ne, e = 1.6·10⁻¹⁹ Кл.";
    meta.formulas = {
        {"F = kq₁q₂/(εr²)", "закон Кулона: 1/r²"},
        {"k = 1/(4πε₀)", "ε₀ = 8.85·10⁻¹² Кл²/(Н·м²)"},
        {"ε = F_вак/F_среда", "во сколько раз слабее в среде"},
        {"q = Ne", "квантование заряда"},
    };
    meta.integrator = "Эйлер полу-неявный (240 Гц)";
    meta.dt = dt;
    meta.duration = dur;
    meta.sampleEvery = 2;
    for (int k = 0; k < 2; ++k) {
        Body b;
        b.setMass(m);
        b.radius = 0.10;
        b.pos = {k ? 3.1 : 1.7, 1.6};
        b.vel = {0.0, 0.0};
        w.addBody(b);
        const bool pos = k ? (q2 >= 0.0) : (q1 >= 0.0);
        const char* col = pos ? "#ff7b72" : "#5aa8e8";
        meta.bodies.push_back({k ? "q₂" : "q₁", m, 0.10, false,
                               col, col, "#ffd166", false,
                               "ball", 0.0});
    }
    // Энергия при притяжении: смягчённое ядро (s = 0.02) жёсткое —
    // шаг 1/240 качает энергию на каждом соударении, размах расходится.
    // Лечение — ЯКОРИ ПО ФАЗАМ цикла (по одному срабатыванию за цикл):
    // (1) контакт: скорость ТОЧНО по U(r_max) − U(0.2);
    // (2) выход из жёсткой зоны (r > 0.5): точная скорость от U(r_max);
    // (3) апоцентр (v ≈ 0): r_max и v = 0. Интегрируется только
    // «плавный» участок 0.5..r_max — там энергии хватает с запасом.
    meta.stepHook = [q1, q2, m, eps, rMax = 1.4,
                     launched = false, outbound = false](
                        World& world, double) mutable {
        Body& a = world.body(0);
        Body& b = world.body(1);
        const double dt = 1.0 / 240.0;
        // подшаги всегда: у полу-неявного Эйлера односторонняя
        // ошибка транзита ~0.003 Дж за пролёт 0.5..1.4 м — с 16
        // подшагами она падает в 16 раз (амплитуда стабильна)
        const int nSub = 16;
        const double d = dt / nSub;
        const double sq = std::sqrt(kSoft);
        const auto U = [&](double r) {
            return kElK * q1 * q2 / (eps * sq) *
                   (1.5707963 - std::atan(r / sq));
        };
        for (int i = 0; i < nSub; i++) {
            const double dx = b.pos.x - a.pos.x, dy = b.pos.y - a.pos.y;
            const double r2 = dx * dx + dy * dy + kSoft;
            const double F = kElK * q1 * q2 / (eps * r2);
            const double sF = F / std::sqrt(r2);  // (dx,dy)/r · F
            for (int k = 0; k < 2; ++k) {
                const double sg = k ? 1.0 : -1.0;  // силы встречны
                Body& mv = k ? b : a;
                mv.vel.x += sg * dx * sF / m * d;
                mv.vel.y += sg * dy * sF / m * d;
                mv.pos.x += mv.vel.x * d;
                mv.pos.y += mv.vel.y * d;
            }
            const double dx2 = b.pos.x - a.pos.x,
                         dy2 = b.pos.y - a.pos.y;
            const double rc = std::hypot(dx2, dy2);
            if (rc < 1e-9) continue;
            const double nx = dx2 / rc, ny = dy2 / rc;
            const double vrel = (b.vel.x - a.vel.x) * nx +
                                (b.vel.y - a.vel.y) * ny;
            if (q1 * q2 < 0.0) {   // только разноимённые касаются
                // (1) контакт: развод на 0.20 + скорость по энергии
                if (rc < 0.20 && vrel < 0.0) {
                    const double push = (0.20 - rc) * 0.5;
                    a.pos.x -= nx * push; a.pos.y -= ny * push;
                    b.pos.x += nx * push; b.pos.y += ny * push;
                    if (rMax > 0.25) {
                        const double v = std::sqrt(std::max(
                            0.0, (U(rMax) - U(0.20)) / m));
                        a.vel.x = -nx * v; a.vel.y = -ny * v;
                        b.vel.x = nx * v;   b.vel.y = ny * v;
                    } else {        // запасной: обмен (в 1D точен)
                        const double va = a.vel.x * nx + a.vel.y * ny,
                                     vb = b.vel.x * nx + b.vel.y * ny;
                        a.vel.x += (vb - va) * nx;
                        a.vel.y += (vb - va) * ny;
                        b.vel.x += (va - vb) * nx;
                        b.vel.y += (va - vb) * ny;
                    }
                    launched = true;
                }
                // (2) выход из жёсткой зоны: точная скорость
                if (launched && rc > 0.5) {
                    launched = false;
                    const double v = std::sqrt(std::max(
                        0.0, (U(rMax) - U(rc)) / m));
                    a.vel.x = -nx * v; a.vel.y = -ny * v;
                    b.vel.x = nx * v;   b.vel.y = ny * v;
                    outbound = true;
                }
                // (3) апоцентр (после выхода, v ≈ 0): обнуляем v, но
                // r_max НЕ трогаем — энергия выхода (2) уже ТОЧНО
                // U(r_max), подъём чуть перекатывается через верх
                // (односторонняя ошибка транзита), а якорь скорости
                // на следующем отскоке снова вернёт прежний размах
                if (outbound && rc > 0.7 &&
                    std::abs(a.vel.x) + std::abs(a.vel.y) +
                            std::abs(b.vel.x) + std::abs(b.vel.y) <
                        0.06) {
                    a.vel.x = a.vel.y = b.vel.x = b.vel.y = 0.0;
                    outbound = false;
                }
            }
        }
    };
    meta.frameLabels = {"r", "F", "v1", "v2"};
    meta.frameValues = [q1, q2, eps](const std::vector<Body>& bs,
                                      double) {
        const double dx = bs[1].pos.x - bs[0].pos.x,
                     dy = bs[1].pos.y - bs[0].pos.y;
        const double r = std::sqrt(dx * dx + dy * dy);
        const double F = kElK * q1 * q2 / (eps * (r * r + kSoft));
        return std::vector<double>{
            r, F, std::hypot(bs[0].vel.x, bs[0].vel.y),
            std::hypot(bs[1].vel.x, bs[1].vel.y)};
    };
    // энергия: U(r) = kq₁q₂/ε·(π/2 − arctan(r/√s))/√s — первообразная
    // силы |F| = kq₁q₂/(ε(r²+s)) (согласовано со stepHook)
    meta.totalEnergy = [q1, q2, m, eps](const std::vector<Body>& bs) {
        const double dx = bs[1].pos.x - bs[0].pos.x,
                     dy = bs[1].pos.y - bs[0].pos.y;
        const double r = std::sqrt(dx * dx + dy * dy);
        const double sq = std::sqrt(kSoft);
        return 0.5 * m * (bs[0].vel.len2() + bs[1].vel.len2()) +
               kElK * q1 * q2 / (eps * sq) *
                   (1.5707963 - std::atan(r / sq));
    };
    meta.hudValues = {
        {"q1", p.q1}, {"q2", p.q2}, {"eps", p.eps}, {"m", p.m},
        {"k", kElK}, {"soft", kSoft},
    };
    meta.fields = {
        {"q1", "заряд q₁ (минус — отрицательный)", "мкКл", -10, 10,
         0.5, p.q1},
        {"q2", "заряд q₂ (минус — отрицательный)", "мкКл", -10, 10,
         0.5, p.q2},
        {"eps", "диэлектрик ε", "", 1, 9, 1, p.eps},
        {"m", "масса шариков m", "г", 10, 100, 5, p.m},
        {"duration", "длительность (0 — авто)", "с", 0, 10, 0.5,
         p.duration},
    };
    return meta;
}

// ============ Контакт проводников: сохранение заряда ============
// Два одинаковых проводящих шарика: q₁ = +6e, q₂ = −2e. Приводим в
// контакт — электроны переносятся ПО ОДНОМУ (квантование!), пока
// потенциалы не сравняются: у одинаковых шаров заряды выравниваются
// до (q₁+q₂)/2 с точностью до одного электрона. Сумма q₁+q₂ НЕ
// меняется (закон сохранения). Затем шарик 1 ЗАЗЕМЛЯЕМ: его заряд
// утекает в Землю (резервуар), q₁ → 0 — сохранение работает только
// для замкнутой системы.
SceneMeta buildElContact(World& w, const ElContactParams& p) {
    SceneMeta meta;
    meta.id = "el_contact";
    meta.section = "el";
    meta.title = "Контакт: Σq = const, q = Ne";
    char sub[170];
    std::snprintf(sub, sizeof(sub),
                  "q₁ = %+.0fe, q₂ = %+.0fe → контакт: заряды делятся "
                  "поровну (до 1e) → заземление q₁ → 0",
                  p.n1, p.n2);
    meta.subtitle = sub;
    meta.notes = "Смотри график: ступеньки по ОДНОМУ электрону — заряд "
                 "квантован, q = Ne. Пока идёт контакт, сумма q₁+q₂ "
                 "постоянна (пунктир равновесия (q₁+q₂)/2): заряды не "
                 "рождаются и не исчезают, а лишь ПЕРЕДАЮТСЯ. После "
                 "разъединения шарик 1 заземляем — теперь система "
                 "«шарик + Земля» замкнута, а сам шарик отдаёт заряд "
                 "Земле: q₁ → 0. У одинаковых шаров при контакте "
                 "заряды равны (с точностью до последнего электрона) — "
                 "равные ПОТЕНЦИАЛЫ, а не «заряды делятся поровну по "
                 "любому закону».";
    meta.theory = "Закон сохранения заряда: в изолированной системе "
                  "алгебраическая сумма зарядов постоянна: q₁ + q₂ + "
                  "… = const. При контакте проводников заряды "
                  "перетекают, пока потенциалы не сравняются; для "
                  "двух ОДИНАКОВОВЫХ шаров это значит равные заряды. "
                  "Переносится заряд целыми электронами: любой заряд "
                  "кратен элементарному q = Ne, e = 1.6·10⁻¹⁹ Кл — "
                  "на графике это ступеньки высотой ровно 1e. "
                  "Заземление = соединение с Землёй (заряд уходит в "
                  "землю, потенциал Земли принят за 0).";
    meta.formulas = {
        {"q₁ + q₂ = const", "сохранение заряда"},
        {"q = Ne", "квантование: только целые электроны"},
        {"q = q₁ = q₂ после контакта", "равные потенциалы"},
        {"φ_земли = 0", "заземление: заряд утекает"},
    };
    meta.integrator = "модель (перенос по одному электрону)";
    meta.dt = 1.0 / 240.0;
    meta.duration = p.duration;
    meta.sampleEvery = 2;
    // шарики: позиции ведёт сценарий (сближение → контакт →
    // разъединение), заряды — состояние переноса
    for (int k = 0; k < 2; ++k) {
        Body b;
        b.setMass(1.0);
        b.radius = 0.32;
        b.pos = {k ? 3.15 : 1.25, 1.6};
        b.vel = {0.0, 0.0};
        w.addBody(b);
        meta.bodies.push_back({k ? "шар 2" : "шар 1", 1.0, 0.32, true,
                               "#3a4258", "#2c3752", "", false,
                               "ball", 0.0});
    }
    // состояние: заряды (в e) и время последнего переноса
    const auto st = std::make_shared<std::array<double, 3>>(
        std::array<double, 3>{p.n1, p.n2, -1.0});
    meta.stepHook = [st](World& world, double t) {
        // сценарий позиций: t<1 сближение, 1..2.6 контакт,
        // 2.6..3.2 разъединение, дальше стоят
        double g1, g2;
        if (t < 1.0) {
            g1 = 1.25 + 0.35 * t;                    // 1.25 → 1.60
            g2 = 3.15 - 0.75 * t;                    // 3.15 → 2.40
        } else if (t < 2.6) {
            g1 = 1.60; g2 = 2.40;                    // касание
        } else {
            g1 = std::max(1.45, 1.60 - 0.25 * (t - 2.6));
            g2 = std::min(2.55, 2.40 + 0.25 * (t - 2.6));
        }
        world.body(0).pos = {g1, 1.6};
        world.body(1).pos = {g2, 1.6};
        double& q1 = (*st)[0];
        double& q2 = (*st)[1];
        double& last = (*st)[2];
        // контакт: по одному электрону каждые 0.2 с до |q1−q2| ≤ 1
        if (t >= 1.0 && t < 2.6 && t - last >= 0.2 && q1 - q2 > 1.0) {
            q1 -= 1.0; q2 += 1.0; last = t;         // e: от 2 к 1
        }
        // заземление шарика 1 (t ≥ 4.2): по одному к нулю
        if (t >= 4.2 && t - last >= 0.15 && q1 != 0.0) {
            q1 += q1 > 0.0 ? -1.0 : 1.0;
            last = t;
        }
    };
    meta.frameLabels = {"q1", "q2"};
    meta.frameValues = [st](const std::vector<Body>&, double) {
        return std::vector<double>{(*st)[0], (*st)[1]};
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {
        {"n1", p.n1}, {"n2", p.n2},
        {"tTouch", 1.0}, {"tGround", 4.2},
    };
    meta.fields = {
        {"n1", "заряд шарика 1 q₁ (в e)", "e", -10, 10, 1, p.n1},
        {"n2", "заряд шарика 2 q₂ (в e)", "e", -10, 10, 1, p.n2},
        {"duration", "длительность", "с", 5, 9, 0.5, p.duration},
    };
    return meta;
}

// ============ Поле диполя: суперпозиция E = E₁ + E₂ ============
// Пробный заряд летит мимо ДИПОЛЯ (+Q₁ слева, −Q₂ справа): траектория
// искривляется суммой полей. Панель: |E₁|, |E₂| и |E₁+E₂| в точке
// пробного — суперпозиция НЕ равна сумме модулей (это векторы!).
SceneMeta buildElField(World& w, const ElFieldParams& p) {
    const double Q1 = p.q1 * 1e-6, Q2 = p.q2 * 1e-6,
                 qp = 0.2e-6, m = 0.004;
    const Vec2 c1{1.35, 1.7}, c2{2.85, 1.7};
    SceneMeta meta;
    meta.id = "el_field";
    meta.section = "el";
    meta.title = "Суперпозиция: E = E₁ + E₂ (векторы)";
    char sub[190];
    std::snprintf(sub, sizeof(sub),
                  "Q₁ = %+.0f мкКл, Q₂ = %+.0f мкКл, пробный q = "
                  "+0.2 мкКл, m = 4 г, v₀ = %.1f м/с · пролёт у ОБОИХ "
                  "зарядов — поле суммы", p.q1, p.q2, p.v0);
    meta.subtitle = sub;
    meta.notes = "Стрелки на сетке — результирующее поле E = E₁ + E₂ "
                 "(сумма ВЕКТОРОВ) в каждой точке. Смотри "
                 "панель: |E₁| + |E₂| ≠ |E₁ + E₂| — поля складываются "
                 "как ВЕКТОРЫ. Между зарядами диполя поля "
                 "одноимённого знака складываются, по краям — "
                 "частично гасятся. Пробный заряд (+) отталкивается от "
                 "плюса и притягивается к минусу. Энергия сохраняется: "
                 "K + qφ = const (поле статично).";
    meta.theory = "Напряжённость поля — сила на единичный заряд: "
                  "E = F/q (Н/Кл = В/м), вектор. Поле точечного заряда: "
                  "E = k|q|/r², направлено от (+) к (−) вдоль радиуса. "
                  "Принцип суперпозиции: если полей несколько, "
                  "напряжённости складываются ВЕКТОРНО: E = E₁ + E₂ + "
                  "…. Силовые линии начинаются на (+), заканчиваются "
                  "на (−), не пересекаются; их густота пропорциональна "
                  "E. Работа поля по замкнутому пути равна нулю "
                  "(потенциальность): K + qφ сохраняется.";
    meta.formulas = {
        {"E = F/q", "напряжённость, В/м"},
        {"E = k|q|/r²", "поле точечного заряда"},
        {"E = E₁ + E₂ + … (векторы)", "принцип суперпозиции"},
        {"W = kq₁q₂/r", "энергия взаимодействия зарядов"},
    };
    meta.integrator = "Эйлер полу-неявный (240 Гц)";
    meta.dt = 1.0 / 240.0;
    meta.duration = p.duration;
    meta.sampleEvery = 2;
    // заряды диполя — неподвижные тела; пробный — подвижный
    for (int k = 0; k < 2; ++k) {
        Body b;
        b.setMass(1.0);
        b.radius = 0.13;
        b.pos = k ? c2 : c1;
        b.vel = {0.0, 0.0};
        w.addBody(b);
        // цвет ПО ЗНАКУ (красный «+», синий «−») — меняется формой
        const char* col = k ? (Q2 >= 0.0 ? "#ff7b72" : "#5aa8e8")
                            : (Q1 >= 0.0 ? "#ff7b72" : "#5aa8e8");
        meta.bodies.push_back({k ? "Q₂" : "Q₁", 1.0, 0.13, true,
                               col, col, "", false,
                               "ball", 0.0});
    }
    {
        Body b;
        b.setMass(m);
        b.radius = 0.06;
        // старт снизу-слева, угол 33°: пролетает у «+» (отталкивание
        // огибает его), затем у «−» (притяжение доворачивает) —
        // траектория ПО УМОЛЧАНИЮ проходит у ОБОИХ зарядов
        b.pos = {-0.35, 0.30};
        b.vel = {0.839 * p.v0, 0.545 * p.v0};
        w.addBody(b);
        meta.bodies.push_back({"пробный", m, 0.06, false, "#ffd166",
                               "#ffd166", "#ffd166", false, "ball",
                               0.0});
    }
    meta.stepHook = [Q1, Q2, qp, m, c1, c2](World& world, double) {
        Body& b = world.body(2);
        const double d1x = b.pos.x - c1.x, d1y = b.pos.y - c1.y;
        const double d2x = b.pos.x - c2.x, d2y = b.pos.y - c2.y;
        const double r1 = std::sqrt(d1x * d1x + d1y * d1y + kSoft);
        const double r2 = std::sqrt(d2x * d2x + d2y * d2y + kSoft);
        // сила на пробный: F = q·(kQ/r³)·d (мягкая, r² + soft)
        const double s1 = kElK * Q1 * qp / (r1 * r1 * r1);
        const double s2 = kElK * Q2 * qp / (r2 * r2 * r2);
        b.vel.x += (s1 * d1x + s2 * d2x) / m * (1.0 / 240.0);
        b.vel.y += (s1 * d1y + s2 * d2y) / m * (1.0 / 240.0);
        b.pos.x += b.vel.x * (1.0 / 240.0);
        b.pos.y += b.vel.y * (1.0 / 240.0);
    };
    meta.stopWhen = [](const std::vector<Body>& bs, double) {
        return bs[2].pos.x > 5.3 || bs[2].pos.x < -0.55 ||
               bs[2].pos.y > 3.4 || bs[2].pos.y < -0.3;
    };
    meta.frameLabels = {"E1", "E2", "Esum", "K", "phi"};
    meta.frameValues = [Q1, Q2, qp, m, c1, c2](
                           const std::vector<Body>& bs, double) {
        const Body& b = bs[2];
        const double d1x = b.pos.x - c1.x, d1y = b.pos.y - c1.y;
        const double d2x = b.pos.x - c2.x, d2y = b.pos.y - c2.y;
        const double r1 = std::sqrt(d1x * d1x + d1y * d1y + kSoft);
        const double r2 = std::sqrt(d2x * d2x + d2y * d2y + kSoft);
        const double E1x = kElK * Q1 * d1x / (r1 * r1 * r1),
                     E1y = kElK * Q1 * d1y / (r1 * r1 * r1);
        const double E2x = kElK * Q2 * d2x / (r2 * r2 * r2),
                     E2y = kElK * Q2 * d2y / (r2 * r2 * r2);
        return std::vector<double>{
            std::hypot(E1x, E1y), std::hypot(E2x, E2y),
            std::hypot(E1x + E2x, E1y + E2y),
            0.5 * m * b.vel.len2(),
            kElK * Q1 / r1 + kElK * Q2 / r2};
    };
    meta.totalEnergy = [qp, m, Q1, Q2, c1, c2](const std::vector<Body>& bs) {
        const Body& b = bs[2];
        const double r1 = std::sqrt((b.pos.x - c1.x) *
                                        (b.pos.x - c1.x) +
                                    (b.pos.y - c1.y) * (b.pos.y - c1.y) +
                                    kSoft);
        const double r2 = std::sqrt((b.pos.x - c2.x) *
                                        (b.pos.x - c2.x) +
                                    (b.pos.y - c2.y) * (b.pos.y - c2.y) +
                                    kSoft);
        return 0.5 * m * b.vel.len2() +
               qp * (kElK * Q1 / r1 + kElK * Q2 / r2);
    };
    meta.hudValues = {
        {"q1", p.q1}, {"q2", p.q2}, {"qp", 0.2}, {"m", m * 1000},
        {"k", kElK}, {"c1x", c1.x}, {"c1y", c1.y},
        {"c2x", c2.x}, {"c2y", c2.y},
    };
    meta.fields = {
        {"q1", "заряд Q₁", "мкКл", -5, 5, 0.5, p.q1},
        {"q2", "заряд Q₂", "мкКл", -5, 5, 0.5, p.q2},
        {"v0", "скорость пробного v₀", "м/с", 1, 4, 0.1, p.v0},
        {"duration", "длительность", "с", 3, 8, 0.5, p.duration},
    };
    return meta;
}

// ===== Однородное поле конденсатора: E = U/d, парабола, A = qU =====
// Заряженный шарик влетает в плоский конденсатор горизонтально:
// внутри — однородное поле E = U/d, сила qE постоянна, траектория —
// ПАРАБОЛА (как бросок в гравитации). После вылета — прямая (поля
// нет). Пластины — проводники: коснувшись, шарик разряжается.
SceneMeta buildElUniform(World& w, const ElUniformParams& p) {
    const double q = 2e-6, m = 0.001, d = 2.0,
                 a = q * p.U / (m * d);      // м/с², к «−» пластине
    const double xL = 0.9, xR = 3.3, yP = 0.75, yM = 2.75;
    // пред-прогон: до удара о пластину или вылета за кадр
    double x = 0.25, y = 1.95, vy = 0.0, tSim = 0.0;
    const double dt = 1.0 / 240.0;
    while (tSim < 10.0) {
        if (x >= xL && x <= xR) {
            vy -= a * dt;
            if (y <= yP + 0.12) break;   // упал на «−» пластину
        }
        x += p.v0 * dt; y += vy * dt; tSim += dt;
        if (x > 4.65 || y < 0.45) break;
    }
    const double dur = p.duration > 0.0 ? p.duration
                                        : tSim + 0.35;
    SceneMeta meta;
    meta.id = "el_uniform";
    meta.section = "el";
    meta.title = "Конденсатор: E = U/d, A = qU";
    char sub[210];
    std::snprintf(sub, sizeof(sub),
                  "U = %.0f В, d = %.1f м → E = U/d = %.0f В/м · "
                  "q = +2 мкКл, m = 1 г, v₀ = %.1f м/с · a = qE/m = "
                  "%.1f м/с²", p.U, d, p.U / d, p.v0, a);
    meta.subtitle = sub;
    meta.notes = "Между пластинами поле ОДНОРОДНОЕ: стрелки равные, "
                 "E = U/d не зависит от точки. Положительный шарик "
                 "тянет к МИНУСУ: внутри — парабола (v_y растёт "
                 "линейно, y — квадратично), вылетел — прямая (поля "
                 "нет, инерция). Панель: v_y(t) — прямая, y(t) — "
                 "парабола. Работа поля: A = qU·Δy/d — только пока "
                 "шарик между пластинами. Увеличь U — шарик не "
                 "вылетит, а упадёт на минусовую пластину и "
                 "разрядится.";
    meta.theory = "Связь напряжённости с напряжением для ОДНОРОДНОГО "
                  "поля: E = U/d (В/м = В/м). Поле плоского "
                  "конденсатора однородно между пластинами (снаружи ≈ "
                  "0). Сила на заряд постоянна: F = qE — движение как "
                  "равнопеременное: по оси поля a = qE/m. Работа поля "
                  "по перемещению заряда: A = q(φ₁ − φ₂) = qU (не "
                  "зависит от пути — поле потенциально). Ёмкость: "
                  "C = q/U, для плоского конденсатора C = εε₀S/d — чем "
                  "меньше зазор d, тем больше ёмкость.";
    meta.formulas = {
        {"E = U/d", "однородное поле: в/м"},
        {"F = qE", "постоянная сила → парабола"},
        {"A = qU", "работа поля = q·(φ₁−φ₂)"},
        {"C = εε₀S/d", "плоский конденсатор"},
    };
    meta.integrator = "Эйлер полу-неявный (240 Гц)";
    meta.dt = dt;
    meta.duration = dur;
    meta.sampleEvery = 2;
    {
        Body b;
        b.setMass(m);
        b.radius = 0.09;
        b.pos = {0.25, 1.95};
        b.vel = {p.v0, 0.0};
        w.addBody(b);
        meta.bodies.push_back({"шарик +q", m, 0.09, false, "#ffd166",
                               "#ffd166", "#ffd166", false, "ball",
                               0.0});
    }
    meta.stepHook = [a, xL, xR, yP, yM](World& world, double) {
        Body& b = world.body(0);
        const bool inside = b.pos.x >= xL && b.pos.x <= xR &&
                            b.pos.y > yP + 0.12 && b.pos.y < yM - 0.10;
        if (inside) {
            // однородное поле: постоянное ускорение к «−» пластине
            b.vel.y -= a * (1.0 / 240.0);
            b.pos.x += b.vel.x * (1.0 / 240.0);
            b.pos.y += b.vel.y * (1.0 / 240.0);
        } else if (b.pos.x >= xL && b.pos.x <= xR &&
                   b.pos.y <= yP + 0.12) {
            // коснулся «−» пластины МЕЖДУ ними: разрядился, прилип
            b.pos.y = yP + 0.12;
            b.vel = {0.0, 0.0};
        } else {
            // снаружи поля нет: инерция (пусть улетает из кадра)
            b.pos.x += b.vel.x * (1.0 / 240.0);
            b.pos.y += b.vel.y * (1.0 / 240.0);
        }
        (void)yM;
    };
    meta.stopWhen = [](const std::vector<Body>& bs, double) {
        return bs[0].pos.x > 4.75 || bs[0].pos.y < 0.45;
    };
    meta.frameLabels = {"x", "y", "vy", "A"};
    meta.frameValues = [U = p.U, d](const std::vector<Body>& bs,
                                    double) {
        const Body& b = bs[0];
        return std::vector<double>{
            b.pos.x, b.pos.y, b.vel.y,
            2e-6 * U / d * (1.95 - b.pos.y)};   // A = qU·Δy/d, Дж
    };
    (void)a;
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {
        {"U", p.U}, {"d", d}, {"q", 2.0}, {"m", 1.0},
        {"E", p.U / d}, {"a", a}, {"xL", xL}, {"xR", xR},
        {"yP", yP}, {"yM", yM}, {"y0", 1.95},
    };
    meta.fields = {
        {"U", "напряжение U", "В", 200, 6000, 100, p.U},
        {"v0", "горизонтальная скорость v₀", "м/с", 2, 5, 0.1, p.v0},
        {"duration", "длительность (0 — авто)", "с", 0, 10, 0.5,
         p.duration},
    };
    return meta;
}

// ============ Энергия заряженного конденсатора ============
// Зарядка от 0 до U: заряд переносим порциями dq (модель). Напряжение
// растёт ЛИНЕЙНО U = q/C, работа зарядки — ПЛОЩАДЬ под U(q): W = ∫U
// dq = q²/2C = qU/2 = CU²/2 — все три формулы дают одно число.
SceneMeta buildElEnergy(World& w, const ElEnergyParams& p) {
    const double T = p.duration;
    SceneMeta meta;
    meta.id = "el_energy";
    meta.section = "el";
    meta.title = "Энергия: W = q²/2C = qU/2 = CU²/2";
    char sub[210];
    std::snprintf(sub, sizeof(sub),
                  "C = %.1f мФ → U: 0 → %.0f В, q: 0 → %.0f мКл, W: 0 → "
                  "%.0f мДж · заряд переносим порциями dq = %.1f мКл",
                  p.C, p.Uend, p.C * p.Uend,
                  p.C * p.Uend * p.Uend / 2.0,
                  p.C * p.Uend * 12.0 / (T * 240.0) * 1000.0);
    meta.subtitle = sub;
    meta.notes = "Панель: U(q) — прямая с наклоном 1/C; ЗАКРАШЕННАЯ "
                 "площадь под ней — работа переноса заряда, она и есть "
                 "энергия конденсатора W = qU/2 (треугольник: половина "
                 "прямоугольника qU — поэтому «половина» в формуле). "
                 "Три формулы — одно число: W = q²/2C = qU/2 = CU²/2 "
                 "(проверь по показаниям в конце). Чем больше C или U, "
                 "тем больше запасённая энергия — квадратичная, а не "
                 "линейная зависимость от U.";
    meta.theory = "Электроёмкость: C = q/U — заряд, который "
                  "принимает проводник на 1 В. Плоский конденсатор: "
                  "C = εε₀S/d. Заряжая конденсатор, каждую порцию dq "
                  "приходится переносить при уже имеющемся напряжении "
                  "U = q/C: суммарная работа W = Σ U dq = ∫₀^q q/C dq = "
                  "q²/2C. Отсюда три равносильные записи (q = CU): "
                  "W = q²/2C = qU/2 = CU²/2. Объёмная плотность энергии "
                  "поля: w = εε₀E²/2 — энергия «живёт» в поле между "
                  "пластинами, не в проводах.";
    meta.formulas = {
        {"C = q/U", "ёмкость, Ф (1 Ф — огромна: мкФ, пФ)"},
        {"C = εε₀S/d", "плоский конденсатор"},
        {"W = q²/2C = qU/2 = CU²/2", "три формулы — одно число"},
        {"w = εε₀E²/2", "плотность энергии поля"},
    };
    meta.integrator = "формула (зарядка порциями dq)";
    meta.dt = 1.0 / 60.0;
    meta.duration = T;
    meta.sampleEvery = 1;
    addMarker(w, meta, {1.6, 1.7}, "пластины");
    addMarker(w, meta, {2.9, 1.7}, "");
    meta.frameLabels = {"q", "U", "W"};
    meta.frameValues = [C = p.C, Ue = p.Uend, T](const std::vector<Body>&,
                                                 double t) {
        const double u = std::min(1.0, t / T) * Ue;   // В
        const double q = C * u;                        // мКл
        return std::vector<double>{q, u, q * u / 2.0}; // W, мДж
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {
        {"C", p.C}, {"Uend", p.Uend}, {"qend", p.C * p.Uend},
        {"Wend", p.C * p.Uend * p.Uend / 2.0},
    };
    meta.fields = {
        {"C", "ёмкость C", "мФ", 0.5, 5, 0.1, p.C},
        {"Uend", "напряжение источника", "В", 4, 24, 1, p.Uend},
        {"duration", "длительность зарядки", "с", 4, 10, 0.5, p.duration},
    };
    return meta;
}

// ============ Соединения конденсаторов ============
// Батарея из C₁ и C₂ заряжается от источника U₀ (модель: зарядка
// через сопротивление — экспонента с τ). ПАРАЛЛЕЛЬНО: напряжения
// одинаковы, q_i = C_iU₀, C_экв = C₁ + C₂. ПОСЛЕДОВАТЕЛЬНО: заряды
// одинаковы, U_i = q/C_i, 1/C_экв = 1/C₁ + 1/C₂ — напряжение делится
// ОБРАТНО пропорционально ёмкостям (меньшая C держит большее U).
SceneMeta buildElBattery(World& w, const ElBatteryParams& p) {
    const bool series = p.mode >= 0.5;
    const double Ceq = series ? p.C1 * p.C2 / (p.C1 + p.C2)
                              : p.C1 + p.C2;
    const double q1i = series ? Ceq * p.U0 : p.C1 * p.U0;   // мКл
    const double q2i = series ? Ceq * p.U0 : p.C2 * p.U0;
    const double tau = 1.0;
    SceneMeta meta;
    meta.id = "el_battery";
    meta.section = "el";
    meta.title = series ? "Последовательно: 1/C = 1/C₁+1/C₂"
                         : "Параллельно: C = C₁+C₂";
    char sub[420];
    std::snprintf(sub, sizeof(sub),
                  "%s · C₁ = %.1f мФ, C₂ = %.1f мФ, U₀ = %.0f В → "
                  "C_экв = %.2f мФ, q₁∞ = %.1f мКл, q₂∞ = %.1f мКл",
                  series ? "последовательно: заряды ОДИНАКОВЫ, U_i = "
                            "q/C_i (делится обратно ёмкостям)"
                         : "параллельно: напряжения ОДИНАКОВЫ, q_i = "
                            "C_i·U₀",
                  p.C1, p.C2, p.U0, Ceq, q1i, q2i);
    meta.subtitle = sub;
    meta.notes = series
        ? "Последовательно: заряды обоих конденсаторов ОДИНАКОВЫ "
          "(между ними нет ответвления — заряду некуда деться), а "
          "напряжения РАЗНЫЕ: U_i = q/C_i — маленькая ёмкость держит "
          "БОЛЬШЕЕ напряжение. Сумма U₁+U₂ = U₀ источника. Пунктиры на "
          "графике — финальные заряды q∞ = C_экв·U₀."
        : "Параллельно: оба конденсатора на ОДИНАКОВОМ напряжении U₀ "
          "(соединены обеими обкладками), заряды РАЗНЫЕ: q_i = C_i·U₀ — "
          "кто ёмче, тот берёт больше заряда. Пунктиры — финальные q_i. "
          "Общая ёмкость ВЫРАСТАЕТ: C = C₁+C₂.";
    meta.theory = "Параллельное соединение: U₁ = U₂ = U, заряды "
                  "складываются q = q₁ + q₂, ёмкости складываются C = "
                  "C₁ + C₂ + … Последовательное: заряды одинаковы q₁ = "
                  "q₂ (перенос заряда не создаёт и не убирает его "
                  "между обкладками), напряжения складываются U = U₁ + "
                  "U₂, обратные ёмкости складываются 1/C = 1/C₁ + 1/C₂ "
                  "(для двух: C = C₁C₂/(C₁+C₂); для N одинаковых: C = "
                  "C₁/N). Энергия батареи: W = C_эквU₀²/2.";
    meta.formulas = {
        {"C = C₁+C₂", "параллельно (U одинаково)"},
        {"1/C = 1/C₁+1/C₂", "последовательно (q одинаково)"},
        {"U_i = q/C_i", "последовательно: делится обратно C"},
        {"W = C_эквU₀²/2", "энергия батареи"},
    };
    meta.integrator = "модель (релаксация к равновесию, τ = 1 с)";
    meta.dt = 1.0 / 60.0;
    meta.duration = p.duration;
    meta.sampleEvery = 1;
    addMarker(w, meta, {2.4, 1.6}, "батарея");
    meta.frameLabels = {"q1", "q2", "Ub"};
    meta.frameValues = [q1i, q2i, U0 = p.U0, tau,
                        series](const std::vector<Body>&, double t) {
        const double e = 1.0 - std::exp(-t / tau);
        return std::vector<double>{
            q1i * e, q2i * e,
            series ? U0 * e : U0 * e};   // U на батарее растёт к U₀
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {
        {"mode", series ? 1.0 : 0.0}, {"C1", p.C1}, {"C2", p.C2},
        {"U0", p.U0}, {"Ceq", Ceq}, {"q1i", q1i}, {"q2i", q2i},
    };
    meta.fields = {
        {"C1", "ёмкость C₁", "мФ", 0.5, 4, 0.1, p.C1},
        {"C2", "ёмкость C₂", "мФ", 0.5, 4, 0.1, p.C2},
        {"U0", "напряжение источника U₀", "В", 4, 24, 1, p.U0},
        {"mode", "соединение: 0 — параллельно, 1 — последовательно",
         "", 0, 1, 1, p.mode},
        {"duration", "длительность", "с", 3, 8, 0.5, p.duration},
    };
    return meta;
}

// ============ Проводящая сфера: внутри E = 0 ============
// Заряженная сфера: весь заряд — НА ПОВЕРХНОСТИ, внутри поля НЕТ.
// Пробный заряд пролетает НАСКВОЗЬ по оси через центр: снаружи
// тормозится полем точечного заряда (E = kQ/r²), внутри летит
// ПРЯМО и равномерно (E = 0), после вылета разгоняется до прежней
// скорости — поле потенциально, энергия сохраняется.
SceneMeta buildElSphere(World& w, const ElSphereParams& p) {
    const double Q = p.Q * 1e-6, qp = 0.15e-6, m = 0.003;
    const Vec2 c{2.4, 1.65};
    // пред-прогон: до вылета за кадр
    double x = -0.6, v = p.v0, tSim = 0.0;
    const double dt = 1.0 / 240.0;
    while (tSim < 10.0 && x < 5.15) {
        const double r = std::abs(x - c.x);
        if (r > p.R)   // сила — ОТ центра (заряды одноимённые)
            v += kElK * Q * qp / m / (r * r + kSoft) *
                 ((x - c.x) > 0.0 ? 1.0 : -1.0) * dt;
        x += v * dt; tSim += dt;
    }
    const double dur = p.duration > 0.0 ? p.duration
                                        : std::min(10.0, tSim + 0.3);
    SceneMeta meta;
    meta.id = "el_sphere";
    meta.section = "el";
    meta.title = "Сфера: внутри E = 0";
    char sub[210];
    std::snprintf(sub, sizeof(sub),
                  "Q = +%.0f мкКл на сфере R = %.1f м · пробный q = "
                  "+0.15 мкКл, v₀ = %.1f м/с — летит НАСКВОЗЬ: внутри "
                  "поля НЕТ", p.Q, p.R, p.v0);
    meta.subtitle = sub;
    meta.notes = "Заряды нарисованы НА ПОВЕРХНОСТИ сферы — внутри "
                 "проводника заряда и поля НЕТ (это свойство "
                 "проводника: поле внутри всегда нулевое, поверхность "
                 "эквипотенциальна). Смотри график-профиль: E = 0 при "
                 "r < R, затем скачок до kQ/R² и спад 1/r²; потенциал "
                 "φ непрерывен: внутри ПОСТОЯНЕН (φ = kQ/R), снаружи "
                 "kQ/r. Пробный заряд тормозится при подлёте, внутри "
                 "летит равномерно прямолинейно, при вылете "
                 "разгоняется ровно до v₀ — энергия сохранилась "
                 "(поле потенциально).";
    meta.theory = "Проводящая сфера: весь заряд распределён по "
                  "ПОВЕРХНОСТИ, внутри проводника E = 0 (иначе заряды "
                  "внутри двигались бы — против равновесия). Вне сферы "
                  "поле — как у ТОЧЕЧНОГО заряда в центре: E = kQ/r². "
                  "Потенциал: снаружи φ = kQ/r, на поверхности и внутри "
                  "φ = kQ/R (поверхность и весь объём — одна "
                  "эквипотенциаль). Ёмкость уединённой сферы: C = "
                  "4πε₀R = R/k. Работа по перемещению заряда из любой "
                  "точки внутри в любую другую — ноль (поля нет).";
    meta.formulas = {
        {"E = 0 (r < R)", "внутри проводника поля нет"},
        {"E = kQ/r² (r > R)", "снаружи — как точечный заряд"},
        {"φ = kQ/R (r ≤ R)", "внутри потенциал постоянен"},
        {"C = 4πε₀R", "ёмкость уединённой сферы"},
    };
    meta.integrator = "Эйлер полу-неявный (240 Гц)";
    meta.dt = dt;
    meta.duration = dur;
    meta.sampleEvery = 2;
    {
        Body b;
        b.setMass(m);
        b.radius = 0.07;
        b.pos = {-0.6, c.y};
        b.vel = {p.v0, 0.0};
        w.addBody(b);
        meta.bodies.push_back({"пробный", m, 0.07, false, "#ffd166",
                               "#ffd166", "#ffd166", false, "ball",
                               0.0});
    }
    meta.stepHook = [Q, qp, m, R = p.R, c](World& world, double) {
        Body& b = world.body(0);
        const double dx = b.pos.x - c.x, dy = b.pos.y - c.y;
        const double r = std::sqrt(dx * dx + dy * dy);
        if (r > R) {
            // снаружи: отталкивание от центра (мягкое)
            const double F = kElK * Q * qp / (r * r + kSoft);
            const double s = F / (r + 1e-9);
            b.vel.x += dx * s / m * (1.0 / 240.0);
            b.vel.y += dy * s / m * (1.0 / 240.0);
        }   // внутри: силы нет — летит равномерно прямолинейно
        b.pos.x += b.vel.x * (1.0 / 240.0);
        b.pos.y += b.vel.y * (1.0 / 240.0);
    };
    meta.frameLabels = {"r", "v", "E"};
    meta.frameValues = [Q, qp, c, R = p.R](const std::vector<Body>& bs,
                                            double) {
        const Body& b = bs[0];
        const double dx = b.pos.x - c.x, dy = b.pos.y - c.y;
        const double r = std::sqrt(dx * dx + dy * dy);
        // измеренное поле на пробном (F/q): внутри сферы — НОЛЬ,
        // снаружи — как от точечного заряда в центре
        const double E = r < R ? 0.0 : kElK * Q / (r * r + kSoft);
        return std::vector<double>{r, std::hypot(b.vel.x, b.vel.y), E};
    };
    // энергия: U = kQqp/√s·(π/2 − arctan(r/√s)) — первообразная
    // силы |F| = kQqp/(r²+s) (согласовано со stepHook)
    meta.totalEnergy = [Q, qp, m, c](const std::vector<Body>& bs) {
        const Body& b = bs[0];
        const double r = std::hypot(b.pos.x - c.x, b.pos.y - c.y);
        const double sq = std::sqrt(kSoft);
        return 0.5 * m * b.vel.len2() +
               kElK * Q * qp / sq * (1.5707963 - std::atan(r / sq));
    };
    meta.hudValues = {
        {"Q", p.Q}, {"R", p.R}, {"qp", 0.15}, {"m", m * 1000},
        {"k", kElK}, {"cx", c.x}, {"cy", c.y}, {"v0", p.v0},
        {"E0", kElK * p.Q * 1e-6 / (p.R * p.R)},
        {"phi0", kElK * p.Q * 1e-6 / p.R},
    };
    meta.fields = {
        {"Q", "заряд сферы Q", "мкКл", 1, 10, 0.5, p.Q},
        {"R", "радиус сферы R", "м", 0.6, 1.5, 0.1, p.R},
        {"v0", "скорость пробного v₀", "м/с", 1.5, 4, 0.1, p.v0},
        {"duration", "длительность (0 — авто)", "с", 0, 12, 0.5,
         p.duration},
    };
    return meta;
}

// ===================== Параметры из формы =====================
ElCoulombParams makeElCoulombParams(
    const std::map<std::string, double>& in) {
    ElCoulombParams p;
    p.q1 = get(in, "q1", p.q1);
    p.q2 = get(in, "q2", p.q2);
    p.eps = get(in, "eps", p.eps);
    p.m = get(in, "m", p.m);
    p.duration = get(in, "duration", p.duration);
    return p;
}

ElContactParams makeElContactParams(
    const std::map<std::string, double>& in) {
    ElContactParams p;
    p.n1 = std::round(get(in, "n1", p.n1));
    p.n2 = std::round(get(in, "n2", p.n2));
    p.duration = get(in, "duration", p.duration);
    return p;
}

ElFieldParams makeElFieldParams(
    const std::map<std::string, double>& in) {
    ElFieldParams p;
    p.q1 = get(in, "q1", p.q1);
    p.q2 = get(in, "q2", p.q2);
    p.v0 = get(in, "v0", p.v0);
    p.duration = get(in, "duration", p.duration);
    return p;
}

ElUniformParams makeElUniformParams(
    const std::map<std::string, double>& in) {
    ElUniformParams p;
    p.U = get(in, "U", p.U);
    p.v0 = get(in, "v0", p.v0);
    p.duration = get(in, "duration", p.duration);
    return p;
}

ElEnergyParams makeElEnergyParams(
    const std::map<std::string, double>& in) {
    ElEnergyParams p;
    p.C = get(in, "C", p.C);
    p.Uend = get(in, "Uend", p.Uend);
    p.duration = get(in, "duration", p.duration);
    return p;
}

ElBatteryParams makeElBatteryParams(
    const std::map<std::string, double>& in) {
    ElBatteryParams p;
    p.C1 = get(in, "C1", p.C1);
    p.C2 = get(in, "C2", p.C2);
    p.U0 = get(in, "U0", p.U0);
    p.mode = get(in, "mode", p.mode);
    p.duration = get(in, "duration", p.duration);
    return p;
}

ElSphereParams makeElSphereParams(
    const std::map<std::string, double>& in) {
    ElSphereParams p;
    p.Q = get(in, "Q", p.Q);
    p.R = get(in, "R", p.R);
    p.v0 = get(in, "v0", p.v0);
    p.duration = get(in, "duration", p.duration);
    return p;
}

} // namespace phys::scenes
