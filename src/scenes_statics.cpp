// phys_engine: сборки сцен раздела «Статика» (равновесие, моменты, рычаги
// и блоки, центр тяжести — по конспекту «Статика»). Темы конспекта:
// три вида равновесия, условие равновесия ΣF = 0, момент силы и правило
// моментов (знаки: ПО ЧАСОВОЙ СТРЕЛКЕ — ПЛЮС, против — минус), рычаги,
// неподвижный/подвижный блок, наклонная плоскость как простой механизм,
// центр тяжести (система тел, тело с вырезом, полукольцо, Папп).
//
// Вращательные сцены (рычаг, подвешенные тела) — честная 1-DOF динамика
// жёсткого тела: θ̈ = (ΣM_cw − cω)/I, симплектический Эйлер с тем же dt,
// что и мир (1/240 с), в stepHook; World-тела (грузы, балка) ставятся из
// θ каждый шаг — скорости тоже честные (v = ω×r).
#include "phys/scenes.hpp"
#include "phys/forces.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <cstdio>

namespace phys::scenes {

namespace {
inline double get(const std::map<std::string, double>& in,
                  const std::string& key, double def) {
    auto it = in.find(key);
    return it != in.end() ? it->second : def;
}

inline double clampTo(const ParamField& f, double v) {
    return std::clamp(v, f.min, f.max);
}

inline constexpr double kG = 9.81;
constexpr double kPi = std::numbers::pi;

// Ось балки при повороте θ (по часовой — плюс, рад) в мировой СК:
// θ = 0 — вдоль +x; поворот по часовой уводит ось вниз.
inline Vec2 beamAxis(double th) { return {std::cos(th), -std::sin(th)}; }

// Состояние вращательного звена (θ — рад, по часовой плюс; ω — рад/с).
// stepHook интегрирует и раскладывает тела по балке; rotations/
// momentValues/forceValues читают то же состояние через shared_ptr.
struct RotState {
    double th = 0.0;   // угол, рад (CW+)
    double om = 0.0;   // угловая скорость, рад/с (CW+)
};

// mg по массе (помощник сцен блоков).
inline double p_mg(double m, double g) { return m * g; }
} // namespace

// ---------- Статика: три вида равновесия ----------

SceneMeta buildEquilibrium(World& w, const EquilibriumParams& p) {
    // Три дорожки (сверху вниз): яма — устойчивое (возвращающая сила),
    // горка — неустойчивое (уводящая), плоскость — безразличное (силы
    // вдоль дорожки нет). Шарики выведены из вершины ОДИНАКОВЫМ
    // смещением x0 и отпущены — сравнение честное.
    // Дорожки: y = y0 + s·k·x², s = +1 (яма), −1 (горка); плоскость y = y0.
    const double yPit = 10.4, yHill = 5.2, yFlat = 0.0;
    const double xRange = 4.0;
    // Общее состояние трёх шариков: (x, u = dx/dt) на своей дорожке.
    auto st = std::make_shared<std::array<RotState, 3>>();
    for (auto& s : *st) { s.th = p.x0; s.om = 0.0; } // th = x, om = ẋ
    // y(x) дорожки и производные: f' = s·2kx, f'' = s·2k.
    const auto trackY = [&](int kind, double x) {
        if (kind == 2) return yFlat;
        const double y0 = kind == 0 ? yPit : yHill;
        const double s = kind == 0 ? 1.0 : -1.0;
        return y0 + s * p.k * x * x;
    };

    Body pit, hill, flat;
    pit.setMass(0.0);  hill.setMass(0.0);  flat.setMass(0.0);
    pit.pos = {p.x0, trackY(0, p.x0)};
    hill.pos = {p.x0, trackY(1, p.x0)};
    flat.pos = {p.x0, trackY(2, p.x0)};
    pit.radius = hill.radius = flat.radius = 0.28;
    w.addBody(pit); w.addBody(hill); w.addBody(flat);

    // 1-DOF динамика шарика на дорожке (без трения — энергия сохраняется):
    // ẍ = −g·f'/(1+f'²). Симплектический Эйлер, dt = 1/240 (stepHook).
    const double dt = 1.0 / 240.0;
    SceneMeta meta;
    meta.stepHook = [st, k = p.k, g = p.g, dt, yPit, yHill, yFlat, xRange]
                    (World& world, double t) mutable {
        if (t > 0.0) {
            for (int i = 0; i < 3; ++i) {
                const double s = i == 0 ? 1.0 : (i == 1 ? -1.0 : 0.0);
                const double fp = s * 2.0 * k * (*st)[i].th;
                const double ax = -g * fp / (1.0 + fp * fp);
                (*st)[i].om += ax * dt;
                (*st)[i].th += (*st)[i].om * dt;
            }
        }
        for (int i = 0; i < 3; ++i) {
            const double s = i == 0 ? 1.0 : (i == 1 ? -1.0 : 0.0);
            const double y0 = i == 0 ? yPit : (i == 1 ? yHill : yFlat);
            const double x = (*st)[i].th, u = (*st)[i].om;
            Body& b = world.body(i);
            const double fp = s * 2.0 * k * x;
            b.pos = {x, y0 + s * k * x * x};
            b.vel = {u, fp * u};
        }
        (void)xRange;
    };

    // Авто-длительность: период малых колебаний в яме T = 2π/√(2gk)
    // (a ≈ −2gkx у дна); показываем 1.5 периода — возврат виден. Горка
    // к этому времени уже «свалится» (stopWhen по выезду за дорожку).
    const double Tpit = 2.0 * kPi / std::sqrt(2.0 * p.g * p.k);
    const double tEff = p.duration > 0.0 ? p.duration
                                        : std::min(1.5 * Tpit + 0.8, 16.0);

    meta.id = "equilibrium";
    meta.section = "statics";
    meta.title = "Три вида равновесия";
    // 400: литеральный текст + худший случай %.1f (99 байт по GCC)
    char sub[400];
    std::snprintf(sub, sizeof(sub),
                  "все три шарика выведены из положения равновесия на "
                  "x₀ = %.1f м и отпущены: яма возвращает (устойчивое, "
                  "T = 2π/√(2gk) = %.1f с), горка уводит (неустойчивое), "
                  "плоскость безразлична", p.x0, Tpit);
    meta.subtitle = sub;
    meta.notes = "Белая mg — сила тяжести, зелёная N — реакция дорожки "
                 "(перпендикулярно поверхности), жёлтая — их "
                 "равнодействующая: в яме она возвращает шарик к дну "
                 "(устойчивое), на горке — уводит от вершины "
                 "(неустойчивое), на плоскости равна нулю (безразличное). "
                 "Потенциальная энергия: в яме — минимум, на горке — "
                 "максимум, на плоскости — постоянна.";
    meta.theory = "Статика изучает условия равновесия тел. Равновесие "
                  "бывает трёх видов. Устойчивое: при выведении возникает "
                  "возвращающая сила — потенциальная энергия в положении "
                  "равновесия минимальна (шарик на дне ямы). Неустойчивое: "
                  "возникает уводящая сила, энергия максимальна (шарик на "
                  "вершине горки). Безразличное: не возникает ни той, ни "
                  "другой — энергия постоянна (шарик на горизонтальной "
                  "плоскости). Из II закона Ньютона: если геометрическая "
                  "сумма всех внешних сил равна нулю, тело покоится или "
                  "движется равномерно прямолинейно — силы уравновешивают "
                  "друг друга. Любая физическая система стремится к "
                  "устойчивому равновесию: самопроизвольный процесс всегда "
                  "идёт с уменьшением потенциальной энергии.";
    meta.formulas = {
        {"ΣF = 0", "условие равновесия (II закон Ньютона)"},
        {"E_п — min", "устойчивое равновесие (возвращающая сила)"},
        {"E_п — max", "неустойчивое равновесие (уводящая сила)"},
        {"E_п = const", "безразличное равновесие"},
    };
    meta.integrator = "symplectic-euler (1-DOF)";
    meta.dt = dt;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    meta.axes = true;
    meta.tracks = {
        {0, yPit, p.k, -xRange, xRange, "устойчивое (яма)"},
        {1, yHill, p.k, -xRange, xRange, "неустойчивое (горка)"},
        {2, yFlat, p.k, -xRange, xRange, "безразличное (плоскость)"},
    };
    meta.bodies = {
        {"шарик в яме", p.m, 0.28, true, "#7ce38b", "#28a745", "#2e6b3a",
         false, "", 0.0},
        {"шарик на горке", p.m, 0.28, true, "#ff9d9d", "#ff5252", "#7a2e2e",
         false, "", 0.0},
        {"шарик на плоскости", p.m, 0.28, true, "#9dc4ff", "#3c78ff",
         "#2e4a7a", false, "", 0.0},
    };
    meta.fields = {
        {"m", "масса шарика", "кг", 0.5, 5.0, 0.1, p.m},
        {"x0", "вывод из равновесия x₀", "м", 0.4, 3.8, 0.1, p.x0},
        {"k", "кривизна ямы/горки", "1/м", 0.1, 0.6, 0.05, p.k},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1, p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 20, 0.5, p.duration},
    };
    // Силы: mg + N + равнодействующая на КАЖДОМ шарике (9 стрелок).
    // N честно учитывает кривизну: N = m(a + gĵ)·n̂, a — ускорение шарика.
    meta.forceVecs = {
        {0, "mg", "#e8e8e8"}, {0, "N", "#7ce38b"}, {0, "F", "#ffd166"},
        {1, "mg", "#e8e8e8"}, {1, "N", "#7ce38b"}, {1, "F", "#ffd166"},
        {2, "mg", "#e8e8e8"}, {2, "N", "#7ce38b"}, {2, "F", "#ffd166"},
    };
    meta.forceValues = [st, k = p.k, g = p.g, m = p.m]
                       (const std::vector<Body>&, double) {
        std::vector<Vec2> out;
        out.reserve(9);
        for (int i = 0; i < 3; ++i) {
            const double s = i == 0 ? 1.0 : (i == 1 ? -1.0 : 0.0);
            const double x = (*st)[i].th, u = (*st)[i].om;
            const double fp = s * 2.0 * k * x;      // f' — наклон
            const double fpp = s * 2.0 * k;        // f'' — кривизна
            const double L2 = 1.0 + fp * fp;
            const double nx = -fp / std::sqrt(L2), ny = 1.0 / std::sqrt(L2);
            const double ax = -g * fp / L2;        // ẍ
            const double ay = fpp * u * u + fp * ax; // ÿ = f''ẋ² + f'ẍ
            const double N = m * (ax * nx + (ay + g) * ny);
            out.push_back({0.0, -m * g});
            out.push_back({nx * N, ny * N});
            out.push_back({m * ax, m * ay}); // равнодействующая = ma
        }
        return out;
    };
    meta.totalEnergy = [st, k = p.k, g = p.g, m = p.m, trackY]
                        (const std::vector<Body>&) {
        double E = 0.0;
        for (int i = 0; i < 3; ++i) {
            const double x = (*st)[i].th, u = (*st)[i].om;
            const double s = i == 0 ? 1.0 : (i == 1 ? -1.0 : 0.0);
            const double y0 = i == 0 ? 10.4 : (i == 1 ? 5.2 : 0.0);
            const double y = i == 2 ? y0 : y0 + s * k * x * x;
            const double v2 = u * u * (1.0 + s * 2.0 * k * x * s * 2.0 * k * x);
            E += m * g * y + 0.5 * m * v2;
            (void)trackY;
        }
        return E;
    };
    meta.stopWhen = [xRange](const std::vector<Body>& bs, double) {
        // горка «свалилась» — неустойчивое равновесие доказано наглядно
        return std::abs(bs[1].pos.x) > xRange - 0.05;
    };
    return meta;
}

EquilibriumParams makeEquilibriumParams(
        const std::map<std::string, double>& in) {
    World w;
    const auto def = buildEquilibrium(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    EquilibriumParams p;
    p.m = field("m", get(in, "m", p.m));
    p.x0 = field("x0", get(in, "x0", p.x0));
    p.k = field("k", get(in, "k", p.k));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------- Статика: равновесие сил (ΣF = 0) ----------

SceneMeta buildForceBalance(World& w, const ForceBalanceParams& p) {
    // Шар на двух наклонных пружинах между якорями. В равновесии
    // T₁ + T₂ + mg = 0 (замкнутый треугольник сил); смещённый шар
    // возвращается — равновесие устойчивое. Колебания затухают
    // (вязкое демпфирование в пружинах).
    Body ball;
    ball.setMass(p.m);
    ball.pos = {p.x0, 0.0};
    ball.radius = 0.32;
    w.addBody(ball);
    Body a1, a2;
    a1.setMass(0.0);
    a1.pos = {-p.spread, p.H};
    a1.radius = 0.07;
    a2.setMass(0.0);
    a2.pos = {p.spread, p.H};
    a2.radius = 0.07;
    w.addBody(a2);
    w.addBody(a1); // порядок: якорь1 — 3-е тело (см. springs ниже)
    // Индексы: 0 — шар, 1 — правый якорь, 2 — левый якорь.
    // Пружины недеформированы при шаре в (0, 0): длина = hypot(spread, H).
    const double len0 = std::hypot(p.spread, p.H);
    w.setForces([k1 = p.k1, k2 = p.k2, len0, g = p.g](std::vector<Body>& bs) {
        forces::gravity(bs, 0.0, -g);
        forces::spring(bs, 0, 1, k2, len0, 2.0);
        forces::spring(bs, 0, 2, k1, len0, 2.0);
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    // Равновесие по вертикали: суммарная вертикальная проекция натяжений
    // двух пружин = mg: (k₁+k₂)·sin²α·|y_eq| = mg → y_eq = −mg/((k₁+k₂)sin²α).
    const double sinA = p.H / len0; // sin угла пружины к горизонту при y=0
    const double yEq = -p.m * p.g / ((p.k1 + p.k2) * sinA * sinA);
    const double period = 2.0 * kPi *
        std::sqrt(p.m / ((p.k1 + p.k2) * sinA * sinA));
    const double tAuto = std::min(2.5 * period + 1.5, 20.0);
    const double tEff = p.duration > 0.0 ? p.duration : tAuto;

    SceneMeta meta;
    meta.id = "force_balance";
    meta.section = "statics";
    meta.title = "Равновесие сил (ΣF = 0)";
    char sub[300];
    std::snprintf(sub, sizeof(sub),
                  "шар m = %.1f кг на двух пружинах: T₁ + T₂ + mg = 0 → "
                  "равновесие на y = %.2f м; смещение x₀ = %.1f м "
                  "возвращается, колебания затухают",
                  p.m, yEq, p.x0);
    meta.subtitle = sub;
    meta.notes = "Сместите шар — равнодействующая двух натяжений и силы "
                 "тяжести возвращает его к положению равновесия: "
                 "устойчивое равновесие. Пунктир — параллелограмм: "
                 "диагональ T₁ + T₂ равна по модулю mg и противоположна "
                 "ей — три силы образуют замкнутый треугольник, их "
                 "векторная сумма равна нулю. В равновесии ускорение "
                 "равно нулю, шар покоится.";
    meta.theory = "Чтобы тело находилось в равновесии, необходимо, чтобы "
                  "равнодействующая всех приложенных к нему сил была "
                  "равна нулю: F⃗₁ + F⃗₂ + F⃗₃ + … = 0. При вычислении "
                  "равнодействующей все силы можно прикладывать к центру "
                  "масс. Три уравновешенные силы образуют замкнутый "
                  "треугольник (правило треугольника сил): каждая сторона "
                  "— вектор силы, построенный последовательно. Если "
                  "равнодействующая не равна нулю, тело получает ускорение "
                  "a⃗ = F⃗/m — это уже динамика, а не статика. Силы, "
                  "приложенные к РАЗНЫМ телам (например, пара III закона "
                  "Ньютона), складывать нельзя — уравновешиваться могут "
                  "только силы, действующие на одно тело.";
    meta.formulas = {
        {"F₁ + F₂ + F₃ + … = 0", "условие равновесия тела"},
        {"T₁·sinα + T₂·sinβ = mg", "проекции на вертикаль (шар на подвесах)"},
        {"T₁·cosα = T₂·cosβ", "проекции на горизонталь"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    meta.axes = true;
    meta.springs = {{0, 1}, {0, 2}};
    meta.bodies = {
        {"шар", p.m, 0.4, false, "#8cc8ff", "#3c78ff", "#32508c", false,
         "", 0.0},
        {"якорь 2", 0.0, 0.07, true, "#9aa4b8", "#9aa4b8", "#9aa4b8",
         false, "", 0.0},
        {"якорь 1", 0.0, 0.07, true, "#9aa4b8", "#9aa4b8", "#9aa4b8",
         false, "", 0.0},
    };
    meta.fields = {
        {"m", "масса шара", "кг", 0.5, 6.0, 0.1, p.m},
        {"k1", "жёсткость левой пружины", "Н/м", 10.0, 120.0, 1.0, p.k1},
        {"k2", "жёсткость правой пружины", "Н/м", 10.0, 120.0, 1.0, p.k2},
        {"x0", "начальное смещение x₀", "м", 0.1, 1.6, 0.05, p.x0},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1, p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 25, 0.5, p.duration},
    };
    // Порядок: T₁ (левая), T₂ (правая), mg — параллелограмм строится по
    // первым двум, диагональ = −mg: наглядное ΣF = 0.
    meta.forceVecs = {
        {0, "T₁", "#ff6b6b"},
        {0, "T₂", "#6bb5ff"},
        {0, "mg", "#e8e8e8"},
    };
    meta.forceParallelogram = true;
    meta.forceValues = [k1 = p.k1, k2 = p.k2, g = p.g, m = p.m, len0]
                       (const std::vector<Body>& bs, double) {
        const Body& b = bs[0];
        // Натяжение пружины: T = k·(длина − len0) вдоль пружины
        auto T = [&](int j, double k) {
            Vec2 r = bs[j].pos - b.pos; // от шара к якорю — сила натяжения
            const double d = r.len();
            return d > 0.0 ? r * ((d - len0) * k / d) : Vec2{};
        };
        return std::vector<Vec2>{T(2, k1), T(1, k2), Vec2{0.0, -m * g}};
    };
    meta.totalEnergy = [k1 = p.k1, k2 = p.k2, g = p.g](const std::vector<Body>& bs) {
        const Body& b = bs[0];
        auto pe = [&](int j, double k) {
            const double d = (bs[j].pos - b.pos).len();
            return 0.5 * k * d * d;
        };
        return 0.5 * b.mass * b.vel.len2() + b.mass * g * b.pos.y +
               pe(1, k2) + pe(2, k1);
    };
    return meta;
}

ForceBalanceParams makeForceBalanceParams(
        const std::map<std::string, double>& in) {
    World w;
    const auto def = buildForceBalance(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    ForceBalanceParams p;
    p.m = field("m", get(in, "m", p.m));
    p.k1 = field("k1", get(in, "k1", p.k1));
    p.k2 = field("k2", get(in, "k2", p.k2));
    p.x0 = field("x0", get(in, "x0", p.x0));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------- Статика: момент силы ----------

SceneMeta buildMoment(World& w, const MomentParams& p) {
    // Сила F приложена к рычагу на расстоянии d от оси под углом β к
    // балке (сила «прикреплена» к рычагу — тянем за ручку). Плечо —
    // перпендикуляр от оси к линии действия силы: d_плечо = d·|sinβ|.
    // Момент M = −F·d·sinβ (минус — против часовой при β > 0: сила
    // «вверх от балки» вращает против часовой). Знаки: по часовой +.
    // Рычаг невесомый, вся инерция — в точке приложения: I = m·d².
    auto st = std::make_shared<RotState>();
    Body beam, tip;
    beam.setMass(0.0);
    beam.pos = {0.0, 2.6}; // ось
    beam.radius = 0.0;
    tip.setMass(0.0);
    tip.pos = {p.d, 2.6};
    tip.radius = 0.05;
    w.addBody(beam); w.addBody(tip);

    const double dBeam = p.d + 0.5;
    const double I = p.mBeam * p.d * p.d;
    // Момент CW+: M(θ) = −F·d·sinβ (β CCW от балки; см. вывод в комментарии
    // файла: τ_z = Fd·sinβ, M_cw = −τ_z). Постоянен — сила следует за балкой.
    const double Mcw = -p.F * p.d * std::sin(p.betaDeg * kPi / 180.0);
    const double dt = 1.0 / 240.0;
    const double pivotY = 2.6;
    SceneMeta meta;
    meta.stepHook = [st, Mcw, I, dt, d = p.d, pivotY](World& world, double t) {
        if (t > 0.0) { // симплектический Эйлер (трения нет — разгон)
            st->om += Mcw / I * dt;
            st->th += st->om * dt;
        }
        const Vec2 ax = beamAxis(st->th);
        world.body(0).pos = {0.0, pivotY};
        world.body(1).pos = Vec2{0.0, pivotY} + ax * d;
        // скорость точки приложения: v = ω × r (CW+)
        world.body(1).vel = Vec2{-st->om * ax.y, st->om * ax.x} * d;
    };
    // Авто: до поворота на 300° ε = M/I: t = √(2·300°/ε), кап 20 с.
    const double eps = std::abs(Mcw) / I;
    const double tAuto = eps > 1e-6
        ? std::min(std::sqrt(2.0 * (300.0 * kPi / 180.0) / eps) + 0.4, 20.0)
        : 6.0;

    meta.id = "moment";
    meta.section = "statics";
    meta.title = "Момент силы";
    const double armLen = p.d * std::abs(std::sin(p.betaDeg * kPi / 180.0));
    char sub[320];
    std::snprintf(sub, sizeof(sub),
                  "F = %.1f Н на плече d = %.1f м, β = %.0f° → плечо силы "
                  "d·sinβ = %.2f м, M = %+.1f Н·м (%s), "
                  "ε = M/I = %.2f рад/с²",
                  p.F, p.d, p.betaDeg, armLen, Mcw,
                  Mcw >= 0.0 ? "по часовой" : "против часовой",
                  eps);
    meta.subtitle = sub;
    meta.notes = "Стрелки у оси O — знаки СТОРОН: правая «+» (уходит вниз "
                 "по часовой), левая «−» (вверх). Знак силы = сторона её "
                 "приложения: у вращающегося рычага знак F меняется, "
                 "когда ПЛЕЧО проходит вертикаль — конец перешёл на "
                 "другую сторону оси. Пунктир — линия действия силы: "
                 "бесконечная прямая, вдоль "
                 "которой тянет сила. Плечо — ПЕРПЕНДИКУЛЯР от оси "
                 "вращения к линии действия (размерная линия со "
                 "засечками): при β = 90° оно равно d, при β = 0 сила "
                 "проходит через ось и момент равен нулю. Дуга вокруг "
                 "оси — момент: по часовой стрелке — ПЛЮС, против — "
                 "минус. M = ±F·d·sinβ; чем больше плечо, тем меньшую "
                 "силу надо приложить для того же результата. Рычаг "
                 "разгоняется: ε = M/I.";
    meta.theory = "Вращающее действие силы зависит не только от её "
                  "величины, но и от расстояния между линией действия "
                  "силы и осью вращения. Длина перпендикуляра, "
                  "проведённого от оси вращения до линии действия силы, "
                  "называется плечом силы. Момент силы — произведение "
                  "модуля силы F на плечо d: M = ±F·d. Правило знаков: "
                  "момент силы, вращающей тело ПО ЧАСОВОЙ СТРЕЛКЕ, — "
                  "положительный, против часовой — отрицательный (если "
                  "взять знаки наоборот, ничего не изменится — важно "
                  "лишь применять одно правило в рамках одной задачи). "
                  "Момент равен нулю, если линия действия силы проходит "
                  "через ось. Моменты измеряются в ньютон-метрах (Н·м). "
                  "Одно и то же значение момента можно получить большой "
                  "силой с малым плечом или малой силой с большим "
                  "плечом: чем больше плечо, тем меньшая сила нужна.";
    meta.formulas = {
        {"M = ±F·d", "момент силы: сила × плечо (Н·м)"},
        {"d_плечо = d·sin β", "плечо — перпендикуляр к линии действия"},
        {"ε = M / I", "угловое ускорение рычага (I — момент инерции)"},
        {"M = 0", "если линия действия проходит через ось"},
    };
    meta.integrator = "symplectic-euler (1-DOF)";
    meta.dt = dt;
    meta.duration = p.duration > 0.0 ? p.duration : tAuto;
    meta.sampleEvery = 4;
    meta.axes = false;
    meta.leverAxes = true; // направляющие знаков сил: справа ↓, слева ↑
    meta.pedestal = true;
    meta.armPerp = true; // линия действия + перпендикуляр-плечо в UI
    meta.bodies = {
        {"рычаг", 0.0, 0.0, true, "#9aa4b8", "#9aa4b8", "#9aa4b8", false,
         "beam", 0.0},
        {"точка приложения", 0.0, 0.06, true, "#ffd166", "#ffd166",
         "#ffd166", false, "", 0.0},
    };
    meta.bodies[0].beamA = 0.5;
    meta.bodies[0].beamB = dBeam;
    meta.bodies[0].beamT = 0.13;
    meta.bodies[0].axisO = true; // буква O у оси вращения
    meta.fields = {
        {"F", "сила F", "Н", 0.5, 30.0, 0.5, p.F},
        {"d", "расстояние до оси d", "м", 0.4, 3.0, 0.1, p.d},
        {"betaDeg", "угол силы к балке β (−90 — по час.)", "°", -180.0,
         180.0, 5.0, p.betaDeg},
        {"mBeam", "масса рычага (инерция)", "кг", 0.5, 8.0, 0.1, p.mBeam},
        {"duration", "длительность (0 — авто)", "с", 0, 25, 0.5, p.duration},
    };
    meta.forceVecs = {
        {1, "F", "#ff6b6b"},
    };
    // Сила «прикреплена» к рычагу: направление поворачивается вместе с
    // балкой; в мировой СК — угол (β − θ) от горизонтали.
    meta.forceValues = [F = p.F, beta = p.betaDeg * kPi / 180.0, st]
                       (const std::vector<Body>&, double) {
        const double ang = beta - st->th;
        return std::vector<Vec2>{Vec2{F * std::cos(ang), F * std::sin(ang)}};
    };
    meta.momentVecs = {
        {0, "M", "#ff9d42"},
    };
    meta.momentValues = [Mcw](const std::vector<Body>&, double) {
        return std::vector<double>{Mcw};
    };
    meta.rotations = [st](const std::vector<Body>&, double) {
        return std::vector<double>{st->th * 180.0 / kPi, 0.0};
    };
    meta.totalEnergy = [I, st](const std::vector<Body>&) {
        return 0.5 * I * st->om * st->om;
    };
    meta.stopWhen = [st](const std::vector<Body>&, double) {
        return std::abs(st->th) > 360.0 * kPi / 180.0; // полный оборот
    };
    return meta;
}

MomentParams makeMomentParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildMoment(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    MomentParams p;
    p.F = field("F", get(in, "F", p.F));
    p.d = field("d", get(in, "d", p.d));
    p.betaDeg = field("betaDeg", get(in, "betaDeg", p.betaDeg));
    p.mBeam = field("mBeam", get(in, "mBeam", p.mBeam));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------- Статика: правило моментов (рычаг) ----------

SceneMeta buildLever(World& w, const LeverParams& p) {
    // Невесомый рычаг на стойке: грузы m₁ (плечо d₁, минус) и m₂ (d₂,
    // плюс). Момент груза относительно оси: M = ±mgd·cosθ (по часовой
    // плюс). ΣM = g·cosθ·(m₂d₂ − m₁d₁): при m₁d₁ = m₂d₂ рычаг в
    // равновесии, иначе поворачивается стороной большего момента и с
    // затуханием зависает тяжёлым концом вниз.
    auto st = std::make_shared<RotState>();
    st->th = p.theta0Deg * kPi / 180.0;
    Body beam, g1, g2;
    beam.setMass(0.0);
    beam.pos = {0.0, 2.8};
    g1.setMass(0.0); // грузы «сидят» на рычаге — ведёт stepHook
    g2.setMass(0.0);
    w.addBody(beam); w.addBody(g1); w.addBody(g2);

    const double I = p.m1 * p.d1 * p.d1 + p.m2 * p.d2 * p.d2;
    // Трение в оси (кг·м²/с): ζ ≈ 0.35 — пара качаний и рычаг зависает.
    const double cDamp = 0.35 * 2.0 * std::sqrt(I * p.g *
                         std::abs(p.m2 * p.d2 - p.m1 * p.d1));
    const double dt = 1.0 / 240.0;
    const double pivotY = 2.8;
    SceneMeta meta;
    meta.stepHook = [st, m1 = p.m1, m2 = p.m2, d1 = p.d1, d2 = p.d2,
                     g = p.g, I, cDamp, dt, pivotY]
                    (World& world, double t) mutable {
        if (t > 0.0) {
            // ΣM (CW+) = g·cosθ·(m₂d₂ − m₁d₁); θ̈ = (ΣM − cω)/I
            const double M = g * std::cos(st->th) * (m2 * d2 - m1 * d1);
            st->om += (M - cDamp * st->om) / I * dt;
            st->th += st->om * dt;
        }
        const Vec2 ax = beamAxis(st->th);
        // Грузы ВИСЯТ НА НИТЯХ под рычагом: точка подвеса — на балке,
        // груз отвесно под ней (нить вертикальна, длина hang).
        constexpr double hang = 0.85;
        world.body(0).pos = {0.0, pivotY};
        world.body(1).pos = Vec2{0.0, pivotY} + ax * (-d1) + Vec2{0.0, -hang};
        world.body(2).pos = Vec2{0.0, pivotY} + ax * (d2) + Vec2{0.0, -hang};
        // v = ω × r (CW+) точки подвеса: груз движется вместе с ней
        // (нить не меняет длины и остаётся вертикальной)
        world.body(1).vel = Vec2{-st->om * ax.y, st->om * ax.x} * (-d1);
        world.body(2).vel = Vec2{-st->om * ax.y, st->om * ax.x} * (d2);
    };

    const bool balanced = std::abs(p.m1 * p.d1 - p.m2 * p.d2) < 1e-9;
    // Авто: уравновешен — 3 с показать статичность; иначе — период
    // малых колебаний вокруг нижнего положения (ЦТ под осью) + запас.
    const double kRest = p.g * std::abs(p.m2 * p.d2 - p.m1 * p.d1);
    const double T0 = kRest > 1e-9
        ? 2.0 * kPi * std::sqrt(I / kRest) : 3.0;
    const double tAuto = std::min(2.5 * T0 + 1.0, 20.0);
    const double tEff = p.duration > 0.0 ? p.duration
                        : (balanced ? 3.5 : tAuto);

    meta.id = "levers";
    meta.section = "statics";
    meta.title = "Правило моментов (рычаг)";
    char sub[320];
    if (balanced)
        std::snprintf(sub, sizeof(sub),
                      "m₁d₁ = %.1f·%.1f = %.1f = m₂d₂ = %.1f·%.1f → "
                      "ΣM = 0: рычаг в равновесии (θ₀ = %.0f° — безразлично "
                      "удерживается)", p.m1, p.d1, p.m1 * p.d1, p.m2, p.d2,
                      p.theta0Deg);
    else
        std::snprintf(sub, sizeof(sub),
                      "M₁ = −m₁gd₁ = %.1f Н·м (против час.), M₂ = +m₂gd₂ = "
                      "%.1f Н·м (по час.) → ΣM = %+.1f Н·м: рычаг "
                      "поворачивается стороной большего момента",
                      -p.m1 * p.g * p.d1, p.m2 * p.g * p.d2,
                      p.g * (p.m2 * p.d2 - p.m1 * p.d1));
    meta.subtitle = sub;
    meta.notes = "Грузы висят на НИТЯХ под рычагом (отвесно). Стрелки у "
                 "оси O — знаки СТОРОН: правая «+», левая «−»; знак силы "
                 "= сторона приложения: m₁g слева — «−», m₂g справа — «+», "
                 "сила на самой оси (N) — без знака. Дуги вокруг оси — "
                 "моменты сил: по "
                 "часовой стрелке — ПЛЮС (правый груз тянет свою сторону "
                 "вниз), против "
                 "часовой — МИНУС (левый). Рычаг в равновесии, если "
                 "алгебраическая сумма моментов равна нулю: m₁d₁ = m₂d₂ "
                 "(золотое правило рычага). Подберите m₂ или d₂ — и "
                 "рычаг замрёт. Неравноплечий рычаг даёт выигрыш в силе: "
                 "F₂ = F₁·d₁/d₂ — но во столько же проигрывает в пути "
                 "(золотое правило механики).";
    meta.theory = "Тело с неподвижной осью вращения находится в "
                  "равновесии, если алгебраическая сумма моментов всех "
                  "приложенных сил относительно этой оси равна нулю: "
                  "M₁ + M₂ + M₃ + … = 0. Моменты берут со знаками: в "
                  "этих сценах по часовой стрелке — плюс, против — "
                  "минус. В общем случае, когда тело может и "
                  "поступательно двигаться, для равновесия нужны ОБА "
                  "условия: равенство нулю равнодействующей сил И "
                  "равенство нулю суммы моментов. Алгоритм решения задач: "
                  "нарисовать все силы с точками приложения; выбрать ось "
                  "вращения в точке приложения самой «ненужной» силы "
                  "(её момент обнулится); записать правило моментов с "
                  "знаками; при необходимости добавить ΣF = 0. Рычаг с "
                  "осью в геометрическом центре — равноплечий (весы): "
                  "на чашках равные грузы — весы в равновесии. "
                  "Неравноплечий рычаг изменяет силу: F₁/F₂ = d₂/d₁.";
    meta.formulas = {
        {"M = ±F·d", "момент силы (по часовой — плюс)"},
        {"M₁ + M₂ + M₃ + … = 0", "правило моментов (равновесие)"},
        {"m₁·d₁ = m₂·d₂", "рычаг в равновесии (веса грузов × плечи)"},
        {"F₁·d₁ = F₂·d₂", "неравноплечий рычаг: выигрыш в силе"},
    };
    meta.integrator = "symplectic-euler (1-DOF)";
    meta.dt = dt;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    meta.axes = false;
    meta.leverAxes = true; // направляющие знаков сил: справа ↓, слева ↑
    meta.pedestal = true;
    meta.hangStrings = {{0, -p.d1, 1}, {0, p.d2, 2}}; // нити грузов
    meta.bodies = {
        {"рычаг", 0.0, 0.0, true, "#9aa4b8", "#9aa4b8", "#9aa4b8", false,
         "beam", 0.0},
        {"груз 1", p.m1, 0.55, true, "#ff9d9d", "#ff5252", "#7a2e2e",
         false, "block", 0.0},
        {"груз 2", p.m2, 0.55, true, "#9dc4ff", "#3c78ff", "#2e4a7a",
         false, "block", 0.0},
    };
    meta.bodies[0].beamA = p.d1 + 0.35;
    meta.bodies[0].beamB = p.d2 + 0.35;
    meta.bodies[0].beamT = 0.14;
    meta.bodies[0].axisO = true; // буква O у оси вращения
    meta.fields = {
        {"m1", "масса груза 1 (лево)", "кг", 0.5, 8.0, 0.1, p.m1},
        {"m2", "масса груза 2 (право)", "кг", 0.5, 8.0, 0.1, p.m2},
        {"d1", "плечо d₁ (лево)", "м", 0.4, 2.8, 0.1, p.d1},
        {"d2", "плечо d₂ (право)", "м", 0.4, 2.8, 0.1, p.d2},
        {"theta0Deg", "начальный наклон θ₀", "°", -30.0, 30.0, 1.0,
         p.theta0Deg},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1, p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 25, 0.5, p.duration},
    };
    // Силы: два веса на грузах + реакция оси на рычаге.
    meta.forceVecs = {
        {1, "m₁g", "#e8e8e8"},
        {2, "m₂g", "#e8e8e8"},
        {0, "N", "#7ce38b"},
    };
    meta.forceValues = [st, m1 = p.m1, m2 = p.m2, g = p.g, d1 = p.d1,
                        d2 = p.d2, I, cDamp](const std::vector<Body>&, double) {
        // v = ω×r; ускорение груза: a = ε×r + ω×(ω×r). Для честной N
        // достаточно вертикальной проекции: a_y = ε·ax_x·u − ω²·ax_y·u
        // (ax — ось балки). ε — по уравнению вращения:
        const double M = g * std::cos(st->th) * (m2 * d2 - m1 * d1);
        const double eps = (M - cDamp * st->om) / I;
        const Vec2 ax = beamAxis(st->th);
        // a(u) = eps·perp(r) − ω²·r, perp(r) для CW: (−ax.y, ax.x)·u
        auto accY = [&](double u) {
            return eps * ax.x * u - st->om * st->om * ax.y * u;
        };
        const double N = (m1 + m2) * g + m1 * accY(-d1) + m2 * accY(d2);
        return std::vector<Vec2>{
            Vec2{0.0, -m1 * g}, Vec2{0.0, -m2 * g}, Vec2{0.0, N}};
    };
    meta.momentVecs = {
        {0, "M₁", "#ff5252"},
        {0, "M₂", "#3c78ff"},
    };
    meta.momentValues = [st, m1 = p.m1, m2 = p.m2, d1 = p.d1, d2 = p.d2,
                         g = p.g](const std::vector<Body>&, double) {
        const double c = std::cos(st->th);
        return std::vector<double>{-m1 * g * d1 * c, m2 * g * d2 * c};
    };
    char lb1[40], lb2[40];
    std::snprintf(lb1, sizeof(lb1), "d₁ = %.1f м", p.d1);
    std::snprintf(lb2, sizeof(lb2), "d₂ = %.1f м", p.d2);
    meta.armDims = {
        {0, -p.d1, 0.0, lb1, -1.0},
        {0, 0.0, p.d2, lb2, 1.0},
    };
    meta.rotations = [st](const std::vector<Body>&, double) {
        return std::vector<double>{st->th * 180.0 / kPi, 0.0, 0.0};
    };
    meta.totalEnergy = [st, I, m1 = p.m1, m2 = p.m2, g = p.g, d1 = p.d1,
                        d2 = p.d2, pivotY = 2.8](const std::vector<Body>&) {
        const Vec2 ax = beamAxis(st->th);
        const double y1 = pivotY + (-d1) * ax.y - 0.85; // − нити грузов
        const double y2 = pivotY + d2 * ax.y - 0.85;
        return 0.5 * I * st->om * st->om + m1 * g * y1 + m2 * g * y2;
    };
    (void)balanced;
    return meta;
}

LeverParams makeLeverParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildLever(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    LeverParams p;
    p.m1 = field("m1", get(in, "m1", p.m1));
    p.m2 = field("m2", get(in, "m2", p.m2));
    p.d1 = field("d1", get(in, "d1", p.d1));
    p.d2 = field("d2", get(in, "d2", p.d2));
    p.theta0Deg = field("theta0Deg", get(in, "theta0Deg", p.theta0Deg));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------- Статика: неподвижный блок ----------

SceneMeta buildFixedPulley(World& w, const FixedPulleyParams& p) {
    // Диск с закреплённой осью, трос через верх: слева груз m, справа
    // тянут с силой F вниз. Нить невесома, трения нет: натяжение по обе
    // стороны одинаково T = F. Блок лишь меняет НАПРАВЛЕНИЕ силы:
    // равновесие при F = mg (выигрыша в силе нет). Груз — честное тело
    // World: ma = T − mg; рука — программное тело (нерастяжимый трос:
    // смещение руки равно смещению груза с обратным знаком).
    Body load, pulley, hand, mount;
    load.setMass(p.m);
    const double yPulley = 6.2, ceilH = 8.2;
    load.pos = {-0.85, yPulley - 2.2};
    load.radius = 0.5;
    w.addBody(load);
    pulley.setMass(0.0);
    pulley.pos = {0.0, yPulley};
    pulley.radius = 0.55;
    w.addBody(pulley);
    hand.setMass(0.0);
    hand.pos = {0.85, yPulley - 2.2};
    hand.radius = 0.1;
    w.addBody(hand);
    mount.setMass(0.0);
    mount.pos = {0.0, ceilH};
    mount.radius = 0.06;
    w.addBody(mount);
    // Индексы: 0 — груз, 1 — шкив, 2 — рука, 3 — крепёж на потолке.

    w.setForces([F = p.F, g = p.g](std::vector<Body>& bs) {
        // На груз: натяжение T = F вверх и тяжесть. Блок и рука —
        // программные/статичные тела, сил не требуют.
        bs[0].applyForce({0.0, F - bs[0].mass * g});
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double yLoad0 = load.pos.y, yHand0 = hand.pos.y;
    SceneMeta meta;
    meta.stepHook = [yLoad0, yHand0](World& world, double) {
        // Рука зеркальна грузу: груз вверх на Δ — рука вниз на Δ
        // (нерастяжимый трос через неподвижный блок).
        const double y = world.body(0).pos.y;
        world.body(2).pos.y = yHand0 - (y - yLoad0);
        world.body(2).vel.y = -world.body(0).vel.y;
    };

    const bool eq = std::abs(p.F - p.m * p.g) < 1e-9;
    const double a = (p.F - p.m * p.g) / p.m;
    // Авто: равновесие — 4 с статики; движение — пока груз не уедет
    // на 1.8 м от старта.
    const double tAuto = std::abs(a) > 0.02
        ? std::min(std::sqrt(2.0 * 1.8 / std::abs(a)) + 0.3, 12.0) : 4.0;
    const double tEff = p.duration > 0.0 ? p.duration : tAuto;

    meta.id = "fixed_pulley";
    meta.section = "statics";
    meta.title = "Неподвижный блок";
    char sub[320];
    if (eq)
        std::snprintf(sub, sizeof(sub),
                      "F = %.2f Н = mg = %.2f Н → T = F = mg: груз в "
                      "равновесии. Блок не даёт выигрыша в силе — только "
                      "меняет её направление", p.F, p.m * p.g);
    else
        std::snprintf(sub, sizeof(sub),
                      "F = %.2f Н, mg = %.2f Н → a = (F − mg)/m = %+.2f м/с² "
                      "(%s)", p.F, p.m * p.g, a,
                      a > 0.0 ? "груз идёт вверх" : "груз опускается");
    meta.subtitle = sub;
    meta.notes = "Неподвижный блок — диск с закреплённой осью, через "
                 "который переброшена нить. Если трения нет и нить "
                 "невесома, натяжение по обе стороны одинаково: T = F. "
                 "Сила тяжести груза уравновешивается натяжением при "
                 "F = mg — выигрыша в силе НЕТ, блок лишь позволяет "
                 "тянуть вниз вместо подъёма вверх. Реакция оси N = 2T "
                 "передаётся кронштейну. Уменьшите F — груз поедет вниз, "
                 "увеличьте — вверх: это уже II закон Ньютона.";
    meta.theory = "Простые механизмы — устройства, преобразующие величину "
                  "или направление силы. Для всех них справедливо золотое "
                  "правило механики: выигрываем в силе — проигрываем в "
                  "перемещении. Неподвижный блок — диск с закреплённой "
                  "осью, через который переброшена нить: он используется "
                  "для изменения направления приложения силы. Если трение "
                  "в блоке отсутствует и нить невесома, сила натяжения "
                  "нити до и после блока не изменяется: T = F. "
                  "Неподвижный блок не даёт ни выигрыша в силе, ни "
                  "проигрыша в перемещении.";
    meta.formulas = {
        {"T = F = mg", "равновесие груза на неподвижном блоке"},
        {"N = 2T", "реакция оси блока (кронштейн держит обе ветви)"},
        {"a = (F − mg)/m", "если F ≠ mg — II закон Ньютона"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    meta.ceilH = ceilH;
    meta.ropes = {{0, 1}, {1, 2}}; // трос: груз — шкив — рука
    meta.axes = true;
    meta.bodies = {
        {"груз", p.m, 0.5, false, "#c9a06b", "#8a6238", "#5c4225", false,
         "block", 0.0},
        {"шкив", 0.0, 0.55, true, "#9aa4b8", "#9aa4b8", "#9aa4b8", false,
         "pulley", 0.0},
        {"свободный конец (рука)", 0.0, 0.12, true, "#ffd166", "#ffd166",
         "#ffd166", false, "", 0.0},
        {"крепёж", 0.0, 0.06, true, "#9aa4b8", "#9aa4b8", "#9aa4b8",
         false, "", 0.0},
    };
    meta.bodies[1].axisO = true; // буква O у оси шкива
    meta.fields = {
        {"m", "масса груза", "кг", 0.5, 8.0, 0.1, p.m},
        {"F", "сила на свободном конце", "Н", 0.5, 60.0, 0.1, p.F},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1, p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 15, 0.5, p.duration},
    };
    // Силы: mg и T на грузе, F на руке, N = 2T на оси шкива.
    meta.forceVecs = {
        {0, "mg", "#e8e8e8"},
        {0, "T", "#7ce38b"},
        {2, "F", "#ff6b6b"},
        {1, "N", "#55e6ff"},
    };
    meta.forceValues = [F = p.F, g = p.g, m = p.m](const std::vector<Body>&,
                                                    double) {
        return std::vector<Vec2>{
            {0.0, -m * g}, {0.0, F}, {0.0, -F}, {0.0, 2.0 * F}};
    };
    meta.totalEnergy = [g = p.g](const std::vector<Body>& bs) {
        return 0.5 * bs[0].mass * bs[0].vel.len2() +
               bs[0].mass * g * bs[0].pos.y;
    };
    meta.stopWhen = [](const std::vector<Body>& bs, double) {
        return bs[0].pos.y > 8.0 || bs[0].pos.y < 1.2;
    };
    return meta;
}

FixedPulleyParams makeFixedPulleyParams(
        const std::map<std::string, double>& in) {
    World w;
    const auto def = buildFixedPulley(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    FixedPulleyParams p;
    p.m = field("m", get(in, "m", p.m));
    p.F = field("F", get(in, "F", p.F));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------- Статика: подвижный блок ----------

SceneMeta buildMovablePulley(World& w, const MovablePulleyParams& p) {
    // Груз m висит на оси ПОДВИЖНОГО блока; трос: левый конец закреплён
    // на потолке, идёт вниз, обхватывает блок СНИЗУ и уходит вверх к
    // руке. Две ветви держат груз: 2T = mg при равновесии → F = T =
    // mg/2 — выигрыш в силе ×2. Золотое правило: рука проходит ВДВОЕ
    // больший путь, чем груз. Блок + груз — честное тело World:
    // ma = 2F − mg; рука — программная (трос нерастяжим: рука вверх
    // ровно на 2× смещения блока).
    Body pulley, anchor, hand, box;
    pulley.setMass(p.m); // блок с грузом — одно тело массы m
    const double ceilH = 9.0;
    const double R = 0.45;
    const double y0 = ceilH - 4.2;
    pulley.pos = {0.0, y0};
    pulley.radius = R;
    w.addBody(pulley);
    anchor.setMass(0.0);
    anchor.pos = {-R, ceilH};
    anchor.radius = 0.06;
    w.addBody(anchor);
    hand.setMass(0.0);
    hand.pos = {R, ceilH - 3.0};
    hand.radius = 0.1;
    w.addBody(hand);
    box.setMass(0.0); // ящик груза под блоком — рисуется, ведёт stepHook
    box.pos = {0.0, y0 - 0.95};
    box.radius = 0.7;
    w.addBody(box);
    // Индексы: 0 — блок с грузом, 1 — крепёж, 2 — рука, 3 — ящик.

    w.setForces([F = p.F, g = p.g](std::vector<Body>& bs) {
        bs[0].applyForce({0.0, 2.0 * F - bs[0].mass * g});
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    SceneMeta meta;
    meta.stepHook = [y0](World& world, double) {
        // Золотое правило: рука вверх на 2Δ при подъёме блока на Δ.
        const double y = world.body(0).pos.y;
        world.body(2).pos.y = (9.0 - 3.0) + 2.0 * (y - y0);
        world.body(2).vel.y = 2.0 * world.body(0).vel.y;
        // ящик жёстко под блоком
        world.body(3).pos = {world.body(0).pos.x,
                             world.body(0).pos.y - 0.95};
        world.body(3).vel = world.body(0).vel;
    };

    const bool eq = std::abs(2.0 * p.F - p.m * p.g) < 1e-9;
    const double a = (2.0 * p.F - p.m * p.g) / p.m;
    const double tAuto = std::abs(a) > 0.02
        ? std::min(std::sqrt(2.0 * 1.7 / std::abs(a)) + 0.3, 12.0) : 4.0;
    const double tEff = p.duration > 0.0 ? p.duration : tAuto;

    meta.id = "movable_pulley";
    meta.section = "statics";
    meta.title = "Подвижный блок";
    char sub[340];
    if (eq)
        std::snprintf(sub, sizeof(sub),
                      "F = %.2f Н = mg/2 = %.2f Н → 2T = mg: груз в "
                      "равновесии, выигрыш в силе ×2", p.F, p.m * p.g / 2.0);
    else
        std::snprintf(sub, sizeof(sub),
                      "F = %.2f Н, mg/2 = %.2f Н → 2F − mg = %+.2f Н, "
                      "a = (2F − mg)/m = %+.2f м/с² (%s); рука проходит "
                      "вдвое больший путь", p.F, p.m * p.g / 2.0,
                      2.0 * p.F - p.m * p.g, a,
                      a > 0.0 ? "груз идёт вверх" : "груз опускается");
    meta.subtitle = sub;
    meta.notes = "Подвижный блок — диск, ось которого движется "
                 "поступательно вместе с грузом. Трос держит груз ДВУМЯ "
                 "ветвями: при равновесии 2T = mg, и рука тянет с силой "
                 "всего F = T = mg/2 — выигрыш в силе ×2. Но золотое "
                 "правило механики: конец троса (рука) проходит ВДВОЕ "
                 "больший путь, чем груз — выигрываем в силе, проигрываем "
                 "в перемещении. Обе силы T на блоке и mg на ящике "
                 "показаны стрелками; убедитесь: работа силы руки "
                 "F·2h равна работе подъёма груза mg·h.";
    meta.theory = "Подвижный блок — диск, на ось которого действует "
                  "груз, а сам блок движется поступательно. Трос "
                  "удерживается двумя ветвями, каждая с натяжением T, "
                  "поэтому подвижный блок позволяет уменьшить силу в "
                  "два раза: F = mg/2, одновременно вдвое увеличив "
                  "необходимое перемещение конца троса. Это золотое "
                  "правило механики: простой механизм не создаёт "
                  "энергию — выигрыш в силе всегда оплачен проигрышем "
                  "в перемещении (рычаг, наклонная плоскость, блоки — "
                  "все). Комбинации блоков (полиспаст) дают больший "
                  "выигрыш: n подвижных ветвей → F = mg/n.";
    meta.formulas = {
        {"2T = mg", "равновесие подвижного блока (две ветви)"},
        {"F = T = mg/2", "выигрыш в силе ×2"},
        {"s_руки = 2·s_груза", "проигрыш в перемещении ×2 (золотое правило)"},
        {"F·2h = mg·h", "работа не изменяется"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    meta.ceilH = ceilH;
    meta.ropes = {{1, 0}, {0, 2}}; // крепёж — блок — рука (обхват снизу)
    meta.axes = true;
    meta.bodies = {
        {"блок с грузом", p.m, R, false, "#9aa4b8", "#9aa4b8", "#9aa4b8",
         false, "pulley", 0.0},
        {"крепёж", 0.0, 0.06, true, "#9aa4b8", "#9aa4b8", "#9aa4b8",
         false, "", 0.0},
        {"свободный конец (рука)", 0.0, 0.12, true, "#ffd166", "#ffd166",
         "#ffd166", false, "", 0.0},
        {"груз", p.m, 0.7, true, "#c9a06b", "#8a6238", "#5c4225", false,
         "block", 0.0},
    };
    meta.bodies[0].axisO = true; // буква O у оси подвижного блока
    meta.fields = {
        {"m", "масса груза", "кг", 0.5, 10.0, 0.1, p.m},
        {"F", "сила на свободном конце", "Н", 0.5, 80.0, 0.5, p.F},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1, p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 15, 0.5, p.duration},
    };
    // Силы: два T вверх на блоке (из мест контакта ветвей), mg на ящике.
    meta.forceVecs = {
        {0, "T", "#7ce38b", -0.85, -0.32},
        {0, "T", "#7ce38b", 0.85, -0.32},
        {3, "mg", "#e8e8e8"},
    };
    meta.forceValues = [F = p.F, g = p.g, m = p.m](const std::vector<Body>&,
                                                    double) {
        return std::vector<Vec2>{
            {0.0, F}, {0.0, F}, {0.0, -m * g}};
    };
    meta.totalEnergy = [g = p.g](const std::vector<Body>& bs) {
        return 0.5 * bs[0].mass * bs[0].vel.len2() +
               bs[0].mass * g * bs[0].pos.y;
    };
    meta.stopWhen = [ceilH](const std::vector<Body>& bs, double) {
        return bs[0].pos.y > ceilH - 1.1 || bs[2].pos.y > ceilH - 0.4 ||
               bs[0].pos.y < 2.0;
    };
    return meta;
}

MovablePulleyParams makeMovablePulleyParams(
        const std::map<std::string, double>& in) {
    World w;
    const auto def = buildMovablePulley(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    MovablePulleyParams p;
    p.m = field("m", get(in, "m", p.m));
    p.F = field("F", get(in, "F", p.F));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------- Статика: наклонная плоскость (простой механизм) ----------

SceneMeta buildInclineHold(World& w, const InclineHoldParams& p) {
    // Брусок на гладкой наклонной плоскости удерживается силой F вдоль
    // плоскости. Выигрыш в силе: F = mg·sinα << mg (α = 30° — вдвое).
    // Золотое правило: путь по плоскости L = h/sinα — проигрыш в пути.
    // μ = 0: при F = mg·sinα брусок в равновесии (безразличном вдоль
    // плоскости), при меньшей — скользит вниз с a = g·sinα − F/m.
    const double ang = p.angleDeg * kPi / 180.0;
    const Vec2 tHat{std::cos(ang), std::sin(ang)};   // вверх вдоль плоскости
    const Vec2 nHat{-std::sin(ang), std::cos(ang)};  // нормаль от плоскости
    const double planeLen = 16.0 / std::cos(ang);
    const double s0 = 0.80 * planeLen; // старт: 80% вверх по плоскости

    Body block;
    block.setMass(p.m);
    block.pos = tHat * s0 + nHat * 0.45;
    block.radius = 0.9;
    w.addBody(block);
    w.setForces([tHat, nHat, F = p.F, N = p.m * p.g * std::cos(ang),
                 g = p.g](std::vector<Body>& bs) {
        bs[0].applyForce(Vec2{0.0, -g * bs[0].mass} + nHat * N + tHat * F);
    });
    w.setIntegrator(std::make_unique<VelocityVerlet>());

    const double need = p.m * p.g * std::sin(ang); // сила удержания
    const bool eq = std::abs(p.F - need) < 1e-9;
    const double a = p.g * std::sin(ang) - p.F / p.m; // вдоль плоскости
    // Авто: равновесие — 4 с; скольжение вниз — до съезда.
    const double tAuto = std::abs(a) > 0.03
        ? std::min(std::sqrt(2.0 * (s0 - 1.5) / std::abs(a)) + 0.4, 12.0)
        : 4.0;
    const double tEff = p.duration > 0.0 ? p.duration : tAuto;

    SceneMeta meta;
    meta.id = "incline_hold";
    meta.section = "statics";
    meta.title = "Наклонная плоскость (механизм)";
    char sub[340];
    if (eq)
        std::snprintf(sub, sizeof(sub),
                      "α = %.0f°: F = mg·sinα = %.1f Н удерживает брусок "
                      "(mg = %.1f Н — выигрыш в силе %.2f×, проигрыш в "
                      "пути 1/sinα = %.2f×)", p.angleDeg, need, p.m * p.g,
                      p.m * p.g / need, 1.0 / std::sin(ang));
    else
        std::snprintf(sub, sizeof(sub),
                      "α = %.0f°: нужна F = mg·sinα = %.1f Н, а F = %.1f Н "
                      "→ a = g·sinα − F/m = %+.2f м/с² (%s)", p.angleDeg,
                      need, p.F, a,
                      a > 0.0 ? "скользит вниз" : "тащим вверх");
    meta.subtitle = sub;
    meta.notes = "Наклонная плоскость — простой механизм для подъёма "
                 "тяжестей: при малом угле и малом трении удерживающая "
                 "сила F = mg·sinα значительно меньше веса mg. За "
                 "выигрыш в силе платят путём: подъём по плоскости "
                 "L = h/sinα длиннее высоты h (золотое правило: "
                 "F·L = mg·h). Оси повёрнуты вдоль плоскости: сила F "
                 "положительна вверх вдоль неё, mg даёт проекцию "
                 "mg·sinα вниз. Уменьшите F — брусок поедет вниз, "
                 "поставьте ровно mg·sinα — замрёт.";
    meta.theory = "Наклонная плоскость — устройство, применяемое для "
                  "подъёма тяжестей: при достаточно малом угле наклона "
                  "и небольшом коэффициенте трения сила, которую "
                  "необходимо приложить, чтобы поднять тело вдоль "
                  "плоскости, может быть значительно меньше веса тела. "
                  "При малом трении F = mg·sinα — в 1/sinα раз меньше "
                  "веса; при этом путь по плоскости L = h/sinα во "
                  "столько же раз больше высоты h. В полном соответствии "
                  "с золотым правилом механики: работа подъёма "
                  "F·L = mg·h не изменяется. Трение меняет условия: "
                  "брусок не соскальзывает, пока mg·sinα ≤ μ·mg·cosα, "
                  "то есть tgα ≤ μ (сцена «Наклонная плоскость» раздела "
                  "Динамика).";
    meta.formulas = {
        {"F = mg·sin α", "удерживающая сила вдоль плоскости (μ ≈ 0)"},
        {"N = mg·cos α", "реакция опоры (ось ⊥ плоскости)"},
        {"L = h / sin α", "проигрыш в пути (золотое правило)"},
        {"F·L = mg·h", "работа не зависит от механизма"},
    };
    meta.integrator = "verlet-velocity";
    meta.dt = 1.0 / 240.0;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    meta.overlay = Overlay::Ground;
    meta.inclineDeg = p.angleDeg;
    meta.inclineLen = 16.0;
    meta.axes = true;
    meta.axesXDeg = p.angleDeg;         // +x — вверх вдоль плоскости
    meta.axesYDeg = 90.0 + p.angleDeg;  // +y — от поверхности
    meta.pathDimBody = 0;               // путь бруска вдоль плоскости
    meta.bodies = {
        {"брусок", p.m, 0.9, false, "#c9a06b", "#8a6238", "#5c4225", false,
         "block", p.angleDeg},
    };
    meta.fields = {
        {"angleDeg", "угол плоскости α", "°", 5.0, 60.0, 1.0, p.angleDeg},
        {"m", "масса бруска", "кг", 0.5, 10.0, 0.1, p.m},
        {"F", "удерживающая сила вдоль плоскости", "Н", 0.0, 60.0, 0.1,
         p.F},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1, p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 15, 0.5, p.duration},
    };
    meta.forceVecs = {
        {0, "mg", "#e8e8e8"},
        {0, "N", "#7ce38b"},
        {0, "F", "#ffd166"},
    };
    meta.forceValues = [tHat, nHat, N = p.m * p.g * std::cos(ang),
                        F = p.F, g = p.g, m = p.m]
                       (const std::vector<Body>&, double) {
        return std::vector<Vec2>{
            {0.0, -m * g}, nHat * N, tHat * F};
    };
    meta.totalEnergy = [m = p.m, g = p.g](const std::vector<Body>& bs) {
        return 0.5 * m * bs[0].vel.len2() + m * g * bs[0].pos.y;
    };
    meta.stopWhen = [tHat](const std::vector<Body>& bs, double) {
        return bs[0].pos.dot(tHat) < 1.4; // доехал до низа плоскости
    };
    (void)eq;
    return meta;
}

InclineHoldParams makeInclineHoldParams(
        const std::map<std::string, double>& in) {
    World w;
    const auto def = buildInclineHold(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    InclineHoldParams p;
    p.angleDeg = field("angleDeg", get(in, "angleDeg", p.angleDeg));
    p.m = field("m", get(in, "m", p.m));
    p.F = field("F", get(in, "F", p.F));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------- Статика: центр тяжести системы тел ----------

SceneMeta buildComBeam(World& w, const ComBeamParams& p) {
    // Лёгкий стержень с грузами m₁ и m₂ на концах, подвешенный за
    // точку на смещении pivotOff от центра стержня. ЦТ системы делит
    // стержень в отношении l₁/l₂ = m₂/m₁ (обратном отношению масс).
    // Подвес в ЦТ — равновесие при любом угле (безразличное); иначе
    // стержень поворачивается, пока ЦТ не окажется ПОД точкой подвеса
    // (устойчивое после затухания).
    auto st = std::make_shared<RotState>();
    st->th = p.theta0Deg * kPi / 180.0;
    const double uL = -p.L / 2.0, uR = +p.L / 2.0; // грузы (от центра)
    const double uP = p.pivotOff;                  // подвес (от центра)
    // ЦТ системы: от центра стержня.
    const double uCm = (p.m1 * uL + p.m2 * uR) / (p.m1 + p.m2);
    const double l1 = std::abs(uCm - uL), l2 = std::abs(uR - uCm);

    Body beam, g1, g2, cog, anchor;
    beam.setMass(0.0);
    const double pivotY = 3.4, ceilH = 7.2;
    beam.pos = {0.0, pivotY};
    w.addBody(beam);
    g1.setMass(0.0); // грузы «сидят» на стержне — ведёт stepHook
    g2.setMass(0.0);
    w.addBody(g1); w.addBody(g2);
    cog.setMass(0.0); // маркер ЦТ — ведёт stepHook
    cog.pos = {uCm - uP, pivotY};
    w.addBody(cog);
    anchor.setMass(0.0); // якорь подвеса на потолке
    anchor.pos = {0.0, ceilH};
    w.addBody(anchor);
    // Индексы: 0 — балка (pos = точка подвеса), 1/2 — грузы, 3 — ЦТ,
    // 4 — якорь на потолке.

    // Вращение вокруг ПОДВЕСА: плечи грузов — от точки подвеса.
    const double I = p.m1 * (uL - uP) * (uL - uP) +
                     p.m2 * (uR - uP) * (uR - uP);
    // Трение в оси (ζ ≈ 0.3): пара качаний — и ЦТ под точкой подвеса.
    const double cDamp = 0.3 * 2.0 * std::sqrt(I * p.g * (p.m1 + p.m2) *
                         std::abs(uCm - uP));
    const double dt = 1.0 / 240.0;
    SceneMeta meta;
    meta.stepHook = [st, m1 = p.m1, m2 = p.m2, uL, uR, uP, uCm, g = p.g,
                     I, cDamp, dt, pivotY](World& world, double t) mutable {
        if (t > 0.0) {
            // ΣM (CW+) = g·cosθ·[m₂(u_R−u_P) + m₁(u_L−u_P)]
            const double M = g * std::cos(st->th) *
                             (m2 * (uR - uP) + m1 * (uL - uP));
            st->om += (M - cDamp * st->om) / I * dt;
            st->th += st->om * dt;
        }
        const Vec2 ax = beamAxis(st->th);
        const Vec2 pv{0.0, pivotY};
        // Грузы ВИСЯТ НА НИТЯХ под стержнем: точки подвеса — на нём,
        // грузы отвесно под ними (нить вертикальна, длина hang).
        constexpr double hang = 0.85;
        world.body(0).pos = pv;
        world.body(1).pos = pv + ax * (uL - uP) + Vec2{0.0, -hang};
        world.body(2).pos = pv + ax * (uR - uP) + Vec2{0.0, -hang};
        world.body(3).pos = pv + ax * (uCm - uP);
        world.body(1).vel = Vec2{-st->om * ax.y, st->om * ax.x} * (uL - uP);
        world.body(2).vel = Vec2{-st->om * ax.y, st->om * ax.x} * (uR - uP);
        world.body(3).vel = Vec2{-st->om * ax.y, st->om * ax.x} *
                            (uCm - uP);
    };

    const bool atCm = std::abs(p.pivotOff - uCm) < 1e-9;
    const double dCm = std::abs(uCm - uP); // ЦТ — от подвеса
    // Период малых колебаний вокруг положения равновесия (ЦТ под
    // подвесом): ω² = g·(m₁+m₂)·d_ЦТ/I.
    const double T0 = 2.0 * kPi *
        std::sqrt(I / ((p.m1 + p.m2) * p.g * dCm));
    const double tAuto = std::min(2.0 * T0 + 1.5, 18.0);
    const double tEff = p.duration > 0.0 ? p.duration
                        : (atCm ? 4.0 : tAuto);

    meta.id = "com_beam";
    meta.section = "statics";
    meta.title = "Центр тяжести системы тел";
    char sub[340];
    if (atCm)
        std::snprintf(sub, sizeof(sub),
                      "m₁ = %.1f кг, m₂ = %.1f кг: ЦТ на %.2f м от центра — "
                      "подвес В ЦТ: безразличное равновесие (θ₀ = %.0f° "
                      "сохраняется)", p.m1, p.m2, uCm, p.theta0Deg);
    else
        std::snprintf(sub, sizeof(sub),
                      "l₁/l₂ = %.2f/%.2f = %.2f = m₂/m₁ = %.2f; подвес на "
                      "%.2f м от ЦТ → стержень поворачивается ЦТ под "
                      "точку подвеса", l1, l2, l1 / l2, p.m2 / p.m1,
                      std::abs(uCm - uP));
    meta.subtitle = sub;
    // 1100: с префиксом про нити и направляющие текст подрос (1001 байт) —
    // прежние 700 обрезали snprintf посреди UTF-8 символа (битый JSON).
    char notes[1100];
    std::snprintf(notes, sizeof(notes),
                  "Грузы висят на НИТЯХ под стержнем. Стрелки у оси O — "
                  "знаки СТОРОН: правая «+», левая «−»; знак силы = "
                  "сторона приложения. Центр тяжести системы из двух тел "
                  "лежит на отрезке, "
                  "соединяющем их центры тяжести, и делит его в отношении, "
                  "ОБРАТНОМ отношению масс: l₁/l₂ = m₂/m₁ — клетчатый "
                  "маркер. Подвесьте стержень точно в ЦТ (смещение подвеса "
                  "= %.2f м) — он останется под любым углом: безразличное "
                  "равновесие. Подвес не в ЦТ — стержень качается и "
                  "останавливается ЦТ строго ПОД точкой подвеса: "
                  "устойчивое равновесие.", uCm);
    meta.notes = notes;
    meta.theory = "Центр масс (центр тяжести) — точка, к которой "
                  "прикладывается сила тяжести, действующая на тело. "
                  "Центр тяжести системы из двух тел с известными "
                  "центрами тяжести лежит на отрезке, соединяющем их, и "
                  "делит его в отношении, обратном отношению масс: "
                  "l₁/l₂ = m₂/m₁. Для любой системы тел с известными "
                  "положениями центров тяжести вводят систему координат "
                  "и считают по формуле x = (x₁m₁ + x₂m₂ + …)/(m₁ + m₂ + "
                  "…) (аналогично для y и z). В однородных телах "
                  "правильной формы (шары, прямоугольники, стержни) "
                  "центр тяжести совпадает с геометрическим центром; у "
                  "однородной треугольной пластины — в точке пересечения "
                  "медиан; у симметричных тел он лежит на оси симметрии. "
                  "Подвешенное на оси тело находится в равновесии, когда "
                  "его центр тяжести — на вертикали под точкой подвеса.";
    meta.formulas = {
        {"l₁/l₂ = m₂/m₁", "ЦТ двух тел делит отрезок обратно массам"},
        {"x_ЦТ = (m₁x₁ + m₂x₂)/(m₁ + m₂)", "координата ЦТ системы тел"},
        {"ЦТ под точкой подвеса", "равновесие подвешенного тела"},
    };
    meta.integrator = "symplectic-euler (1-DOF)";
    meta.dt = dt;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    meta.axes = false;
    meta.leverAxes = true; // направляющие знаков сил: справа ↓, слева ↑
    meta.ceilH = ceilH;
    meta.ropes = {{4, 0}}; // подвес: якорь — балка
    meta.hangStrings = {{0, uL - uP, 1}, {0, uR - uP, 2}}; // нити грузов
    meta.bodies = {
        {"стержень", 0.0, 0.0, true, "#9aa4b8", "#9aa4b8", "#9aa4b8",
         false, "beam", 0.0},
        {"груз 1", p.m1, 0.5, true, "#ff9d9d", "#ff5252", "#7a2e2e", false,
         "block", 0.0},
        {"груз 2", p.m2, 0.5, true, "#9dc4ff", "#3c78ff", "#2e4a7a", false,
         "block", 0.0},
        {"центр тяжести", (p.m1 + p.m2), 0.3, true, "#ffd166", "#ffd166",
         "#ffd166", false, "cog", 0.0},
        {"подвес", 0.0, 0.06, true, "#9aa4b8", "#9aa4b8", "#9aa4b8",
         false, "", 0.0},
    };
    meta.bodies[0].beamA = uP - uL;   // от подвеса до груза 1
    meta.bodies[0].beamB = uR - uP;   // от подвеса до груза 2
    meta.bodies[0].beamT = 0.11;
    meta.bodies[0].axisO = true; // буква O у оси (точки подвеса)
    meta.fields = {
        {"m1", "масса груза 1 (лево)", "кг", 0.5, 8.0, 0.1, p.m1},
        {"m2", "масса груза 2 (право)", "кг", 0.5, 8.0, 0.1, p.m2},
        {"L", "длина стержня", "м", 2.0, 6.0, 0.2, p.L},
        {"pivotOff", "смещение подвеса от центра", "м", -1.5, 1.5, 0.05,
         p.pivotOff},
        {"theta0Deg", "начальный толчок θ₀", "°", -25.0, 25.0, 1.0,
         p.theta0Deg},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1, p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 25, 0.5, p.duration},
    };
    meta.forceVecs = {
        {1, "m₁g", "#e8e8e8"},
        {2, "m₂g", "#e8e8e8"},
        {0, "T", "#7ce38b"},
    };
    meta.forceValues = [st, m1 = p.m1, m2 = p.m2, uL, uR, uP, g = p.g, I,
                        cDamp](const std::vector<Body>&, double) {
        // Реакция подвеса: T = (m₁+m₂)g + Σm·a_y(грузов).
        const double M = g * std::cos(st->th) *
                         (m2 * (uR - uP) + m1 * (uL - uP));
        const double eps = (M - cDamp * st->om) / I;
        const Vec2 ax = beamAxis(st->th);
        auto accY = [&](double u) {
            return eps * ax.x * u - st->om * st->om * ax.y * u;
        };
        const double T = (m1 + m2) * g + m1 * accY(uL - uP) +
                         m2 * accY(uR - uP);
        return std::vector<Vec2>{
            Vec2{0.0, -m1 * g}, Vec2{0.0, -m2 * g}, Vec2{0.0, T}};
    };
    meta.momentVecs = {
        {0, "M₁", "#ff5252"},
        {0, "M₂", "#3c78ff"},
    };
    meta.momentValues = [st, m1 = p.m1, m2 = p.m2, uL, uR, uP,
                         g = p.g](const std::vector<Body>&, double) {
        const double c = std::cos(st->th);
        return std::vector<double>{
            g * c * m1 * (uL - uP), g * c * m2 * (uR - uP)};
    };
    char lb1[48], lb2[48];
    std::snprintf(lb1, sizeof(lb1), "l₁ = %.2f м", l1);
    std::snprintf(lb2, sizeof(lb2), "l₂ = %.2f м", l2);
    meta.armDims = {
        {0, uL - uP, uCm - uP, lb1, -1.0},
        {0, uCm - uP, uR - uP, lb2, 1.0},
    };
    meta.rotations = [st](const std::vector<Body>&, double) {
        return std::vector<double>{st->th * 180.0 / kPi, 0.0, 0.0, 0.0,
                                   0.0};
    };
    meta.totalEnergy = [st, I, m1 = p.m1, m2 = p.m2, uL, uR, uP, pivotY,
                        g = p.g](const std::vector<Body>&) {
        const Vec2 ax = beamAxis(st->th);
        const double y1 = pivotY + (uL - uP) * ax.y - 0.85; // − нити
        const double y2 = pivotY + (uR - uP) * ax.y - 0.85;
        return 0.5 * I * st->om * st->om + m1 * g * y1 + m2 * g * y2;
    };
    (void)atCm;
    return meta;
}

ComBeamParams makeComBeamParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildComBeam(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    ComBeamParams p;
    p.m1 = field("m1", get(in, "m1", p.m1));
    p.m2 = field("m2", get(in, "m2", p.m2));
    p.L = field("L", get(in, "L", p.L));
    p.pivotOff = field("pivotOff", get(in, "pivotOff", p.pivotOff));
    p.theta0Deg = field("theta0Deg", get(in, "theta0Deg", p.theta0Deg));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------- Статика: центр тяжести пластины (вырез, полукольцо) ----------

SceneMeta buildComPlate(World& w, const ComPlateParams& p) {
    // Пластина на штыре (полюс = точка подвеса). kind 0 — квадрат w×w с
    // квадратным вырезом c×c в правом верхнем углу: ЦТ ищем методом
    // отрицательных масс. kind 1 — полукольцо: ЦТ на 4(R³−r³)/(3π(R²−r²))
    // от центра — ВНЕ материала дуги. Маятник: M_cw = mg·x_ЦТ(θ).
    auto st = std::make_shared<RotState>();
    st->th = p.theta0Deg * kPi / 180.0;
    const double poleY = 4.2;

    double mass = 0.0, xCt = 0.0, yCt = 0.0, I = 1.0;
    std::vector<Vec2> poly;
    if (p.kind == 0) {
        // Полный квадрат w×w (масса m₁, ЦТ (w/2, −w/2)) минус вырез c×c
        // в правом верхнем углу (m₂, ЦТ (w−c/2, −c/2)). Полюс — угол (0,0).
        const double m1 = p.rho * p.w * p.w;
        const double m2 = p.rho * p.cut * p.cut;
        mass = m1 - m2;
        xCt = (m1 * p.w / 2.0 - m2 * (p.w - p.cut / 2.0)) / mass;
        yCt = (m1 * (-p.w / 2.0) - m2 * (-p.cut / 2.0)) / mass;
        // Полярный момент инерции относительно полюса (угла):
        const double I1 = m1 * (p.w * p.w + p.w * p.w) / 3.0;
        const double d2 = (p.w - p.cut / 2.0) * (p.w - p.cut / 2.0) +
                          (p.cut / 2.0) * (p.cut / 2.0);
        const double I2 = m2 * p.cut * p.cut / 3.0 + m2 * d2;
        I = I1 - I2;
        poly = {{0.0, 0.0},
                {p.w - p.cut, 0.0},
                {p.w - p.cut, -p.cut},
                {p.w, -p.cut},
                {p.w, -p.w},
                {0.0, -p.w}};
    } else {
        // Полукольцо: внешний R, внутренний r = R − t, центр кольца на
        // (R, 0) от полюса (левый конец внешней дуги = точка подвеса).
        const double t = 0.3 * p.R;
        const double r = p.R - t;
        mass = p.rho * kPi * (p.R * p.R - r * r) / 2.0;
        const double yC = 4.0 / (3.0 * kPi) *
                          (p.R * p.R * p.R - r * r * r) /
                          (p.R * p.R - r * r);
        xCt = p.R;      // ЦТ — над центром кольца
        yCt = yC;
        const double J = p.rho * kPi *
                         (p.R * p.R * p.R * p.R - r * r * r * r) / 4.0;
        I = J + mass * p.R * p.R;
        poly.push_back({0.0, 0.0});
        const int nA = 20;
        for (int k = 1; k <= nA; ++k) { // внешняя дуга π → 0
            const double phi = kPi * (1.0 - static_cast<double>(k) / nA);
            poly.push_back({p.R + p.R * std::cos(phi),
                            p.R * std::sin(phi)});
        }
        for (int k = 0; k <= nA; ++k) { // внутренняя дуга 0 → π
            const double phi = kPi * static_cast<double>(k) / nA;
            poly.push_back({p.R + r * std::cos(phi), r * std::sin(phi)});
        }
    }
    // Трение на штыре (ζ ≈ 0.3): пластина качнётся и повиснет ЦТ вниз.
    const double cDamp = 0.3 * 2.0 * std::sqrt(I * p.g *
                         std::hypot(xCt, yCt) * mass);
    const double dt = 1.0 / 240.0;

    Body plate, cog, pin;
    plate.setMass(0.0);
    plate.pos = {0.0, poleY};
    w.addBody(plate);
    cog.setMass(0.0);
    cog.pos = {xCt, poleY + yCt};
    w.addBody(cog);
    pin.setMass(0.0); // штырь (ось качания)
    pin.pos = {0.0, poleY};
    pin.radius = 0.08;
    w.addBody(pin);
    // Индексы: 0 — пластина (pos = полюс, вращается), 1 — ЦТ, 2 — штырь.

    SceneMeta meta;
    meta.stepHook = [st, mass, xCt, yCt, I, cDamp, dt, poleY, g = p.g]
                    (World& world, double t) mutable {
        if (t > 0.0) {
            // M_cw = mg·x_w(ЦТ); x_w = x_ct·cosθ + y_ct·sinθ
            const double M = mass * g *
                             (xCt * std::cos(st->th) + yCt * std::sin(st->th));
            st->om += (M - cDamp * st->om) / I * dt;
            st->th += st->om * dt;
        }
        // мировая позиция ЦТ: полюс + R(θ)·(x_ct, y_ct)
        const double c = std::cos(st->th), s = std::sin(st->th);
        world.body(1).pos = {xCt * c + yCt * s,
                             poleY + (-xCt * s + yCt * c)};
    };

    const double T0 = 2.0 * kPi * std::sqrt(I / (mass * p.g *
                             std::hypot(xCt, yCt)));
    const double tEff = p.duration > 0.0 ? p.duration
                        : std::min(2.0 * T0 + 1.5, 18.0);

    meta.id = "com_plate";
    meta.section = "statics";
    meta.title = "Центр тяжести пластины";
    char sub[340];
    if (p.kind == 0)
        std::snprintf(sub, sizeof(sub),
                      "квадрат %.0f×%.0f м с вырезом %.0f×%.0f м: m = "
                      "(%.0f·%.0f − %.0f·%.0f)·ρ = %.1f кг; ЦТ: x = "
                      "(m₁x₁ − m₂x₂)/(m₁−m₂) = %.2f м, y = %.2f м — смещён "
                      "ОТ выреза", p.w, p.w, p.cut, p.cut, p.w, p.w,
                      p.cut, p.cut, mass, xCt, yCt);
    else
        std::snprintf(sub, sizeof(sub),
                      "полукольцо R = %.1f м: ЦТ на 4(R³−r³)/(3π(R²−r²)) = "
                      "%.2f м от центра — ВНЕ материала дуги (тонкое "
                      "полукольцо: 2R/π = %.2f м)", p.R, yCt,
                      2.0 * p.R / kPi);
    meta.subtitle = sub;
    meta.notes = "Клетчатый маркер — центр тяжести: пластина качается на "
                 "штыре и останавливается ЦТ строго ПОД точкой подвеса. "
                 "У пластины с вырезом ЦТ смещён от выреза (метод "
                 "отрицательных масс: полный квадрат + «отрицательный» "
                 "вырез). У полукольца ЦТ вообще ВНЕ материала тела — "
                 "центр тяжести может не лежать внутри тела (кольца, "
                 "полукольца, изогнутые предметы). Белая mg приложена "
                 "к ЦТ, дуга — момент силы тяжести относительно штыря.";
    meta.theory = "Центр тяжести может не лежать внутри тела: у колец, "
                  "полуколец, изогнутых предметов он выходит за пределы "
                  "материала. Однородное тело правильной формы с вырезом "
                  "сводят к обратной задаче: мысленно вставляют вырез "
                  "обратно, получают тело правильной формы с известным "
                  "ЦТ и представляют систему из двух тел — тела с вырезом "
                  "и самого выреза с «отрицательной» массой: x_ЦТ = "
                  "(m₁x₁ − m₂x₂)/(m₁ − m₂). Для тел вращения (теорема "
                  "Паппа) объём V = S·L, где S — площадь пластины, L — "
                  "путь центра тяжести при вращении (следующая сцена). "
                  "Подвешенное тело устойчиво, когда его ЦТ — ниже точкики "
                  "подвеса: поэтому пластина, качаясь на штыре, всегда "
                  "поворачивается ЦТ под точку подвеса.";
    meta.formulas = {
        {"x_ЦТ = (m₁x₁ − m₂x₂)/(m₁ − m₂)", "метод отрицательных масс (вырез)"},
        {"y_ЦТ = 4(R³ − r³)/(3π(R² − r²))", "ЦТ полукольца от центра дуги"},
        {"y_ЦТ = 2R/π", "ЦТ тонкого полукольца (проволочного)"},
        {"ЦТ — вне тела", "кольцо, полукольцо, изогнутые предметы"},
    };
    meta.integrator = "symplectic-euler (1-DOF)";
    meta.dt = dt;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    meta.axes = true;
    // штырь — точка качания: стойку под ним закрыла бы сама пластина
    meta.pedestal = false;
    meta.bodies = {
        {"пластина", mass, 0.0, true, "#6b8cc9", "#4a6aa8", "#4a6aa8",
         false, "plate", 0.0},
        {"центр тяжести", mass, 0.3, true, "#ffd166", "#ffd166", "#ffd166",
         false, "cog", 0.0},
        {"штырь", 0.0, 0.08, true, "#9aa4b8", "#9aa4b8", "#9aa4b8",
         false, "", 0.0},
    };
    meta.bodies[0].poly = poly;
    meta.bodies[2].axisO = true; // буква O у штыря (оси качания)
    meta.fields = {
        {"kind", "вид: 0 — с вырезом, 1 — полукольцо", "", 0.0, 1.0, 1.0,
         static_cast<double>(p.kind)},
        {"R", "радиус полукольца R", "м", 1.2, 3.5, 0.1, p.R},
        {"w", "сторона квадрата", "м", 2.0, 6.0, 0.2, p.w},
        {"cut", "сторона выреза", "м", 0.5, 3.0, 0.1, p.cut},
        {"rho", "поверхностная плотность", "кг/м²", 0.2, 4.0, 0.1, p.rho},
        {"theta0Deg", "начальный толчок θ₀", "°", -40.0, 40.0, 1.0,
         p.theta0Deg},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1, p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 25, 0.5, p.duration},
    };
    meta.forceVecs = {
        {1, "mg", "#e8e8e8"},
        {2, "N", "#7ce38b"},
    };
    meta.forceValues = [st, mass, xCt, yCt, I, cDamp, g = p.g]
                       (const std::vector<Body>&, double) {
        // Реакция штыря: N = m(g + a_y(ЦТ)); a = ε·perp(r) − ω²·r.
        const double M = mass * g *
                         (xCt * std::cos(st->th) + yCt * std::sin(st->th));
        const double eps = (M - cDamp * st->om) / I;
        const double c = std::cos(st->th), s = std::sin(st->th);
        const double ry = -xCt * s + yCt * c; // вертикаль ЦТ от полюса
        // perp (CW+): (−r.y, r.x)
        const double ay = eps * (-ry) - st->om * st->om * ry;
        const double N = mass * (g + ay);
        return std::vector<Vec2>{Vec2{0.0, -mass * g}, Vec2{0.0, N}};
    };
    meta.momentVecs = {
        {0, "M", "#ff9d42"},
    };
    meta.momentValues = [st, mass, xCt, yCt, g = p.g](const std::vector<Body>&,
                                              double) {
        const double M = mass * g *
                         (xCt * std::cos(st->th) + yCt * std::sin(st->th));
        return std::vector<double>{M};
    };
    meta.rotations = [st](const std::vector<Body>&, double) {
        return std::vector<double>{st->th * 180.0 / kPi, 0.0, 0.0};
    };
    meta.totalEnergy = [st, I, mass, xCt, yCt, poleY,
                        g = p.g](const std::vector<Body>&) {
        const double c = std::cos(st->th), s = std::sin(st->th);
        const double yCtW = poleY + (-xCt * s + yCt * c);
        return 0.5 * I * st->om * st->om + mass * g * yCtW;
    };
    return meta;
}

ComPlateParams makeComPlateParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildComPlate(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    ComPlateParams p;
    p.kind = static_cast<int>(field("kind", get(in, "kind", p.kind)));
    p.R = field("R", get(in, "R", p.R));
    p.w = field("w", get(in, "w", p.w));
    p.cut = field("cut", get(in, "cut", p.cut));
    p.rho = field("rho", get(in, "rho", p.rho));
    p.theta0Deg = field("theta0Deg", get(in, "theta0Deg", p.theta0Deg));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// ---------- Статика: теорема Паппа ----------

SceneMeta buildPappus(World& w, const PappusParams& p) {
    // Плоская фигура вращается вокруг лежащей в её плоскости оси (ось —
    // ВЕРТИКАЛЬ через полюс: сцена повёрнута на 90° против часовой,
    // фигуры — СЛЕВА от оси) и «заметает» тело вращения. Вращение
    // равномерное (кинематика заметания): полуоборот за T секунд. Все
    // величины — по фигуре kind (площадь S, ЦТ на (cx, ρ) от оси):
    //   0 полукруг R:        S = πR²/2,   ρ = 4R/3π, cx = 0    → шар
    //   1 прямоугольник w×h: S = w·h,     ρ = h/2,   cx = 0    → цилиндр
    //   2 треугольник w×h:   S = w·h/2,   ρ = h/3,   cx = −w/6 → конус
    //   3 круг r на высоте R (ось фигуру НЕ пересекает): S = πr²,
    //     ρ = R, cx = 0                                               → тор
    // Для каждой: V = S·L = S·2πρ — замкнутые формулы тел вращения.
    double S = 0.0, rho = 0.0, cx = 0.0, V = 0.0, Vref = 0.0;
    if (p.kind == 0) {
        S = kPi * p.R * p.R / 2.0;
        rho = 4.0 * p.R / (3.0 * kPi);
        V = S * 2.0 * kPi * rho;
        Vref = 4.0 / 3.0 * kPi * p.R * p.R * p.R; // шар
    } else if (p.kind == 1) {
        S = p.w * p.h;
        rho = p.h / 2.0;
        V = S * 2.0 * kPi * rho;
        Vref = kPi * p.h * p.h * p.w;             // цилиндр
    } else if (p.kind == 2) {
        S = p.w * p.h / 2.0;
        rho = p.h / 3.0;
        cx = -p.w / 6.0;
        V = S * 2.0 * kPi * rho;
        Vref = kPi * p.h * p.h * p.w / 3.0;        // конус
    } else {
        S = kPi * p.r * p.r;
        rho = p.R; // круг на оси своей симметрии: ЦТ в центре
        V = S * 2.0 * kPi * rho;
        Vref = 2.0 * kPi * kPi * p.R * p.r * p.r;  // тор
    }
    const double L = 2.0 * kPi * rho; // путь ЦТ за полный оборот

    Body cog, plate;
    cog.setMass(0.0); // ЦТ пластины — ведёт stepHook
    cog.pos = {-rho, cx}; // старт: слева от вертикальной оси (ψ = 0)
    cog.radius = 0.3;
    w.addBody(cog);
    plate.setMass(0.0); // пластина: полюс = точка оси под ЦТ
    plate.pos = {0.0, 0.0};
    w.addBody(plate);
    // Индексы: 0 — ЦТ, 1 — пластина.

    const double dt = 1.0 / 240.0;
    SceneMeta meta;
    // Ось вращения — ВЕРТИКАЛЬНАЯ (вся сцена повёрнута на 90° против
    // часовой: ось ↑, фигуры — слева от оси). ЦТ идёт по окружности
    // радиуса ρ вокруг оси: на экране его путь — ГОРИЗОНТАЛЬНЫЙ отрезок
    // (старт — слева от оси, при ψ = 180° ЦТ справа).
    meta.stepHook = [rho, cx, T = p.T](World& world, double t) {
        const double psi = kPi * t / T; // равномерное вращение, рад
        world.body(0).pos = {-rho * std::cos(psi), cx};
        world.body(0).vel = {rho * kPi / T * std::sin(psi), 0.0};
    };

    meta.id = "pappus";
    meta.section = "statics";
    meta.title = "Теорема Паппа";
    const char* figName[4] = {"полукруг", "прямоугольник", "треугольник",
                              "круг"};
    const char* bodyName[4] = {"шар", "цилиндр", "конус", "тор"};
    char sub[420];
    std::snprintf(sub, sizeof(sub),
                  "%s: S = %.2f м², ЦТ на ρ = %.2f м от оси, L = 2πρ = "
                  "%.2f м → V = S·L = %.1f м³ (%s: %.1f м³)",
                  figName[p.kind], S, rho, L, V, bodyName[p.kind], Vref);
    meta.subtitle = sub;
    meta.notes = "Пластина делает полуоборот — и тело вращения "
                 "«заметено» полностью: объём равен произведению площади "
                 "пластины на путь её центра тяжести. Клетчатый маркер — "
                 "ЦТ фигуры: он идёт по окружности радиуса ρ и проходит "
                 "за оборот путь L = 2πρ. Смените фигуру (вид: 0–3): "
                 "полукруг заметает шар, прямоугольник — цилиндр, "
                 "треугольник — конус, а круг, ось которого НЕ "
                 "пересекает, — тор (у тора ЦТ вне материала трубы). "
                 "Проверьте каждую: V = S·L даёт точную формулу объёма.";
    meta.theory = "Теорема Паппа (Гульдина): объём тела, полученного при "
                  "вращении плоской пластины вокруг оси, лежащей в её "
                  "плоскости и не пересекающей пластины, равен "
                  "произведению её площади на путь, пройденный центром "
                  "тяжести: V = S·L, где L = 2πρ — длина окружности, "
                  "которую описывает ЦТ. Чтобы найти ЦТ пластины, которая "
                  "при вращении образует тело с легко вычисляемым "
                  "объёмом, теорему обращают: из известного объёма "
                  "находят L, а из него — расстояние ЦТ до оси. Примеры: "
                  "полукруг заметает шар V = 4πR³/3 при S = πR²/2 — "
                  "значит L = 8R/3 и ρ = 4R/(3π); прямоугольник "
                  "(основание на оси) — цилиндр; треугольник (катет на "
                  "оси) — конус V = πR²h/3; круг с центром на расстоянии "
                  "R от оси — тор V = 2π²Rr².";
    if (p.kind == 0)
        meta.formulas = {
            {"V = S·L", "объём тела вращения (теорема Паппа)"},
            {"ρ = 4R/(3π)", "ЦТ полукруга от центра"},
            {"L = 2πρ = 8R/3", "путь ЦТ полукруга за оборот"},
            {"V = 4πR³/3", "полукруг заметает шар"},
        };
    else if (p.kind == 1)
        meta.formulas = {
            {"V = S·L", "объём тела вращения (теорема Паппа)"},
            {"ρ = h/2", "ЦТ прямоугольника от оси"},
            {"V = πh²w", "прямоугольник заметает цилиндр"},
            {"L = 2πρ", "путь ЦТ за оборот"},
        };
    else if (p.kind == 2)
        meta.formulas = {
            {"V = S·L", "объём тела вращения (теорема Паппа)"},
            {"ρ = h/3", "ЦТ треугольника от оси (катет на оси)"},
            {"V = πh²w/3", "треугольник заметает конус"},
            {"L = 2πρ", "путь ЦТ за оборот"},
        };
    else
        meta.formulas = {
            {"V = S·L", "объём тела вращения (теорема Паппа)"},
            {"ρ = R", "ЦТ круга — его центр (на оси симметрии)"},
            {"V = 2π²Rr²", "круг заметает тор (ось вне фигуры!)"},
            {"L = 2πR", "путь ЦТ за оборот"},
        };
    meta.integrator = "кинематика (равномерное вращение)";
    meta.dt = dt;
    meta.duration = 2.0 * p.T; // полный оборот
    meta.sampleEvery = 4;
    meta.axes = false; // оси мировые мешают: ось вращения — своя (горизонталь)
    meta.bodies = {
        {"центр тяжести пластины", 0.0, 0.3, true, "#ffd166", "#ffd166",
         "#ffd166", false, "cog", 0.0},
        {"пластина", 0.0, 0.0, true, "#6b8cc9", "#4a6aa8", "#4a6aa8",
         false, "plate", 0.0},
    };
    // Контур фигуры в местной системе (полюс — точка оси под ЦТ);
    // рисуется плеером по виду фигуры (проекция сжимается К ОСИ по
    // |cosψ|; ось — вертикаль, фигуры слева от неё).
    if (p.kind == 0)
        meta.bodies[1].poly = {{-p.R, 0.0}, {p.R, 0.0}};
    else if (p.kind == 1)
        meta.bodies[1].poly = {{-p.w / 2.0, 0.0}, {p.w / 2.0, 0.0},
                               {p.w / 2.0, p.h}, {-p.w / 2.0, p.h}};
    else if (p.kind == 2)
        meta.bodies[1].poly = {{-p.w / 2.0, 0.0}, {p.w / 2.0, 0.0},
                               {-p.w / 2.0, p.h}};
    else
        meta.bodies[1].poly = {{-p.r, p.R}, {p.r, p.R}};
    meta.bodies[1].axisO = true; // буква O на оси вращения (полюс)
    meta.fields = {
        {"kind", "вид: 0 полукруг(шар), 1 прямоуг.(цилиндр), "
                 "2 треуг.(конус), 3 круг(тор)", "", 0.0, 3.0, 1.0,
         static_cast<double>(p.kind)},
        {"R", "радиус полукруга / радиус оси тора R", "м", 1.0, 4.0, 0.1,
         p.R},
        {"w", "основание прямоугольника/треугольника w", "м", 0.8, 4.0,
         0.1, p.w},
        {"h", "высота прямоугольника/треугольника h", "м", 0.5, 3.0, 0.1,
         p.h},
        {"r", "радиус круга тора r", "м", 0.3, 1.5, 0.1, p.r},
        {"T", "время полуоборота", "с", 2.0, 12.0, 0.5, p.T},
    };
    meta.rotations = [T = p.T](const std::vector<Body>&, double t) {
        // ψ — угол заметания (полуоборот за T): плеер рисует по нему
        // проекцию пластины и степень «наметённого» шара.
        const double psi = kPi * t / T;
        return std::vector<double>{psi * 180.0 / kPi, psi * 180.0 / kPi};
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    return meta;
}

PappusParams makePappusParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildPappus(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    PappusParams p;
    p.kind = static_cast<int>(field("kind", get(in, "kind", p.kind)));
    p.R = field("R", get(in, "R", p.R));
    p.w = field("w", get(in, "w", p.w));
    p.h = field("h", get(in, "h", p.h));
    p.r = field("r", get(in, "r", p.r));
    p.T = field("T", get(in, "T", p.T));
    return p;
}

// ---------- Статика: ЦТ ломаного стержня ----------

SceneMeta buildBentRod(World& w, const BentRodParams& p) {
    // Два однородных звена l₁ (длинное, подвес — в его СЕРЕДИНЕ) и l₂
    // под углом излома β (β = 180° — прямой стержень). Местная система
    // при θ = 0: начало — середина звена 1, звено 1 вдоль ±x, звено 2 —
    // от конца звена 1 (x = l₁/2) в направлении (cos(π−β), sin(π−β)).
    // ЦТ системы: взвешенное среднее ЦТ звеньев (у каждого — середина);
    // подвешенный стержень поворачивается ЦТ под точку подвеса
    // (как ЦТ пластины: M_cw = Mg·(x_ct·cosθ + y_ct·sinθ)).
    auto st = std::make_shared<RotState>();
    st->th = p.theta0Deg * kPi / 180.0;
    const double beta = p.bendDeg * kPi / 180.0;   // угол излома
    const double dirB = kPi - beta;                // направление звена 2
    const double m1 = p.rho * p.l1, m2 = p.rho * p.l2;
    const double M = m1 + m2;
    // ЦТ звеньев в местной системе (θ = 0): звено 1 — ЦТ НА ОСИ
    // (подвес в его середине — само звено уравновешено, M₁ = 0);
    // звено 2 — от стыка (x = l₁/2) в направлении dirB
    const double c1x = 0.0, c1y = 0.0;
    const double c2x = p.l1 / 2.0 + p.l2 / 2.0 * std::cos(dirB);
    const double c2y = p.l2 / 2.0 * std::sin(dirB);
    const double xCt = (m1 * c1x + m2 * c2x) / M;
    const double yCt = (m1 * c1y + m2 * c2y) / M;
    // Момент инерции около подвеса: звено 1 — ось в его СЕРЕДИНЕ
    // (m₁l₁²/12); звено 2 — параллельная ось от ЦТ
    // (m₂l₂²/12 + m₂d², d = |ЦТ₂ − подвес|).
    const double d2 = std::hypot(c2x, c2y);
    const double I = m1 * p.l1 * p.l1 / 12.0 +
                     m2 * (p.l2 * p.l2 / 12.0 + d2 * d2);
    const double rCt = std::hypot(xCt, yCt);
    // Трение в подвесе (ζ ≈ 0.3): пара качаний — и ЦТ под подвесом.
    const double cDamp = 0.3 * 2.0 * std::sqrt(I * p.g * M * rCt);
    const double dt = 1.0 / 240.0;
    const double pivotY = 3.6, ceilH = 7.4;

    Body rod1, rod2, cog, anchor;
    rod1.setMass(0.0);
    rod1.pos = {0.0, pivotY}; // pos = точка подвеса (ось вращения)
    w.addBody(rod1);
    rod2.setMass(0.0);        // pos = стык звеньев — ведёт stepHook
    rod2.pos = {p.l1 / 2.0, pivotY};
    w.addBody(rod2);
    cog.setMass(0.0);         // ЦТ системы — ведёт stepHook
    cog.pos = {xCt, pivotY + yCt};
    w.addBody(cog);
    anchor.setMass(0.0);      // якорь подвеса на потолке
    anchor.pos = {0.0, ceilH};
    w.addBody(anchor);
    // Индексы: 0 — звено 1 (подвес), 1 — звено 2, 2 — ЦТ, 3 — якорь.

    SceneMeta meta;
    meta.stepHook = [st, l1 = p.l1, dirB, xCt, yCt, M, g = p.g, I, cDamp,
                     dt, pivotY](World& world, double t) mutable {
        if (t > 0.0) {
            // ΣM (CW+) = g·M·(x_ct·cosθ + y_ct·sinθ); θ̈ = (ΣM − cω)/I
            const double Mm = g * M *
                (xCt * std::cos(st->th) + yCt * std::sin(st->th));
            st->om += (Mm - cDamp * st->om) / I * dt;
            st->th += st->om * dt;
        }
        const Vec2 ax = beamAxis(st->th);        // ось звена 1 (CW+)
        const Vec2 pv{0.0, pivotY};
        world.body(0).pos = pv;
        world.body(1).pos = pv + ax * (l1 / 2.0); // стык звеньев
        // ЦТ системы: полюс + поворот местной (x_ct, y_ct) на θ (CW+)
        const double c = std::cos(st->th), s = std::sin(st->th);
        world.body(2).pos = {xCt * c + yCt * s,
                             pivotY + (-xCt * s + yCt * c)};
        // v = ω × r (CW+): стык звеньев и ЦТ — точки на радиусах от оси
        const Vec2 perp{-st->om * ax.y, st->om * ax.x};
        world.body(1).vel = perp * l1;
        const double rx = xCt * c + yCt * s, ry = -xCt * s + yCt * c;
        world.body(2).vel = Vec2{-st->om * ry, st->om * rx};
    };

    // Период малых колебаний около равновесия (ЦТ под подвесом):
    // ω² = gM·r_ЦТ/I; авто — пара периодов, чтобы увидеть успокоение.
    const double T0 = 2.0 * kPi * std::sqrt(I / (p.g * M * rCt));
    const double tEff = p.duration > 0.0 ? p.duration
                        : std::min(2.0 * T0 + 1.5, 18.0);

    meta.id = "bent_rod";
    meta.section = "statics";
    meta.title = "ЦТ ломаного стержня";
    char sub[420];
    std::snprintf(sub, sizeof(sub),
                  "звенья l₁ = %.1f м и l₂ = %.1f м, излом β = %.0f°: "
                  "ЦТ x = (x₁m₁ + x₂m₂)/(m₁+m₂) = %.2f м, y = %.2f м "
                  "(m = ρl) → стержень поворачивается ЦТ под точку "
                  "подвеса", p.l1, p.l2, p.bendDeg, xCt, yCt);
    meta.subtitle = sub;
    meta.notes = "Ломаный стержень — СИСТЕМА двух однородных звеньев: "
                 "ЦТ каждого — в середине, ЦТ системы — взвешенное "
                 "среднее (m = ρl). Подвешен за СЕРЕДИНУ длинного "
                 "звена: звено 1 само уравновешено (его ЦТ на оси, "
                 "M₁ = 0), поворачивает систему только вес звена 2. "
                 "Клетчатый маркер — ЦТ: стержень "
                 "качается на подвесе и останавливается ЦТ строго ПОД "
                 "точкой подвеса. Стрелки у оси O — знаки СТОРОН: правая "
                 "«+», левая «−»; знак силы = сторона приложения. "
                 "Поставьте β = 180° — прямой стержень, подвес в "
                 "середине ЗВЕНА 1, а не всего стержня: ЦТ правее оси, "
                 "стержень повисает НАКЛОННО, ЦТ точно под подвесом.";
    meta.theory = "Центр тяжести ломаного (составного) стержня находят "
                  "разбиением на однородные части: у каждого звена ЦТ "
                  "в середине, масса m = ρl (ρ — погонная плотность), "
                  "а ЦТ системы — по общей формуле x_ЦТ = "
                  "(x₁m₁ + x₂m₂)/(m₁ + m₂), аналогично y. Зная ЦТ, "
                  "предсказывают поведение подвешенного тела: оно "
                  "устойчиво, когда ЦТ НИЖЕ точки подвеса, — качаясь, "
                  "стержень всегда поворачивается ЦТ под точку подвеса. "
                  "Отсюда классический приём задач: подвесь тело за "
                  "две разные точки — прямые отвеса пересекутся в ЦТ.";
    meta.formulas = {
        {"x_ЦТ = (x₁m₁ + x₂m₂)/(m₁+m₂)", "ЦТ системы звеньев (m = ρl)"},
        {"m = ρ·l", "масса однородного звена"},
        {"ЦТ под точкой подвеса", "равновесие подвешенного тела"},
        {"β = 180° → ЦТ в середине", "прямой стержень — частный случай"},
    };
    meta.integrator = "symplectic-euler (1-DOF)";
    meta.dt = dt;
    meta.duration = tEff;
    meta.sampleEvery = 4;
    meta.axes = false;
    meta.leverAxes = true; // направляющие знаков сил: справа ↓, слева ↑
    meta.ceilH = ceilH;
    meta.ropes = {{3, 0}}; // подвес: якорь — звено 1
    meta.bodies = {
        {"звено 1", 0.0, 0.0, true, "#9aa4b8", "#9aa4b8", "#9aa4b8",
         false, "beam", 0.0},
        {"звено 2", 0.0, 0.0, true, "#9aa4b8", "#9aa4b8", "#9aa4b8",
         false, "beam", 0.0},
        {"центр тяжести", M, 0.3, true, "#ffd166", "#ffd166", "#ffd166",
         false, "cog", 0.0},
        {"подвес", 0.0, 0.06, true, "#9aa4b8", "#9aa4b8", "#9aa4b8",
         false, "", 0.0},
    };
    meta.bodies[0].beamA = p.l1 / 2.0; // подвес — в СЕРЕДИНЕ звена 1
    meta.bodies[0].beamB = p.l1 / 2.0;
    meta.bodies[0].beamT = 0.10;
    meta.bodies[0].axisO = true; // буква O у оси (точки подвеса)
    meta.bodies[1].beamA = 0.0;
    meta.bodies[1].beamB = p.l2;
    meta.bodies[1].beamT = 0.10;
    meta.fields = {
        {"l1", "длина звена 1 (подвес в середине)", "м", 0.8, 3.5,
         0.1, p.l1},
        {"l2", "длина звена 2", "м", 0.8, 3.5, 0.1, p.l2},
        {"bendDeg", "угол излома β (180 — прямой)", "°", 30.0, 180.0,
         5.0, p.bendDeg},
        {"rho", "погонная плотность ρ", "кг/м", 0.5, 3.0, 0.1, p.rho},
        {"theta0Deg", "начальный толчок θ₀", "°", -60.0, 60.0, 1.0,
         p.theta0Deg},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1,
         p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 25, 0.5,
         p.duration},
    };
    // Силы: вес всей системы — у ЦТ, реакция подвеса — у оси.
    meta.forceVecs = {
        {2, "mg", "#e8e8e8"},
        {0, "T", "#7ce38b"},
    };
    meta.forceValues = [st, M, xCt, yCt, g = p.g, I, cDamp]
                       (const std::vector<Body>&, double) {
        // Реакция подвеса: T = M(g + a_y(ЦТ)); a = ε·perp(r) − ω²·r.
        const double Mm = g * M *
            (xCt * std::cos(st->th) + yCt * std::sin(st->th));
        const double eps = (Mm - cDamp * st->om) / I;
        const double c = std::cos(st->th), s = std::sin(st->th);
        const double rx = xCt * c + yCt * s;
        const double ry = -xCt * s + yCt * c;
        const double ay = eps * rx - st->om * st->om * ry;
        return std::vector<Vec2>{
            Vec2{0.0, -M * g}, Vec2{0.0, M * (g + ay)}};
    };
    // Моменты ЗВЕНЬЕВ относительно подвеса (для графика M₁/M₂/ΣM):
    // M_i = g·m_i·(c_ix·cosθ + c_iy·sinθ).
    meta.momentVecs = {
        {0, "M₁", "#ff5252"},
        {0, "M₂", "#3c78ff"},
    };
    meta.momentValues = [st, m1, m2, c1x, c1y, c2x, c2y, g = p.g]
                        (const std::vector<Body>&, double) {
        const double c = std::cos(st->th), s = std::sin(st->th);
        return std::vector<double>{
            g * m1 * (c1x * c + c1y * s),
            g * m2 * (c2x * c + c2y * s)};
    };
    char lb1[40], lb2[40];
    std::snprintf(lb1, sizeof(lb1), "l₁ = %.1f м", p.l1);
    std::snprintf(lb2, sizeof(lb2), "l₂ = %.1f м", p.l2);
    meta.armDims = {
        {0, -p.l1 / 2.0, p.l1 / 2.0, lb1, -1.0},
        {1, 0.0, p.l2, lb2, 1.0},
    };
    meta.rotations = [st, bend = p.bendDeg](const std::vector<Body>&,
                                            double) {
        // звено 2 повёрнуто к звену 1 на (β − 180°) в местной системе
        return std::vector<double>{st->th * 180.0 / kPi,
                                   st->th * 180.0 / kPi + bend - 180.0,
                                   0.0, 0.0};
    };
    meta.totalEnergy = [st, I, m1, m2, c1x, c1y, c2x, c2y, pivotY,
                        g = p.g](const std::vector<Body>&) {
        const double c = std::cos(st->th), s = std::sin(st->th);
        const double y1 = pivotY + (-c1x * s + c1y * c);
        const double y2 = pivotY + (-c2x * s + c2y * c);
        return 0.5 * I * st->om * st->om + m1 * g * y1 + m2 * g * y2;
    };
    return meta;
}

BentRodParams makeBentRodParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildBentRod(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    BentRodParams p;
    p.l1 = field("l1", get(in, "l1", p.l1));
    p.l2 = field("l2", get(in, "l2", p.l2));
    p.bendDeg = field("bendDeg", get(in, "bendDeg", p.bendDeg));
    p.rho = field("rho", get(in, "rho", p.rho));
    p.theta0Deg = field("theta0Deg", get(in, "theta0Deg", p.theta0Deg));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

} // namespace phys::scenes
