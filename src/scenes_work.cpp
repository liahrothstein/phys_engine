// phys_engine: сборки сцен раздела «Работа и энергия» — работа силы
// A = FS·cosα (сумма работ при равномерном движении = ΔEk = 0), работа
// переменной силы как ПЛОЩАДЬ под графиком F(x) (пружина), мощность
// P = Fv при разгоне, теорема о кинетической энергии A = ΔEk (торможение
// трением: Ek → тепло), потенциальная энергия mgh (вертикальный бросок),
// ЗСЭ при скатывании с горки (v = √(2gh) не зависит от крутизны),
// пружинная пушка (kx₀²/2 → Ek → mgh) и КПД наклонной плоскости.
// Теория — educon.by, «Работа, мощность, энергия».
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

// Палитра раздела: тела и стрелки. Силы как в динамике: тяга F — жёлтая,
// mg — красная, реакция N — зелёная, трение — розовая.
constexpr const char* kBody1 = "#5aa8e8"; // голубой (тело 1)
constexpr const char* kBody2 = "#ffb347"; // оранжевый (тело 2)
constexpr const char* kHalo1 = "#5aa8e8", *kHalo2 = "#ffb347";
constexpr const char* kTrail1 = "#5aa8e8", *kTrail2 = "#ffb347";
constexpr const char* kGrey = "#8a94a6";
constexpr const char* kPull = "#ffd166";  // сила тяги F
constexpr const char* kGrav = "#ff7b72";  // сила тяжести mg
constexpr const char* kNorm = "#7ce38b";  // реакция опоры N
constexpr const char* kFric = "#ff9ecb";  // трение

} // namespace

// == Работа силы A = FS·cosα: сани тянут равномерно под углом ==
// Сани волокут за верёвку под углом α к горизонту РАВНОМЕРНО (сила F
// подбирается: F = μmg/(cosα + μsinα)). Работа тяги A = FS·cosα > 0,
// трения — отрицательна, сила тяжести перпендикулярна пути (A = 0);
// сумма работ = ΔEk = 0 — равномерное движение без изменения энергии.
SceneMeta buildWorkForce(World& w, const WorkForceParams& p) {
    const double alpha = p.alphaDeg * kPi / 180.0;
    const double ca = std::cos(alpha), sa = std::sin(alpha);
    const double g = 9.81;
    // Равномерность: F·cosα = μN, N = mg − F·sinα → F = μmg/(cosα+μsinα)
    const double F = p.mu * p.m * g / (ca + p.mu * sa);
    const double N = p.m * g - F * sa;
    const double Ffr = p.mu * N;           // = F·cosα — равномерно
    const double S = 6.0;                  // путь, м
    const double dur = p.duration > 0.0 ? p.duration : S / p.v;
    const double AF = F * S * ca;          // работа тяги, Дж
    const double rCart = 0.35;             // сани: длина 0.7, высота 0.35
    const double x0 = -3.2, ropeL = 1.1;   // старт саней, верёвка
    const double yC = rCart / 2.0;

    Body sledge, hand;
    sledge.setMass(0.0); // сани ведёт stepHook (равномерное движение)
    sledge.pos = {x0, yC};
    w.addBody(sledge);
    hand.setMass(0.0);   // рука: конец верёвки под углом α
    hand.pos = {x0 + ropeL * ca, yC + ropeL * sa};
    w.addBody(hand);
    // Индексы: 0 — сани, 1 — рука (верёвка ropes ниже).

    SceneMeta meta;
    meta.stepHook = [v = p.v, x0, yC, ca, sa](World& world, double t) {
        world.body(0).pos = {x0 + v * t, yC};
        world.body(0).vel = {v, 0.0};
        world.body(1).pos = {x0 + v * t + 1.1 * ca, yC + 1.1 * sa};
        world.body(1).vel = {v, 0.0};
    };

    meta.id = "work_force";
    meta.section = "work";
    meta.title = "Работа силы A = FS·cosα";
    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "m = %.1f кг, μ = %.2f, α = %.0f°: F = μmg/(cosα+μsinα) = "
                  "%.1f Н тянет равномерно; A_тяги = FS·cosα = %.1f Дж, "
                  "A_тр = −μNS = −%.1f Дж, A_тяж = 0 (mg ⊥ S) — ΣA = "
                  "ΔEk = 0",
                  p.m, p.mu, p.alphaDeg, F, AF, Ffr * S);
    meta.subtitle = sub;
    meta.notes = "Работа — скаляр: важен угол между силой и путём. Тяга "
                 "совершает положительную работу, трение — отрицательную, "
                 "а сила тяжести при горизонтальном пути — НУЛЕВУЮ "
                 "(перпендикулярна перемещению). Так как движение "
                 "равномерное, Ek не меняется — и сумма всех работ равна "
                 "нулю: график A(S) показывает, как работы тяги и трения "
                 "растут по модулю, но гасят друг друга. Меняй α и μ: "
                 "cosα падает с ростом угла — при той же силе работы "
                 "меньше.";
    meta.theory = "Работой постоянной силы называется скалярная величина, "
                  "равная произведению модулей силы и перемещения на "
                  "косинус угла между векторами силы и перемещения: "
                  "A = FS·cosα. Работа положительна при 0° ≤ α ≤ 90°, "
                  "отрицательна при 90° < α ≤ 180° (сила «мешает»), "
                  "а при α = 90° равна нулю — сила, перпендикулярная "
                  "перемещению, работы не совершает. Единица работы — "
                  "джоуль: 1 Дж = 1 Н·м. Сумма работ всех сил равна "
                  "изменению кинетической энергии тела (теорема о "
                  "кинетической энергии): при равномерном движении "
                  "ΔEk = 0, поэтому положительные и отрицательные работы "
                  "уравновешиваются.";
    meta.formulas = {
        {"A = FS·cosα", "работа силы: Дж; α — угол F⃗ к перемещению"},
        {"A > 0 при α < 90°, A < 0 при α > 90°", "знак работы"},
        {"A = 0 при α = 90°", "сила ⊥ перемещению — работы нет"},
        {"ΣA = ΔEk", "сумма работ всех сил = изменение кин. энергии"},
    };
    meta.integrator = "step-hook (равномерное движение)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.overlay = Overlay::Ground;
    meta.ropes = {{0, 1}}; // верёвка от саней к руке
    meta.bodies = {
        {"сани m", p.m, rCart, true, kBody1, kHalo1, kTrail1, false,
         "block", 0.0},
        {"рука", 0.0, 0.06, true, kPull, kPull, kPull, true, "", 0.0},
    };
    meta.fields = {
        {"m", "масса саней m", "кг", 2.0, 30.0, 1.0, p.m},
        {"mu", "трение о пол μ", "", 0.05, 0.8, 0.05, p.mu},
        {"alphaDeg", "угол верёвки α", "°", 0.0, 60.0, 5.0, p.alphaDeg},
        {"v", "скорость саней", "м/с", 0.5, 2.0, 0.25, p.v},
        {"duration", "длительность (0 — авто)", "с", 0, 12, 0.5,
         p.duration},
    };
    meta.forceVecs = {
        {0, "F", kPull},
        {0, "mg", kGrav},
        {0, "N", kNorm},
        {0, "F_тр", kFric},
    };
    meta.forceValues = [F, ca, sa, m = p.m, N, Ffr]
                       (const std::vector<Body>&, double) {
        return std::vector<Vec2>{{F * ca, F * sa}, {0.0, -m * 9.81},
                                 {0.0, N}, {-Ffr, 0.0}};
    };
    meta.hudValues = {
        {"m", p.m}, {"mu", p.mu}, {"alpha", p.alphaDeg}, {"F", F},
        {"N", N}, {"Ffr", Ffr}, {"v", p.v}, {"x0", x0},
        {"AF", AF}, {"AFr", -Ffr * S}, {"S", S},
    };
    meta.totalEnergy = [m = p.m, v = p.v](const std::vector<Body>&) {
        return 0.5 * m * v * v;             // Ek = const (равномерно)
    };
    return meta;
}

// == Работа переменной силы = площадь под графиком F(x) ==
// Конец пружины тянут равномерно по времени: F = kx растёт линейно,
// работа численно равна ПЛОЩАДИ под графиком F(x) — на графике панели
// заливка растёт вместе с тягой. A = kx₀²/2 (площадь треугольника).
SceneMeta buildWorkArea(World& w, const WorkAreaParams& p) {
    const double dur = p.duration > 0.0 ? p.duration : 4.0;
    const double xAnchor = -1.6;   // якорь пружины (стена)
    const double L0 = 0.6;         // природная длина
    const double xHand0 = xAnchor + L0; // недеформирована в старте
    const double Fend = p.k * p.x0;
    const double Aend = p.k * p.x0 * p.x0 / 2.0;

    Body anchor, hand;
    anchor.setMass(0.0);
    anchor.pos = {xAnchor, 0.0};
    w.addBody(anchor);
    hand.setMass(0.0);
    hand.pos = {xHand0, 0.0};
    w.addBody(hand);
    // Индексы: 0 — якорь (стена), 1 — рука (конец пружины).

    SceneMeta meta;
    meta.stepHook = [xHand0, x0 = p.x0, T = dur](World& world, double t) {
        const double tt = std::min(t, T);
        world.body(1).pos = {xHand0 + x0 * tt / T, 0.0};
    };

    meta.id = "work_area";
    meta.section = "work";
    meta.title = "Работа — площадь под F(x)";
    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "k = %.0f Н/м, тянут до x₀ = %.2f м: F растёт линейно "
                  "0 → %.0f Н; A = площадь под F(x) = kx₀²/2 = %.1f Дж "
                  "(не FS: сила ПЕРЕМЕННАЯ)",
                  p.k, p.x0, Fend, Aend);
    meta.subtitle = sub;
    meta.notes = "Формула A = FS годится только для ПОСТОЯННОЙ силы. Если "
                 "сила меняется (пружина: F = kx), работа равна ПЛОЩАДИ "
                 "фигуры под графиком F(x): для пружины это треугольник "
                 "с основанием x₀ и высотой kx₀ — его площадь "
                 "kx₀²/2 и есть работа. На панели график F(x) заливается "
                 "по мере тяги: растущая заливка — накапливаемая работа. "
                 "Эта же величина запасается пружиной как её "
                 "потенциальная энергия: Ep = kx²/2.";
    meta.theory = "Если сила изменяется с перемещением, для нахождения "
                  "работы строят график зависимости силы от перемещения и "
                  "находят площадь фигуры под графиком. Для постоянной "
                  "силы это прямоугольник FS — формула A = FS·cosα. "
                  "Пример силы, зависящей от координаты, — сила упругости "
                  "пружины по закону Гука F = kx: график — наклонная "
                  "прямая, работа по растяжению от нуля до x₀ равна "
                  "площади треугольника A = kx₀²/2. Растянутая пружина "
                  "способна совершить такую же работу при сжатии — эта "
                  "энергия запасена как потенциальная энергия упругой "
                  "деформации Ep = kx²/2.";
    meta.formulas = {
        {"A = площадь под F(x)", "переменная сила: работа = площадь"},
        {"F = kx", "закон Гука: сила растёт с растяжением"},
        {"A = kx₀²/2", "площадь треугольника под F(x) — работа пружины"},
        {"Ep = kx²/2", "энергия, запасённая пружиной (как работа тяги)"},
    };
    meta.integrator = "step-hook (квазистатическая тяга)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.springs = {{0, 1}}; // пружина: зигзаг растягивается
    meta.bodies = {
        {"стена", 0.0, 0.05, true, kGrey, kGrey, kGrey, true, "", 0.0},
        {"рука (конец пружины)", 0.0, 0.07, true, kPull, kPull, kPull,
         true, "", 0.0},
    };
    meta.fields = {
        {"k", "жёсткость пружины k", "Н/м", 50.0, 400.0, 10.0, p.k},
        {"x0", "конечное растяжение x₀", "м", 0.1, 0.45, 0.05, p.x0},
        {"duration", "время тяги", "с", 2.0, 8.0, 0.5, p.duration},
    };
    meta.forceVecs = {
        {1, "F = kx", kPull},
    };
    meta.forceValues = [k = p.k, x0 = p.x0, T = dur]
                       (const std::vector<Body>&, double t) {
        const double tt = std::min(t, T);
        return std::vector<Vec2>{{k * x0 * tt / T, 0.0}};
    };
    meta.hudValues = {
        {"k", p.k}, {"x0", p.x0}, {"T", dur}, {"Fend", Fend},
        {"Aend", Aend},
    };
    meta.totalEnergy = [k = p.k, xHand0](const std::vector<Body>& bs) {
        if (bs.size() < 2) return 0.0;
        const double dl = bs[1].pos.x - xHand0; // текущее растяжение
        return k * dl * dl / 2.0;               // Ep пружины = A тяги
    };
    return meta;
}

// == Мощность P = Fv: разгон постоянной силой ==
// Тележку разгоняет постоянная сила F: v = at растёт, поэтому мгновенная
// мощность P = Fv растёт ЛИНЕЙНО, а работа A = ∫P dt = Fx — парабола,
// и в любой момент равна кинетической энергии (теорема о кин. энергии).
SceneMeta buildPowerMotion(World& w, const PowerMotionParams& p) {
    const double a = p.F / p.m;             // ускорение разгона
    const double dur = p.duration > 0.0 ? p.duration : 5.0;
    const double x0 = -4.5;                 // старт тележки
    const double rCart = 0.3;               // тележка: длина 0.6, высота 0.3

    Body cart;
    cart.setMass(0.0); // тележку ведёт stepHook (разгон)
    cart.pos = {x0, rCart / 2.0};
    w.addBody(cart);
    // Индексы: 0 — тележка.

    SceneMeta meta;
    meta.stepHook = [a, x0, yC = rCart / 2.0](World& world, double t) {
        world.body(0).pos = {x0 + a * t * t / 2.0, yC};
        world.body(0).vel = {a * t, 0.0};
    };

    meta.id = "power_motion";
    meta.section = "work";
    meta.title = "Мощность P = Fv";
    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "m = %.1f кг, F = %.1f Н → a = F/m = %.2f м/с²; v = at "
                  "растёт — мгновенная мощность P = Fv тоже (до %.1f Вт); "
                  "работа A = Fx = ∫Pdt = %.1f Дж = Eк",
                  p.m, p.F, a, p.F * a * dur, p.F * a * dur * dur / 2.0);
    meta.subtitle = sub;
    meta.notes = "Мощность — работа в единицу времени: P = A/t (средняя) "
                 "или P = Fv·cosα (мгновенная). Пока тележка стоит, "
                 "мощность нулевая — сила есть, работы нет. С разгоном "
                 "скорость растёт и при ПОСТОЯННОЙ силе мощность растёт "
                 "линейно. График A(t) — парабола: это площадь под "
                 "линией P(t). Обрати внимание: кривые работы A = Fx и "
                 "кинетической энергии Eк = mv²/2 СОВПАДАЮТ — это теорема "
                 "о кинетической энергии в действии.";
    meta.theory = "Мощностью называется работа силы, совершаемая в "
                  "единицу времени: средняя мощность P = A/t, мгновенная "
                  "при движении со скоростью v — P = Fv·cosα, где α — "
                  "угол между силой и скоростью. Единица мощности — ватт: "
                  "1 Вт = 1 Дж/с (в технике — лошадиная сила, "
                  "1 л. с. ≈ 735 Вт). При равномерном движении мощность "
                  "постоянна, при разгоне с постоянной силой скорость "
                  "растёт линейно — и мощность растёт линейно, а работа "
                  "как площадь под графиком P(t) — квадратично. Зная "
                  "мощность двигателя и скорость, можно оценить силу "
                  "тяги: F = P/v.";
    meta.formulas = {
        {"P = A/t", "средняя мощность, Вт = Дж/с"},
        {"P = Fv·cosα", "мгновенная мощность при движении"},
        {"A = ∫P dt", "работа = площадь под графиком P(t)"},
        {"1 л. с. ≈ 735 Вт", "внесистемная единица мощности"},
    };
    meta.integrator = "step-hook (разгон a = F/m)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.overlay = Overlay::Ground;
    meta.showVelocity = true;
    meta.bodies = {
        {"тележка m", p.m, rCart, true, kBody1, kHalo1, kTrail1, false,
         "block", 0.0},
    };
    meta.fields = {
        {"m", "масса тележки m", "кг", 0.5, 8.0, 0.5, p.m},
        {"F", "сила тяги F", "Н", 0.5, 6.0, 0.5, p.F},
        {"duration", "длительность разгона", "с", 2.0, 6.0, 0.5,
         p.duration},
    };
    meta.forceVecs = {
        {0, "F", kPull},
    };
    meta.forceValues = [F = p.F](const std::vector<Body>&, double) {
        return std::vector<Vec2>{{F, 0.0}};
    };
    meta.hudValues = {
        {"m", p.m}, {"F", p.F}, {"a", a}, {"dur", dur}, {"x0", x0},
        {"Pend", p.F * a * dur}, {"Aend", p.F * a * dur * dur / 2.0},
    };
    meta.totalEnergy = [m = p.m](const std::vector<Body>& bs) {
        return bs.empty() ? 0.0 : 0.5 * m * bs[0].vel.len2();
    };
    return meta;
}

// == Теорема о кинетической энергии A = ΔEk: торможение трением ==
// Тележка катится по гладкому полу и въезжает на шероховатый участок:
// Ek падает до нуля, трение совершает отрицательную работу, механика
// не исчезает — переходит в тепло Q = μmgS (Ek + Q = Ek₀ = const).
SceneMeta buildKineticStop(World& w, const KineticStopParams& p) {
    const double g = 9.81;
    const double a = p.mu * g;             // торможение |a| = μg
    const double S = p.v0 * p.v0 / (2.0 * a); // тормозной путь
    const double t1 = 2.5 / p.v0;          // гладкий участок (2.5 м)
    const double t2 = p.v0 / a;            // время торможения
    const double Ek0 = p.m * p.v0 * p.v0 / 2.0;
    const double dur = p.duration > 0.0 ? p.duration : t1 + t2 + 0.6;
    const double rCart = 0.3;               // тележка: длина 0.6, высота 0.3
    const double x0 = -2.5, yC = rCart / 2.0;

    Body cart;
    cart.setMass(0.0); // тележку ведёт stepHook (торможение кусочно)
    cart.pos = {x0, yC};
    w.addBody(cart);
    // Индексы: 0 — тележка.

    SceneMeta meta;
    meta.stepHook = [v0 = p.v0, a, t1, t2, x0, yC](World& world, double t) {
        if (t < t1) {                       // гладко: равномерно
            world.body(0).pos = {x0 + v0 * t, yC};
            world.body(0).vel = {v0, 0.0};
        } else if (t < t1 + t2) {           // шероховатое: тормозит
            const double tau = t - t1;
            world.body(0).pos = {x0 + v0 * t1 + v0 * tau - a * tau * tau /
                                 2.0, yC};
            world.body(0).vel = {v0 - a * tau, 0.0};
        } else {                            // остановилась
            world.body(0).pos = {x0 + v0 * t1 + v0 * v0 / (2.0 * a), yC};
            world.body(0).vel = {0.0, 0.0};
        }
    };

    meta.id = "kinetic_stop";
    meta.section = "work";
    meta.title = "Теорема о кин. энергии";
    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "v₀ = %.1f м/с, μ = %.2f: тормозной путь S = v₀²/(2μg) = "
                  "%.2f м; Ek₀ = %.1f Дж → 0, работа трения A_тр = "
                  "−μmgS = −%.1f Дж = −Ek₀ (A = ΔEk!)",
                  p.v0, p.mu, S, Ek0, p.mu * p.m * g * S);
    meta.subtitle = sub;
    meta.notes = "Теорема о кинетической энергии: суммарная работа всех "
                 "сил равна изменению Ek. Здесь работает только трение — "
                 "оно совершает отрицательную работу, и вся кинетическая "
                 "энергия уходит в тепло Q = μmgS. На графике кривые "
                 "Eк(t) и Q(t) зеркальны, их сумма всё время Ek₀ — "
                 "механическая энергия не исчезает, а переходит во "
                 "внутреннюю (нагрев поверхностей). Тормозной путь растёт "
                 "как КВАДРАТ скорости: удвоишь v₀ — путь вчетверо "
                 "длиннее. Сравни с μ: маленькое трение — длинный путь.";
    meta.theory = "Работа равнодействующей силы равна изменению "
                  "кинетической энергии тела: A = Ek₂ − Ek₁. Теорема "
                  "справедлива и для изменяющихся сил. При торможении "
                  "работа силы трения отрицательна: A_тр = −F_тр·S, "
                  "поэтому 0 − mv₀²/2 = −μmgS, откуда тормозной путь "
                  "S = v₀²/(2μg). Кинетическая энергия не исчезает — "
                  "при трении она переходит во внутреннюю энергию "
                  "(нагрев): механическая Ek уменьшается на столько, "
                  "на сколько растёт тепловая Q — их сумма сохраняется.";
    meta.formulas = {
        {"A = Ek₂ − Ek₁", "теорема о кинетической энергии"},
        {"S = v₀²/(2μg)", "тормозной путь (из теоремы)"},
        {"Q = μmgS", "тепло, выделившееся при трении"},
        {"Ek + Q = const", "энергия меняет форму, не исчезая"},
    };
    meta.integrator = "step-hook (равномерно → торможение)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.overlay = Overlay::Ground;
    meta.markers = {{0.0, "шероховатое: μ"}};
    meta.bodies = {
        {"тележка m", p.m, rCart, true, kBody1, kHalo1, kTrail1, false,
         "block", 0.0},
    };
    meta.fields = {
        {"m", "масса тележки m", "кг", 0.5, 8.0, 0.5, p.m},
        {"v0", "начальная скорость v₀", "м/с", 1.0, 6.0, 0.5, p.v0},
        {"mu", "трение шероховатого μ", "", 0.1, 0.8, 0.05, p.mu},
        {"duration", "длительность (0 — авто)", "с", 0, 6, 0.5,
         p.duration},
    };
    meta.forceVecs = {
        {0, "F_тр", kFric},
    };
    meta.forceValues = [mu = p.mu, m = p.m, g = 9.81, t1, t2]
                       (const std::vector<Body>&, double t) {
        if (t < t1 || t > t1 + t2) return std::vector<Vec2>{{0.0, 0.0}};
        return std::vector<Vec2>{{-mu * m * g, 0.0}};
    };
    meta.hudValues = {
        {"m", p.m}, {"v0", p.v0}, {"mu", p.mu}, {"S", S}, {"Ek0", Ek0},
        {"t1", t1}, {"tstop", t1 + t2}, {"Q", p.mu * p.m * 9.81 * S},
    };
    meta.totalEnergy = [m = p.m](const std::vector<Body>& bs) {
        return bs.empty() ? 0.0 : 0.5 * m * bs[0].vel.len2();
    };
    return meta;
}

// == Потенциальная энергия Ep = mgh: вертикальный бросок ==
// Мяч подброшен вверх с v₀: на подъёме Ek переходит в Ep = mgy, в
// верхней точке Ek = 0 и Ep максимальна (h_max = v₀²/2g), на спуске —
// обратно. Полная энергия E = mv₀²/2 = const (ЗСЭ).
SceneMeta buildPotentialGravity(World& w, const PotentialGravityParams& p) {
    const double hMax = p.v0 * p.v0 / (2.0 * p.g);
    const double tFlight = 2.0 * p.v0 / p.g; // до возвращения на землю
    const double dur = p.duration > 0.0 ? p.duration : tFlight + 0.3;
    const double E0 = p.m * p.v0 * p.v0 / 2.0;
    const double r = 0.12;

    Body ball;
    ball.setMass(0.0); // мяч ведёт stepHook (парабола)
    ball.pos = {0.0, r};
    w.addBody(ball);
    // Индексы: 0 — мяч.

    SceneMeta meta;
    meta.stepHook = [v0 = p.v0, g = p.g, tF = tFlight, r]
                    (World& world, double t) {
        if (t < tF) {  // полёт: парабола
            world.body(0).pos = {0.0, r + v0 * t - g * t * t / 2.0};
            world.body(0).vel = {0.0, v0 - g * t};
        } else {       // приземлился: неупругий удар, лежит (Ek → тепло)
            world.body(0).pos = {0.0, r};
            world.body(0).vel = {0.0, 0.0};
        }
    };

    meta.id = "potential_gravity";
    meta.section = "work";
    meta.title = "Потенциальная энергия mgh";
    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "v₀ = %.1f м/с вверх: h_max = v₀²/(2g) = %.2f м, "
                  "E = mv₀²/2 = %.1f Дж = const; подъём: Ek → Ep, "
                  "спуск: Ep → Ek (Ep = mgh над землёй)",
                  p.v0, hMax, E0);
    meta.subtitle = sub;
    meta.notes = "Потенциальная энергия в поле тяжести Ep = mgh зависит "
                 "от высоты над выбранным НУЛЁМ (здесь — земля). На "
                 "подъёме скорость падает — кинетическая энергия "
                 "переходит в потенциальную; в верхней точке вся энергия "
                 "потенциальна. На спуске — наоборот. На графике кривые "
                 "Ek(t) и Ep(t) зеркальны, их сумма — горизонтальная "
                 "прямая: это закон сохранения механической энергии. "
                 "У земли вся энергия снова кинетическая. Удар о землю — "
                 "неупругий: Ek переходит в тепло и деформацию.";
    meta.theory = "Потенциальная энергия — энергия взаимодействия, "
                  "зависящая от взаимного положения тел. В поле тяжести "
                  "Ep = mgh, где h — высота центра тяжести над нулевым "
                  "уровнем (выбирается из удобства — важна лишь РАЗНОСТЬ "
                  "высот). Потенциальную энергию вводят только для "
                  "консервативных сил (тяготение, упругость): их работа "
                  "не зависит от траектории и равна убыли потенциальной "
                  "энергии: A = −(Ep₂ − Ep₁). Если в замкнутой системе "
                  "действуют только силы тяготения и упругости, "
                  "механическая энергия сохраняется: Ek₁ + Ep₁ = "
                  "Ek₂ + Ep₂.";
    meta.formulas = {
        {"Ep = mgh", "потенциальная энергия над нулём отсчёта"},
        {"A_тяж = −(Ep₂ − Ep₁)", "работа консервативной силы"},
        {"Ek₁ + Ep₁ = Ek₂ + Ep₂", "закон сохранения мех. энергии (ЗСЭ)"},
        {"h_max = v₀²/(2g)", "высота, где Ek = 0"},
    };
    meta.integrator = "step-hook (парабола полёта)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.overlay = Overlay::Ground;
    meta.showVelocity = true;
    meta.bodies = {
        {"мяч m", p.m, r, true, kBody1, kHalo1, kTrail1, false, "", 0.0},
    };
    meta.fields = {
        {"m", "масса мяча m", "кг", 0.1, 2.0, 0.1, p.m},
        {"v0", "начальная скорость v₀", "м/с", 1.0, 10.0, 0.5, p.v0},
        {"g", "g (9.81 — Земля, 1.62 — Луна)", "м/с²", 1.0, 15.0, 0.01,
         p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 6, 0.5,
         p.duration},
    };
    meta.forceVecs = {
        {0, "mg", kGrav},
    };
    meta.forceValues = [m = p.m, g = p.g](const std::vector<Body>&,
                                          double) {
        return std::vector<Vec2>{{0.0, -m * g}};
    };
    meta.hudValues = {
        {"m", p.m}, {"v0", p.v0}, {"g", p.g}, {"hmax", hMax}, {"E0", E0},
        {"tF", tFlight},
    };
    meta.totalEnergy = [m = p.m, g = p.g](const std::vector<Body>& bs) {
        if (bs.empty()) return 0.0;
        return 0.5 * m * bs[0].vel.len2() + m * g * bs[0].pos.y;
    };
    return meta;
}

// == ЗСЭ — скатывание с горки: v = √(2gh) не зависит от крутизны ==
// Шар без трения скатывается со склона высотой h: внизу Ep = mgh
// перешла в Ek, v = √(2gh). Крутизну склона меняет ползунок — скорость
// внизу ОДНА И ТА ЖЕ (ЗСЭ не зависит от профиля пути!).
SceneMeta buildEnergyHill(World& w, const EnergyHillParams& p) {
    const double alpha = p.alphaDeg * kPi / 180.0;
    const double g = 9.81;
    const double L = p.h / std::sin(alpha);      // длина склона
    const double a = g * std::sin(alpha);        // ускорение вдоль склона
    const double t1 = std::sqrt(2.0 * L / a);    // время скатывания
    const double v1 = std::sqrt(2.0 * g * p.h);  // v внизу — √(2gh)
    const double dur = p.duration > 0.0 ? p.duration : t1 + 1.0;
    const double xTop = -L * std::cos(alpha);    // вершина склона
    const double r = 0.12;

    Body ball, top;
    ball.setMass(0.0); // шар ведёт stepHook (скатывание кусочно)
    ball.pos = {xTop, p.h + r};
    w.addBody(ball);
    top.setMass(0.0);   // вершина склона: якорь рамки + якорь линии
    top.pos = {xTop, p.h};
    w.addBody(top);
    // Индексы: 0 — шар, 1 — вершина склона (статична).

    SceneMeta meta;
    meta.stepHook = [a, t1, v1, ca = std::cos(alpha), sa = std::sin(alpha),
                     xTop, h = p.h, r]
                    (World& world, double t) {
        if (t < t1) {  // на склоне: s = at²/2 вдоль наклона
            const double s = a * t * t / 2.0;
            world.body(0).pos = {xTop + s * ca, h + r - s * sa};
            const double v = a * t;
            world.body(0).vel = {v * ca, -v * sa};
        } else {       // горизонталь: равномерно с v = √(2gh)
            const double tau = t - t1;
            world.body(0).pos = {tau * v1, r};
            world.body(0).vel = {v1, 0.0};
        }
    };

    meta.id = "energy_hill";
    meta.section = "work";
    meta.title = "ЗСЭ — скатывание с горки";
    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "h = %.2f м: внизу v = √(2gh) = %.2f м/с при ЛЮБОМ "
                  "угле склона (сейчас α = %.0f°, L = %.1f м — поменяй "
                  "угол, скорость не изменится)",
                  p.h, v1, p.alphaDeg, L);
    meta.subtitle = sub;
    meta.notes = "Закон сохранения механической энергии связывает только "
                 "ДВЕ точки траектории: Ep на вершине и Ek внизу — "
                 "mgh = mv²/2, откуда v = √(2gh). Как именно шар "
                 "разгонялся (крутой склон — быстро, пологий — долго) "
                 "не важно: конечная скорость определяется лишь ВЫСОТОЙ. "
                 "На графике видно: чем положе склон, тем дольше длится "
                 "переход Ep → Ek, но итоговые значения одинаковы. Это "
                 "главная сила ЗСЭ — он позволяет найти скорость без "
                 "анализа движения во всех промежуточных точках.";
    meta.theory = "Полной механической энергией называют сумму "
                  "кинетической и потенциальной энергий: E = Ek + Ep. "
                  "Если в замкнутой системе действуют только "
                  "консервативные силы (тяготение, упругость), "
                  "механическая энергия сохраняется: Ek₁ + Ep₁ = "
                  "Ek₂ + Ep₂. ЗСЭ — следствие законов Ньютона, но он "
                  "позволяет связать координаты и скорости в двух точках "
                  "траектории БЕЗ анализа промежуточного движения. "
                  "Скатываясь без трения с любой горки высотой h, тело "
                  "приходит вниз со скоростью v = √(2gh) — независимо от "
                  "формы горки. Если есть трение, часть механической "
                  "энергии переходит в тепло: E₂ = E₁ − Q.";
    meta.formulas = {
        {"E = Ek + Ep", "полная механическая энергия"},
        {"Ek₁ + Ep₁ = Ek₂ + Ep₂", "ЗСЭ (без трения)"},
        {"v = √(2gh)", "скорость внизу — не зависит от профиля"},
        {"E₂ = E₁ − Q_тр", "с трением: потери в тепло"},
    };
    meta.integrator = "step-hook (склон → горизонталь)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.overlay = Overlay::Ground;
    meta.showVelocity = true;
    meta.bodies = {
        {"шар m", p.m, r, true, kBody1, kHalo1, kTrail1, false, "", 0.0},
        {"вершина склона", 0.0, 0.04, true, kGrey, kGrey, kGrey, true,
         "", 0.0},
    };
    meta.fields = {
        {"m", "масса шара m", "кг", 0.1, 2.0, 0.1, p.m},
        {"h", "высота горки h", "м", 0.4, 2.0, 0.1, p.h},
        {"alphaDeg", "крутизна склона α", "°", 20.0, 60.0, 5.0,
         p.alphaDeg},
        {"duration", "длительность (0 — авто)", "с", 0, 6, 0.5,
         p.duration},
    };
    meta.hudValues = {
        {"m", p.m}, {"h", p.h}, {"alpha", p.alphaDeg}, {"L", L},
        {"v1", v1}, {"t1", t1}, {"xTop", xTop},
    };
    meta.totalEnergy = [m = p.m, g = 9.81](const std::vector<Body>& bs) {
        if (bs.empty()) return 0.0;
        return 0.5 * m * bs[0].vel.len2() + m * g * bs[0].pos.y;
    };
    return meta;
}

// == Пружинная пушка: kx₀²/2 → Ek → mgh ==
// Пружина сжата на x₀ и выпускает шар вертикально: разгон — точная
// половина периода гармоники (до отрыва при x = 0), затем свободный
// полёт. Ep_пруж = kx₀²/2 полностью переходит в Ek + Ep_грав: полная
// E = kx₀²/2 = const на всех фазах, высшая точка H = kx₀²/(2mg).
SceneMeta buildSpringGun(World& w, const SpringGunParams& p) {
    const double g = p.g;
    // Ствол наклонён на β: шар отлетает ВБОК от пружины (не падает на
    // неё). Разгон — вдоль оси ствола: тяжесть вдоль оси g·cosβ.
    const double beta = 6.0 * kPi / 180.0;
    const double db = std::sin(beta), dc = std::cos(beta); // ось ствола
    const double gAx = g * dc;               // тяжесть вдоль оси ствола
    const double mgk = p.m * gAx / p.k;      // статическое сжатие mg·cosβ/k
    // страховка: пружина должна вытолкнуть шар (x₀ > 2mg·cosβ/k + запас)
    const double x0 = std::max(p.x0, 2.0 * mgk + 0.05);
    const double om = std::sqrt(p.k / p.m);  // частота пружины
    const double L0 = 0.6;                   // природная длина пружины
    // смещение конца от природной: x(t) = −mg/k − (x₀−mg/k)cos(ωt);
    // отрыв при x = 0: cos(ωt₁) = −(mg/k)/(x₀−mg/k)
    const double c1 = -mgk / (x0 - mgk);
    const double t1 = std::acos(c1) / om;   // момент отрыва
    const double vAx = om * (x0 - mgk) * std::sin(om * t1); // осевая v
    const double vx1 = db * vAx, vy1 = dc * vAx; // скорость отрыва
    const double E0 = p.k * x0 * x0 / 2.0;   // энергия пружины = полная
    const double r = 0.1;
    const double yStart = dc * (L0 - x0 + r);   // старт шарика (на сжатой)
    const double rise = E0 / (p.m * g);      // подъём над стартом: kx₀²/2mg
    const double xD0 = db * (L0 + r), yD0 = dc * (L0 + r); // точка отрыва
    const double yTop = yD0 + vy1 * vy1 / (2.0 * g); // вершина траектории
    const double tauFall =
        (vy1 + std::sqrt(vy1 * vy1 + 2.0 * g * (yD0 - r))) / g;
    const double tLand = t1 + tauFall;      // посадка рядом с пушкой
    const double xLand = xD0 + vx1 * tauFall;
    const double dur = p.duration > 0.0 ? p.duration : tLand + 0.3;

    Body ball, base;
    ball.setMass(0.0); // шар ведёт stepHook (гармоника → парабола)
    ball.pos = {db * (L0 - x0 + r), yStart};
    w.addBody(ball);
    base.setMass(0.0); // якорь пружины у земли
    base.pos = {0.0, 0.0};
    w.addBody(base);
    // Индексы: 0 — шар, 1 — основание пружины (пружину рисует UI).

    SceneMeta meta;
    meta.stepHook = [om, mgk, x0, t1, vAx, db, dc, g, L0, r, tLand, xLand]
                    (World& world, double t) {
        if (t < t1) {  // в стволе: x(t) = −mg/k − (x₀−mg/k)cos(ωt) вдоль оси
            const double x = -mgk - (x0 - mgk) * std::cos(om * t);
            const double v = om * (x0 - mgk) * std::sin(om * t);
            const double s = L0 + x + r;       // позиция центра вдоль оси
            world.body(0).pos = {db * s, dc * s};
            world.body(0).vel = {db * v, dc * v};
        } else if (t < tLand) {  // полёт: парабола от точки отрыва
            const double tau = t - t1;
            world.body(0).pos = {db * (L0 + r) + db * vAx * tau,
                                 dc * (L0 + r) + dc * vAx * tau -
                                 g * tau * tau / 2.0};
            world.body(0).vel = {db * vAx, dc * vAx - g * tau};
        } else {       // приземлился рядом: неупругий удар, лежит
            world.body(0).pos = {xLand, r};
            world.body(0).vel = {0.0, 0.0};
        }
    };

    meta.id = "spring_gun";
    meta.section = "work";
    meta.title = "Пружинная пушка";
    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "k = %.0f Н/м, x₀ = %.2f м, m = %.2f кг: Ep = kx₀²/2 = "
                  "%.1f Дж; отрыв при t₁ = %.3f с со скоростью %.2f м/с; "
                  "подъём H = kx₀²/(2mg) = %.2f м — вся E = %.1f Дж = "
                  "const",
                  p.k, x0, p.m, E0, t1, vAx, rise, E0);
    meta.subtitle = sub;
    meta.notes = "Сжатая пружина запасает Ep = kx₀²/2 — на графике видно, "
                 "как по мере разгона пружина отдаёт энергию: кривая "
                 "Ep_пруж падает, Ek и Ep_грав растут (шар поднимается "
                 "уже во время разгона!). После отрыва пружина своё "
                 "отдала — полёт это обмен Ek ↔ Ep_грав. Сумма всех "
                 "трёх энергий — горизонтальная прямая kx₀²/2. Высота "
                 "подъёма не зависит от жёсткости и массы ПО ОТДЕЛЬНОСТИ "
                 "— только от запасённой энергии: H = kx₀²/(2mg). "
                 "Меняй k, x₀, m — полная энергия на графике не дрогнет.";
    meta.theory = "Потенциальная энергия деформированной пружины "
                  "Ep = kx²/2 — это работа, которую совершила внешняя "
                  "сила при сжатии (площадь под графиком F(x) силы "
                  "упругости). Отпущенная пружина разгоняет тело: к "
                  "моменту возврата в природную длину (x = 0) вся "
                  "запасённая энергия перешла в кинетическую (плюс уже "
                  "набранная высота). Далее — свободный полёт, где "
                  "работает ЗСЭ: в высшей точке Ek = 0 и вся энергия "
                  "потенциальна: mgH = kx₀²/2. Полная механическая "
                  "энергия E = Ep_пруж + Ek + Ep_грав сохраняется на "
                  "всех фазах выстрела — силы упругости и тяготения "
                  "консервативны.";
    meta.formulas = {
        {"Ep = kx₀²/2", "энергия сжатой пружины"},
        {"v₁ = x₀√(k/m)", "скорость отрыва (без учёта mg)"},
        {"mgH = kx₀²/2", "высота подъёма из ЗСЭ"},
        {"E = Ep_пруж + Ek + Ep_грав = const", "полная энергия выстрела"},
    };
    meta.integrator = "step-hook (полуволна гармоники → парабола)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.overlay = Overlay::Ground;
    meta.showVelocity = true;
    meta.bodies = {
        {"шар m", p.m, r, true, kBody1, kHalo1, kTrail1, false, "", 0.0},
        {"основание пружины", 0.0, 0.04, true, kGrey, kGrey, kGrey, true,
         "", 0.0},
    };
    meta.fields = {
        {"m", "масса шара m", "кг", 0.2, 1.0, 0.05, p.m},
        {"k", "жёсткость пружины k", "Н/м", 100.0, 400.0, 10.0, p.k},
        {"x0", "сжатие пружины x₀", "м", 0.15, 0.45, 0.05, x0},
        {"duration", "длительность (0 — авто)", "с", 0, 4, 0.5,
         p.duration},
    };
    meta.hudValues = {
        {"m", p.m}, {"k", p.k}, {"x0", x0}, {"L0", L0}, {"E0", E0},
        {"vAx", vAx}, {"t1", t1}, {"H", rise}, {"yTop", yTop},
        {"yStart", yStart}, {"omega", om}, {"tLand", tLand},
        {"xLand", xLand}, {"beta", beta * 180.0 / kPi},
    };
    // Полная энергия ШАРА (Ek + mgΔh от старта): на пружине растёт по
    // мере отдачи Ep_пруж, в полёте постоянна (= E0 в момент отрыва).
    meta.totalEnergy = [m = p.m, g = g, yStart]
                       (const std::vector<Body>& bs) {
        if (bs.empty()) return 0.0;
        return 0.5 * m * bs[0].vel.len2() +
               m * g * (bs[0].pos.y - yStart);
    };
    return meta;
}

// == КПД наклонной плоскости: полезная и затраченная работа ==
// Груз тянут РАВНОМЕРНО вверх по склону с трением. Полезная работа —
// подъём на высоту h: A_пол = mgh; затраченная — тяга: A_затр = F·L,
// где F = mg(sinα + μcosα). КПД η = A_пол/A_затр < 1 — разница уходит
// в тепло трения Q = μmg·cosα·L.
SceneMeta buildEfficiencyIncline(World& w, const EfficiencyInclineParams& p) {
    const double ang = p.alphaDeg * kPi / 180.0;
    const double g = 9.81;
    const Vec2 tHat{std::cos(ang), std::sin(ang)};     // вверх вдоль склона
    const Vec2 nHat{-std::sin(ang), std::cos(ang)};   // нормаль от склона
    const double F = p.m * g * (std::sin(ang) + p.mu * std::cos(ang));
    const double N = p.m * g * std::cos(ang);
    const double h = p.L * std::sin(ang);            // высота подъёма
    const double Apol = p.m * g * h;                 // полезная работа
    const double Azatr = F * p.L;                    // затраченная
    const double Q = Azatr - Apol;                   // потери (трение)
    const double eta = Apol / Azatr;                 // КПД
    const double v = 1.0;                            // равномерная тяга
    const double dur = p.duration > 0.0 ? p.duration : p.L / v;
    const double rB = 0.22;                          // груз-брусок
    const double s0 = 0.5;                            // старт вдоль склона

    Body crate;
    crate.setMass(0.0); // груз ведёт stepHook (равномерно вдоль склона)
    crate.pos = tHat * s0 + nHat * (rB / 2.0);
    w.addBody(crate);
    // Индексы: 0 — груз.

    SceneMeta meta;
    meta.stepHook = [tHat, nHat, v, s0, rB](World& world, double t) {
        const double s = s0 + v * t;
        world.body(0).pos = tHat * s + nHat * (rB / 2.0);
        world.body(0).vel = {v * tHat.x, v * tHat.y};
    };

    meta.id = "efficiency_incline";
    meta.section = "work";
    meta.title = "КПД наклонной плоскости";
    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "m = %.0f кг, α = %.0f°, μ = %.2f: F = mg(sinα+μcosα) = "
                  "%.0f Н; A_пол = mgh = %.0f Дж, A_затр = F·L = %.0f Дж "
                  "→ η = %.0f%% (Q = %.0f Дж — трение)",
                  p.m, p.alphaDeg, p.mu, F, Apol, Azatr, eta * 100.0, Q);
    meta.subtitle = sub;
    meta.notes = "Полезная работа — та, ради которой механизм "
                 "используется: подъём груза на высоту h, A_пол = mgh. "
                 "Затраченная — вся работа силы тяги вдоль склона. "
                 "Разница — неизбежные потери на трение Q. На графике "
                 "две прямые расходятся: наклон полезной работы меньше "
                 "затраченной, отношение наклонов и есть КПД. Увеличь μ "
                 "или уменьши α — расхождение вырастет. КПД ВСЕГДА "
                 "меньше 100%: вечный двигатель невозможен. Наклонная "
                 "плоскость как простой механизм даёт выигрыш в СИЛЕ "
                 "(mg·sinα < mg), но не в работе — золотое правило "
                 "механики.";
    meta.theory = "Коэффициент полезного действия — характеристика "
                  "эффективности преобразования энергии: η = A_пол/"
                  "A_затр = P_пол/P_затр. Полезная и затраченная работа "
                  "определяются из условия задачи логическим "
                  "рассуждением. Из-за неизбежных потерь (трение, "
                  "нагрев) КПД всегда меньше единицы и выражается в "
                  "процентах. Для наклонной плоскости с трением: тяговая "
                  "сила при равномерном подъёме F = mg(sinα + μcosα), "
                  "затраченная работа A_затр = F·L, полезная — только "
                  "против силы тяжести: A_пол = mgh = mgL·sinα. Отсюда "
                  "η = sinα/(sinα + μcosα): трение снижает КПД, а при "
                  "уменьшении угла растёт доля бесполезной работы "
                  "прижима — наклонная плоскость становится "
                  "неэффективной.";
    meta.formulas = {
        {"η = A_пол/A_затр", "КПД: доля полезной работы (< 1)"},
        {"A_пол = mgh", "полезная — подъём груза"},
        {"A_затр = F·L, F = mg(sinα+μcosα)", "затраченная — тяга"},
        {"η = sinα/(sinα + μcosα)", "КПД наклонной с трением"},
    };
    meta.integrator = "step-hook (равномерно вдоль склона)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.inclineDeg = p.alphaDeg;    // склон + земля — рисует UI
    meta.inclineLen = p.L * std::cos(ang) + 2.2;
    meta.bodies = {
        {"груз m", p.m, rB, true, kBody1, kHalo1, kTrail1, false, "block",
         p.alphaDeg},
    };
    meta.fields = {
        {"m", "масса груза m", "кг", 2.0, 50.0, 1.0, p.m},
        {"alphaDeg", "угол склона α", "°", 15.0, 50.0, 5.0, p.alphaDeg},
        {"mu", "трение о склон μ", "", 0.0, 0.5, 0.05, p.mu},
        {"duration", "длительность (0 — авто)", "с", 0, 10, 0.5,
         p.duration},
    };
    meta.forceVecs = {
        {0, "F", kPull},
        {0, "mg", kGrav},
        {0, "N", kNorm},
        {0, "F_тр", kFric},
    };
    meta.forceValues = [F, m = p.m, g = 9.81, N, mu = p.mu, ang]
                       (const std::vector<Body>&, double) {
        return std::vector<Vec2>{
            {F * std::cos(ang), F * std::sin(ang)},   // тяга вдоль склона
            {0.0, -m * g},                             // тяжесть
            {N * -std::sin(ang), N * std::cos(ang)},   // нормаль
            {-mu * N * std::cos(ang), -mu * N * std::sin(ang)}};
    };
    meta.hudValues = {
        {"m", p.m}, {"alpha", p.alphaDeg}, {"mu", p.mu}, {"L", p.L},
        {"h", h}, {"F", F}, {"Apol", Apol}, {"Azatr", Azatr}, {"Q", Q},
        {"eta", eta}, {"v", v}, {"s0", s0}, {"ang", ang},
    };
    meta.totalEnergy = [m = p.m, v](const std::vector<Body>&) {
        return 0.5 * m * v * v;         // Ek = const (равномерно)
    };
    return meta;
}

// ---- Параметры из формы (клампинг по диапазонам полей сборок) ----

WorkForceParams makeWorkForceParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildWorkForce(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    WorkForceParams p;
    p.m = field("m", get(in, "m", p.m));
    p.mu = field("mu", get(in, "mu", p.mu));
    p.alphaDeg = field("alphaDeg", get(in, "alphaDeg", p.alphaDeg));
    p.v = field("v", get(in, "v", p.v));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

WorkAreaParams makeWorkAreaParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildWorkArea(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    WorkAreaParams p;
    p.k = field("k", get(in, "k", p.k));
    p.x0 = field("x0", get(in, "x0", p.x0));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

PowerMotionParams makePowerMotionParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildPowerMotion(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    PowerMotionParams p;
    p.m = field("m", get(in, "m", p.m));
    p.F = field("F", get(in, "F", p.F));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

KineticStopParams makeKineticStopParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildKineticStop(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    KineticStopParams p;
    p.m = field("m", get(in, "m", p.m));
    p.v0 = field("v0", get(in, "v0", p.v0));
    p.mu = field("mu", get(in, "mu", p.mu));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

PotentialGravityParams makePotentialGravityParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildPotentialGravity(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    PotentialGravityParams p;
    p.m = field("m", get(in, "m", p.m));
    p.v0 = field("v0", get(in, "v0", p.v0));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

EnergyHillParams makeEnergyHillParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildEnergyHill(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    EnergyHillParams p;
    p.m = field("m", get(in, "m", p.m));
    p.h = field("h", get(in, "h", p.h));
    p.alphaDeg = field("alphaDeg", get(in, "alphaDeg", p.alphaDeg));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

SpringGunParams makeSpringGunParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildSpringGun(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    SpringGunParams p;
    p.m = field("m", get(in, "m", p.m));
    p.k = field("k", get(in, "k", p.k));
    p.x0 = field("x0", get(in, "x0", p.x0));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

EfficiencyInclineParams makeEfficiencyInclineParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildEfficiencyIncline(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    EfficiencyInclineParams p;
    p.m = field("m", get(in, "m", p.m));
    p.alphaDeg = field("alphaDeg", get(in, "alphaDeg", p.alphaDeg));
    p.mu = field("mu", get(in, "mu", p.mu));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

} // namespace phys::scenes