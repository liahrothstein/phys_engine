// phys_engine: сборки сцен раздела «Гидростатика» — давление столба
// жидкости (p = p₀ + ρgh, поршень), закон Паскаля на гидравлическом
// прессе, сообщающиеся сосуды, закон Архимеда (вес тела в жидкости) и
// плавание тел (V_погр/V = ρ_т/ρ_ж). Теория — educon.by, «Гидростатика».
#include "phys/scenes.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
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

// Жидкости каталога: цвет заливки UI берёт из TankSpec (разные жидкости —
// разные цвета, чтобы жидкость не путалась с воздухом и бруском).
struct LiquidDef {
    const char* name;
    const char* color;
    double rho;
};
constexpr LiquidDef LIQ[3] = {
    {"вода", "#4a90d9", 1000.0},
    {"масло", "#d9a44a", 800.0},
    {"ртуть", "#b8c4cc", 13600.0},
};

// Материал бруска по плотности: подпись и цвет (пробка → сталь).
struct BlockDef {
    const char* name;
    const char* color;
};
BlockDef blockDef(double rho) {
    if (rho < 400.0) return {"пробка", "#d2b48c"};
    if (rho < 700.0) return {"дерево", "#b07a45"};
    if (rho < 970.0) return {"лёд", "#cfe8ff"};
    if (rho < 3500.0) return {"алюминий", "#c0c8d4"};
    return {"сталь", "#8a94a6"};
}

// Плавающий куб: полное состояние динамики (m·a = mg − ρ_ж·g·V_погр(h)
// − c·v, дно — неупругая опора). Интегрируется в stepHook.
struct FloatState {
    double y = 0.0;   // центр куба, м
    double v = 0.0;   // м/с
    double tPrev = 0.0;
};

// Один шаг полуявного Эйлера для плавающего куба. y_w — уровень
// жидкости, y_bot — дно, m — масса, a — ребро, rhoL — жидкость,
// cDamp — вязкое трение. Возвращает (y, v, V_погр).
void floatStep(FloatState& st, double dt, double m, double a, double rhoL,
               double g, double yW, double yBot, double cDamp) {
    const double A = a * a;
    const double d = std::clamp(yW - (st.y - a / 2.0), 0.0, a);
    const double fa = rhoL * g * A * d;
    const double acc = -g + fa / m - cDamp / m * st.v;
    st.v += acc * dt;
    st.y += st.v * dt;
    if (st.y - a / 2.0 < yBot) { // дно: неупругий удар, брусок лежит
        st.y = yBot + a / 2.0;
        st.v = 0.0;
    }
}

// Затухающие колебания: q(t) = A·e^{−γt}·cos(ωt) — уровни в U-трубке.
double dampedOsc(double A, double gamma, double omega, double t) {
    return A * std::exp(-gamma * t) * std::cos(omega * t);
}

// Плавный ход пресса: разгон-торможение (без рывка на старте).
double smooth01(double t) {
    return t * t * (3.0 - 2.0 * t);
}

} // namespace

// == Гидростатическое давление: зонд в закрытом баке, p = p₀ + ρgh ==
SceneMeta buildHydroPressure(World& w, const HydroPressureParams& p) {
    const int liq = static_cast<int>(p.liquid);
    const double rho = LIQ[liq].rho;
    const double p0 = p.F / p.S; // давление поршня на поверхность, Па
    const double dur = p.duration > 0.0 ? p.duration : 10.0;

    Body probe, piston;
    probe.setMass(0.0); // зонд-датчик: опускается от поверхности ко дну
    probe.pos = {0.0, p.H};
    w.addBody(probe);
    piston.setMass(0.0); // центр тарелки поршня (на поверхности)
    piston.pos = {0.0, p.H + 0.07};
    w.addBody(piston);
    // Индексы: 0 — зонд, 1 — поршень.

    const double tD = 0.8 * dur; // зонд идёт 80% ролика, у дна — пауза
    SceneMeta meta;
    meta.stepHook = [H = p.H, tD](World& world, double t) {
        const double frac = std::min(1.0, t / tD);
        // зонд: от поверхности (H) до почти дна (0.06H), равномерно
        world.body(0).pos = {0.0, H * (1.0 - 0.94 * frac)};
        world.body(0).vel = {0.0, frac < 1.0 ? -0.94 * H / tD : 0.0};
    };

    meta.id = "hydro_pressure";
    meta.section = "hydro";
    meta.title = "Гидростатическое давление";
    char sub[420];
    std::snprintf(sub, sizeof(sub),
                  "%s: p₀ = F/S = %.0f Па; на глубине h давление "
                  "p = p₀ + ρgh = %.0f + %.0fh (на дне h = %.1f м → "
                  "p = %.1f кПа)", LIQ[liq].name, p0, p0, rho * p.g, p.H,
                  (p0 + rho * p.g * p.H) / 1000.0);
    meta.subtitle = sub;
    meta.notes = "Зонд опускается — давление растёт пропорционально "
                 "глубине: p = ρgh. Поршень добавляет p₀ = F/S (закон "
                 "Паскаля: передаётся в любую точку без изменения). "
                 "Смените жидкость: у ртути (ρ = 13600) давление на той "
                 "же глубине в 13,6 раза больше.";
    meta.theory = "Давление — сила на единицу площади: p = F/S (Па = "
                  "Н/м²). Закон Паскаля: жидкость передаёт оказываемое "
                  "на неё внешнее давление по всем направлениям без "
                  "изменения. В поле тяжести столб жидкости высотой h "
                  " создаёт гидростатическое давление p = ρgh — оно "
                  "растёт с глубиной линейно и не зависит от формы "
                  "сосуда (гидростатический парадокс). Если на поверхности "
                  "есть поршень с внешним давлением p₀ = F/S, полное "
                  "давление на глубине h: p = p₀ + ρgh. Среднее давление "
                  "на боковую стенку высотой h: p_ср = (0 + ρgh)/2 = "
                  "ρgh/2. Нормальная атмосфера: p_атм ≈ 101325 Па = "
                  "760 мм рт. ст.";
    meta.formulas = {
        {"p = F/S", "определение давления, Па = Н/м²"},
        {"p = ρgh", "гидростатическое давление столба высотой h"},
        {"p = p₀ + ρgh", "полное давление: поршень + столб (Паскаль)"},
        {"p_ср = ρgh/2", "среднее давление на боковую стенку"},
    };
    meta.integrator = "step-hook (кинематика зонда)";
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.bodies = {
        {"зонд", 0.0, 0.0, false, "#7ce38b", "#7ce38b", "#7ce38b",
         false, "", 0.0},
        {"поршень", 0.0, 0.03, true, "#9aa4b8", "#9aa4b8", "#9aa4b8",
         false, "", 0.0},
    };
    meta.fields = {
        {"liquid", "жидкость: 0 вода, 1 масло, 2 ртуть", "", 0.0, 2.0,
         1.0, p.liquid},
        {"H", "глубина бака H", "м", 2.0, 6.0, 0.5, p.H},
        {"F", "сила на поршне F", "Н", 0.0, 2000.0, 50.0, p.F},
        {"S", "площадь поршня S", "м²", 0.05, 0.5, 0.05, p.S},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1,
         p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 20, 0.5,
         p.duration},
    };
    meta.hydroTanks = {
        {-1.5, 0.0, 1.5, p.H, p.H + 0.8, true, LIQ[liq].name,
         LIQ[liq].color, rho, -1, -1, true},
    };
    meta.hydroPistons = {
        {-1.5, 1.5, 0.14, 0.07, 0.55, 0.0, 1, ""},
    };
    meta.hudValues = {
        {"liquid", p.liquid}, {"H", p.H}, {"g", p.g},
        {"p0", p0},           {"rho", rho}, {"F", p.F}, {"S", p.S},
    };
    return meta;
}

// == Сообщающиеся сосуды: U-трубка, уровни выравниваются ==
SceneMeta buildVessels(World& w, const VesselsParams& p) {
    const int kind = static_cast<int>(p.kind);
    const double rho1 = 1000.0;            // вода (слева и снизу)
    const double rho2 = kind == 1 ? p.rho2 : rho1;
    const double hC = 0.8;                 // соединительная трубка, м
    const double dur = p.duration > 0.0 ? p.duration : 12.0;
    const double gamma = 0.35;             // вязкое затухание, 1/с

    // Начальные уровни (от дна, y = 0): слева выше на dh
    const double hL0 = 2.8 + p.dh / 2.0, hR0 = 2.8 - p.dh / 2.0;
    // Равновесие. kind 0: уровни равны: h* = (hL0 + hR0)/2.
    // kind 1: справа масло НАД водой (граница раздела y_i в правой
    // трубке): длины столбов сохраняются, hL + y_i = c₁,
    // hR − y_i = c₂; из равенства давлений на границе
    // ρ₁(hL − y_i) = ρ₂(hR − y_i) = ρ₂·c₂ → hL* и y_i*.
    double hLs, hRs, yIs, omega, q0;
    if (kind == 1) {
        const double yI0 = 1.4; // старт границы раздела в правой трубке
        const double c1 = hL0 + yI0, c2 = hR0 - yI0;
        hLs = (c1 + rho2 / rho1 * c2) / 2.0;
        yIs = (c1 - rho2 / rho1 * c2) / 2.0;
        hRs = c2 + yIs;
        // Частота двухжидкостной U-трубки: (ρ₁L₁ + ρ₂L₂)q'' =
        // −(ρ₁ + ρ₂)g·q (q — переток длины).
        const double L1 = hL0 + hC + yI0, L2 = hR0 - yI0;
        omega = std::sqrt((rho1 + rho2) * 9.81 / (rho1 * L1 + rho2 * L2));
        q0 = hL0 - hLs;
    } else {
        hLs = hRs = (hL0 + hR0) / 2.0;
        yIs = hC / 2.0; // фиктивная (не рисуется)
        omega = std::sqrt(2.0 * 9.81 / (hL0 + hR0 + hC));
        q0 = hL0 - hLs;
    }

    Body left, right, iface;
    left.setMass(0.0);   // маркер уровня слева — ведёт stepHook
    left.pos = {-1.8, hL0};
    w.addBody(left);
    right.setMass(0.0);  // маркер уровня справа
    right.pos = {1.8, hR0};
    w.addBody(right);
    iface.setMass(0.0);  // граница раздела вода/масло (kind 1)
    iface.pos = {1.8, yIs};
    w.addBody(iface);
    // Индексы: 0 — уровень слева, 1 — уровень справа, 2 — граница.

    SceneMeta meta;
    meta.stepHook = [kind, hLs, hRs, yIs, q0, omega, gamma]
                    (World& world, double t) {
        const double q = dampedOsc(q0, gamma, omega, t);
        world.body(0).pos = {-1.8, hLs + q};
        world.body(1).pos = {1.8, hRs - q};
        const double dq = -q0 * std::exp(-gamma * t) *
            (gamma * std::cos(omega * t) + omega * std::sin(omega * t));
        world.body(0).vel = {0.0, dq};
        world.body(1).vel = {0.0, -dq};
        if (kind == 1) { // граница раздела движется против левого колена
            world.body(2).pos = {1.8, yIs - q};
            world.body(2).vel = {0.0, -dq};
        } else { // одна жидкость: маркер границы не нужен — в соединении
            world.body(2).pos = {1.8, 0.4};
            world.body(2).vel = {0.0, 0.0};
        }
    };

    meta.id = "vessels";
    meta.section = "hydro";
    meta.title = "Сообщающиеся сосуды";
    char sub[420];
    if (kind == 1)
        std::snprintf(sub, sizeof(sub),
                      "вода (ρ₁ = 1000 кг/м³) слева + масло (ρ₂ = %.0f "
                      "кг/м³) справа: "
                      "в равновесии ρ₁(h₁ − y) = ρ₂(h₂ − y) от границы "
                      "раздела — уровень МАСЛА выше (ρ₂ < ρ₁)", rho2);
    else
        std::snprintf(sub, sizeof(sub),
                      "одна жидкость: уровни выравниваются h₁ = h₂ "
                      "(столб перетекает, колебания затухают)");
    meta.subtitle = sub;
    meta.notes = "Одна жидкость: уровни выравниваются — h₁ = h₂. "
                 "Вода + масло (вид 1): уровни НАД границей раздела "
                 "обратно пропорциональны плотностям, ρ₁(h₁−y) = ρ₂(h₂−y) "
                 "— лёгкое масло выше. Меняйте ρ₂: при ρ₂ → ρ₁ разница "
                 "уровней исчезает.";
    meta.theory = "Сообщающиеся сосуды — сосуды, соединённые ниже "
                  "уровня жидкости: жидкость может перетекать между "
                  "ними. Алгоритм решения задач: 1) выбрать уровень "
                  "сравнения (удобно — границу раздела жидкостей или "
                  "дно); 2) записать равенство давлений обоих колён "
                  "на этом уровне; 3) связать высоты с объёмом "
                  "(для одинаковых колён — просто h); 4) решить "
                  "систему. Для ОДНОЙ жидкости в равновесии уровни "
                  "во всех коленах равны (иначе давление на дно "
                  "различно — жидкость перетекает). Для двух "
                  "несмешивающихся жидкостей из равенства давлений "
                  "на уровне границы: ρ₁h₁ = ρ₂h₂ (высоты столбов "
                  "НАД границей): во сколько раз жидкость легче, во "
                  "столько раз её столб выше. Так работают "
                  "жидкостные манометры и водомерные стеклянные "
                  "трубки паровых котлов.";
    meta.formulas = {
        {"h₁ = h₂", "одна жидкость в сообщающихся сосудах"},
        {"ρ₁h₁ = ρ₂h₂", "две жидкости: столбы над границей раздела"},
        {"p₁ = p₂ на дне", "равновесие: давления на дне равны"},
    };
    meta.integrator = "step-hook (затухающие колебания уровней)";
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.bodies = {
        {"уровень слева", 0.0, 0.03, true, "#4a90d9", "#4a90d9",
         "#4a90d9", false, "", 0.0},
        {"уровень справа", 0.0, 0.03, true, "#4a90d9", "#4a90d9",
         "#4a90d9", false, "", 0.0},
        // вид 1: маркер границы вода/масло; вид 0 — точка в соединении
        // (уровни одной жидкости — тела 0 и 1, граница не нужна)
        {kind == 1 ? "граница раздела" : "соединение (заполнено)",
         0.0, 0.03, true, "#d9a44a", "#d9a44a", "#d9a44a", false, "", 0.0},
    };
    meta.fields = {
        {"kind", "вид: 0 одна жидкость, 1 вода + масло", "", 0.0, 1.0,
         1.0, p.kind},
        {"rho2", "плотность масла ρ₂ (вид 1)", "кг/м³", 600.0, 950.0,
         25.0, p.rho2},
        {"dh", "начальная разность уровней", "м", 0.4, 2.0, 0.2, p.dh},
        {"duration", "длительность (0 — авто)", "с", 0, 20, 0.5,
         p.duration},
    };
    // Стенки U-контура рисует ветка сцены; tanks — заливки жидкостью
    // (уровни — по телам-маркерам) и рамка камеры.
    if (kind == 1) {
        // слева вода от дна до h₁; соединение — вода; справа вода
        // до границы y_i, выше — масло до h₂
        meta.hydroTanks = {
            {-2.4, 0.0, -1.2, hLs, 4.8, false, "вода", LIQ[0].color,
             rho1, 0, -1, true},
            {-1.2, 0.0, 1.2, hC, 0.0, false, "", LIQ[0].color, rho1, -1,
             -1, true},
            {1.2, 0.0, 2.4, yIs, 4.8, false, "", LIQ[0].color, rho1, 2,
             -1, true},
            {1.2, 0.0, 2.4, hRs, 4.8, false, "масло", LIQ[1].color,
             rho2, 1, 2, true},
        };
    } else {
        meta.hydroTanks = {
            {-2.4, 0.0, -1.2, hLs, 4.8, false, "вода", LIQ[0].color,
             rho1, 0, -1, true},
            {-1.2, 0.0, 1.2, hC, 0.0, false, "", LIQ[0].color, rho1, -1,
             -1, true},
            {1.2, 0.0, 2.4, hRs, 4.8, false, "вода", LIQ[0].color,
             rho1, 1, -1, true},
        };
    }
    meta.hudValues = {
        {"kind", static_cast<double>(kind)}, {"rho1", rho1},
        {"rho2", rho2},
    };
    return meta;
}

// == Гидравлический пресс: F₂ = F₁·S₂/S₁, S₁h₁ = S₂h₂ ==
SceneMeta buildPress(World& w, const PressParams& p) {
    const double S1 = kPi * p.d1 * p.d1 / 4.0;
    const double S2 = kPi * p.d2 * p.d2 / 4.0;
    const double F2 = p.F1 * S2 / S1;
    const double h2max = p.h1 * S1 / S2;
    const double dur = p.duration > 0.0 ? p.duration : 10.0;
    // Геометрия: малый цилиндр слева, большой справа, труба понизу
    // (межцилиндровый промежуток КОРОТКИЙ: 1.4 м — было 4.0)
    const double xL = -2.7, xR = -1.1, hPipe = 0.5;
    const double Ls0 = 1.1, Lb0 = 0.9; // столбы жидкости под поршнями
    const double loadA = 0.55;        // ребро груза-куба на большом

    Body small, big, load;
    small.setMass(0.0); // малый поршень — ведёт stepHook
    small.pos = {xL + p.d1 / 2.0, Ls0 + 0.06};
    w.addBody(small);
    big.setMass(0.0);   // большой поршень
    big.pos = {xR + p.d2 / 2.0, Lb0 + 0.06};
    w.addBody(big);
    load.setMass(0.0);  // груз на большом поршне (куб)
    load.pos = {xR + p.d2 / 2.0, Lb0 + 0.12 + loadA / 2.0};
    w.addBody(load);
    // Индексы: 0 — малый поршень, 1 — большой поршень, 2 — груз.

    const double tD = 0.7 * dur;
    SceneMeta meta;
    meta.stepHook = [S1, S2, h1 = p.h1, xL, xR, d1 = p.d1, d2 = p.d2,
                     Ls0, Lb0, loadA, tD]
                    (World& world, double t) mutable {
        const double tau = std::min(1.0, t / tD);
        const double frac = smooth01(tau);
        const double Ls = Ls0 - h1 * frac;
        const double Lb = Lb0 + h1 * S1 / S2 * frac;
        world.body(0).pos = {xL + d1 / 2.0, Ls + 0.06};
        world.body(1).pos = {xR + d2 / 2.0, Lb + 0.06};
        world.body(2).pos = {xR + d2 / 2.0, Lb + 0.12 + loadA / 2.0};
        // скорость поршней: d(smooth01)/dτ = 6τ(1−τ), ход за tD
        const double vS = tau < 1.0 ? 6.0 * tau * (1.0 - tau) * h1 / tD
                                     : 0.0;
        world.body(0).vel = {0.0, -vS};
        world.body(1).vel = {0.0, vS * S1 / S2};
        world.body(2).vel = world.body(1).vel;
    };

    meta.id = "press";
    meta.section = "hydro";
    meta.title = "Гидравлический пресс";
    char sub[560];
    std::snprintf(sub, sizeof(sub),
                  "груз m = F₁/g = %.1f кг (вес F₁ = %.0f Н) давит на "
                  "малый поршень S₁ = πd₁²/4 = %.3f м² → жидкость давит "
                  "на большой S₂ = %.3f м² с силой F₂ = F₁·S₂/S₁ = %.0f Н "
                  "(выигрыш ×%.1f); ходы: S₁h₁ = S₂h₂",
                  p.F1 / 9.81, p.F1, S1, S2, F2, S2 / S1);
    meta.subtitle = sub;
    meta.notes = "Груз на штоке давит на малый поршень: p = F₁/S₁ — "
                 "по Паскалю то же давление снизу на большой поршень: "
                 "F₂ = F₁·S₂/S₁ (выигрыш ×16). Но путь обратно: "
                 "S₁h₁ = S₂h₂ — золотое правило F₁h₁ = F₂h₂, выигрыша "
                 "в работе нет.";
    meta.theory = "Гидравлический пресс — два цилиндра разного сечения, "
                  "соединённые трубкой с жидкостью. По закону Паскаля "
                  "давление в жидкости передаётся без изменения: "
                  "F₁/S₁ = F₂/S₂, откуда F₂ = F₁·S₂/S₁ — пресс даёт "
                  "выигрыш в силе во столько раз, во сколько площадь "
                  "большого поршня больше малого (S = πd²/4). "
                  "Несжимаемая жидкость: объём, вытесненный малым "
                  "поршнем, весь переходит под большой — S₁h₁ = S₂h₂. "
                  "Перемножив, получаем золотое правило механики: "
                  "F₁h₁ = F₂h₂ — выигрыша в работе нет, пресс лишь "
                  "«обменивает» путь на силу. КПД реального пресса "
                  "η = A_пол/A_затр = F₂h₂/(F₁h₁) < 1 (трение, утечки). "
                  "Так устроены гидравлические домкраты и тормоза.";
    meta.formulas = {
        {"F₁/S₁ = F₂/S₂", "закон Паскаля: давление одно и то же"},
        {"F₂ = F₁·S₂/S₁", "выигрыш в силе = отношение площадей"},
        {"S₁h₁ = S₂h₂", "несжимаемая жидкость: объёсы равны"},
        {"F₁h₁ = F₂h₂", "золотое правило механики (η = F₂h₂/F₁h₁)"},
    };
    meta.integrator = "step-hook (кинематика поршней)";
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.bodies = {
        {"малый поршень", 0.0, 0.03, true, "#9aa4b8", "#9aa4b8",
         "#9aa4b8", false, "", 0.0},
        {"большой поршень", 0.0, 0.03, true, "#9aa4b8", "#9aa4b8",
         "#9aa4b8", false, "", 0.0},
        {"груз", 300.0, loadA / 2.0, false, "#8a94a6", "#8a94a6",
         "#8a94a6", false, "cube", 0.0},
    };
    meta.fields = {
        {"F1", "сила на малом поршне F₁", "Н", 50.0, 1000.0, 50.0,
         p.F1},
        {"d1", "диаметр малого цилиндра d₁", "м", 0.1, 0.4, 0.05,
         p.d1},
        {"d2", "диаметр большого цилиндра d₂", "м", 0.4, 1.2, 0.1,
         p.d2},
        {"h1", "ход малого поршня h₁", "м", 0.05, 0.3, 0.05, p.h1},
        {"duration", "длительность (0 — авто)", "с", 0, 20, 0.5,
         p.duration},
    };
    // Жидкость: цилиндры + труба (заливки рисует ветка пресса —
    // уровень = тарелка поршня минус полтолщины; walls = false:
    // контур цилиндров и трубы рисует ветка). Танки держат рамку.
    meta.hydroTanks = {
        {xL, 0.0, xL + p.d1, Ls0 + 0.06, Ls0 + p.h1 + 1.1, false, "вода",
         LIQ[0].color, 1000.0, 0, -1, false},
        {xL + p.d1, 0.0, xR, hPipe, 0.0, false, "", LIQ[0].color, 1000.0,
         -1, -1, false},
        {xR, 0.0, xR + p.d2, Lb0 + 0.06, Lb0 + h2max + 1.3, false, "вода",
         LIQ[0].color, 1000.0, 1, -1, false},
    };
    meta.hydroPistons = {
        // topPlate 0.5: перекладина-площадка на штоке — груз стоит НА
        // НЕЙ и перекладина хорошо видна по бокам груза
        {xL, xL + p.d1, 0.12, 0.07, 0.7, 0.5, 0, "S₁"},
        {xR, xR + p.d2, 0.12, 0.09, 0.9, 0.0, 1, "S₂"},
    };
    meta.hudValues = {
        {"F1", p.F1}, {"S1", S1},   {"S2", S2},
        {"F2", F2},   {"h1max", p.h1}, {"h2max", h2max},
        // loadA: ребро груза-куба на большом поршне — UI ставит
        // стрелку F₂ на открытую часть тарелки ЗА ребром куба
        {"loadA", loadA},
    };
    return meta;
}

// == Закон Архимеда: брусок на динамометре опускают в жидкость ==
SceneMeta buildArchimedes(World& w, const ArchimedesParams& p) {
    const int liq = static_cast<int>(p.liquid);
    const double rhoL = LIQ[liq].rho;
    const double V = p.a * p.a * p.a;
    const double m = p.rhoB * V;
    const double mg = m * p.g;
    const double yW = 1.2;           // уровень жидкости в баке
    const double kSpring = mg / 0.45; // растяжение в воздухе 0.45 м
    const double kHook0 = 3.3;         // старт крана (низко — быстро)
    const double dur = p.duration > 0.0 ? p.duration : 9.0;
    const auto bd = blockDef(p.rhoB);

    // Кран стартует НИЗКО (3.3 м): брусок быстро доходит до жидкости —
    // при старте 5.2 м половина ролика была пустым спуском
    Body block, hook;
    block.setMass(0.0); // брусок-куб — ведёт stepHook (квазистатика)
    block.pos = {0.0, kHook0 - 0.45 - p.a / 2.0};
    w.addBody(block);
    hook.setMass(0.0);  // якорь пружины-динамометра (ползёт вниз)
    hook.pos = {0.0, kHook0};
    w.addBody(hook);
    // Индексы: 0 — брусок, 1 — якорь пружины.

    // Квазистатика: показание динамометра T = mg − ρ_ж·g·V_погр, растяжение
    // пружины T/k; брусок висит под якорем на растяжении. Плавающий
    // брусок (ρ_т < ρ_ж): у поверхности T → 0 — пружина больше НЕ ТЯНЕТ
    // (не толкает), брусок остаётся на плаву с V_погр/V = ρ_т/ρ_ж.
    const double yFloat = yW + p.a / 2.0 - p.a * p.rhoB / rhoL;
    const bool floats = p.rhoB < rhoL;
    const double stretchEnd = floats
                                  ? 0.0
                                  : (mg - rhoL * p.g * V) / kSpring;
    // Конец: тонущий брусок ПОЛНОСТЬЮ под водой (верх ниже уровня
    // на 0.25 м): центр = yW − a/2 − 0.25; плавающий — на плаву.
    const double yEndBlock = floats ? yFloat
                                     : yW - p.a / 2.0 - 0.25;
    const double yEndHook = yEndBlock + stretchEnd + p.a / 2.0;

    const double tD = 0.5 * dur; // спуск — только половина ролика
    SceneMeta meta;
    meta.stepHook = [tD, kSpring, a = p.a, yW, yEndHook, mg, rhoL,
                     g = p.g, hook0 = kHook0](World& world, double t) {
        // кран опускает пружину-динамометр до расчётной глубины
        const double frac = smooth01(std::min(1.0, t / tD));
        const double yHook = hook0 + (yEndHook - hook0) * frac;
        world.body(1).pos = {0.0, yHook};
        // Квазистатика с фиксированной точкой (8 итераций сходится:
        // |d(T/k)/dy| = ρ_ж·g·a²/k < 1): y = якорь − a/2 − max(T,0)/k,
        // T = mg − ρ_ж·g·a²·d(y), d — глубина погружения низа бруска
        double yb = yHook - a / 2.0 - 0.45; // старт: растяжение в воздухе
        for (int i = 0; i < 8; ++i) {
            const double d = std::clamp(yW - (yb - a / 2.0), 0.0, a);
            const double T = std::max(0.0, mg - rhoL * g * a * a * d);
            yb = yHook - a / 2.0 - T / kSpring;
        }
        world.body(0).pos = {0.0, yb};
        world.body(0).vel = {0.0, 0.0};
    };

    meta.id = "archimedes";
    meta.section = "hydro";
    meta.title = "Закон Архимеда";
    char sub[420];
    std::snprintf(sub, sizeof(sub),
                  "%s ρ_т = %.0f кг/м³ в %s: V = a³ = %.2f м³ → "
                  "F_A = ρ_ж·g·V = %.0f Н; динамометр: mg = %.0f Н → "
                  "P = mg − F_A = %.0f Н (в %s раз легче)",
                  bd.name, p.rhoB, LIQ[liq].name, V, rhoL * p.g * V, mg,
                  mg - rhoL * p.g * V, LIQ[liq].name);
    meta.subtitle = sub;
    meta.notes = "В воздухе пружина растянута на mg. В жидкости "
                 "динамометр показывает меньше ровно на F_A = ρ_ж·g·V — "
                 "и НЕ зависит от глубины (после полного погружения "
                 "стрелка замирает). Формула: P = mg·(1 − ρ_ж/ρ_т).";
    meta.theory = "Закон Архимеда: на тело, погружённое в жидкость (или "
                  "газ), действует выталкивающая сила, равная весу "
                  "вытесненной жидкости: F_A = ρ_ж·g·V (V — объём "
                  "погружённой части). Она появляется из-за разности "
                  "гидростатических давлений на нижнюю и верхнюю грани "
                  "тела: давление снизу больше. Поэтому вес тела в "
                  "жидкости (показание динамометра) уменьшается: "
                  "P_ж = mg − F_A = P_возд·(1 − ρ_ж/ρ_т). Плавает тело "
                  "или тонет — решает сравнение mg с F_A, т. е. "
                  "плотности: ρ_т > ρ_ж — тонет, ρ_т < ρ_ж — всплывает. "
                  "На этом же законе — воздухоплавание: шар поднимает "
                  "сила Архимеда, если его средняя плотность (с газом "
                  "внутри) меньше плотности воздуха.";
    meta.formulas = {
        {"F_A = ρ_ж·g·V", "сила Архимеда: вес вытесненной жидкости"},
        {"P_ж = mg − F_A", "вес тела в жидкости (динамометр)"},
        {"P_ж = P_возд(1 − ρ_ж/ρ_т)", "вес в жидкости через плотности"},
    };
    meta.integrator = "step-hook (квазистатика динамометра)";
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.ceilH = 4.3;
    meta.springs = {{1, 0}}; // динамометр: якорь — брусок
    meta.bodies = {
        {"брусок", m, p.a / 2.0, false, bd.color, bd.color, bd.color,
         false, "cube", 0.0},
        {"динамометр", 0.0, 0.05, true, "#9aa4b8", "#9aa4b8", "#9aa4b8",
         false, "", 0.0},
    };
    meta.fields = {
        {"rhoB", "плотность бруска ρ_т", "кг/м³", 240.0, 7800.0, 20.0,
         p.rhoB},
        {"liquid", "жидкость: 0 вода, 1 масло, 2 ртуть", "", 0.0, 2.0,
         1.0, p.liquid},
        {"a", "ребро куба-бруска a", "м", 0.3, 0.8, 0.05, p.a},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1,
         p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 20, 0.5,
         p.duration},
    };
    meta.hydroTanks = {
        {-1.7, 0.35, 1.7, yW, 2.1, true, LIQ[liq].name, LIQ[liq].color,
         rhoL, -1, -1, true},
    };
    meta.hudValues = {
        {"rhoB", p.rhoB}, {"rhoL", rhoL}, {"a", p.a}, {"g", p.g},
    };
    // Силы: mg вниз, F_A вверх (синяя жидкости), T — натяжение пружины
    // (якорь — верх бруска, где крепится пружины). Якоря mg и F_A —
    // a/2.5 от центра, не из самого центра: стрелки из центра
    // перекрывали букву «V» внутри бруска.
    // F_A — ПОСЛЕДНЕЙ (рисуется поверх T: обе вверх из верхней
    // половины бруска, раньше жёлтый T закрашивал синий F_A)
    meta.forceVecs = {
        {0, "mg", "#ff7b72", 0.0, -p.a / 2.5},
        {0, "T", "#ffd166", 0.0, p.a / 2.0},
        {0, "F_A", "#5aa8e8", 0.0, p.a / 2.5},
    };
    meta.forceValues = [rhoL, g = p.g, a = p.a, m, yW, kSpring, mg]
                       (const std::vector<Body>& bodies, double) {
        const double y = bodies[0].pos.y;
        const double d = std::clamp(yW - (y - a / 2.0), 0.0, a);
        const double fa = rhoL * g * a * a * d;
        const double T = std::max(0.0, m * g - fa);
        // порядок = каталогу: mg, T, F_A
        return std::vector<Vec2>{
            Vec2{0.0, -mg}, Vec2{0.0, T}, Vec2{0.0, fa}};
    };
    return meta;
}

// == Плавание бруска: V_погр/V = ρ_т/ρ_ж (точная динамика) ==
SceneMeta buildFloatBlock(World& w, const FloatParams& p) {
    const int liq = static_cast<int>(p.liquid);
    const double rhoL = LIQ[liq].rho;
    const double m = p.rhoB * p.a * p.a * p.a;
    const double yW = 2.2, yBot = 0.35;
    const double dEq = p.a * p.rhoB / rhoL; // равновесное погружение
    const double dur = p.duration > 0.0 ? p.duration : 12.0;
    const auto bd = blockDef(p.rhoB);

    auto st = std::make_shared<FloatState>();
    st->y = yW + 1.15; // брусок над водой (низ на 1.15 м выше уровня)
    st->v = 0.0;

    Body block;
    block.setMass(0.0); // куб-брусок: динамику ведёт stepHook
    block.pos = {0.0, st->y};
    w.addBody(block);
    // Индексы: 0 — брусок.

    // Затухание ~0.45 критического: пара-тройка видимых колебаний —
    // и брусок в равновесии (ζ = c/(2√(km)), k = ρ_ж·g·a²)
    const double cDamp = 0.45 * 2.0 * std::sqrt(rhoL * p.g * p.a * p.a * m);
    SceneMeta meta;
    meta.stepHook = [st, m, a = p.a, rhoL, g = p.g, yW, yBot, cDamp,
                     dt = 1.0 / 240.0](World& world, double t) mutable {
        if (t > st->tPrev) {
            floatStep(*st, t - st->tPrev, m, a, rhoL, g, yW, yBot,
                      cDamp);
            st->tPrev = t;
        }
        world.body(0).pos = {0.0, st->y};
        world.body(0).vel = {0.0, st->v};
    };

    meta.id = "float_block";
    meta.section = "hydro";
    meta.title = "Плавание бруска";
    char sub[420];
    std::snprintf(sub, sizeof(sub),
                  "%s ρ_т = %.0f в %s (ρ_ж = %.0f): V_погр/V = ρ_т/ρ_ж = "
                  "%.2f → в воду погружено %.2f из %.2f м (вес "
                  "вытесненной = весу бруска)", bd.name, p.rhoB,
                  LIQ[liq].name, rhoL, p.rhoB / rhoL, dEq, p.a);
    meta.subtitle = sub;
    meta.notes = "Брусок раскачивается и замирает: mg = ρ_ж·g·V_погр — "
                 "погружённая доля V_погр/V = ρ_т/ρ_ж. Плотнее жидкость "
                 "(ртуть!) — меньше погружение; плотнее брусок (сталь) "
                 "— тонет (сцена «Условия плавания»).";
    meta.theory = "Плавание тел. Если тело плавает, две силы — Архимеда "
                  "и тяжести — уравновешены: mg = ρ_ж·g·V_погр. Деля на "
                  "g и на полный объём, получаем ключевое соотношение "
                  "V_погр/V = ρ_т/ρ_ж: погружённая доля равна отношению "
                  "плотностей (у льда в воде — 0.9, у пробки — 0.24). "
                  "Из него же — условия плавания: ρ_т < ρ_ж — тело "
                  "плавает (mg < F_A при полном погружении), ρ_т = ρ_ж — "
                  "висит в толще, ρ_т > ρ_ж — тонет. Средняя плотность "
                  "включает воздух внутри тела: корабль из стали "
                  "плавает, потому что его средняя плотность с "
                  "пустотами меньше воды. При помощи закона Архимеда "
                  "осуществляется и мореплавание, и воздухоплавание: "
                  "шар поднимается, если средняя плотность меньше "
                  "плотности воздуха (лёгкий газ или горячий воздух).";
    meta.formulas = {
        {"V_погр/V = ρ_т/ρ_ж", "погружённая доля плавающего тела"},
        {"mg = ρ_ж·g·V_погр", "равновесие плавающего тела"},
        {"ρ_т < ρ_ж — плавает", "условия плавания"},
        {"ρ_т > ρ_ж — тонет", "сравнение плотностей"},
    };
    meta.integrator = "step-hook (полуявный Эйлер, 1-DOF)";
    meta.totalEnergy = [m, g = p.g](const std::vector<Body>& bs) {
        return m * (bs[0].vel.y * bs[0].vel.y / 2.0 + g * bs[0].pos.y);
    };
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.bodies = {
        {"брусок", m, p.a / 2.0, false, bd.color, bd.color, bd.color,
         false, "cube", 0.0},
    };
    meta.fields = {
        {"rhoB", "плотность бруска ρ_т", "кг/м³", 240.0, 7800.0, 20.0,
         p.rhoB},
        {"liquid", "жидкость: 0 вода, 1 масло, 2 ртуть", "", 0.0, 2.0,
         1.0, p.liquid},
        {"a", "ребро куба-бруска a", "м", 0.5, 1.0, 0.05, p.a},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1,
         p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 20, 0.5,
         p.duration},
    };
    meta.hydroTanks = {
        {-2.2, yBot, 2.2, yW, 3.8, true, LIQ[liq].name, LIQ[liq].color,
         rhoL, -1, -1, true},
    };
    meta.hudValues = {
        {"rhoB", p.rhoB}, {"rhoL", rhoL}, {"a", p.a}, {"g", p.g},
    };
    meta.forceVecs = {
        {0, "mg", "#ff7b72"},
        {0, "F_A", "#5aa8e8"},
    };
    meta.forceValues = [m, g = p.g, rhoL, a = p.a, yW]
                       (const std::vector<Body>& bodies, double) {
        const double y = bodies[0].pos.y;
        const double d = std::clamp(yW - (y - a / 2.0), 0.0, a);
        return std::vector<Vec2>{
            Vec2{0.0, -m * g}, Vec2{0.0, rhoL * g * a * a * d}};
    };
    return meta;
}

// == Плавание в трёх жидкостях: один брусок — три погружения ==
SceneMeta buildFloatLiquids(World& w, const FloatLiquidsParams& p) {
    const double m = p.rhoB * p.a * p.a * p.a;
    const double yW = 2.4, yBot = 0.35;
    const double dur = p.duration > 0.0 ? p.duration : 12.0;
    const auto bd = blockDef(p.rhoB);
    const double xs[3] = {-3.8, 0.0, 3.8};
    const double tankX[3][2] = {{-4.6, -3.0}, {-0.8, 0.8}, {3.0, 4.6}};

    auto st0 = std::make_shared<FloatState>();
    auto st1 = std::make_shared<FloatState>();
    auto st2 = std::make_shared<FloatState>();
    for (auto* s : {st0.get(), st1.get(), st2.get()}) {
        s->y = yW + 1.15;
        s->v = 0.0;
    }

    Body b0, b1, b2;
    b0.setMass(0.0); // бруски — динамику ведёт stepHook (по жидкости)
    b0.pos = {xs[0], st0->y};
    w.addBody(b0);
    b1.setMass(0.0);
    b1.pos = {xs[1], st1->y};
    w.addBody(b1);
    b2.setMass(0.0);
    b2.pos = {xs[2], st2->y};
    w.addBody(b2);
    // Индексы: 0 — брусок в воде, 1 — в масле, 2 — в ртути.

    const double c[3] = {
        0.45 * 2.0 * std::sqrt(LIQ[0].rho * p.g * p.a * p.a * m),
        0.45 * 2.0 * std::sqrt(LIQ[1].rho * p.g * p.a * p.a * m),
        0.45 * 2.0 * std::sqrt(LIQ[2].rho * p.g * p.a * p.a * m)};
    SceneMeta meta;
    meta.stepHook = [st0, st1, st2, m, a = p.a, g = p.g, yW, yBot, c,
                     xs, dt = 1.0 / 240.0](World& world, double t) mutable {
        if (t > st0->tPrev) {
            const double h = t - st0->tPrev;
            floatStep(*st0, h, m, a, LIQ[0].rho, g, yW, yBot, c[0]);
            floatStep(*st1, h, m, a, LIQ[1].rho, g, yW, yBot, c[1]);
            floatStep(*st2, h, m, a, LIQ[2].rho, g, yW, yBot, c[2]);
            st0->tPrev = t; st1->tPrev = t; st2->tPrev = t;
        }
        FloatState* ss[3] = {st0.get(), st1.get(), st2.get()};
        for (int i = 0; i < 3; ++i) {
            world.body(i).pos = {xs[i], ss[i]->y};
            world.body(i).vel = {0.0, ss[i]->v};
        }
    };

    meta.id = "float_liquids";
    meta.section = "hydro";
    meta.title = "Плавание в разных жидкостях";
    char sub[460];
    std::snprintf(sub, sizeof(sub),
                  "один и тот же %s брусок (ρ_т = %.0f): V_погр/V = "
                  "ρ_т/ρ_ж — в воде %.0f%%, в масле (800) %.0f%%, "
                  "в ртути (13600) — всего %.1f%%", bd.name, p.rhoB,
                  100.0 * p.rhoB / LIQ[0].rho,
                  100.0 * p.rhoB / LIQ[1].rho,
                  100.0 * p.rhoB / LIQ[2].rho);
    meta.subtitle = sub;
    meta.notes = "Один брусок — три жидкости: погружение V_погр/V = "
                 "ρ_т/ρ_ж. Масло легче — садится глубже; ртуть тяжелее "
                 "в 13,6 раз — брусок едва притапливается. Вес "
                 "вытесненной жидкости у всех трёх одинаков — равен "
                 "весу бруска.";
    meta.theory = "Одно и то же тело в разных жидкостях плавает "
                  "по-разному: глубина погружения подбирается так, "
                  "чтобы вес вытесненной жидкости сравнялся с весом "
                  "тела. Поэтому V_погр/V = ρ_т/ρ_ж: чем тяжелее "
                  "(плотнее) жидкость, тем меньшая доля объёма нужна, "
                  "чтобы вытеснить вес тела. В ртути плавает даже "
                  "сталь (ρ = 7800 < 13600), а в воде тонет; в масле "
                  "даже лёд сидит глубже, чем в воде. Этим пользуются "
                  "для измерения плотности: ареометр — поплавок со "
                  "шкалой, глубина его погружения обратно "
                  "пропорциональна плотности жидкости.";
    meta.formulas = {
        {"V_погр/V = ρ_т/ρ_ж", "доля погружённого объёма"},
        {"mg = ρ_ж·g·V_погр", "вес вытесненной = весу тела"},
        {"ρ_ртути = 13600 кг/м³", "самая тяжёлая из бытовых жидкостей"},
    };
    meta.integrator = "step-hook (3 × полуявный Эйлер)";
    meta.totalEnergy = [m, g = p.g](const std::vector<Body>& bs) {
        double E = 0.0;
        for (int i = 0; i < 3; ++i)
            E += m * (bs[i].vel.y * bs[i].vel.y / 2.0 + g * bs[i].pos.y);
        return E;
    };
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.bodies = {
        {"в воде", m, p.a / 2.0, false, bd.color, bd.color, bd.color,
         false, "cube", 0.0},
        {"в масле", m, p.a / 2.0, false, bd.color, bd.color, bd.color,
         false, "cube", 0.0},
        {"в ртути", m, p.a / 2.0, false, bd.color, bd.color, bd.color,
         false, "cube", 0.0},
    };
    meta.fields = {
        {"rhoB", "плотность бруска ρ_т", "кг/м³", 240.0, 950.0, 20.0,
         p.rhoB},
        {"a", "ребро куба-бруска a", "м", 0.6, 1.0, 0.05, p.a},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1,
         p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 20, 0.5,
         p.duration},
    };
    meta.hydroTanks = {
        {tankX[0][0], yBot, tankX[0][1], yW, 3.9, true, LIQ[0].name,
         LIQ[0].color, LIQ[0].rho, -1, -1, true},
        {tankX[1][0], yBot, tankX[1][1], yW, 3.9, true, LIQ[1].name,
         LIQ[1].color, LIQ[1].rho, -1, -1, true},
        {tankX[2][0], yBot, tankX[2][1], yW, 3.9, true, LIQ[2].name,
         LIQ[2].color, LIQ[2].rho, -1, -1, true},
    };
    meta.hudValues = {
        {"rhoB", p.rhoB}, {"a", p.a}, {"g", p.g},
    };
    // Силы — у среднего бруска (в масле): mg и F_A
    meta.forceVecs = {
        {1, "mg", "#ff7b72"},
        {1, "F_A", "#5aa8e8"},
    };
    meta.forceValues = [g = p.g, a = p.a, yW, m]
                       (const std::vector<Body>& bodies, double) {
        const double y = bodies[1].pos.y;
        const double d = std::clamp(yW - (y - a / 2.0), 0.0, a);
        return std::vector<Vec2>{
            Vec2{0.0, -m * g}, Vec2{0.0, LIQ[1].rho * g * a * a * d}};
    };
    return meta;
}

// == Условия плавания: три бруска разной плотности ==
SceneMeta buildFloatCond(World& w, const FloatCondParams& p) {
    const int liq = static_cast<int>(p.liquid);
    const double rhoL = LIQ[liq].rho;
    const double yW = 2.6, yBot = 0.35;
    const double dur = p.duration > 0.0 ? p.duration : 12.0;
    const double xs[3] = {-1.9, 0.0, 1.9};
    const double m[3] = {p.rho1 * p.a * p.a * p.a,
                         p.rho2 * p.a * p.a * p.a,
                         p.rho3 * p.a * p.a * p.a};

    auto st0 = std::make_shared<FloatState>();
    auto st1 = std::make_shared<FloatState>();
    auto st2 = std::make_shared<FloatState>();
    for (auto* s : {st0.get(), st1.get(), st2.get()}) {
        s->y = yW + 1.1;
        s->v = 0.0;
    }

    for (int i = 0; i < 3; ++i) {
        Body b;
        b.setMass(0.0);
        b.pos = {xs[i], yW + 1.1};
        w.addBody(b);
    }
    // Индексы: 0 — пробка, 1 — лёд, 2 — сталь.

    // Затухание — СВОЁ у каждого бруска (ζ ≈ 0.45): у пробки масса
    // мала, у стали велика — общий коэффициент душил бы лёгкие бруски
    const double cD[3] = {
        0.45 * 2.0 * std::sqrt(rhoL * p.g * p.a * p.a * m[0]),
        0.45 * 2.0 * std::sqrt(rhoL * p.g * p.a * p.a * m[1]),
        0.45 * 2.0 * std::sqrt(rhoL * p.g * p.a * p.a * m[2])};
    SceneMeta meta;
    meta.stepHook = [st0, st1, st2, m, a = p.a, rhoL, g = p.g, yW, yBot,
                     cD, xs](World& world, double t) mutable {
        if (t > st0->tPrev) {
            const double h = t - st0->tPrev;
            FloatState* ss[3] = {st0.get(), st1.get(), st2.get()};
            for (int i = 0; i < 3; ++i)
                floatStep(*ss[i], h, m[i], a, rhoL, g, yW, yBot, cD[i]);
            st0->tPrev = t; st1->tPrev = t; st2->tPrev = t;
        }
        FloatState* ss[3] = {st0.get(), st1.get(), st2.get()};
        for (int i = 0; i < 3; ++i) {
            world.body(i).pos = {xs[i], ss[i]->y};
            world.body(i).vel = {0.0, ss[i]->v};
        }
    };

    meta.id = "float_conditions";
    meta.section = "hydro";
    meta.title = "Условия плавания тел";
    const auto bd1 = blockDef(p.rho1), bd2 = blockDef(p.rho2),
               bd3 = blockDef(p.rho3);
    char sub[460];
    std::snprintf(sub, sizeof(sub),
                  "%s ρ₁ = %.0f, %s ρ₂ = %.0f, %s ρ₃ = %.0f в %s "
                  "(ρ_ж = %.0f): ρ_т < ρ_ж — плавает (V_погр/V = "
                  "ρ_т/ρ_ж), ρ_т > ρ_ж — тонет: mg > F_A", bd1.name,
                  p.rho1, bd2.name, p.rho2, bd3.name, p.rho3,
                  LIQ[liq].name, rhoL);
    meta.subtitle = sub;
    meta.notes = "Пробка (ρ = 240) — плавает, утонув на четверть; "
                 "лёд (900) — на 90% под водой; сталь (7800) — тонет: "
                 "mg > F_A. Условие плавания — сравнение ПЛОТНОСТЕЙ: "
                 "в ртути и сталь поплывёт.";
    meta.theory = "Условия плавания вытекают из закона Архимеда "
                  "сравнением силы тяжести и выталкивающей силы при "
                  "ПОЛНОМ погружении: ρ_т > ρ_ж (mg > F_A) — тело "
                  "опускается на дно; ρ_т < ρ_ж (mg < F_A) — всплывает "
                  "и плавает: объём погружённой части подбирается "
                  "так, что вес вытесненной жидкости равен весу тела "
                  "(V_погр/V = ρ_т/ρ_ж); ρ_т = ρ_ж — тело висит в "
                  "толще (равновесие безразлично, как у рыбы с "
                  "плавательным пузырём). Ключевая величина — СРЕДНЯЯ "
                  "плотность тела: стальной корабль плавает, ибо его "
                  "средняя плотность (сталь + воздух внутри) меньше "
                  "воды; лист стали той же массы — тонет. Для "
                  "подъёма воздушного шара нужен газ легче воздуха: "
                  "водород, гелий или нагретый воздух.";
    meta.formulas = {
        {"ρ_т < ρ_ж — плавает", "mg < F_A при полном погружении"},
        {"ρ_т > ρ_ж — тонет", "mg > F_A: брусок ляжет на дно"},
        {"V_погр/V = ρ_т/ρ_ж", "доля погружённого объёма (плавает)"},
        {"ρ_т = ρ_ж — взвешен", "равновесие в толче жидкости"},
    };
    meta.integrator = "step-hook (3 × полуявный Эйлер)";
    meta.totalEnergy = [m, g = p.g](const std::vector<Body>& bs) {
        double E = 0.0;
        for (int i = 0; i < 3; ++i)
            E += m[i] * (bs[i].vel.y * bs[i].vel.y / 2.0 + g * bs[i].pos.y);
        return E;
    };
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.bodies = {
        {"пробка", m[0], p.a / 2.0, false, bd1.color, bd1.color,
         bd1.color, false, "cube", 0.0},
        {"лёд", m[1], p.a / 2.0, false, bd2.color, bd2.color, bd2.color,
         false, "cube", 0.0},
        {"сталь", m[2], p.a / 2.0, false, bd3.color, bd3.color,
         bd3.color, false, "cube", 0.0},
    };
    meta.fields = {
        {"rho1", "плотность бруска 1 ρ₁ (пробка)", "кг/м³", 100.0,
         950.0, 20.0, p.rho1},
        {"rho2", "плотность бруска 2 ρ₂ (лёд)", "кг/м³", 100.0, 950.0,
         20.0, p.rho2},
        {"rho3", "плотность бруска 3 ρ₃ (сталь)", "кг/м³", 1000.0,
         9000.0, 100.0, p.rho3},
        {"liquid", "жидкость: 0 вода, 1 масло, 2 ртуть", "", 0.0, 2.0,
         1.0, p.liquid},
        {"a", "ребро кубов a", "м", 0.6, 1.0, 0.05, p.a},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1,
         p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 20, 0.5,
         p.duration},
    };
    meta.hydroTanks = {
        {-3.4, yBot, 3.4, yW, 4.0, true, LIQ[liq].name, LIQ[liq].color,
         rhoL, -1, -1, true},
    };
    meta.hudValues = {
        {"rho1", p.rho1}, {"rho2", p.rho2}, {"rho3", p.rho3},
        {"rhoL", rhoL},  {"a", p.a},       {"g", p.g},
    };
    // Силы — у среднего бруска (лёд): mg и F_A почти равны — равновесие
    meta.forceVecs = {
        {1, "mg", "#ff7b72"},
        {1, "F_A", "#5aa8e8"},
    };
    meta.forceValues = [rhoL, g = p.g, a = p.a, yW, m]
                       (const std::vector<Body>& bodies, double) {
        const double y = bodies[1].pos.y;
        const double d = std::clamp(yW - (y - a / 2.0), 0.0, a);
        return std::vector<Vec2>{
            Vec2{0.0, -m[1] * g}, Vec2{0.0, rhoL * g * a * a * d}};
    };
    return meta;
}

// == Параметры из формы (клампятся в диапазоны полей) ==

HydroPressureParams makeHydroPressureParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildHydroPressure(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    HydroPressureParams p;
    p.liquid = field("liquid", get(in, "liquid", p.liquid));
    p.H = field("H", get(in, "H", p.H));
    p.F = field("F", get(in, "F", p.F));
    p.S = field("S", get(in, "S", p.S));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

VesselsParams makeVesselsParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildVessels(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    VesselsParams p;
    p.kind = field("kind", get(in, "kind", p.kind));
    p.rho2 = field("rho2", get(in, "rho2", p.rho2));
    p.dh = field("dh", get(in, "dh", p.dh));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

PressParams makePressParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildPress(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    PressParams p;
    p.F1 = field("F1", get(in, "F1", p.F1));
    p.d1 = field("d1", get(in, "d1", p.d1));
    p.d2 = field("d2", get(in, "d2", p.d2));
    p.h1 = field("h1", get(in, "h1", p.h1));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

ArchimedesParams makeArchimedesParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildArchimedes(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    ArchimedesParams p;
    p.rhoB = field("rhoB", get(in, "rhoB", p.rhoB));
    p.liquid = field("liquid", get(in, "liquid", p.liquid));
    p.a = field("a", get(in, "a", p.a));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

FloatParams makeFloatParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildFloatBlock(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    FloatParams p;
    p.rhoB = field("rhoB", get(in, "rhoB", p.rhoB));
    p.liquid = field("liquid", get(in, "liquid", p.liquid));
    p.a = field("a", get(in, "a", p.a));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

FloatLiquidsParams makeFloatLiquidsParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildFloatLiquids(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    FloatLiquidsParams p;
    p.rhoB = field("rhoB", get(in, "rhoB", p.rhoB));
    p.a = field("a", get(in, "a", p.a));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

// == Давление p = F/S: человек на снегу в ботинках и на лыжах ==
// Одна и та же сила давления (F = mg), разные площади опоры:
// ботинки S₁ = 2·(0.30×0.12) = 0.072 м², лыжи S₂ = 2·(L·0.10).
// Снег выдерживает p ≤ p_max; перегруз — проваливание глубиной
// 0.55·(p/p_max − 1) (до 0.9 м), недогруз — упругая осадка 2 см.
// Квазистатика: h(t) = h_∞·(1 − e^(−t/τ)), τ = 0.45 с.
SceneMeta buildSnowShoes(World& w, const SnowShoesParams& p) {
    const double S1 = 2.0 * 0.30 * 0.12;    // две подошвы, м²
    const double S2 = 2.0 * p.Lski * 0.10;   // две лыжи, м²
    const double F = p.m * p.g;              // вес = сила давления
    const double p1 = F / S1, p2 = F / S2;   // давления, Па
    const double pMax = p.pSnow * 1000.0;    // предел снега, Па
    const auto sink = [pMax](double pr) {
        return pr > pMax
            ? std::min(0.9, 0.55 * (pr / pMax - 1.0)) // проваливание
            : 0.02 * (pr / pMax);                      // осадка
    };
    const double h1 = sink(p1), h2 = sink(p2);
    const double dur = p.duration > 0.0 ? p.duration : 6.0;
    const double tau = 0.45; // релаксация снега, с
    const double xB = -1.8, xS = 1.8; // ботинки слева, лыжи справа

    Body b1, b2;
    b1.setMass(0.0); // фигурки ведёт stepHook (квазистатика)
    b1.pos = {xB, 0.0};
    w.addBody(b1);
    b2.setMass(0.0);
    b2.pos = {xS, 0.0};
    w.addBody(b2);
    // Индексы: 0 — человек в ботинках, 1 — на лыжах (тела = подошвы).

    SceneMeta meta;
    meta.stepHook = [h1, h2, tau, xB, xS](World& world, double t) {
        const double k = 1.0 - std::exp(-t / tau);
        world.body(0).pos = {xB, -h1 * k};
        world.body(1).pos = {xS, -h2 * k};
    };

    meta.id = "snow_shoes";
    meta.section = "hydro";
    meta.title = "Давление p = F/S";
    char sub[300];
    std::snprintf(sub, sizeof(sub),
                  "Сила одна (F = mg = %.0f Н), площади разные: "
                  "ботинки S₁ = %.0f см² → p₁ = %.1f кПа — тонет, "
                  "лыжи S₂ = %.0f см² → p₂ = %.1f кПа — держит "
                  "(снег: p ≤ %.1f кПа)",
                  F, S1 * 1e4, p1 / 1000.0, S2 * 1e4, p2 / 1000.0,
                  p.pSnow);
    meta.subtitle = sub;
    meta.notes = "Стрелки mg одинаковые: сила одна (F = mg). Но "
                 "p = F/S — у ботинок S₁ мала, p₁ > p_max, человек "
                 "тонет в снегу; у лыж S₂ в 4.6 раза больше — p₂ ниже "
                 "предела, лыжник на насте. Меняй массу или длину лыж.";
    meta.theory = "Давление — это сила, приходящаяся на единицу площади "
                  "опоры: p = F/S. Единица давления — паскаль: 1 Па = "
                  "1 Н/м², тысячу паскалей называют килопаскалем. При "
                  "одной и той же силе давление обратно пропорционально "
                  "площади: p₁/p₂ = S₂/S₁ — лыжи выигрывают именно "
                  "площадью, а не силой. Человек массой 60 кг давит на "
                  "снег с силой F = mg ≈ 589 Н. В ботинках (две подошвы "
                  "30×12 см) S₁ = 720 см² = 0.072 м², и p₁ ≈ 8.2 кПа — "
                  "рыхлый снег (порядка 4 кПа) не выдерживает, нога "
                  "проваливается. На лыжах S₂ = 3300 см² = 0.33 м², "
                  "p₂ ≈ 1.8 кПа — лыжник держится на поверхности. Так же "
                  "устроены снегоходные гусеницы и широкие шины, а "
                  "острая игла или нож — наоборот: маленькая площадь "
                  "даёт большое давление при малой силе.";
    meta.formulas = {
        {"p = F/S", "давление = сила давления / площадь опоры"},
        {"1 Па = 1 Н/м²", "единица давления (1 кПа = 1000 Па)"},
        {"p₁/p₂ = S₂/S₁", "при одной силе давление обратно пропорционально площади"},
        {"F = mg", "сила давления человека на снег (вес)"},
    };
    meta.integrator = "step-hook (квазистатика снега: h(t) = h_∞·(1 − e^(−t/τ)))";
    // квазистатика: «энергия» фиктивна (снег рассеивает) — как у прессы
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 4;
    meta.bodies = {
        {"ботинки", 0.0, 0.004, false, "#8a5a33", "#8a5a33", "#8a5a33",
         false, "cube", 0.0},
        {"лыжи", 0.0, 0.004, false, "#d8e4ee", "#d8e4ee", "#d8e4ee",
         false, "cube", 0.0},
    };
    meta.fields = {
        {"m", "масса человека m", "кг", 40.0, 110.0, 1.0, p.m},
        {"Lski", "длина одной лыжи L", "м", 1.2, 2.0, 0.05, p.Lski},
        {"pSnow", "предел прочности снега p_max", "кПа", 2.0, 6.0, 0.5,
         p.pSnow},
        {"g", "ускорение свободного падения", "м/с²", 1.0, 25.0, 0.1,
         p.g},
        {"duration", "длительность (0 — авто)", "с", 0, 15, 0.5,
         p.duration},
    };
    // «Невидимый танк» (liquid=false, walls=false — не рисуется):
    // рамка вида — снег до −1.6 м, фигурки с подписью до +2.6 м;
    // рамка УЗКАЯ (±3.6): фигурки крупнее, глубина ямы читается
    meta.hydroTanks = {
        {-3.6, -1.6, 3.6, 2.6, 0.0, false, "", "", 0.0, -1, -1, false},
    };
    meta.hudValues = {
        {"m", p.m}, {"F", F}, {"S1", S1}, {"S2", S2}, {"p1", p1},
        {"p2", p2}, {"pMax", pMax}, {"Lski", p.Lski}, {"g", p.g},
    };
    // Обе стрелки — одна и та же сила mg (якорь — торс фигурки):
    // равные стрелки при разных давлениях — суть демонстрации
    meta.forceVecs = {
        {0, "mg", "#ff7b72", 0.0, 0.95},
        {1, "mg", "#ff7b72", 0.0, 0.95},
    };
    meta.forceValues = [F](const std::vector<Body>&, double) {
        return std::vector<Vec2>{Vec2{0.0, -F}, Vec2{0.0, -F}};
    };
    return meta;
}

SnowShoesParams makeSnowShoesParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildSnowShoes(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    SnowShoesParams p;
    p.m = field("m", get(in, "m", p.m));
    p.Lski = field("Lski", get(in, "Lski", p.Lski));
    p.pSnow = field("pSnow", get(in, "pSnow", p.pSnow));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

FloatCondParams makeFloatCondParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildFloatCond(w);
    auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    FloatCondParams p;
    p.rho1 = field("rho1", get(in, "rho1", p.rho1));
    p.rho2 = field("rho2", get(in, "rho2", p.rho2));
    p.rho3 = field("rho3", get(in, "rho3", p.rho3));
    p.liquid = field("liquid", get(in, "liquid", p.liquid));
    p.a = field("a", get(in, "a", p.a));
    p.g = field("g", get(in, "g", p.g));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

} // namespace phys::scenes
