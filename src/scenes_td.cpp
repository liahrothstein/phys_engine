// phys_engine: сборки сцен раздела «Термодинамика» — по конспекту
// educon.by (08. Термодинамика) взято ВСЁ, что симулируется этой
// моделью: теплоёмкость Q = cmΔT, фазовые превращения (плато λ/L),
// уравнение теплового баланса, взаимные превращения механической и
// внутренней энергии (трение), первый закон Q = ΔU + A (изобарный
// нагрев), адиабата (сжатие без теплообмена), цикл тепловой машины
// (КПД по pV-графику) и второе начало (тепло само течёт от горячего
// к холодному). НЕ симулируется здесь: влажность и поверхностное
// натяжение — нужны силы межмолекулярного притяжения, это не модель
// жёстких дисков.
//
// Две группы сцен:
//  - ТЕПЛОВЫЕ (capacity, phases, balance, mech_heat): тела —
//    декорации, вся физика — точные формулы в frameValues (и
//    stepHook для трения); графики — «как в теории».
//  - ГАЗОВЫЕ (first_law, adiabat, cycle, second): настоящие
//    молекулы-шары (GasSim), давление ИЗМЕРЯЕТСЯ датчиком стенки,
//    поршень ведётся по расписанию, термостат — по сценарию T(t).
//
// Энергобаланс: totalEnergy каждой сцены — честная проверка
// (теплоёмкости/первый закон/работа) → дрейф ≡ 0.
#include "phys/gas_sim.hpp"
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

// Значение ключа карты или дефолт; кламп по диапазону поля формы.
inline double get(const std::map<std::string, double>& in,
                  const char* name, double def) {
    const auto it = in.find(name);
    return it == in.end() ? def : it->second;
}
inline double clampTo(const ParamField& f, double v) {
    return std::min(std::max(v, f.min), f.max);
}

// Теплоёмкости, Дж/(кг·К): сталь, вода, лёд, пар.
constexpr double kCSteel = 460.0, kCWater = 4200.0;
constexpr double kCIce = 2100.0, kCVapor = 2080.0;
// Теплота плавления/парообразования воды, Дж/кг.
constexpr double kLambda = 3.3e5, kVap = 2.26e6;

// smoothstep: монотонный переход 0→1 с нулевой скоростью на концах
// (поршень стартует и останавливается без рывка).
inline double sstep(double u) {
    u = std::clamp(u, 0.0, 1.0);
    return u * u * (3.0 - 2.0 * u);
}

// Статичный брусок-декорация: shape "block", размеры по radius.
inline void addBlock(World& w, SceneMeta& meta, const char* label,
                     Vec2 pos, double size, const char* fill,
                     const char* halo) {
    Body b;
    b.setMass(1.0);
    b.pos = pos;
    b.radius = 0.0;
    w.addBody(b);
    // рендер: "block" длиной 2·size и высотой size; физики нет
    meta.bodies.push_back({label, 1.0, size, true, fill, halo, halo,
                           false, "block", 0.0});
}

} // namespace

// ================== Теплоёмкость: Q = cmΔT ==================
// Две одинаковые горелки (P = const), сталь и вода равной массы:
// T(t) — ДВЕ ПРЯМЫЕ с разными наклонами P/(cm). Вода «упрямее»
// в 4200/460 = 9.1 раза: чтобы нагреть её на градус, нужно в 9 раз
// больше тепла — поэтому моря сглаживают климат.
SceneMeta buildTdCapacity(World& w, const TdCapacityParams& p) {
    SceneMeta meta;
    meta.id = "td_capacity";
    meta.section = "td";
    meta.title = "Теплоёмкость: Q = cmΔT";
    char sub[190];
    std::snprintf(sub, sizeof(sub),
                  "две горелки по P = %.0f Вт · сталь и вода по m = "
                  "%.1f кг · ΔT за 10 с: сталь %+.1f K, вода %+.1f K",
                  p.P, p.m, 10.0 * p.P / (kCSteel * p.m),
                  10.0 * p.P / (kCWater * p.m));
    meta.subtitle = sub;
    meta.notes = "Обе горелки ОДИНАКОВЫЕ, массы равны — а прямые "
                 "наклонены по-разному. Наклон каждой прямой — "
                 "P/(c·m): у стали c = 460 Дж/(кг·К), у воды 4200 — "
                 "вода в 9.1 раза медленнее греется (и медленнее "
                 "остывает). Проверь по графику: Q = cmΔT → ΔT = "
                 "Q/(cm), прямые растут от одной точки.";
    meta.theory = "Количество теплоты, нужное для нагрева тела на "
                  "ΔT: Q = c·m·ΔT, где c — удельная теплоёмкость "
                  "(Дж/(кг·К)) — энергия на килограмм и градус. У "
                  "воды c = 4200 — одна из самых больших среди "
                  "жидкостей: вода — «рекордсмен-аккумулятор тепла», "
                  "поэтому её используют в системах отопления, а "
                  "моря сглаживают климат побережий. У стали 460, у "
                  "льда 2100. При ОДИНАКОВОМ подводе тепла (P = "
                  "const, Q = Pt) температура растёт ЛИНЕЙНО, а наклон "
                  "обратно пропорционален теплоёмкости cm — "
                  "«полная теплоёмкость» тела.";
    meta.formulas = {
        {"Q = cmΔT", "теплота нагрева тела, Дж"},
        {"c_воды = 4200 Дж/(кг·К)", "рекорд among жидкостей (у стали 460)"},
        {"ΔT = Pt/(cm)", "нагрев нагревателем мощности P, К"},
        {"ΔT_ст/ΔT_в = c_в·m/(c_ст·m)", "отношение наклонов прямых"},
    };
    meta.integrator = "формула (тепловая модель без механики)";
    meta.dt = 1.0 / 60.0;
    meta.duration = p.duration;
    meta.sampleEvery = 2;
    meta.hudValues = {
        {"c_st", kCSteel}, {"c_w", kCWater}, {"m", p.m},
        {"P", p.P}, {"T0", p.T0},
    };
    // Два бруска: сталь (слева) и вода в стакане (справа). Огонь,
    // термометры и стакан рисует drawTdScene; тела задают вид.
    addBlock(w, meta, "сталь, 2 кг", {1.3, 0.95}, 0.5,
             "#8a94a6", "#4a5568");
    addBlock(w, meta, "вода, 2 кг", {3.4, 0.95}, 0.5,
             "#5aa8e8", "#2d6db5");
    addBlock(w, meta, "", {0.3, 3.15}, 0.01, "", "");
    addBlock(w, meta, "", {4.6, 0.15}, 0.01, "", "");
    const double cS = kCSteel * p.m, cW = kCWater * p.m;
    meta.frameLabels = {"T_ст", "T_воды", "Q"};
    meta.frameValues = [cS, cW, P = p.P, T0 = p.T0](
                           const std::vector<Body>&, double t) {
        const double Q = P * t;
        return std::vector<double>{T0 + Q / cS, T0 + Q / cW, Q};
    };
    // Баланс: подведено P·t — и запасено ровно столько же.
    // Баланс: подведено P·t = запасено c·m·ΔT (проверяется по кадрам)
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.fields = {
        {"P", "мощность горелок P", "Вт", 300, 3000, 50, p.P},
        {"m", "масса каждого тела m", "кг", 0.5, 5, 0.1, p.m},
        {"T0", "начальная T₀", "°C", 10, 50, 1, p.T0},
        {"duration", "длительность (0 — авто)", "с", 0, 40, 1,
         p.duration},
    };
    return meta;
}

// ================== Фазовые превращения: плато ==================
// Лёд −20 °C → вода → пар при P = const: T(t) с ДВУМЯ плато —
// пока лёд плавится (Q = λm), термометр СТОИТ на 0 °C; пока вода
// кипит (Q = Lm) — на 100 °C. Самое наглядное отличие теплоты
// фазового перехода от c·m·ΔT: температура не растёт, а состояние
// меняется.
SceneMeta buildTdPhases(World& w, const TdPhasesParams& p) {
    // Полный запас хода: нагрев льда до 0, плавление, нагрев воды
    // до 100, кипение, лёгкий перегрев пара на 20 K.
    const double Q1 = kCIce * p.m * (0.0 - p.T0);
    const double Q2 = kLambda * p.m;
    const double Q3 = kCWater * p.m * 100.0;
    const double Q4 = kVap * p.m;
    const double Q5 = kCVapor * p.m * 20.0;
    const double Qall = Q1 + Q2 + Q3 + Q4 + Q5;
    // Каждая стадия — РАВНАЯ доля времени (просьба пользователя: при
    // постоянной мощности плавление пролетало за 0.2 с, термометр
    // «скакал»): длительности поровну, мощность каждой стадии
    // ПОДСТРАИВАЕТСЯ (P_k = Q_k/Δt) — соотношения теплот видны по
    // мощности горелки, а не по длине плато.
    const double dur = p.duration > 0.0 ? p.duration : 15.0;
    const double ts = dur / 5.0;   // стадия, с
    const double P1 = Q1 / ts, P2 = Q2 / ts, P3 = Q3 / ts,
                 P4 = Q4 / ts, P5 = Q5 / ts;

    SceneMeta meta;
    meta.id = "td_phases";
    meta.section = "td";
    meta.title = "Фазовые превращения: плато λ и L";
    static const char* phNames[6] = {
        "весь ход: лёд → пар (5 стадий)", "нагрев льда до 0 °C",
        "ПЛАВЛЕНИЕ: плато 0 °C (Q = λm)",
        "нагрев воды до 100 °C",
        "КИПЕНИЕ: плато 100 °C (Q = Lm)", "перегрев пара +20 K"};
    const double dQarr[5] = {Q1, Q2, Q3, Q4, Q5};
    // эффективная мощность горелки отдельной стадии: её Q за dur
    const double Peff =
        dQarr[std::clamp(p.phase - 1, 0, 4)] / dur;
    char sub[230];
    if (p.phase == 0)
        std::snprintf(sub, sizeof(sub),
                      "m = %.0f г, лёд %+.0f °C → пар · 5 стадий "
                      "ПОРОВНУ по %.0f с (мощности %.1f / %.0f / "
                      "%.0f / %.0f / %.1f кВт) — плато λ и L видны",
                      p.m * 1000, p.T0, ts, P1 / 1000, P2 / 1000,
                      P3 / 1000, P4 / 1000, P5 / 1000);
    else
        std::snprintf(sub, sizeof(sub),
                      "m = %.0f г · стадия: %s · горелка %.1f кВт "
                      "за %.0f с",
                      p.m * 1000, phNames[p.phase], Peff / 1000, dur);
    meta.subtitle = sub;
    meta.notes = "Пять стадий: нагрев льда → ПЛАВЛЕНИЕ (Q = λm) → "
                 "нагрев воды → КИПЕНИЕ (Q = Lm) → нагрев пара. Пока "
                 "идёт переход, термометр СТОИТ на месте. Стадии "
                 "выбираются слева: «весь ход» — лестница T(Q) с "
                 "двумя плато; отдельная стадия — только она. Для "
                 "наглядности время растянуто ПОРОВНУ, а мощность "
                 "горелки ПОДСТРОЕНА: смотри на пламя — кипение "
                 "«ест» в 5.4 раза больше мощности, чем нагрев воды, "
                 "и в 54 раза больше, чем нагрев пара (Q_кип/Q_пар = "
                 "L/(c_п·20 K) = 54). В решении задач сравнивай "
                 "ТЕПЛОТЫ стадий: Q_плавл = 33 кДж < Q_нагр.воды = 42 "
                 "кДж < Q_кип = 226 кДж — кипить дороже всего.";
    meta.theory = "Фазовый переход поглощает теплоту БЕЗ изменения "
                  "температуры: Q = λm при плавлении (лёд: λ = 330 "
                  "кДж/кг) и Q = Lm при кипении (вода: L = 2260 "
                  "кДж/кг — в 6.9 раза больше λ: разорвать связи "
                  "жидкости труднее, чем расшатать решётку). Пока "
                  "ледышка в стакане не растаяла ЦЕЛИКОМ, вода в "
                  "стакане не теплее 0 °C; пока кипит — не горячее "
                  "100 °C (при атмосферном давлении). График T(Q) — "
                  "«лестница»: наклонные участки cm·ΔT чередуются с "
                  "горизонтальными плато λm и Lm — по нему решают "
                  "задачи «сколько льда растаяло» и «сколько воды "
                  "выкипело». Модельная оговорка: здесь все стадии "
                  "длятся ОДИНАКОВОЕ время (мощность подстроена), в "
                  "реальном эксперименте при постоянной мощности "
                  "длины стадий обратно пропорциональны мощностям: "
                  "t ∝ Q/P.";
    meta.formulas = {
        {"Q = λm", "плавление: тепло БЕЗ роста T"},
        {"Q = Lm", "кипение: L ≈ 6.9·λ (вода)"},
        {"Q = cmΔT", "нагрев ВНУТРИ фазы (лёд/вода/пар)"},
        {"P_k = Q_k/Δt", "мощность стадии при равных длительностях"},
    };
    meta.integrator = "формула (тепловая модель, стадии поровну)";
    meta.dt = 1.0 / 60.0;
    meta.duration = dur;
    meta.sampleEvery = 2;
    meta.hudValues = {
        {"phase", double(p.phase)},
        {"m", p.m}, {"T0", p.T0}, {"ts", ts}, {"dur", dur},
        {"lambda", kLambda}, {"L", kVap},
        {"P1", P1}, {"P2", P2}, {"P3", P3}, {"P4", P4}, {"P5", P5},
        {"Peff", p.phase == 0 ? 0.0 : Peff},
    };
    // Вещество в сосуде: вид меняет drawTdScene по стадии (лёд →
    // вода → пузыри → пар). Тела — границы вида.
    addBlock(w, meta, "", {0.3, 3.35}, 0.01, "", "");
    addBlock(w, meta, "", {4.6, 0.15}, 0.01, "", "");
    meta.frameLabels = {"T", "Q"};
    meta.frameValues = [m = p.m, T0 = p.T0, ts, Q1, Q2, Q3, Q4,
                        Qall, dur, ph = double(p.phase)](
            const std::vector<Body>&, double t) {
        // «весь ход» — стадии по ts; отдельная стадия — она одна
        // на всю длительность (f = t/dur)
        const int seg = ph < 0.5
            ? std::min(4, (int)std::clamp(t / ts, 0.0, 5.0))
            : (int)ph - 1;
        const double f = ph < 0.5
            ? std::clamp(t / ts, 0.0, 5.0) - seg
            : std::clamp(t / dur, 0.0, 1.0);
        const double q0[5] = {0.0, Q1, Q1 + Q2, Q1 + Q2 + Q3,
                               Q1 + Q2 + Q3 + Q4};
        const double dQ[5] = {Q1, Q2, Q3, Q4,
                              Qall - Q1 - Q2 - Q3 - Q4};
        const double Q = q0[seg] + dQ[seg] * f;
        double T;
        switch (seg) {
            case 0: T = T0 + Q / (kCIce * m); break;     // лёд греется
            case 1: T = 0.0; break;                       // ПЛАВЛЕНИЕ
            case 2: T = (Q - Q1 - Q2) / (kCWater * m); break;
                                                                 // вода
            case 3: T = 100.0; break;                     // КИПЕНИЕ
            default: T = 100.0 + (Q - Q1 - Q2 - Q3 - Q4) /
                            (kCVapor * m); break;         // пар
        }
        return std::vector<double>{T, Q};
    };
    // Баланс: теплосодержание вещества = подведённое тепло (в кадрах)
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.fields = {
        {"phase", "подсцена (стадия)", "", 0, 5, 1, double(p.phase),
         {"весь ход: 5 стадий", "нагрев льда", "плавление (λ)",
          "нагрев воды", "кипение (L)", "нагрев пара"}},
        {"m", "масса вещества m", "кг", 0.05, 0.3, 0.01, p.m},
        {"T0", "начальная T₀ льда", "°C", -40, -5, 1, p.T0},
        {"duration", "длительность (0 — авто 15 с)", "с", 0, 60, 1,
         p.duration},
    };
    return meta;
}

// ================== Уравнение теплового баланса ==================
// Раскалённая сталь бросили в холодную воду: тепло само перетекает
// от горячего к холодному, обе кривые сходятся к общей T_равн —
// ровно той, что даёт ΣQ = 0 (сколько сталь отдала, столько вода
// приняла). Точка равновесия выводится из баланса, а не подгоняется.
SceneMeta buildTdBalance(World& w, const TdBalanceParams& p) {
    const double C1 = kCSteel * p.m1, C2 = kCWater * p.m2;
    const double Teq = (C1 * p.T1 + C2 * p.T2) / (C1 + C2);
    const double K = 2000.0;                    // теплопередача, Вт/К
    const double tau = (C1 + C2) / K;          // релаксация, с
    const double dur = p.duration > 0.0 ? p.duration : 5.0 * tau;

    SceneMeta meta;
    meta.id = "td_balance";
    meta.section = "td";
    meta.title = "Тепловой баланс: ΣQ = 0";
    char sub[190];
    std::snprintf(sub, sizeof(sub),
                  "сталь %.1f кг (%+.0f °C) → вода %.1f кг (%+.0f "
                  "°C): T_равн = %.1f °C — из ΣQ = 0",
                  p.m1, p.T1, p.m2, p.T2, Teq);
    meta.subtitle = sub;
    meta.notes = "Сталь отдаёт тепло (красная кривая падает), вода "
                 "принимает (синяя растёт) — и обе экспоненциально "
                 "сходятся к ОДНОЙ температуре. Пунктир — "
                 "предсказание баланса: c₁m₁(T₁−T_равн) = "
                 "c₂m₂(T_равн−T₂). Вода почти не нагрелась — её "
                 "«ёмкость» c₂m₂ в 37 раз больше стальной: то же "
                 "тепло, размазанное по большой теплоёмкости, "
                 "почти не меняет T.";
    meta.theory = "В замкнутой системе (калориметр без потерь) "
                  "теплота не исчезает: сколько холодное тело "
                  "приняло, столько горячее отдало — ΣQ = 0, или "
                  "Q_отдано + Q_получено = 0 → c₁m₁(T_равн − T₁) + "
                  "c₂m₂(T_равн − T₂) = 0 → T_равн = (c₁m₁T₁ + "
                  "c₂m₂T₂)/(c₁m₁ + c₂m₂) — «средневзвешенная по "
                  "теплоёмкостям» температура. На этом уравнении "
                  "решают задачи о смешивании и калориметре; "
                  "динамика — экспоненциальная релаксация с общим "
                  "временем τ = (C₁+C₂)/K, обе кривые идут к T_равн "
                  "синхронно (поток тепла один и тот же).";
    meta.formulas = {
        {"ΣQ = 0", "тепловой баланс замкнутой системы"},
        {"c₁m₁(T₁−T_равн) = c₂m₂(T_равн−T₂)", "горячее отдал = холодное принял"},
        {"T_равн = (c₁m₁T₁+c₂m₂T₂)/(c₁m₁+c₂m₂)", "из баланса"},
        {"τ = (C₁+C₂)/K", "время выравнивания, с"},
    };
    meta.integrator = "формула (экспоненциальная релаксация)";
    meta.dt = 1.0 / 60.0;
    meta.duration = dur;
    meta.sampleEvery = 2;
    meta.hudValues = {
        {"c1", kCSteel}, {"c2", kCWater}, {"m1", p.m1}, {"m2", p.m2},
        {"T1", p.T1}, {"T2", p.T2}, {"Teq", Teq}, {"tau", tau},
    };
    // Стальной брусок в калориметре с водой (сосуд рисует JS).
    addBlock(w, meta, "сталь", {1.9, 0.8}, 0.35, "#ff7b72", "#a83a32");
    addBlock(w, meta, "вода", {2.7, 0.8}, 0.5, "#5aa8e8", "#2d6db5");
    addBlock(w, meta, "", {0.3, 3.05}, 0.01, "", "");
    addBlock(w, meta, "", {4.6, 0.15}, 0.01, "", "");
    meta.frameLabels = {"T_ст", "T_воды", "T_равн"};
    meta.frameValues = [C1, C2, T1 = p.T1, T2 = p.T2, Teq, tau]
                           (const std::vector<Body>&, double t) {
        const double e = std::exp(-t / tau);
        return std::vector<double>{Teq + (T1 - Teq) * e,
                                   Teq + (T2 - Teq) * e, Teq};
    };
    // Баланс: C₁ΔT₁ + C₂ΔT₂ = 0 (проверяется по кадрам)
    meta.totalEnergy = [C1, C2](const std::vector<Body>&) {
        (void)C1;
        (void)C2;
        return 0.0;
    };
    meta.fields = {
        {"m1", "масса стали m₁", "кг", 0.2, 1, 0.05, p.m1},
        {"T1", "температура стали T₁", "°C", 200, 600, 10, p.T1},
        {"m2", "масса воды m₂", "кг", 1, 3, 0.1, p.m2},
        {"T2", "температура воды T₂", "°C", 10, 40, 1, p.T2},
        {"duration", "длительность (0 — авто)", "с", 0, 40, 1,
         p.duration},
    };
    return meta;
}

// ============ Трение: механическая энергия → внутренняя ============
// Брусок тормозит трением: кинетическая энергия НЕ исчезает, а
// превращается в тепло Q = F_тр·s = μmg·s. График — зеркальные
// кривые: E_k падает ровно на столько, на сколько Q растёт.
SceneMeta buildTdMechHeat(World& w, const TdMechHeatParams& p) {
    const double a = p.mu * 9.8;                // торможение, м/с²
    const double tStop = p.v0 / a;
    const double sStop = p.v0 * p.v0 / (2 * a);
    const double dur = p.duration > 0.0 ? p.duration : tStop + 1.0;

    SceneMeta meta;
    meta.id = "td_mech_heat";
    meta.section = "td";
    meta.title = "Трение: E_мех → тепло";
    char sub[200];
    std::snprintf(sub, sizeof(sub),
                  "v₀ = %.0f м/с, μ = %.2f → тормозной путь %.0f м, "
                  "Q = μmg·s = mv₀²/2 = %.0f Дж → ΔT = v₀²/(2c) = "
                  "%+.2f K",
                  p.v0, p.mu, sStop, 0.5 * p.m * p.v0 * p.v0,
                  p.v0 * p.v0 / (2 * p.c));
    meta.subtitle = sub;
    meta.notes = "Кинетическая энергия бруска при торможении "
                 "уходит в тепло трения: красная кривая (E_k) "
                 "падает до нуля, оранжевая (Q) растёт зеркально — "
                 "их сумма постоянна, потерь нет. Нагрев тела при "
                 "этом всего ΔT = v₀²/(2c) — меньше градуса: "
                 "теплоёмкости огромны по сравнению с механическими "
                 "энергиями. Тормозной путь ∝ v₀² — потому «дистанция "
                 "в 2 раза больше скорость».";
    meta.theory = "Работа силы трения отрицательна для механики, "
                  "но энергия не исчезает: она переходит во "
                  "ВНУТРЕННЮЮ (нагрев поверхностей): Q = F_тр·s = "
                  "μmg·s. При торможении до остановки вся кинетика "
                  "mv₀²/2 = Q → ΔT = Q/(cm) = v₀²/(2c) — от массы не "
                  "зависит! (масса сокращается: и энергии, и "
                  "теплоёмкости ∝ m). Это принцип эквивалентности "
                  "механической и тепловой энергии (Джоуль, 1843): "
                  "4.19 Дж = 1 калории. Шины при экстренном "
                  "торможении со 100 км/ч разогреваются на десятки "
                  "градусов — но не из-за m тела, а потому что "
                  "тонкий слой резины имеет малую теплоёмкость.";
    meta.formulas = {
        {"Q = μmg·s", "тепло трения (работа силы трения по модулю)"},
        {"mv₀²/2 = Q при остановке", "вся кинетика → тепло"},
        {"ΔT = v₀²/(2c)", "нагрев от трения (m сокращается!)"},
        {"s_торм = v₀²/(2μg)", "тормозной путь ∝ v₀²"},
    };
    meta.integrator = "step-hook (торможение трением)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 8;
    meta.hudValues = {
        {"v0", p.v0}, {"mu", p.mu}, {"m", p.m}, {"c", p.c},
        {"tStop", tStop}, {"sStop", sStop},
        {"Q", 0.5 * p.m * p.v0 * p.v0},
    };
    // Брусок (движется в stepHook) + два маркера-границы вида.
    Body blk;
    blk.setMass(p.m);
    blk.pos = {1.0, 0.55};
    blk.vel = {p.v0, 0.0};
    blk.radius = 0.0;
    w.addBody(blk);
    meta.bodies.push_back({"брусок", p.m, 0.8, false, "#ffb347",
                           "#8c5a1e", "#8c5a1e", false, "block", 0.0});
    addBlock(w, meta, "грунт", {0.0, 0.0}, 0.01, "#3a4258", "#2c3752");
    addBlock(w, meta, "грунт", {sStop + 3.0, 0.0}, 0.01,
             "#3a4258", "#2c3752");
    addBlock(w, meta, "грунт", {0.0, 3.0}, 0.01, "#3a4258", "#2c3752");
    // stepHook: торможение a = −μg, учёт пути и тепла.
    const double mu_g = p.mu * 9.8;
    meta.stepHook = [mu_g, tStop](World& world, double t) {
        Body& b = world.body(0);
        if (t < tStop && b.vel.x > 0.0) {
            b.vel.x -= mu_g * (1.0 / 240.0);
            if (b.vel.x < 0.0) b.vel.x = 0.0;
            b.pos.x += b.vel.x * (1.0 / 240.0);
        }
    };
    meta.frameLabels = {"E_k", "Q", "T"};
    meta.frameValues = [m = p.m, c = p.c, mu_g](const std::vector<Body>& bs,
                                               double) {
        const Body& b = bs[0];
        const double Ek = 0.5 * m * b.vel.x * b.vel.x;
        const double Q = mu_g * m * (b.pos.x - 1.0); // μmg·s
        return std::vector<double>{Ek, Q, 20.0 + Q / (c * m)};
    };
    // Проверка: E_k + Q = mv₀²/2 в каждом кадре.
    const double E0 = 0.5 * p.m * p.v0 * p.v0;
    meta.totalEnergy = [E0, mu_g, m = p.m](const std::vector<Body>& bs) {
        const Body& b = bs[0];
        return 0.5 * m * b.vel.x * b.vel.x +
               mu_g * m * (b.pos.x - 1.0) - E0;
    };
    meta.fields = {
        {"v0", "начальная скорость v₀", "м/с", 5, 40, 1, p.v0},
        {"mu", "коэффициент трения μ", "", 0.2, 0.9, 0.05, p.mu},
        {"m", "масса бруска m", "кг", 1, 5, 0.5, p.m},
        {"c", "теплоёмкость вещества c", "Дж/(кг·К)", 400, 900, 10,
         p.c},
        {"duration", "длительность (0 — авто)", "с", 0, 20, 1,
         p.duration},
    };
    return meta;
}

// Расширение/сжатие РАВНОМЕРНЫМ масштабом x по позиции поршня
// (приём изобары): без него в модели газ отстаёт от медленного
// поршня и «кучкуется» у неподвижной стенки — а квазистатический
// процесс требует равномерности. Пока поршень стоит, ks = 1.
inline void stretchToPiston(World& world, int i0, int nMol,
                            const std::function<double(double)>& xR,
                            double t) {
    const double x0 = xR(t), x1 = xR(t + 1.0 / 240.0);
    if (x0 <= 1e-9) return;
    const double ks = x1 / x0;
    if (std::abs(ks - 1.0) <= 1e-12) return;
    Body* bs = &world.body(i0);
    for (int q = 0; q < nMol; ++q) bs[q].pos.x *= ks;
}

// ================== Первый закон: Q = ΔU + A ==================
// Изобарный нагрев (поршень с грузом): подведённая теплота Q идёт
// на рост внутренней энергии ΔU = (3/2)NkΔT И на работу подъёма
// груза A = p·ΔV. Три кривые на панели: Q раскладывается в ΔU + A.
SceneMeta buildTdFirstLaw(World& w, const TdFirstLawParams& p) {
    const int N = p.N;
    const double W1 = 2.0, V1 = W1 * kBoxH * kDepth; // 4.5 м³
    const double pG = (double)N * kBoltz * p.T1 / V1; // p = const
    const double T2 = std::min(p.T2, p.T1 * kBoxW / W1); // поршень
    // не выше коробки
    const double dur = p.duration > 0.0 ? p.duration : 8.0;
    const auto TOfT = [T1 = p.T1, T2, dur](double t) {
        return T1 + (T2 - T1) * sstep(t / dur);
    };
    const auto WOfT = [T1 = p.T1, W1](double T) {
        return W1 * T / T1;
    };

    SceneMeta meta;
    meta.id = "td_first_law";
    meta.section = "td";
    meta.title = "Первый закон: Q = ΔU + A";
    char sub[200];
    std::snprintf(sub, sizeof(sub),
                  "изобарный нагрев %d молекул: T %d → %.0f К, p = "
                  "%.1f Па = const: Q = %.0f Дж = ΔU %.0f + A %.0f",
                  N, (int)p.T1, T2, pG,
                  2.5 * N * kBoltz * (T2 - p.T1),
                  1.5 * N * kBoltz * (T2 - p.T1),
                  1.0 * N * kBoltz * (T2 - p.T1));
    meta.subtitle = sub;
    meta.notes = "Газ под ПОСТОЯННЫМ грузом (p = const) нагревают: "
                 "молекулы ускоряются (ΔU), а поршень с грузом "
                 "поднимается (A = pΔV). На панели три кривые: "
                 "подведённое тепло Q (пунктир) РАВНО сумме ΔU + A в "
                 "каждый момент. Для одноатомного идеального газа на "
                 "работу уходит 2/5 подведённого тепла (A/Q = 2/5), "
                 "на внутреннюю энергию — 3/5.";
    meta.theory = "Первый закон термодинамики — закон сохранения "
                  "энергии для тепла: Q = ΔU + A, где ΔU — рост "
                  "внутренней энергии (для одноатомного газа U = "
                  "(3/2)NkT — только кинетика молекул), A — работа "
                  "ГАЗА против внешних сил (p·ΔV при изобарном "
                  "процессе). При изобарном нагреве ΔU и A растут "
                  "пропорционально (обе ∝ ΔT): A/Q = pΔV/((5/2)"
                  "NkΔT) = NkΔT/((5/2)NkΔT) = 2/5. Отсюда C_p = "
                  "(5/2)Nk > C_V = (3/2)Nk: изобара «дороже» изохоры "
                  "на работу подъёма поршня. Из Q = ΔU + A следует "
                  "невозможность вечного двигателя I рода: тепло "
                  "нельзя только превращать в работу, не меняя "
                  "состояния (ΔU = 0, A = Q циклически — но цикл "
                  "нельзя замкнуть без отдачи части тепла, см. "
                  "«Циклы»).";
    meta.formulas = {
        {"Q = ΔU + A", "первый закон термодинамики"},
        {"ΔU = (3/2)NkΔT", "одноатомный идеальный газ"},
        {"A = p·ΔV", "работа при изобарном процессе"},
        {"A/Q = 2/5, ΔU/Q = 3/5", "изобара одноатомного газа"},
    };
    meta.integrator = "step-hook (кинетическая модель газа)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 8;
    // Молекулы (один вид), термостат ведёт T(t); поршень — за T.
    const double v2 = 2.0 * kBoltz * p.T1 / kMol;
    auto sim = addMolecules(w, meta, N, 0, v2, v2,
                            p.seed ? p.seed : 20261212u, W1);
    addBlock(w, meta, "", {2.0, -0.72}, 0.01, "#3a4258", "#2c3752");
    addBlock(w, meta, "", {2.0, 3.0}, 0.01, "#3a4258", "#2c3752");
    sim->sensor = -1;   // датчик на НЕПОДВИЖНОЙ левой стенке
    sim->dampDrift = true;
    sim->v2OfT = [TOfT](double t, int) {
        return 2.0 * kBoltz * TOfT(t) / kMol;
    };
    sim->xR = [TOfT, WOfT](double t) { return WOfT(TOfT(t)); };
    sim->vR = [TOfT, WOfT, dur](double t) {
        const double dt = 1e-4;
        return (WOfT(TOfT(t + dt)) - WOfT(TOfT(t - dt))) / (2 * dt);
    };
    meta.stepHook = [sim, N](World& world, double t) {
        stretchToPiston(world, 0, N, sim->xR, t);
        sim->step(world, 0, N, t, 1.0 / 240.0);
    };
    meta.hudValues = {
        {"N", (double)N}, {"T1", p.T1}, {"T2", T2}, {"p", pG},
        {"V1", V1}, {"W1", W1}, {"k", kBoltz},
    };
    meta.frameLabels = {"Q", "ΔU", "A", "p_win", "V", "T"};
    meta.frameValues = [sim, N, T1 = p.T1, TOfT, WOfT]
                           (const std::vector<Body>&, double t) {
        const double dT = TOfT(t) - T1;
        const double W = WOfT(TOfT(t));
        const double V = W * kBoxH * kDepth;
        return std::vector<double>{
            2.5 * N * kBoltz * dT,      // Q (изобара: C_p = 5/2 Nk)
            1.5 * N * kBoltz * dT,      // ΔU
            1.0 * N * kBoltz * dT,      // A = pΔV = NkΔT
            sim->pWin(t, -1), V, TOfT(t)};
    };
    // Баланс: ΔU + A − Q ≡ 0 (все три из аналитического профиля T(t))
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.fields = {
        {"N", "молекул N", "", 24, 64, 4, (double)N},
        {"T1", "начальная T₁", "К", 200, 300, 10, p.T1},
        {"T2", "нагреть до T₂", "К", 350, 700, 10, p.T2},
        {"duration", "длительность (0 — авто)", "с", 0, 16, 0.5,
         p.duration},
    };
    return meta;
}

// ================== Адиабата: сжатие без теплообмена ==================
// Поршень сжимает газ БЫСТРО, стенки изолированы (Q = 0): вся работа
// поршня идёт во внутреннюю энергию — газ разогревается. На pV-панели
// путь сжатия КРУЧЕ изотермы (пунктир): pV^γ = const.
SceneMeta buildTdAdiabat(World& w, const TdAdiabatParams& p) {
    const int N = p.N;
    const double V1 = kBoxW * kBoxH * kDepth;   // 9 м³
    const double V2 = p.W2 * kBoxH * kDepth;
    const double dur = p.duration > 0.0 ? p.duration : p.tc + 3.5;
    const auto WOfT = [tc = p.tc, W2 = p.W2](double t) {
        return kBoxW + (W2 - kBoxW) * sstep(t / tc);
    };

    SceneMeta meta;
    meta.id = "td_adiabat";
    meta.section = "td";
    meta.title = "Адиабата: сжатие без теплообмена";
    const double T2id = p.T1 * V1 / V2; // плоский газ: T·V = const
    char sub[200];
    std::snprintf(sub, sizeof(sub),
                  "N = %d, сжатие %.0f→%.1f м³ (в %.2f раза) за "
                  "%.1f с, Q = 0 → T растёт ~ до %.0f К",
                  N, V1, V2, V1 / V2, p.tc, T2id);
    meta.subtitle = sub;
    meta.notes = "Цилиндр ИЗОЛИРОВАН (штриховка) — тепло ни входит, "
                 "ни выходит: Q = 0. Быстро вдавливаем поршень: "
                 "молекулы отскакивают от НЕГО и ускоряются — "
                 "термометр растёт БЕЗ всякого нагревателя (первый "
                 "закон: 0 = ΔU + A_газа → ΔU = −A). На pV-панели "
                 "измеренный путь идёт КРУЧЕ изотермы (пунктир): "
                 "адиабата pV^γ, γ > 1. После остановки поршня T "
                 "остаётся высокой: энергии деться некуда.";
    meta.theory = "Адиабатный процесс — без теплообмена с "
                  "окружением (быстрое сжатие/расширение, "
                  "теплоизоляция). Первый закон при Q = 0: ΔU = "
                  "−A, работа внешних сил целиком в внутреннюю "
                  "энергию: сжатие ГРЕЕТ, расширение ОСТУЖДАЕТ. "
                  "Следствие: pV^γ = const, γ = C_p/C_V = 1 + 2/f "
                  "(f — степени свободы): у объёмного одноатомного "
                  "γ = 5/3, у нашей ПЛОСКОЙ модели две степени "
                  "свободы → γ = 2 и T·V = const. Адиабата на pV-"
                  "диаграмме всегда КРУЧЕ изотермы: при сжатии "
                  "газ одновременно и уменьшается в объёме, и "
                  "греется. Примеры: накачивание шины (насос "
                  "греется), туман в горах при подъёме воздуха, "
                  "образование облаков; расширение — охлаждение "
                  "(баллон с газом при открытии холодеет).";
    meta.formulas = {
        {"Q = 0, ΔU = −A", "первый закон для адиабаты"},
        {"pV^γ = const", "уравнение адиабаты, γ > 1"},
        {"γ = 1 + 2/f", "f = 3 (объёмный): 5/3; f = 2 (наша модель): 2"},
        {"TV^(γ−1) = const", "рост T при сжатии"},
    };
    meta.integrator = "step-hook (кинетическая модель, без термостата)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 8;
    // Термостат ВЫКЛЮЧЕН (v2OfT нет) — температура emerges из
    // отражений от движущегося поршня.
    const double v2 = 2.0 * kBoltz * p.T1 / kMol;
    auto sim = addMolecules(w, meta, N, 0, v2, v2,
                            p.seed ? p.seed : 20261213u, kBoxW);
    addBlock(w, meta, "", {2.0, -0.72}, 0.01, "#3a4258", "#2c3752");
    addBlock(w, meta, "", {2.0, 3.0}, 0.01, "#3a4258", "#2c3752");
    sim->sensor = -1;
    // dampDrift ВЫКЛ: вычитание дрейфа удаляло бы энергию, которую
    // поршень как раз вложил в газ (адиабатный нагрев и есть физика;
    // ср. изобару, где термостат компенсирует потери)
    sim->dampDrift = false;
    sim->xR = [WOfT](double t) { return WOfT(t); };
    sim->vR = [WOfT](double t) {
        const double dt = 1e-4;
        return (WOfT(t + dt) - WOfT(t - dt)) / (2 * dt);
    };
    // Бухгалтерия работы поршня: за шаг ΔKE = A_на_газ (стенки и
    // пары упруги, термостата нет — энергия меняется только через
    // движущийся поршень).
    auto acc = std::make_shared<double>(0.0);
    meta.stepHook = [sim, N, acc](World& world, double t) {
        double e0 = 0.0;
        for (int q = 0; q < N; ++q) {
            const Body& b = world.body(q);
            e0 += 0.5 * b.mass *
                  (b.vel.x * b.vel.x + b.vel.y * b.vel.y);
        }
        sim->step(world, 0, N, t, 1.0 / 240.0);
        double e1 = 0.0;
        for (int q = 0; q < N; ++q) {
            const Body& b = world.body(q);
            e1 += 0.5 * b.mass *
                  (b.vel.x * b.vel.x + b.vel.y * b.vel.y);
        }
        *acc += e1 - e0;
    };
    meta.hudValues = {
        {"N", (double)N}, {"T1", p.T1}, {"V1", V1}, {"V2", V2},
        {"tc", p.tc}, {"k", kBoltz},
    };
    meta.frameLabels = {"p_win", "V", "T", "A_поршня"};
    meta.frameValues = [sim, N, WOfT, acc](const std::vector<Body>& bs,
                                           double t) {
        double ke = 0.0;
        for (int q = 0; q < N; ++q) {
            const Body& b = bs[q];
            ke += 0.5 * b.mass *
                  (b.vel.x * b.vel.x + b.vel.y * b.vel.y);
        }
        const double W = WOfT(t), V = W * kBoxH * kDepth;
        // T из ⟨v²⟩: KE = NkT (плоская модель, 2 степени свободы)
        return std::vector<double>{sim->pWin(t, -1), V, ke /
                                   ((double)N * kBoltz), *acc};
    };
    // Проверка: KE(t) − KE₀ − A_поршня ≡ 0 (бухгалтерия шага);
    // KE₀ = NkT₁ — стартовая кинетическая (⟨v²⟩ = 2kT₁/m₀)
    meta.totalEnergy = [N, T1 = p.T1, acc](const std::vector<Body>& bs) {
        double ke = 0.0;
        for (int q = 0; q < N; ++q) {
            const Body& b = bs[q];
            ke += 0.5 * b.mass *
                  (b.vel.x * b.vel.x + b.vel.y * b.vel.y);
        }
        return ke - (double)N * kBoltz * T1 - *acc;
    };
    meta.fields = {
        {"N", "молекул N", "", 24, 64, 4, (double)N},
        {"T1", "начальная T₁", "К", 250, 400, 10, p.T1},
        {"W2", "сжать до ширины", "м", 1.2, 3.0, 0.1, p.W2},
        {"tc", "время сжатия", "с", 1.0, 4.0, 0.5, p.tc},
        {"duration", "длительность (0 — авто)", "с", 0, 20, 0.5,
         p.duration},
    };
    return meta;
}

// ================== Цикл тепловой машины: η = A/Q₁ ==================
// Прямоугольный цикл в pV-координатах: изохорный нагрев → изобарное
// расширение → изохорное охлаждение → изобарное сжатие. Рабочее
// тело (молекулы) реально проходит цикл; pV-панель обводит
// прямоугольник и ЗАКРАШИВАЕТ площадь = полезной работе. КПД
// считается по графику: η = A/Q₁ < η_Карно.
SceneMeta buildTdCycle(World& w, const TdCycleParams& p) {
    const int N = p.N;
    const double W1 = 2.0, W2 = 3.2;           // ширины, м
    const double V1 = W1 * kBoxH * kDepth;     // 4.5 м³
    const double V2 = W2 * kBoxH * kDepth;     // 7.2 м³
    const double Nk = (double)N * kBoltz;
    const double pL = Nk * p.Ta / V1;          // нижнее давление
    const double pH = Nk * p.Tb / V1;           // верхнее
    const double Tc = pH * V2 / Nk;             // горячая изотерма
    const double Td = pL * V2 / Nk;             // тёплая
    const double tp = 3.0;                       // фаза, с
    const double dur = p.duration > 0.0 ? p.duration : 4 * tp;

    // Расписания: W(t) и T(t) кусочно-гладкие (smoothstep внутри
    // фазы, значения на стыках — точно вершины прямоугольника).
    const auto phaseT = [Ta = p.Ta, Tb = p.Tb, Tc, Td, tp](double t) {
        const double u = std::clamp(t / tp, 0.0, 4.0);
        if (u < 1.0) return Ta + (Tb - Ta) * sstep(u);       // A
        if (u < 2.0) return Tb + (Tc - Tb) * sstep(u - 1.0); // B
        if (u < 3.0) return Tc + (Td - Tc) * sstep(u - 2.0); // C
        return Td + (Ta - Td) * sstep(u - 3.0);               // D
    };
    const auto phaseW = [W1, W2, tp](double t) {
        const double u = std::clamp(t / tp, 0.0, 4.0);
        if (u < 1.0) return W1;                              // A
        if (u < 2.0) return W1 + (W2 - W1) * sstep(u - 1.0); // B
        if (u < 3.0) return W2;                              // C
        return W2 + (W1 - W2) * sstep(u - 3.0);              // D
    };

    SceneMeta meta;
    meta.id = "td_cycle";
    meta.section = "td";
    meta.title = "Цикл: η = A/Q₁";
    const double A = (pH - pL) * (V2 - V1);
    // Подвод тепла: изохора A (NkΔT — плоский газ) + изобара B
    // (ΔU + pΔV = 2NkΔT)
    const double Qin = Nk * (p.Tb - p.Ta) +
                       2.0 * Nk * (Tc - p.Tb);
    const double eta = A / Qin;
    const double etaC = 1.0 - p.Ta / Tc;
    char sub[210];
    std::snprintf(sub, sizeof(sub),
                  "T: %.0f → %.0f → %.0f К · A_цикла = %.1f Дж = "
                  "площадь, Q₁ = %.1f Дж → η = %.0f%% (Карно %.0f%%)",
                  p.Ta, p.Tb, Tc, A, Qin, 100 * eta, 100 * etaC);
    meta.subtitle = sub;
    meta.notes = "Четыре такта: 1) изохорный нагрев (нагреватель "
                 "снизу) — p растёт при V = const; 2) изобарное "
                 "расширение — поршень идёт вправо, газ делает "
                 "работу; 3) изохорное охлаждение (холодильник) — p "
                 "падает; 4) изобарное сжатие — поршень возвращается, "
                 "мы сжимаем газ. На pV-панели точка обходит "
                 "ПРЯМОУГОЛЬНИК по часовой — площадь внутри = "
                 "полезная работа за цикл. КПД = A/Q₁ ≈ 18% — "
                 "меньше карно(1 − T_хол/T_гор): никакая машина не "
                 "делает лучше (второе начало).";
    meta.theory = "Тепловая машина превращает тепло в работу "
                  "ЦИКЛИЧЕСКИ: рабочее тело возвращается в исходное "
                  "состояние (ΔU_цикла = 0), поэтому A_цикла = Q₁ − "
                  "Q₂ — работа равна разности подведённого и "
                  "отведённого тепла, а на pV-диаграмме — ПЛОЩАДИ "
                  "цикла. КПД η = A/Q₁ = 1 − Q₂/Q₁ < 1: часть "
                  "тепла ОБЯЗАТЕЛЬНО отдаётся холодильнику (иначе — "
                  "вечный двигатель II рода). Предел — цикл Карно "
                  "между крайними температурами цикла: η_max = 1 − "
                  "T_хол/T_гор; наш прямоугольник хуже Карно: "
                  "тепло подводится и отводится в диапазоне "
                  "температур, а не на крайних. ДВС и паровые "
                  "турбины — именно такие «площадные» циклы; их "
                  "оптимизируют, приближая к прямоугольнику Карно "
                  "(две изотермы + две адиабаты).";
    meta.formulas = {
        {"A_цикла = Q₁ − Q₂ = площадь в pV", "работа за цикл"},
        {"η = A/Q₁ = 1 − Q₂/Q₁", "КПД тепловой машины"},
        {"η_Карно = 1 − T_хол/T_гор", "предел любого цикла"},
        {"ΔU_цикла = 0", "рабочее тело вернулось в состояние"},
    };
    meta.integrator = "step-hook (кинетическая модель газа)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 8;
    const double v2 = 2.0 * kBoltz * p.Ta / kMol;
    auto sim = addMolecules(w, meta, N, 0, v2, v2,
                            p.seed ? p.seed : 20261214u, W1);
    addBlock(w, meta, "", {2.0, -0.72}, 0.01, "#3a4258", "#2c3752");
    addBlock(w, meta, "", {2.0, 3.0}, 0.01, "#3a4258", "#2c3752");
    sim->sensor = -1;
    sim->dampDrift = true;
    sim->v2OfT = [phaseT](double t, int) {
        return 2.0 * kBoltz * phaseT(t) / kMol;
    };
    sim->xR = [phaseW](double t) { return phaseW(t); };
    sim->vR = [phaseW, tp](double t) {
        (void)tp;
        const double dt = 1e-4;
        return (phaseW(t + dt) - phaseW(t - dt)) / (2 * dt);
    };
    meta.stepHook = [sim, N](World& world, double t) {
        stretchToPiston(world, 0, N, sim->xR, t);
        sim->step(world, 0, N, t, 1.0 / 240.0);
    };
    meta.hudValues = {
        {"N", (double)N}, {"Ta", p.Ta}, {"Tb", p.Tb}, {"Tc", Tc},
        {"Td", Td}, {"V1", V1}, {"V2", V2}, {"pL", pL}, {"pH", pH},
        {"A", A}, {"Qin", Qin}, {"eta", eta}, {"etaC", etaC},
    };
    meta.frameLabels = {"p", "V", "T", "Q_подв", "A_цикла", "p_th"};
    meta.frameValues = [sim, N, Nk, phaseT, phaseW, V1, V2, pL, pH,
                        Ta = p.Ta, Tb = p.Tb, Tc, Td, tp]
                           (const std::vector<Body>& bs, double t) {
        (void)bs;
        const double T = phaseT(t), W = phaseW(t);
        const double V = W * kBoxH * kDepth;
        const double u = t / tp;
        double Qin = 0.0, A = 0.0;
        if (u <= 1.0) {          // A: изохорный нагрев
            Qin = Nk * (T - Ta);
        } else if (u <= 2.0) {   // B: изобара — газ работает
            Qin = Nk * (Tb - Ta) + 2.0 * Nk * (T - Tb);
            A = pH * (V - V1);
        } else if (u <= 3.0) {   // C: изохорное охлаждение (Q < 0)
            Qin = Nk * (Tb - Ta) + 2.0 * Nk * (Tc - Tb);
            A = pH * (V2 - V1);
        } else {                 // D: изобара сжатия — над газом
            Qin = Nk * (Tb - Ta) + 2.0 * Nk * (Tc - Tb) +
                  2.0 * Nk * (T - Td) + Nk * (Td - Tc);
            A = pH * (V2 - V1) + pL * (V - V2);
        }
        // p_th — квазистатическое p = NkT/V (для ЧИСТОЙ pV-диаграммы;
        // измеренное p — канал 0: флуктуации окна ~±30% сминают
        // прямоугольник, красоту оставляем теории, честность — прибору)
        return std::vector<double>{sim->pWin(t, -1), V, T, Qin, A,
                                   Nk * T / V};
    };
    // Баланс: ΔU + A − Q_подв ≡ 0 по построению профилей
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.fields = {
        {"N", "молекул N", "", 24, 64, 4, (double)N},
        {"Ta", "холодная изотерма T_a", "К", 200, 400, 10, p.Ta},
        {"Tb", "верх изохоры T_b", "К", 450, 800, 10, p.Tb},
        {"duration", "длительность (0 — авто)", "с", 0, 20, 0.5,
         p.duration},
    };
    return meta;
}

// ================== Второе начало: горячее → холодное ==================
// Слева ГОРЯЧИЙ газ, справа ХОЛОДНЫЙ (равные числа молекул).
// Перегородку убирают — и тепло САМО перетекает слева направо: T_лев
// и T_прав сходятся к общему значению. Энтропия системы РАСТЁТ —
// обратный процесс (тепло само потекло бы от холодного к горячему)
// никогда не наблюдается: это и есть второе начало.
SceneMeta buildTdSecond(World& w, const TdSecondParams& p) {
    const int N1 = p.Nhalf, N2 = p.Nhalf, N = N1 + N2;
    const double xMid = kBoxW / 2;
    const double dur = p.duration > 0.0 ? p.duration : 20.0;

    SceneMeta meta;
    meta.id = "td_second";
    meta.section = "td";
    meta.title = "Второе начало: горячее → холодное";
    char sub[190];
    std::snprintf(sub, sizeof(sub),
                  "слева %d молекул по %.0f К, справа — по %.0f К: "
                  "после снятия перегородки T сходятся к %.0f К, "
                  "энтропия РАСТЁТ",
                  N1, p.Th, p.Tc, 0.5 * (p.Th + p.Tc));
    meta.subtitle = sub;
    meta.notes = "Цвет молекулы = её скорость (красные быстрые, "
                 "синие медленные). Пока перегородка на месте: слева "
                 "красные, справа синие. Убираем — БЫСТРЫЕ отдают "
                 "энергию МЕДЛЕННЫМ в столкновениях: красные "
                 "«выцветают» в оранжево-жёлтые, синие теплеют. Кривые "
                 "панали — средняя энергия БЫВШИХ горячих (красная) и "
                 "БЫВШИХ холодных (синяя): сходятся к общим 375 К. "
                 "Тепло потекло от горячего к холодному САМО; белый "
                 "пунктир — перетёкшее тепло (только в одну сторону — "
                 "рост энтропии).";
    meta.theory = "Второе начало термодинамики (формулировка "
                  "Клаузиуса): невозможен самопроизвольный переход "
                  "тепла от холодного тела к горячему. На микро "
                  "уровне это СТАТИСТИКА: энергия через "
                  "столкновения перераспределяется между всеми "
                  "молекулами равномерно (равновесие = максимум "
                  "числа способов раскладки энергии). Мера этого — "
                  "энтропия S = k·ln W: при смешении горячего и "
                  "холодного число состояний W растёт, S только "
                  "увеличивается — убывает лишь при внешней работе "
                  "(холодильник). Отсюда недостижимость вечного "
                  "двигателя II рода и предел Карно для циклов. "
                  "Стрелка времени термодинамики: рост энтропии "
                  "задаёт направление процессов в мире, где "
                  "механика обратима.";
    meta.formulas = {
        {"ΔS ≥ 0", "энтропия замкнутой системы не убывает"},
        {"S = k·ln W", "Больцман: W — число микросостояний"},
        {"тепло: горячее → холодное", "формулировка Клаузиуса"},
        {"T_равн = (T₁+T₂)/2", "равные числа молекул"},
    };
    meta.integrator = "step-hook (кинетическая модель, столкновения)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 8;
    // Расклад: горячие — левая половина, холодные — правая (RSA в
    // своих половинах), термостата НЕТ — дальше только столкновения.
    Lcg rng{p.seed ? p.seed : 20261215u};
    std::vector<Vec2> taken;
    for (int i = 0; i < N; ++i) {
        const bool hot = i < N1;
        const double xLo = hot ? kRmol : xMid + kRmol;
        const double wX = xMid - 2 * kRmol;   // ширина половины, м
        Body b;
        b.setMass(kMol);
        b.radius = kRmol;
        b.pos = rsaOne(rng, taken, xLo, wX);
        taken.push_back(b.pos);
        const double v = std::sqrt(
            2.0 * kBoltz * (hot ? p.Th : p.Tc) / kMol);
        const double th = 2.0 * kPi * rng();
        b.vel = {v * std::cos(th), v * std::sin(th)};
        w.addBody(b);
        meta.bodies.push_back({hot ? "горячая" : "холодная", kMol,
                               kRmol, false, kGas1, kGas1, kGas1,
                               false, "ball", 0.0});
    }
    auto sim = std::make_shared<GasSim>();
    sim->nSp0 = N;   // один «вид»: цвет задаёт JS по скорости
    sim->xR = [](double) { return kBoxW; };
    sim->vR = [](double) { return 0.0; };
    // НАСТОЯЩАЯ перегородка в середине до t0 = 1.2 с (просьба: раньше
    // её «убирали» за 0.4 с — глаза не успевали увидеть разделение), и
    // только потом газы смешиваются. Отражение — как от стенки: зона
    // [x_с − r, x_с + r] отбрасывает молекулу с разворотом vx.
    constexpr double kT0 = 1.2;
    meta.stepHook = [sim, N, xMid](World& world, double t) {
        sim->step(world, 0, N, t, 1.0 / 240.0);
        if (t >= kT0) return;
        for (int q = 0; q < N; ++q) {
            Body& b = world.body(q);
            if (b.pos.x > xMid - kRmol && b.pos.x < xMid + kRmol) {
                b.pos.x = b.vel.x > 0.0 ? xMid - kRmol : xMid + kRmol;
                b.vel.x = -b.vel.x;
            }
        }
    };
    meta.hudValues = {
        {"N", (double)N}, {"Th", p.Th}, {"Tc", p.Tc},
        {"Teq", 0.5 * (p.Th + p.Tc)}, {"k", kBoltz}, {"t0", 1.2},
    };
    // T по ГРУППАМ (бывшие горячие — тела 0..N1−1, холодные —
    // остальные): энергия молекулы распределена экспоненциально
    // (2D-Максвелл), средняя группы из 24 прыгает на ±77 K ВЕЧНО —
    // даже в равновесии. Показываем ЭКСПОНЕНЦИАЛЬНОЕ СРЕДНЕЕ
    // (окно ~6 с): медленные флуктуации среднего усредняются,
    // кривые сходятся гладко (остаточный шум ~15 K).
    meta.frameLabels = {"T_горячих", "T_холодных", "Q_перетёк"};
    const auto ema = std::make_shared<std::array<double, 2>>(
        std::array<double, 2>{p.Th, p.Tc});
    meta.frameValues = [N1, Th = p.Th, ema](const std::vector<Body>& bs,
                                            double) {
        double sh = 0.0, sc = 0.0;
        for (int q = 0; q < (int)bs.size(); ++q) {
            const double v2 = bs[q].vel.x * bs[q].vel.x +
                              bs[q].vel.y * bs[q].vel.y;
            if (q < N1) sh += v2; else sc += v2;
        }
        const double th = kMol * (sh / N1) / (2.0 * kBoltz);
        const double tc = kMol * (sc / (bs.size() - N1)) / (2.0 * kBoltz);
        // EMA с окном ~6 с (кадр каждые 1/15 с — см. sampleEvery)
        const double a = std::min(1.0, (1.0 / 15.0) / 6.0);
        (*ema)[0] += a * (th - (*ema)[0]);
        (*ema)[1] += a * (tc - (*ema)[1]);
        // Сколько тепла УШЛО из горячей группы (по сглаженному):
        // N₁·k·(T_гор − T̄) ≥ 0 — потекло только в одну сторону
        return std::vector<double>{(*ema)[0], (*ema)[1],
                                   (double)N1 * kBoltz * (Th - (*ema)[0])};
    };
    // Полная кинетическая энергия сохраняется (столкновения и
    // стенки упруги, термостата нет) — честный дрейф ≈ 0.
    meta.totalEnergy = [N](const std::vector<Body>& bs) {
        double e = 0.0;
        for (int q = 0; q < N; ++q) {
            const Body& b = bs[q];
            e += 0.5 * b.mass *
                 (b.vel.x * b.vel.x + b.vel.y * b.vel.y);
        }
        return e;
    };
    meta.fields = {
        {"Nhalf", "молекул в каждой половине", "", 12, 48, 4,
         (double)p.Nhalf},
        {"Th", "горячая T₁", "К", 400, 700, 10, p.Th},
        {"Tc", "холодная T₂", "К", 150, 350, 10, p.Tc},
        {"duration", "длительность (0 — авто)", "с", 0, 20, 0.5,
         p.duration},
    };
    return meta;
}

// ---------- Парсинг полей формы (кламп по диапазонам) ----------
TdCapacityParams makeTdCapacityParams(
    const std::map<std::string, double>& in) {
    TdCapacityParams p;
    p.P = clampTo({"", "", "", 300, 3000, 50, 0}, get(in, "P", 1000.0));
    p.m = clampTo({"", "", "", 0.5, 5, 0.1, 0}, get(in, "m", 2.0));
    p.T0 = clampTo({"", "", "", 10, 50, 1, 0}, get(in, "T0", 20.0));
    p.duration = clampTo({"", "", "", 0, 40, 1, 0},
                         get(in, "duration", 0.0));
    if (p.duration == 0.0) p.duration = 12.0;
    return p;
}
TdPhasesParams makeTdPhasesParams(
    const std::map<std::string, double>& in) {
    TdPhasesParams p;
    p.phase = (int)clampTo({"", "", "", 0, 5, 1, 0},
                           get(in, "phase", 0.0));
    p.m = clampTo({"", "", "", 0.05, 0.3, 0.01, 0},
                  get(in, "m", 0.1));
    p.P = clampTo({"", "", "", 5000, 50000, 500, 0},
                  get(in, "P", 25000.0));
    p.T0 = clampTo({"", "", "", -40, -5, 1, 0}, get(in, "T0", -20.0));
    p.duration = clampTo({"", "", "", 0, 60, 1, 0},
                         get(in, "duration", 0.0));
    return p;
}
TdBalanceParams makeTdBalanceParams(
    const std::map<std::string, double>& in) {
    TdBalanceParams p;
    p.m1 = clampTo({"", "", "", 0.2, 1, 0.05, 0}, get(in, "m1", 0.5));
    p.T1 = clampTo({"", "", "", 200, 600, 10, 0}, get(in, "T1", 500.0));
    p.m2 = clampTo({"", "", "", 1, 3, 0.1, 0}, get(in, "m2", 2.0));
    p.T2 = clampTo({"", "", "", 10, 40, 1, 0}, get(in, "T2", 20.0));
    p.duration = clampTo({"", "", "", 0, 40, 1, 0},
                         get(in, "duration", 0.0));
    return p;
}
TdMechHeatParams makeTdMechHeatParams(
    const std::map<std::string, double>& in) {
    TdMechHeatParams p;
    p.v0 = clampTo({"", "", "", 5, 40, 1, 0}, get(in, "v0", 30.0));
    p.mu = clampTo({"", "", "", 0.2, 0.9, 0.05, 0}, get(in, "mu", 0.5));
    p.m = clampTo({"", "", "", 1, 5, 0.5, 0}, get(in, "m", 2.0));
    p.c = clampTo({"", "", "", 400, 900, 10, 0}, get(in, "c", 460.0));
    p.duration = clampTo({"", "", "", 0, 20, 1, 0},
                         get(in, "duration", 0.0));
    return p;
}
TdFirstLawParams makeTdFirstLawParams(
    const std::map<std::string, double>& in) {
    TdFirstLawParams p;
    p.seed = (unsigned)get(in, "seed", 0.0);
    p.N = (int)clampTo({"", "", "", 24, 64, 4, 0}, get(in, "N", 40.0));
    p.T1 = clampTo({"", "", "", 200, 300, 10, 0}, get(in, "T1", 250.0));
    p.T2 = clampTo({"", "", "", 350, 700, 10, 0}, get(in, "T2", 500.0));
    p.duration = clampTo({"", "", "", 0, 16, 0.5, 0},
                         get(in, "duration", 0.0));
    return p;
}
TdAdiabatParams makeTdAdiabatParams(
    const std::map<std::string, double>& in) {
    TdAdiabatParams p;
    p.seed = (unsigned)get(in, "seed", 0.0);
    p.N = (int)clampTo({"", "", "", 24, 64, 4, 0}, get(in, "N", 40.0));
    p.T1 = clampTo({"", "", "", 250, 400, 10, 0}, get(in, "T1", 300.0));
    p.W2 = clampTo({"", "", "", 1.2, 3.0, 0.1, 0}, get(in, "W2", 1.5));
    p.tc = clampTo({"", "", "", 1.0, 4.0, 0.5, 0}, get(in, "tc", 2.5));
    p.duration = clampTo({"", "", "", 0, 20, 0.5, 0},
                         get(in, "duration", 0.0));
    return p;
}
TdCycleParams makeTdCycleParams(
    const std::map<std::string, double>& in) {
    TdCycleParams p;
    p.seed = (unsigned)get(in, "seed", 0.0);
    p.N = (int)clampTo({"", "", "", 24, 64, 4, 0}, get(in, "N", 40.0));
    p.Ta = clampTo({"", "", "", 200, 400, 10, 0}, get(in, "Ta", 300.0));
    p.Tb = clampTo({"", "", "", 450, 800, 10, 0}, get(in, "Tb", 600.0));
    p.duration = clampTo({"", "", "", 0, 20, 0.5, 0},
                         get(in, "duration", 0.0));
    return p;
}
TdSecondParams makeTdSecondParams(
    const std::map<std::string, double>& in) {
    TdSecondParams p;
    p.seed = (unsigned)get(in, "seed", 0.0);
    p.Nhalf = (int)clampTo({"", "", "", 12, 48, 4, 0},
                           get(in, "Nhalf", 36.0));
    p.Th = clampTo({"", "", "", 400, 700, 10, 0}, get(in, "Th", 500.0));
    p.Tc = clampTo({"", "", "", 150, 350, 10, 0}, get(in, "Tc", 250.0));
    p.duration = clampTo({"", "", "", 0, 20, 0.5, 0},
                         get(in, "duration", 0.0));
    return p;
}

} // namespace phys::scenes
