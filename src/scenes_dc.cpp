// phys_engine: сборки сцен раздела «Электрический ток» — по конспекту
// educon.by (Электрический ток) взято ВСЁ, что симулируется этой
// моделью: сила тока I = q/t и средний ток (двухфазный прогон: q —
// площадь под I(t)), плотность тока j = I/S = q₀nv (дрейф электронов
// в проводнике), сопротивление R = ρl/S (провод удлиняется, ток
// падает), закон Ома и ВАХ (резистор — прямая, диод — порог 0.6 В и
// ноль в обратную), соединения проводников (последовательно:
// I одинаков, U = U₁+U₂ — делитель на реостате; параллельно:
// U одинаково, I = I₁+I₂ — R_экв = R₁R₂/(R₁+R₂)), полная цепь
// I = ε/(R+r) с U_кл = ε − Ir и I_кз = ε/r, соединения источников
// (ε₁+ε₂ согласованно и ε₁−ε₂ встречно, r складываются), закон
// Джоуля–Ленца Q = I²RΔt с нагревом спирали и R = R₀(1+αΔT),
// энергобаланс цепи P_пол = ε²R/(R+r)² — максимум ε²/4r при R = r,
// потери I²r и КПД η = R/(R+r)), электролиз m = kIt (катод
// обрастает веществом линейно по времени), ток в газах
// (несамостоятельный разряд: ионизация β, вынос на электроды n/τ,
// рекомбинация γn² — плато и спад после выключения ионизатора),
// вакуумный диод (термоэлектронная эмиссия — Ричардсон, холодный
// катод — ноль, реверс — заперто) и приборы (вольтметр шунтирует
// цепь при R_V ~ R: U_изм < U_ист; R_V → ∞ — идеальный).
// НЕ симулируется: самостоятельный разряд/молния (лавина при
// больших полях), электростатическая индукция в электролите.
//
// Все сцены — МОДЕЛЬНЫЕ (как el_contact/energy/battery): тела —
// маркеры рамки вида, вся физика — точные формулы в каналах кадра
// (frameLabels/frameValues). Отрисовка цепей — в drawDcScene (UI)
// по мировым координатам: схемы рисует HTML, числа — С++.
#include "phys/scenes.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace phys::scenes {
namespace {

// Значение ключа карты или дефолт.
inline double get(const std::map<std::string, double>& in,
                  const char* name, double def) {
    const auto it = in.find(name);
    return it == in.end() ? def : it->second;
}

// Маркер-декорация (тело без физики; два маркера по углам задают
// рамку вида для схем drawDcScene: x 0.3..4.9, y 0.3..3.1).
inline void addMarker(World& w, SceneMeta& meta, Vec2 pos) {
    Body b;
    b.setMass(1.0);
    b.pos = pos;
    b.radius = 0.0;
    w.addBody(b);
    meta.bodies.push_back({"", 1.0, 0.01, true, "", "", "", false,
                           "block", 0.0});
}

// Рамка вида для всех сцен раздела (единая — схемы в мировых
// координатах x 0.3..4.9, y 0.3..3.1).
inline void addViewBox(World& w, SceneMeta& meta) {
    addMarker(w, meta, {0.3, 0.3});
    addMarker(w, meta, {4.9, 3.1});
}

// Линейный ход 0→1 на [t0, t1] с фиксацией на концах (реостаты,
// свипы ВАХ): в t1 — ровно 1.0.
inline double ramp(double t, double t0, double t1) {
    if (t <= t0) return 0.0;
    if (t >= t1) return 1.0;
    return (t - t0) / (t1 - t0);
}

constexpr double kE = 1.6e-19;   // Кл, элементарный заряд

} // namespace

// ============ Сила тока: I = q/t, I_ср = q/t ============
// Подсцены (выбор слева): «обе фазы» (I₁ → I₂ — средний ток
// считают по ЗАРЯДУ, не как среднее токов), «фаза 1: I₁» и
// «фаза 2: I₂» — каждый ток отдельным прогоном.
SceneMeta buildDcCurrent(World& w, const DcCurrentParams& p) {
    SceneMeta meta;
    meta.id = "dc_current";
    meta.section = "dc";
    meta.title = "Сила тока: I = q/t";
    char sub[260];
    if (p.phase == 1)
        std::snprintf(sub, sizeof(sub),
                      "фаза 1: I₁ = %.1f А весь прогон · q = I₁t = %.1f Кл"
                      " · I_ср = q/t = I₁",
                      p.I1, p.I1 * p.duration);
    else if (p.phase == 2)
        std::snprintf(sub, sizeof(sub),
                      "фаза 2: I₂ = %.1f А весь прогон · q = I₂t = %.1f Кл"
                      " · I_ср = q/t = I₂",
                      p.I2, p.I2 * p.duration);
    else
        std::snprintf(sub, sizeof(sub),
                      "обе фазы: I₁ = %.1f А до t₁ = %.1f с · потом "
                      "I₂ = %.1f А · за прогон q = I₁t₁ + I₂(t−t₁) = "
                      "%.1f Кл",
                      p.I1, p.t1, p.I2,
                      p.I1 * p.t1 + p.I2 * (p.duration - p.t1));
    meta.subtitle = sub;
    meta.notes = "Сила тока — ЗАРЯД в единицу времени: I = q/t. Две "
                 "фазы: сначала I₁, потом I₂ — на панели q растёт "
                 "кусочно-линейно (наклон = ток фазы), а I_ср = q/t — "
                 "НЕ (I₁+I₂)/2: среднее считается по площади под "
                 "графиком I(t). Смотри на канве: электроны бегут "
                 "быстрее во второй фазе, кулонметр q набирает заряд, "
                 "амперметр показывает ток фазы.";
    meta.theory = "Электрический ток — упорядоченное движение "
                  "свободных носителей заряда под действием "
                  "электрического поля. Сила тока — скалярная "
                  "величина, равная отношению заряда q, прошедшего "
                  "через поперечное сечение проводника за время t: "
                  "I = q/t. Единица — ампер: 1 А = 1 Кл/с. Если ток "
                  "меняется, средний ток считают по полному заряду: "
                  "I_ср = q/t, где q — площадь под графиком I(t) "
                  "(на участках постоянного тока q_i = I_i·t_i).";
    meta.formulas = {
        {"I = q/t", "сила тока: заряд за секунду"},
        {"q = It", "заряд = площадь под I(t)"},
        {"I_ср = q/t", "по ЗАРЯДУ, не по токам фаз"},
        {"1 А = 1 Кл/с", "единица силы тока"},
    };
    meta.integrator = "модель (точные формулы в каналах)";
    meta.dt = 1.0 / 60.0;
    meta.duration = p.duration;
    meta.sampleEvery = 1;
    addViewBox(w, meta);
    const double I1 = p.I1, I2 = p.I2, t1 = p.t1, ph = p.phase;
    meta.frameLabels = {"q", "I", "Iavg"};
    meta.frameValues = [I1, I2, t1, ph](const std::vector<Body>&,
                                        double t) {
        double I, q;
        if (ph == 1.0) { I = I1; q = I1 * t; }
        else if (ph == 2.0) { I = I2; q = I2 * t; }
        else {
            I = t < t1 ? I1 : I2;
            q = t < t1 ? I1 * t : I1 * t1 + I2 * (t - t1);
        }
        // кадр t = 0: предел q/t → ток фазы (не 0/0 = NaN)
        const double avg = t > 1e-12 ? q / t : I;
        return std::vector<double>{q, I, avg};
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {{"phase", double(p.phase)}, {"I1", p.I1},
                      {"I2", p.I2}, {"t1", p.t1}};
    meta.fields = {
        {"phase", "подсцена", "", 0, 2, 1, double(p.phase),
         {"обе фазы: I₁ → I₂", "фаза 1: I₁", "фаза 2: I₂"}},
        {"I1", "ток фазы 1 I₁", "А", 0.5, 8, 0.5, p.I1},
        {"I2", "ток фазы 2 I₂", "А", 0.5, 8, 0.5, p.I2},
        {"t1", "длительность фазы 1 t₁", "с", 0.5, 4, 0.5, p.t1},
        {"duration", "длительность прогона", "с", 4, 10, 0.5,
         p.duration},
    };
    return meta;
}

// ============ Плотность тока: j = I/S = q₀nv ============
// Проводник сечением S: скорость дрейфа v растёт (электроны несут
// заряд быстрее) — ток I = q₀nvS растёт линейно, плотность
// j = I/S. Медь: n = 8.5·10²⁸ м⁻³ — реальная концентрация; дрейф
// мал (~0.1 мм/с), а ток уже амперы: носителей ОЧЕНЬ много.
SceneMeta buildDcDensity(World& w, const DcDensityParams& p) {
    const double nReal = p.n * 1e19;   // м⁻³
    const double vMax = 1e-4;          // м/с (0.1 мм/с)
    SceneMeta meta;
    meta.id = "dc_density";
    meta.section = "dc";
    meta.title = "Плотность тока j";
    char sub[240];
    std::snprintf(sub, sizeof(sub),
                  "медь: n = %.2f·10²⁸ м⁻³ · S = %.0f мм² · дрейф v до "
                  "0.1 мм/с: I = q₀nvS до %.2f А",
                  p.n / 10.0, p.S * 1e6,
                  kE * nReal * vMax * p.S);
    meta.subtitle = sub;
    meta.notes = "Ток — это ДРЕЙФ электронов: I = q₀nvS (q₀ — заряд "
                 "электрона, n — концентрация, v — скорость дрейфа, "
                 "S — сечение). Дрейф медленный (доли мм/с!), но "
                 "носителей в металле так много, что ток — амперы. "
                 "Плотность тока j = I/S показывает «плотность "
                 "потока»: в тонком проводнике при том же токе j "
                 "больше. Меняй S: ток при том же дрейфе меняется "
                 "пропорционально.";
    meta.theory = "Плотность тока j = I/S = q/(SΔt) — заряд через "
                  "единицу площади в единицу времени. Если в "
                  "проводнике концентрация свободных носителей n и "
                  "все дрейфуют со скоростью v, то за Δt через "
                  "сечение S проходит заряд q = q₀·n·v·S·Δt — "
                  "отсюда I = q₀nvS и j = q₀nv. В меди n = 8.5·10²⁸ "
                  "м⁻³: при дрейфе 0.1 мм/с и сечении 1 мм² ток "
                  "уже ~1.4 А.";
    meta.formulas = {
        {"j = I/S", "плотность тока, А/м²"},
        {"I = q₀nvS", "ток дрейфа носителей"},
        {"j = q₀nv", "плотность = поток заряда"},
    };
    meta.integrator = "модель (точные формулы в каналах)";
    meta.dt = 1.0 / 60.0;
    meta.duration = p.duration;
    meta.sampleEvery = 1;
    addViewBox(w, meta);
    const double nR = nReal, S = p.S, vm = vMax, dur = p.duration;
    meta.frameLabels = {"v", "I", "j"};
    meta.frameValues = [nR, S, vm, dur](const std::vector<Body>&,
                                       double t) {
        const double v = vm * ramp(t, 0.0, dur);
        const double I = kE * nR * v * S;
        return std::vector<double>{v, I, I / S};
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {{"n", p.n}, {"S", p.S}, {"vmax", vMax}};
    meta.fields = {
        {"n", "концентрация n, ×10¹⁹ м⁻³", "",
         1e8, 2e10, 1e8, p.n},
        {"S", "сечение S", "мм²", 0.2, 4, 0.2, p.S * 1e6},
        {"duration", "длительность прогона", "с", 4, 10, 0.5,
         p.duration},
    };
    return meta;
}

// ============ Сопротивление: R = ρl/S ============
// Провод УДЛИНЯЕТСЯ (l: 0.5 → 10 м): R = ρl/S растёт линейно, ток
// I = U/R падает гиперболой, лампа тускнеет. Нихром ρ = 1.1 мкОм·м.
SceneMeta buildDcResistance(World& w, const DcResistanceParams& p) {
    const double l0 = 0.5, l1 = 10.0;
    SceneMeta meta;
    meta.id = "dc_resistance";
    meta.section = "dc";
    meta.title = "Сопротивление ρl/S";
    char sub[240];
    std::snprintf(sub, sizeof(sub),
                  "нихром: ρ = %.1f мкОм·м · S = %.0f мм² · U = %.1f В"
                  " · l растёт 0.5 → 10 м: R до %.1f Ом, ток падает "
                  "до %.2f А",
                  p.rho * 1e6, p.S * 1e6, p.U,
                  p.rho * l1 / p.S, p.U / (p.rho * l1 / p.S));
    meta.subtitle = sub;
    meta.notes = "Сопротивление — свойство ПРОВОДНИКА: R = ρl/S — "
                 "длиннее провод → больше сопротивление (току "
                 "труднее), толще сечение → меньше (носителей больше "
                 "параллельно). Смотри: провод наращивается, "
                 "омметр ползёт вверх линейно по l, ток I = U/R "
                 "падает гиперболой — лампа тускнеет. ρ — удельное "
                 "сопротивление ВЕЩЕСТВА (табличная величина).";
    meta.theory = "Сопротивление проводника R = ρl/S, где ρ — "
                  "удельное сопротивление вещества (Ом·м; у меди "
                  "0.017, у нихрома 1.1 мкОм·м), l — длина, S — "
                  "площадь поперечного сечения. Единица "
                  "сопротивления — ом: 1 Ом = 1 В/А. С ростом "
                  "температуры сопротивление металлов РАСТЁТ: "
                  "R = R₀(1 + αΔT) — эта зависимость — в сцене "
                  "«Джоуль–Ленц».";
    meta.formulas = {
        {"R = ρl/S", "сопротивление проводника"},
        {"I = U/R", "закон Ома для участка"},
        {"1 Ом = 1 В/А", "единица сопротивления"},
    };
    meta.integrator = "модель (точные формулы в каналах)";
    meta.dt = 1.0 / 60.0;
    meta.duration = p.duration;
    meta.sampleEvery = 1;
    addViewBox(w, meta);
    const double rho = p.rho, S = p.S, U = p.U, dur = p.duration;
    meta.frameLabels = {"l", "R", "I"};
    meta.frameValues = [rho, S, U, dur, l0, l1](
                           const std::vector<Body>&, double t) {
        const double l = l0 + (l1 - l0) * ramp(t, 0.3, dur - 0.3);
        const double R = rho * l / S;
        return std::vector<double>{l, R, U / R};
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {{"rho", p.rho}, {"S", p.S}, {"U", p.U}};
    meta.fields = {
        {"rho", "удельное сопротивление ρ", "мкОм·м", 0.2, 2.5, 0.1,
         p.rho * 1e6},
        {"S", "сечение S", "мм²", 0.2, 3, 0.2, p.S * 1e6},
        {"U", "напряжение U", "В", 2, 12, 1, p.U},
        {"duration", "длительность прогона", "с", 4, 10, 0.5,
         p.duration},
    };
    return meta;
}

// ============ Закон Ома и ВАХ: резистор / диод ============
// Свип напряжения U шагами ТОЧНО 0.05 В/кадр (0→+6, пауза, +6→−6,
// −6→0): тогда I = U/R = 0.0025·k — значения точны до 6 знаков
// (экспорт %.6f), законы сходятся в E2E «в ноль». Режим 0 —
// резистор: I = U/R на каждом кадре (прямая через ноль). Режим 1 —
// диод: прямой ток при U > 0.6 В (порог), обратный — ровно ноль.
SceneMeta buildDcOhm(World& w, const DcOhmParams& p) {
    const bool diode = p.mode >= 0.5;
    const double Umax = 6.0;
    SceneMeta meta;
    meta.id = "dc_ohm";
    meta.section = "dc";
    meta.title = "Закон Ома и ВАХ";
    char sub[230];
    std::snprintf(sub, sizeof(sub),
                  "%s · свип U: 0 → +%.0f → −%.0f → 0 В · %s",
                  diode ? "диод: порог 0.6 В, обратный — ноль" :
                          "резистор: I = U/R",
                  Umax, Umax,
                  diode ? "I = (U − 0.6)/R_d при U > 0.6 В"
                        : "R = 20 Ом: I = U/R во всех кадрах");
    meta.subtitle = sub;
    meta.notes = "Закон Ома для участка цепи: I = U/R — ток "
                 "прямо пропорционален напряжению. На панели — "
                 "вольт-амперная характеристика (ВАХ): резистор — "
                 "ПРЯМАЯ через ноль (и в минус: ток меняет "
                 "направление). Переключи режим на диод: до 0.6 В "
                 "тока нет, выше — растёт; в ОБРАТНУЮ сторону — "
                 "ноль всегда: диод пропускает в одну сторону. "
                 "Это НЕлинейный элемент — его сопротивление "
                 "зависит от направления.";
    meta.theory = "Закон Ома (1826): сила тока на однородном "
                  "участке цепи прямо пропорциональна напряжению и "
                  "обратно пропорциональна сопротивлению: I = U/R. "
                  "Он выполняется для металлических проводников и "
                  "электролитов — но не для ВСЕХ элементов: диод — "
                  "нелинейный элемент, его сопротивление зависит от "
                  "направления протекания тока (прямой порог ~0.6 В "
                  "у кремниевых, обратный ток практически нулевой).";
    meta.formulas = {
        {"I = U/R", "закон Ома для участка"},
        {"R = U/I", "сопротивление = наклон ВАХ"},
        {"I = (U − U_пор)/R_d", "диод: только U > U_пор"},
    };
    meta.integrator = "модель (точные формулы в каналах)";
    meta.dt = 1.0 / 60.0;
    meta.duration = p.duration;
    meta.sampleEvery = 1;
    addViewBox(w, meta);
    const double R = p.R, Rd = p.Rd;
    const bool isDiode = diode;
    // U(t) по НОМЕРУ КАДРА (k = t/dt): шаг ровно 0.05 В — значения
    // точны в десятичной записи (экспорт %.6f без округления)
    meta.frameLabels = {"U", "I"};
    meta.frameValues = [R, Rd, isDiode, Umax](
                           const std::vector<Body>&, double t) {
        const int k = static_cast<int>(t * 60.0 + 0.5);
        double U;   // границы фаз — в кадрах: 120 | 30 | 240 | 120
        if (k < 120) U = 0.05 * k;
        else if (k < 150) U = Umax;
        else if (k < 390) U = Umax - 0.05 * (k - 150);
        else U = -Umax + 0.05 * (k - 390);
        const double I = !isDiode ? U / R
                       : (U > 0.6 ? (U - 0.6) / Rd : 0.0);
        return std::vector<double>{U, I};
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {{"R", p.R}, {"Rd", p.Rd},
                      {"mode", diode ? 1.0 : 0.0}};
    meta.fields = {
        {"mode", "режим: 0 — резистор, 1 — диод", "", 0, 1, 1,
         p.mode},
        {"R", "сопротивление R (резистор)", "Ом", 5, 50, 1,
         p.R},
        {"Rd", "прямое сопротивление диода R_d", "Ом", 2, 20, 1,
         p.Rd},
        {"duration", "длительность свипа", "с", 8, 10, 0.5,
         p.duration},
    };
    return meta;
}

// ============ Последовательное соединение ============
// Батарея U → R₁ → реостат R₂ (растёт): ток ОДИН на всех (I =
// U/(R₁+R₂)), напряжения ДЕЛЯТСЯ: U₁ = IR₁, U₂ = IR₂, U₁+U₂ = U
// всегда. Делитель напряжения: чем больше R₂, тем больше на нём.
SceneMeta buildDcSeries(World& w, const DcSeriesParams& p) {
    const double R2min = 1.0;
    SceneMeta meta;
    meta.id = "dc_series";
    meta.section = "dc";
    meta.title = "Последовательное: U₁+U₂";
    char sub[240];
    std::snprintf(sub, sizeof(sub),
                  "U = %.0f В · R₁ = %.1f Ом · реостат R₂: %.0f → %.0f"
                  " Ом · I = U/(R₁+R₂): %.2f → %.2f А · U₁+U₂ = U",
                  p.U, p.R1, R2min, p.R2max, p.U / (p.R1 + R2min),
                  p.U / (p.R1 + p.R2max));
    meta.subtitle = sub;
    meta.notes = "Последовательно — ОДНА дорога: ток на всех "
                 "элементах ОДИНАКОВ (I₁ = I₂ = I), а напряжения "
                 "складываются: U = U₁ + U₂. Реостат растёт — ток "
                 "падает, но пропорция U_i = IR_i сохраняется: "
                 "напряжение ПЕРЕРАСПРЕДЕЛЯЕТСЯ на больший R "
                 "(делитель). Смотри панель: U₁ падает, U₂ растёт, "
                 "сумма — горизонтальная прямая (пунктир = U).";
    meta.theory = "Закономерности последовательного соединения: "
                  "I₁ = I₂ = … = I (ток один — цепь без разветвлений), "
                  "U = U₁ + U₂ + …, R = R₁ + R₂ + … (для N "
                  "одинаковых R_э = NR). Напряжение делится "
                  "пропорционально сопротивлениям: U_i = IR_i — "
                  "принцип делителя напряжения. Заряды последовательно "
                  "соединённых конденсаторов одинаковы, обратные "
                  "ёмкости складываются (см. «Электростатику»).";
    meta.formulas = {
        {"I₁ = I₂ = I", "ток одинаков"},
        {"U = U₁ + U₂", "напряжения складываются"},
        {"R = R₁ + R₂", "сопротивления складываются"},
        {"U_i = IR_i", "делится пропорционально R"},
    };
    meta.integrator = "модель (точные формулы в каналах)";
    meta.dt = 1.0 / 60.0;
    meta.duration = p.duration;
    meta.sampleEvery = 1;
    addViewBox(w, meta);
    const double U = p.U, R1 = p.R1, R2m = R2min,
                 R2M = p.R2max, dur = p.duration;
    meta.frameLabels = {"I", "U1", "U2"};
    meta.frameValues = [U, R1, R2m, R2M, dur](
                           const std::vector<Body>&, double t) {
        const double R2 = R2m + (R2M - R2m) * ramp(t, 0.4, dur - 0.4);
        const double I = U / (R1 + R2);
        return std::vector<double>{I, I * R1, I * R2};
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {{"U", p.U}, {"R1", p.R1}, {"R2", p.R2max}};
    meta.fields = {
        {"U", "напряжение источника U", "В", 3, 24, 1, p.U},
        {"R1", "сопротивление R₁", "Ом", 0.5, 6, 0.5, p.R1},
        {"R2max", "реостат R₂ до", "Ом", 4, 30, 1, p.R2max},
        {"duration", "длительность (R₂ растёт)", "с", 4, 10, 0.5,
         p.duration},
    };
    return meta;
}

// ============ Параллельное соединение ============
// Батарея U → две ветви: R₁ (лампа 1) и реостат R₂ (лампа 2).
// Напряжение на ветвях ОДИНАКОВОЕ: I₁ = U/R₁ не зависит от R₂, а
// токи складываются: I = I₁ + I₂. R_экв = R₁R₂/(R₁+R₂) < R₁.
SceneMeta buildDcParallel(World& w, const DcParallelParams& p) {
    SceneMeta meta;
    meta.id = "dc_parallel";
    meta.section = "dc";
    meta.title = "Параллельное: I₁+I₂";
    char sub[250];
    std::snprintf(sub, sizeof(sub),
                  "U = %.0f В · R₁ = %.1f Ом (I₁ = %.1f А) · реостат"
                  " R₂: %.1f → %.0f Ом · I = I₁ + I₂ · R_экв = "
                  "R₁R₂/(R₁+R₂)",
                  p.U, p.R1, p.U / p.R1, p.R2min, p.R2max);
    meta.subtitle = sub;
    meta.notes = "Параллельно — ДВЕ дороги: напряжение на ветвях "
                 "ОДИНАКОВОЕ (U₁ = U₂ = U), а токи складываются: "
                 "I = I₁ + I₂. Ключевое: ток ветви НЕ зависит от "
                 "соседней: I₁ = U/R₁ при любом R₂ (лампа 1 горит "
                 "ровно, пока меняешь реостат ветви 2). Общий ток "
                 "падает, R_экв = R₁R₂/(R₁+R₂) растёт — и всегда "
                 "МЕНЬШЕ меньшего из сопротивлений.";
    meta.theory = "Закономерности параллельного соединения: "
                  "U₁ = U₂ = … = U, I = I₁ + I₂ + …, 1/R = 1/R₁ + "
                  "1/R₂ + … (для N одинаковых R_э = R/N). Ток "
                  "делится обратно пропорционально сопротивлениям "
                  "ветвей: I_i = U/R_i. В быту розетки соединены "
                  "параллельно — каждый прибор получает полное "
                  "напряжение сети независимо от остальных.";
    meta.formulas = {
        {"U₁ = U₂ = U", "напряжение одинаково"},
        {"I = I₁ + I₂", "токи складываются"},
        {"1/R = 1/R₁ + 1/R₂", "R_экв меньше меньшего"},
        {"R = R/n", "N одинаковых параллельно"},
    };
    meta.integrator = "модель (точные формулы в каналах)";
    meta.dt = 1.0 / 60.0;
    meta.duration = p.duration;
    meta.sampleEvery = 1;
    addViewBox(w, meta);
    const double U = p.U, R1 = p.R1, R2m = p.R2min,
                 R2M = p.R2max, dur = p.duration;
    meta.frameLabels = {"I", "I1", "I2"};
    meta.frameValues = [U, R1, R2m, R2M, dur](
                           const std::vector<Body>&, double t) {
        const double R2 = R2m + (R2M - R2m) * ramp(t, 0.4, dur - 0.4);
        const double I1 = U / R1, I2 = U / R2;
        return std::vector<double>{I1 + I2, I1, I2};
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {{"U", p.U}, {"R1", p.R1}, {"R2", p.R2max}};
    meta.fields = {
        {"U", "напряжение источника U", "В", 3, 24, 1, p.U},
        {"R1", "сопротивление ветви 1 R₁", "Ом", 1, 8, 0.5, p.R1},
        {"R2max", "реостат ветви 2 R₂ до", "Ом", 4, 30, 1, p.R2max},
        {"duration", "длительность (R₂ растёт)", "с", 4, 10, 0.5,
         p.duration},
    };
    return meta;
}

// ============ Полная цепь: I = ε/(R+r) ============
// Батарея с ВНУТРЕННИМ сопротивлением r и реостат R снаружи. Ток
// I = ε/(R+r) меньше, чем ε/R: часть ЭДС «съедает» внутреннее
// падение. Напряжение на КЛЕММАХ U_кл = ε − Ir растёт с R, при
// R→∞ → ε (холостой ход). Короткое замыкание: I_кз = ε/r.
SceneMeta buildDcFull(World& w, const DcFullParams& p) {
    const double R0 = 0.5, R1 = 11.5;
    SceneMeta meta;
    meta.id = "dc_full";
    meta.section = "dc";
    meta.title = "Полная цепь (ε, r)";
    char sub[250];
    std::snprintf(sub, sizeof(sub),
                  "ε = %.0f В, r = %.1f Ом · реостат R: %.1f → %.1f Ом"
                  " · I = ε/(R+r): %.1f → %.2f А · U_кл = ε − Ir → ε"
                  " · I_кз = ε/r = %.0f А",
                  p.emf, p.r, R0, R1, p.emf / (R0 + p.r),
                  p.emf / (R1 + p.r), p.emf / p.r);
    meta.subtitle = sub;
    meta.notes = "В ПОЛНОЙ цепи ток считает закон Ома с ВНУТРЕННИМ "
                 "сопротивлением источника: I = ε/(R + r). ЭДС ε — "
                 "работа сторонних сил по переносу заряда; на "
                 "внутреннем сопротивлении падает Ir, поэтому "
                 "напряжение на клеммах МЕНЬШЕ ЭДС: U_кл = ε − Ir. "
                 "Увеличивай R: ток падает, U_кл → ε (холостой ход). "
                 "При R → 0 — короткое замыкание: I_кз = ε/r — "
                 "огромный ток (у нас %.0f А) — поэтому источники "
                 "коротить нельзя.";
    meta.theory = "Закон Ома для полной цепи: I = ε/(R + r), где ε — "
                  "ЭДС источника (ε = A_ст/q — работа сторонних сил "
                  "по перемещению единичного заряда), r — внутреннее "
                  "сопротивление, R — внешняя цепь. Напряжение на "
                  "клеммах (падение во внешней цепи): U_кл = IR = "
                  "ε − Ir = εR/(R+r). Ток короткого замыкания "
                  "(R = 0): I_кз = ε/r — у исправной батарейки r "
                  "мало, ток огромен — провод плавится.";
    meta.formulas = {
        {"ε = A_ст/q", "ЭДС: работа сторонних сил"},
        {"I = ε/(R + r)", "закон Ома для полной цепи"},
        {"U_кл = ε − Ir", "напряжение на клеммах"},
        {"I_кз = ε/r", "ток короткого замыкания"},
    };
    meta.integrator = "модель (точные формулы в каналах)";
    meta.dt = 1.0 / 60.0;
    meta.duration = p.duration;
    meta.sampleEvery = 1;
    addViewBox(w, meta);
    const double emf = p.emf, r = p.r, dur = p.duration;
    meta.frameLabels = {"R", "I", "Ukl"};
    meta.frameValues = [emf, r, dur, R0, R1](
                           const std::vector<Body>&, double t) {
        const double R = R0 + (R1 - R0) * ramp(t, 0.4, dur - 0.4);
        const double I = emf / (R + r);
        return std::vector<double>{R, I, emf - I * r};
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {{"emf", p.emf}, {"r", p.r},
                      {"Ikz", p.emf / p.r}};
    meta.fields = {
        {"emf", "ЭДС источника ε", "В", 3, 24, 1, p.emf},
        {"r", "внутреннее сопротивление r", "Ом", 0.2, 4, 0.1, p.r},
        {"duration", "длительность (R растёт)", "с", 5, 10, 0.5,
         p.duration},
    };
    return meta;
}

// ============ Источники: ε₁+ε₂ и ε₁−ε₂ ============
// Подсцены (выбор слева): (0) один источник ε₁; (1) второй
// ПОДКЛЮЧЁН СОГЛАСОВАННО — ЭДС складываются ε = ε₁+ε₂, внутренние
// тоже: r = r₁+r₂ = 2r; (2) второй ПЕРЕВЕРНУТ (встречно):
// ε = ε₁−ε₂, но r всё ещё 2r. Ток I = ε_экв/(R + r_экв).
SceneMeta buildDcBatteries(World& w, const DcBatteriesParams& p) {
    SceneMeta meta;
    meta.id = "dc_batteries";
    meta.section = "dc";
    meta.title = "Источники: ε₁±ε₂";
    char sub[280];
    const double phE = p.phase == 1 ? p.emf1 + p.emf2
                    : p.phase == 2 ? p.emf1 - p.emf2 : p.emf1;
    const double phR = p.phase == 0 ? p.rr : 2 * p.rr;
    std::snprintf(sub, sizeof(sub),
                  "ε₁ = %.0f В, ε₂ = %.0f В, r₁ = r₂ = %.1f Ом, R = "
                  "%.0f Ом · ε_экв = %.0f В, r_экв = %.1f Ом → "
                  "I = ε_экв/(R+r_экв) = %.2f А",
                  p.emf1, p.emf2, p.rr, p.R, phE, phR,
                  phE / (p.R + phR));
    meta.subtitle = sub;
    meta.notes = "Соединение источников: согласованно (плюс к минусу) "
                 "— ЭДС СКЛАДЫВАЮТСЯ: ε = ε₁+ε₂, внутренние "
                 "сопротивления тоже: r = r₁+r₂. Встречно — ЭДС "
                 "ВЫЧИТАЮТСЯ: ε = ε₁−ε₂ ( кто сильнее, тот и «толкает» "
                 "ток в свою сторону), но r всё равно 2r — по цепи "
                 "идут оба. Смотри фазы на канве: батарея 2 "
                 "подключается, потом переворачивается; стрелка "
                 "амперметра: вверх → ещё выше → вниз.";
    meta.theory = "Несколько ЭДС последовательно: при включении в "
                  "одном направлении ε = ε₁ + ε₂ + …, r = r₁ + r₂ + …; "
                  "при разных направлениях ЭДС вычитаются: ε = ε₁ − ε₂ "
                  "(r всё равно складывается — оба источника в цепи). "
                  "Параллельное соединение одинаковых источников: "
                  "1/r = 1/r₁ + 1/r₂ — внутреннее сопротивление "
                  "падает, ЭДС та же. Сторонние силы — силы "
                  "неэлектростатического происхождения, действующие "
                  "на носители со стороны источника; их работа на "
                  "единицу заряда и есть ЭДС: ε = A_ст/q.";
    meta.formulas = {
        {"ε = ε₁ + ε₂", "согласованно (в одном направлении)"},
        {"ε = ε₁ − ε₂", "встречно (ЭДС вычитаются)"},
        {"r = r₁ + r₂", "внутренние — всегда складываются"},
        {"ε = A_ст/q", "работа сторонних сил"},
    };
    meta.integrator = "модель (точные формулы в каналах)";
    meta.dt = 1.0 / 60.0;
    meta.duration = p.duration;
    meta.sampleEvery = 1;
    addViewBox(w, meta);
    const double e1 = p.emf1, e2 = p.emf2, R = p.R, rr = p.rr;
    meta.frameLabels = {"emf", "I", "Ukl"};
    meta.frameValues = [e1, e2, R, rr, ph = double(p.phase)](
                           const std::vector<Body>&, double) {
        double e, rIn;
        if (ph == 1.0) { e = e1 + e2; rIn = 2 * rr; }  // согласованно
        else if (ph == 2.0) { e = e1 - e2; rIn = 2 * rr; }  // встречно
        else { e = e1; rIn = rr; }                     // одна батарея
        const double I = e / (R + rIn);
        return std::vector<double>{e, I, e - I * rIn};
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {{"phase", double(p.phase)}, {"emf1", p.emf1},
                      {"emf2", p.emf2}, {"R", p.R}, {"rr", p.rr}};
    meta.fields = {
        {"phase", "подсцена", "", 0, 2, 1, double(p.phase),
         {"одна батарея: ε₁", "две согласованно: ε₁+ε₂",
          "две встречно: ε₁−ε₂"}},
        {"emf1", "ЭДС первого ε₁", "В", 2, 18, 1, p.emf1},
        {"emf2", "ЭДС второго ε₂", "В", 1, 9, 0.5, p.emf2},
        {"rr", "внутреннее r каждого источника", "Ом", 0.1, 2, 0.1,
         p.rr},
        {"R", "нагрузка R", "Ом", 2, 12, 0.5, p.R},
        {"duration", "длительность прогона", "с", 4, 12, 0.5,
         p.duration},
    };
    return meta;
}

// ============ Джоуль–Ленц: Q = I²Rt и R = R₀(1+αΔT) ============
// Спираль греется током: Q = ∫I²Rdt накапливается, температура
// растёт (с остыванием по Ньютону), а сопротивление металла растёт
// с температурой: R = R₀(1+αΔT) — поэтому ток НЕМНОГО падает.
// Состояние (T, Q) интегрируется при сборке сцены мелким шагом.
SceneMeta buildDcJoule(World& w, const DcJouleParams& p) {
    // Таблица T(t), Q(t): шаг 1/240 с, полу-неявный Эйлер
    const double dtT = 1.0 / 240.0;
    const int N = static_cast<int>(p.duration / dtT) + 1;
    std::vector<double> T(N), Q(N);
    T[0] = 20.0;
    Q[0] = 0.0;
    const double cM = 0.35, cool = 0.01;   // Дж/К, Вт/К
    const double dur = p.duration;
    for (int k = 0; k + 1 < N; ++k) {
        const double Rk = p.R0 * (1.0 + p.alpha * (T[k] - 20.0));
        const double Pk = p.U * p.U / Rk;
        T[k + 1] = T[k] + dtT * (Pk - cool * (T[k] - 20.0)) / cM;
        Q[k + 1] = Q[k] + dtT * Pk;
    }
    const double Qmax = p.U * p.U / p.R0 * p.duration;
    SceneMeta meta;
    meta.id = "dc_joule";
    meta.section = "dc";
    meta.title = "Джоуль–Ленц: I²Rt";
    char sub[260];
    std::snprintf(sub, sizeof(sub),
                  "U = %.0f В, R₀ = %.0f Ом (20 °C), α = %.4f 1/К · "
                  "нагрев: %.0f → %.0f °C · Q = ∫I²Rdt ≈ %.1f Дж "
                  "(максимум U²t/R₀ = %.1f Дж)",
                  p.U, p.R0, p.alpha, T[0], T[N - 1], Q[N - 1], Qmax);
    meta.subtitle = sub;
    meta.notes = "Ток греет проводник: Q = I²RΔt = IUΔt = U²RΔt/R — "
                 "работа тока целиком в тепло (закон Джоуля–Ленца). "
                 "Спираль раскаляется (цвет = температура!), "
                 "термометр ползёт, Q накапливается. И тонкость: у "
                 "металла R РАСТЁТ с температурой: R = R₀(1+αΔT) — "
                 "смотри, ток чуть-чуть ПАДАЕТ по мере нагрева, а Q "
                 "растёт чуть медленнее прямой U²t/R₀ (пунктир).";
    meta.theory = "Закон Джоуля–Ленца: при протекании тока "
                  "проводник нагревается, выделившееся тепло Q = A = "
                  "I²RΔt = IUΔt = (U²/R)Δt. Мощность тока: P = A/Δt = "
                  "IU = U²/R = I²R. Сопротивление металлов растёт с "
                  "температурой: R = R₀(1 + αΔT), α ≈ 0.004 1/К у "
                  "вольфрама/меди — нить лампы при 2500 °C имеет "
                  "сопротивление в ~10 раз больше, чем холодная.";
    meta.formulas = {
        {"Q = I²RΔt", "закон Джоуля–Ленца"},
        {"P = IU = I²R = U²/R", "мощность тока"},
        {"R = R₀(1 + αΔT)", "металлы: R растёт с T"},
    };
    meta.integrator = "модель (интегрирование при сборке, шаг 1/240)";
    meta.dt = 1.0 / 60.0;
    meta.duration = dur;
    meta.sampleEvery = 1;
    addViewBox(w, meta);
    const double U = p.U, R0 = p.R0, al = p.alpha;
    auto stateAt = [T, Q, dtT, N](double t) {
        int k = static_cast<int>(t / dtT + 0.5);
        if (k < 0) k = 0;
        if (k >= N) k = N - 1;
        return std::pair<double, double>{T[k], Q[k]};
    };
    meta.frameLabels = {"T", "I", "R", "Q"};
    meta.frameValues = [U, R0, al, stateAt](const std::vector<Body>&,
                                            double t) {
        const auto [T, Q] = stateAt(t);
        const double R = R0 * (1.0 + al * (T - 20.0));
        return std::vector<double>{T, U / R, R, Q};
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {{"R0", p.R0}, {"alpha", p.alpha},
                      {"Qmax", Qmax}, {"U", p.U}};
    meta.fields = {
        {"U", "напряжение U", "В", 2, 12, 1, p.U},
        {"R0", "сопротивление R₀ при 20 °C", "Ом", 5, 30, 1, p.R0},
        {"alpha", "температурный коэффициент α", "1/К", 0.001,
         0.006, 0.0005, p.alpha},
        {"duration", "длительность нагрева", "с", 5, 12, 0.5,
         p.duration},
    };
    return meta;
}

// ============ Энергобаланс цепи: P, P_max, η ============
// Реостат R идёт через r: полезная мощность P = ε²R/(R+r)² —
// КОЛОКОЛ с максимумом ε²/4r ровно при R = r (согласование!).
// Потери внутри источника P_пот = I²r, полная P_полн = Iε,
// КПД η = R/(R+r) → 1 при R → ∞ (но тогда P → 0).
SceneMeta buildDcBalance(World& w, const DcBalanceParams& p) {
    const double R0 = 0.4, R1 = 4.0;
    const double Pmax = p.emf * p.emf / (4.0 * p.r);
    SceneMeta meta;
    meta.id = "dc_balance";
    meta.section = "dc";
    meta.title = "Энергобаланс: P и η";
    char sub[260];
    std::snprintf(sub, sizeof(sub),
                  "ε = %.0f В, r = %.1f Ом · R: 0.4 → 4 Ом (через "
                  "r = %.1f) · P_пол = ε²R/(R+r)² — максимум ε²/4r = "
                  "%.1f Вт при R = r · η = R/(R+r)",
                  p.emf, p.r, p.r, Pmax);
    meta.subtitle = sub;
    meta.notes = "Куда уходит энергия источника? Полезная мощность "
                 "во внешней цепи P = I²R = ε²R/(R+r)² — КОЛОКОЛ: "
                 "при R → 0 ток большой, но напряжение нулевое "
                 "(мощность мала); при R → ∞ напряжение равно ε, но "
                 "ток нулевой. Максимум — при R = r: P_max = ε²/4r "
                 "(согласование сопротивлений). Потери внутри "
                 "источника P_пот = I²r — наоборот, убывают. КПД "
                 "η = R/(R+r) растёт, но в максимуме мощности η = "
                 "всего 50%: половина энергии греет сам источник!";
    meta.theory = "Энергобаланс замкнутой цепи: P_полезн = P_внеш = "
                  "I²R = ε²R/(R+r)²; P_потери = P_внутр = I²r; "
                  "P_полн = P_внеш + P_внутр = Iε = ε²/(R+r). "
                  "Максимум полезной мощности — при R = r: P_max = "
                  "ε²/4r (равенство мощностей при двух разных R: "
                  "r = √(R₁R₂)). КПД источника η = P_полезн/P_полн = "
                  "R/(R+r) — при большой нагрузке КПД высокий, но "
                  "мощность мала: мощность и КПД — разные вещи.";
    meta.formulas = {
        {"P = ε²R/(R+r)²", "полезная мощность (колокол)"},
        {"P_max = ε²/4r", "максимум при R = r"},
        {"P_пот = I²r", "потери внутри источника"},
        {"η = R/(R+r)", "КПД источника"},
    };
    meta.integrator = "модель (точные формулы в каналах)";
    meta.dt = 1.0 / 60.0;
    meta.duration = p.duration;
    meta.sampleEvery = 1;
    addViewBox(w, meta);
    const double emf = p.emf, r = p.r, dur = p.duration;
    meta.frameLabels = {"R", "P", "Ppot", "Pfull", "eta"};
    meta.frameValues = [emf, r, dur, R0, R1](
                           const std::vector<Body>&, double t) {
        const double R = R0 + (R1 - R0) * ramp(t, 0.4, dur - 0.4);
        const double I = emf / (R + r);
        return std::vector<double>{R, I * I * R, I * I * r,
                                  I * emf, R / (R + r)};
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {{"Pmax", Pmax}, {"r", p.r}, {"emf", p.emf}};
    meta.fields = {
        {"emf", "ЭДС источника ε", "В", 4, 18, 1, p.emf},
        {"r", "внутреннее сопротивление r", "Ом", 0.5, 4, 0.25, p.r},
        {"duration", "длительность (R растёт)", "с", 6, 12, 0.5,
         p.duration},
    };
    return meta;
}

// ============ Электролиз: m = kIt ============
// Ванна с раствором: ионы несут вещество к электродам. Катод
// обрастает металлом ЛИНЕЙНО по времени: m = kIt (закон Фарадея,
// k — электрохимический эквивалент вещества).
SceneMeta buildDcElectrolysis(World& w, const DcElectrolysisParams& p) {
    SceneMeta meta;
    meta.id = "dc_electrolysis";
    meta.section = "dc";
    meta.title = "Электролиз: m = kIt";
    char sub[240];
    std::snprintf(sub, sizeof(sub),
                  "медь: k = %.2f мг/Кл · I = %.1f А · за %.0f с: "
                  "m = kIt = %.1f мг — линейно по времени",
                  p.k, p.I, p.duration, p.k * p.I * p.duration);
    meta.subtitle = sub;
    meta.notes = "В электролите ток несёт ВЕЩЕСТВО: катионы (синие "
                 "шарики) идут к КАТОДУ (минус), анионы (оранжевые) "
                 "— к АНОДУ (плюс). На катоде металл осаждается: m = "
                 "kIt — масса растёт ЛИНЕЙНО (прямая на панели "
                 "через ноль). k — электрохимический эквивалент: у "
                 "меди 0.33 мг/Кл (одновалентной — вдвое больше). "
                 "Электролиз — рафинирование меди, гальваника.";
    meta.theory = "Электролиз — выделение вещества на электродах "
                  "при прохождении тока через электролит (проводящую "
                  "среду с переносом вещества; диссоциация — распад "
                  "молекул на ионы). Закон Фарадея (1833): m = kQ = "
                  "kIt, где k = M/(enN_A) — электрохимический "
                  "эквивалент (M — молярная масса, n — валентность), "
                  "F = eN_A ≈ 96500 Кл/моль — постоянная Фарадея. "
                  "На аноде окисляются анионы, на катоде "
                  "восстанавливаются катионы.";
    meta.formulas = {
        {"m = kQ = kIt", "закон Фарадея для электролиза"},
        {"k = M/(enN_A)", "электрохимический эквивалент"},
        {"F = eN_A ≈ 96500 Кл/моль", "постоянная Фарадея"},
    };
    meta.integrator = "модель (точные формулы в каналах)";
    meta.dt = 1.0 / 60.0;
    meta.duration = p.duration;
    meta.sampleEvery = 1;
    addViewBox(w, meta);
    const double k = p.k, I = p.I;
    // каналы: m = kIt (мг) и прошедший заряд q = It (Кл): m = k·q —
    // закон Фарадея через заряд
    meta.frameLabels = {"m", "q"};
    meta.frameValues = [k, I](const std::vector<Body>&, double t) {
        return std::vector<double>{k * I * t, I * t};
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {{"k", p.k}, {"I", p.I}};
    meta.fields = {
        {"k", "электрохимический эквивалент k", "мг/Кл", 0.11,
         1.04, 0.01, p.k},
        {"I", "ток электролиза I", "А", 0.5, 4, 0.25, p.I},
        {"duration", "длительность", "с", 6, 12, 0.5, p.duration},
    };
    return meta;
}

// ============ Ток в газах: ионизация и рекомбинация ============
// Подсцены (выбор слева): «ионизатор включён» — пары рождаются β,
// поле собирает ионы (вынос n/τ), рекомбинация γn²: dn/dt =
// β − n/τ − γn² → ПЛАТО; «выключен» — старт с плато и спад:
// без ионизатора разряд гаснет (несамостоятельный!).
SceneMeta buildDcGas(World& w, const DcGasParams& p) {
    // стационарная точка при ON: β = n/τ + γn² (положит. корень)
    const double nPlateau =
        (std::sqrt(1.0 / (p.tau * p.tau) + 4.0 * p.gam * p.beta) -
         1.0 / p.tau) / (2.0 * p.gam);
    // Таблица n(t): полу-неявная схема (γ-член по старому n).
    // ON: рост от 0 к плато. OFF: старт с плато, спад к 0.
    const double dtT = 1.0 / 240.0;
    const int N = static_cast<int>(p.duration / dtT) + 1;
    std::vector<double> n(N);
    n[0] = p.phase == 1 ? nPlateau : 0.0;
    const double src = p.phase == 1 ? 0.0 : p.beta;
    for (int k = 0; k + 1 < N; ++k)
        n[k + 1] = (n[k] + dtT * src) /
                   (1.0 + dtT / p.tau + dtT * p.gam * n[k]);
    SceneMeta meta;
    meta.id = "dc_gas";
    meta.section = "dc";
    meta.title = "Ток в газах";
    char sub[260];
    std::snprintf(sub, sizeof(sub),
                  p.phase == 1
                      ? "ионизатор ВЫКЛЮЧЕН: старт с плато %.0f пар — "
                        "спад: разряд НЕсамостоятельный"
                      : "ионизатор β = %.0f пар/с, вынос n/τ (τ = %.1f с)"
                        ", рекомбинация γn² (γ = %.3f) → плато %.0f пар",
                  p.beta, p.tau, p.gam, nPlateau);
    meta.subtitle = sub;
    meta.notes = "Газ — изолятор, пока нет ионов: ионизатор (УФ, "
                 "рентген, нагрев) ОТРЫВАЕТ электроны от атомов — "
                 "пары ион+электрон. Поле разводит их к электродам — "
                 "ток! Но пары гибнут рекомбинацией (ион + электрон "
                 "→ атом). Подсцена «включён»: рост → ПЛАТО, где "
                 "рождение = убыль: β = n/τ + γn². Подсцена "
                 "«выключен»: старт с плато — ток спадает: разряд "
                 "НЕсамостоятельный (живёт только при внешнем "
                 "ионизаторе).";
    meta.theory = "Ионизация — отрыв электрона от атома (источник: "
                  "высокая температура, УФ, рентген); рекомбинация — "
                  "обратный процесс. Ток в газе с внешним ионизатором "
                  "— несамостоятельный: без ионизатора гаснет. "
                  "Самостоятельный разряд (искра, молния) — когда "
                  "удары электронов сами ионизируют атомы (лавина) — "
                  "это за рамками модели. Баланс концентрации пар: "
                  "dn/dt = β − n/τ − γn², стационар: β = n/τ + γn².";
    meta.formulas = {
        {"dn/dt = β − n/τ − γn²", "баланс пар ионизации"},
        {"β = n/τ + γn²", "плато (стационар)"},
        {"I = n/τ", "ток выноса на электроды"},
    };
    meta.integrator = "модель (интегрирование при сборке, шаг 1/240)";
    meta.dt = 1.0 / 60.0;
    meta.duration = p.duration;
    meta.sampleEvery = 1;
    addViewBox(w, meta);
    const double tau = p.tau;
    meta.frameLabels = {"n", "I"};
    meta.frameValues = [n, tau, dtT, N](const std::vector<Body>&,
                                        double t) {
        int k = static_cast<int>(t / dtT + 0.5);
        if (k < 0) k = 0;
        if (k >= N) k = N - 1;
        return std::vector<double>{n[k], n[k] / tau};
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {{"phase", double(p.phase)}, {"tau", p.tau},
                      {"beta", p.beta}, {"gam", p.gam}};
    meta.fields = {
        {"phase", "подсцена (ионизатор)", "", 0, 1, 1,
         double(p.phase),
         {"включён: рост → плато", "выключен: разряд гаснет"}},
        {"beta", "мощность ионизатора β", "пар/с", 10, 100, 5,
         p.beta},
        {"tau", "время выноса τ", "с", 0.4, 2, 0.1, p.tau},
        {"gam", "рекомбинация γ", "", 0.002, 0.03, 0.002, p.gam},
        {"duration", "длительность прогона", "с", 4, 10, 0.5,
         p.duration},
    };
    return meta;
}

// ============ Вакуумный диод: термоэлектронная эмиссия ============
// Подсцены (выбор слева): (0) холодный катод — носителей нет,
// I ≈ 0 при любом напряжении; (1) накал — термоэлектронная эмиссия
// (Ричардсон): электроны вырываются из горячего катода, ток
// вырастает до насыщения; (2) реверс полярности — поле запирает:
// I = 0.
SceneMeta buildDcVacuum(World& w, const DcVacuumParams& p) {
    const double Ua = 100.0, Th = 2400.0, Tc = 300.0,
                 Tspan = 2100.0, Th0 = 400.0;
    SceneMeta meta;
    meta.id = "dc_vacuum";
    meta.section = "dc";
    meta.title = "Вакуумный диод";
    char sub[250];
    std::snprintf(sub, sizeof(sub),
                  "Uₐ = %.0f В · %s",
                  Ua,
                  p.phase == 0
                      ? "холодный катод: эмиссии нет, I ≈ 0 при любом U"
                  : p.phase == 1
                      ? "накал до 2400 К: эмиссия → ток насыщения"
                      : "реверс батареи: поле запирает — I = 0 (диод!)");
    meta.subtitle = sub;
    meta.notes = "В вакууме столкновений нет — ток возможен только "
                 "из-за ЭМИССИИ электронов с катода. Фаза 1: катод "
                 "холодный — электронам не хватает энергии, I ≈ 0 "
                 "(вольт-амперная «пробка»). Фаза 2: катод "
                 "раскаляется — термоэлектронная эмиссия: электронам "
                 "тепловая энергия позволяет ВЫРВАТЬСЯ (Ричардсон: "
                 "резкая экспонента от T) — ток вырастает до "
                 "насыщения. Фаза 3: батарею ПЕРЕВЕРНУЛИ — поле "
                 "втягивает электроны обратно: I = 0. Диод!";
    meta.theory = "Вакуум — разрежение, при котором пробег молекулы "
                  "длиннее сосуда: столкновений нет, ток в вакууме — "
                  "только за счёт эмиссии носителей. Термоэлектронная "
                  "эмиссия — испускание электронов нагретыми телами "
                  "(формула Ричардсона—Дэшмана: j ~ T²·exp(−W/kT) — "
                  "резкая зависимость от работы выхода W). При "
                  "реверсе анодного напряжения поле возвращает "
                  "электроны к катоду: обратный ток через вакуумный "
                  "диод не идёт — односторонняя проводимость.";
    meta.formulas = {
        {"j ~ T²·exp(−W/kT)", "Ричардсон—Дэшман: эмиссия"},
        {"I_нас = все эмитированные", "ток насыщения"},
        {"Uₐ < 0 → I = 0", "запирание обратным полем"},
    };
    meta.integrator = "модель (точные формулы в каналах)";
    meta.dt = 1.0 / 60.0;
    meta.duration = p.duration;
    meta.sampleEvery = 1;
    addViewBox(w, meta);
    const double In = p.In;
    meta.frameLabels = {"T", "Ua", "I"};
    meta.frameValues = [In, Ua, Th, Tc, Tspan, Th0,
                        ph = double(p.phase)](
                           const std::vector<Body>&, double t) {
        double T = Tc, U = Ua, I = 0.0;
        if (ph == 1.0) {                 // накал с t = 0
            T = Tc + Tspan * (1.0 - std::exp(-t / 1.2));
            I = In * std::exp(-((Th - T) / Th0) * ((Th - T) / Th0));
        } else if (ph == 2.0) {           // горячий, но поле встречное
            T = Th;
            U = -Ua;
            I = 0.0;
        }
        // ph == 0: катод холодный — T = 300 К, эмиссии нет (I ≈ 1e−12)
        if (ph == 0.0)
            I = In * std::exp(-((Th - T) / Th0) * ((Th - T) / Th0));
        return std::vector<double>{T, U, I};
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {{"phase", double(p.phase)}, {"In", p.In},
                      {"Ua", Ua}, {"Th", Th}};
    meta.fields = {
        {"phase", "подсцена", "", 0, 2, 1, double(p.phase),
         {"холодный катод: I ≈ 0", "накал: эмиссия → насыщение",
          "реверс полярности: запирание"}},
        {"In", "ток насыщения I_нас", "А", 0.5, 4, 0.25, p.In},
        {"duration", "длительность прогона", "с", 4, 12, 0.5,
         p.duration},
    };
    return meta;
}

// ============ Приборы: вольтметр и его R_V ============
// Вольтметр подключается ПАРАЛЛЕЛЬНО измеряемому участку и САМ
// становится ветвью цепи. Три фазы: R_V = R/10 (плохой — шунтирует:
// U_изм сильно меньше правды), R_V = R, R_V = 1 МОм (почти не
// влияет: U_изм → U_ист). Амперметр последовательно с R_A.
SceneMeta buildDcMeters(World& w, const DcMetersParams& p) {
    SceneMeta meta;
    meta.id = "dc_meters";
    meta.section = "dc";
    meta.title = "Вольтметр и R_V";
    const double Rpar1 = p.R * (p.R / 10.0) / (p.R + p.R / 10.0);
    char sub[280];
    std::snprintf(sub, sizeof(sub),
                  "U = %.0f В, R = %.0f Ом, амперметр R_A = %.0f Ом · "
                  "R_V: R/10 = %.0f → R = %.0f → 1 МОм · U_изм: "
                  "%.2f → … → U_ист = %.2f В",
                  p.U, p.R, p.RA, p.R / 10.0, p.R,
                  p.U * Rpar1 / (p.RA + Rpar1),
                  p.U * p.R / (p.RA + p.R));
    meta.subtitle = sub;
    meta.notes = "Прибор — ЧАСТЬ цепи: идеальный вольтметр имеет "
                 "R_V → ∞ (не ответвляет ток), идеальный амперметр — "
                 "R_A → 0. Реальный вольтметр с малым R_V ПОДКЛЮЧАЕТСЯ "
                 "параллельно R и ШУНТИРУЕТ его: ток идёт через "
                 "вольтметр, общее сопротивление падает, напряжение "
                 "на участке ПАДАЕТ — прибор «врёт» вниз (фаза 1: "
                 "ошибка ~50%!). Хороший прибор (R_V = 1 МОм) почти "
                 "не влияет: U_изм = U_ист. Амперметр включён "
                 "последовательно — его R_A добавляется в цепь.";
    meta.theory = "Вольтметр измеряет разность потенциалов, "
                  "включается ПАРАЛЛЕЛЬНО участку; его собственное "
                  "сопротивление должно быть БОЛЬШИМ (R_V → ∞), иначе "
                  "он ответвляет ток и меняет режим цепи. Амперметр "
                  "измеряет ток, включается ПОСЛЕДОВАТЕЛЬНО; его "
                  "сопротивление должно быть маленьким (R_A → 0). "
                  "Ошибка измерения зависит от отношения R_V к "
                  "сопротивлению участка: при R_V ~ R прибор "
                  "искажает показания в разы.";
    meta.formulas = {
        {"R_V → ∞", "идеальный вольтметр (параллельно)"},
        {"R_A → 0", "идеальный амперметр (последовательно)"},
        {"U_изм = U·R∥/(R_A+R∥)", "реальная цепь с прибором"},
    };
    meta.integrator = "модель (точные формулы в каналах)";
    meta.dt = 1.0 / 60.0;
    meta.duration = p.duration;
    meta.sampleEvery = 1;
    addViewBox(w, meta);
    const double U = p.U, R = p.R, RA = p.RA;
    const double Uist = U * R / (RA + R);
    meta.frameLabels = {"Uizm", "Uist", "err"};
    meta.frameValues = [U, R, RA, Uist,
                        ph = double(p.phase)](
                           const std::vector<Body>&, double) {
        const double RV = ph == 0.0 ? R / 10.0
                        : ph == 1.0 ? R : 1.0e6;
        const double Rpar = R * RV / (R + RV);
        const double Uizm = U * Rpar / (RA + Rpar);
        return std::vector<double>{Uizm, Uist,
                                   (Uist - Uizm) / Uist * 100.0};
    };
    meta.totalEnergy = [](const std::vector<Body>&) { return 0.0; };
    meta.hudValues = {{"phase", double(p.phase)}, {"R", p.R},
                      {"RA", p.RA}, {"U", p.U}};
    meta.fields = {
        {"phase", "подсцена (прибор)", "", 0, 2, 1, double(p.phase),
         {"R_V = R/10 (шунтирует)", "R_V = R (посредственный)",
          "R_V = 1 МОм (почти идеален)"}},
        {"U", "напряжение источника U", "В", 3, 24, 1, p.U},
        {"R", "сопротивление участка R", "Ом", 20, 300, 10, p.R},
        {"RA", "амперметр R_A", "Ом", 1, 30, 1, p.RA},
        {"duration", "длительность прогона", "с", 4, 9, 0.5,
         p.duration},
    };
    return meta;
}

// ============ Параметры из формы (едиицы UI → СИ) ============

DcCurrentParams makeDcCurrentParams(
    const std::map<std::string, double>& in) {
    DcCurrentParams p;
    p.phase = (int)get(in, "phase", p.phase);
    p.I1 = get(in, "I1", p.I1);
    p.I2 = get(in, "I2", p.I2);
    p.t1 = get(in, "t1", p.t1);
    p.duration = get(in, "duration", p.duration);
    return p;
}
DcDensityParams makeDcDensityParams(
    const std::map<std::string, double>& in) {
    DcDensityParams p;
    p.n = get(in, "n", p.n);
    p.S = get(in, "S", p.S * 1e6) * 1e-6;   // мм² → м²
    p.duration = get(in, "duration", p.duration);
    return p;
}
DcResistanceParams makeDcResistanceParams(
    const std::map<std::string, double>& in) {
    DcResistanceParams p;
    p.rho = get(in, "rho", p.rho * 1e6) * 1e-6;  // мкОм·м → Ом·м
    p.S = get(in, "S", p.S * 1e6) * 1e-6;
    p.U = get(in, "U", p.U);
    p.duration = get(in, "duration", p.duration);
    return p;
}
DcOhmParams makeDcOhmParams(
    const std::map<std::string, double>& in) {
    DcOhmParams p;
    p.R = get(in, "R", p.R);
    p.Rd = get(in, "Rd", p.Rd);
    p.mode = get(in, "mode", p.mode);
    p.duration = get(in, "duration", p.duration);
    return p;
}
DcSeriesParams makeDcSeriesParams(
    const std::map<std::string, double>& in) {
    DcSeriesParams p;
    p.U = get(in, "U", p.U);
    p.R1 = get(in, "R1", p.R1);
    p.R2max = get(in, "R2max", p.R2max);
    p.duration = get(in, "duration", p.duration);
    return p;
}
DcParallelParams makeDcParallelParams(
    const std::map<std::string, double>& in) {
    DcParallelParams p;
    p.U = get(in, "U", p.U);
    p.R1 = get(in, "R1", p.R1);
    p.R2min = get(in, "R2min", p.R2min);
    p.R2max = get(in, "R2max", p.R2max);
    p.duration = get(in, "duration", p.duration);
    return p;
}
DcFullParams makeDcFullParams(
    const std::map<std::string, double>& in) {
    DcFullParams p;
    p.emf = get(in, "emf", p.emf);
    p.r = get(in, "r", p.r);
    p.duration = get(in, "duration", p.duration);
    return p;
}
DcBatteriesParams makeDcBatteriesParams(
    const std::map<std::string, double>& in) {
    DcBatteriesParams p;
    p.phase = (int)get(in, "phase", p.phase);
    p.emf1 = get(in, "emf1", p.emf1);
    p.emf2 = get(in, "emf2", p.emf2);
    p.rr = get(in, "rr", p.rr);
    p.R = get(in, "R", p.R);
    p.duration = get(in, "duration", p.duration);
    return p;
}
DcJouleParams makeDcJouleParams(
    const std::map<std::string, double>& in) {
    DcJouleParams p;
    p.U = get(in, "U", p.U);
    p.R0 = get(in, "R0", p.R0);
    p.alpha = get(in, "alpha", p.alpha);
    p.duration = get(in, "duration", p.duration);
    return p;
}
DcBalanceParams makeDcBalanceParams(
    const std::map<std::string, double>& in) {
    DcBalanceParams p;
    p.emf = get(in, "emf", p.emf);
    p.r = get(in, "r", p.r);
    p.duration = get(in, "duration", p.duration);
    return p;
}
DcElectrolysisParams makeDcElectrolysisParams(
    const std::map<std::string, double>& in) {
    DcElectrolysisParams p;
    p.k = get(in, "k", p.k);
    p.I = get(in, "I", p.I);
    p.duration = get(in, "duration", p.duration);
    return p;
}
DcGasParams makeDcGasParams(
    const std::map<std::string, double>& in) {
    DcGasParams p;
    p.phase = (int)get(in, "phase", p.phase);
    p.beta = get(in, "beta", p.beta);
    p.tau = get(in, "tau", p.tau);
    p.gam = get(in, "gam", p.gam);
    p.duration = get(in, "duration", p.duration);
    return p;
}
DcVacuumParams makeDcVacuumParams(
    const std::map<std::string, double>& in) {
    DcVacuumParams p;
    p.phase = (int)get(in, "phase", p.phase);
    p.In = get(in, "In", p.In);
    p.duration = get(in, "duration", p.duration);
    return p;
}
DcMetersParams makeDcMetersParams(
    const std::map<std::string, double>& in) {
    DcMetersParams p;
    p.phase = (int)get(in, "phase", p.phase);
    p.U = get(in, "U", p.U);
    p.R = get(in, "R", p.R);
    p.RA = get(in, "RA", p.RA);
    p.duration = get(in, "duration", p.duration);
    return p;
}

} // namespace phys::scenes

