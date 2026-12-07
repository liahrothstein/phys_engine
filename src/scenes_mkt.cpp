// phys_engine: сборки сцен раздела «МКТ газа» — газ из ШАРОВ (просьба
// пользователя: молекулы — шарики, вещество НЕ конкретизируется; принцип
// тот же, что в остальных разделах — всё из теории симулируется).
// Раздел по конспекту educon.by «Молекулярная физика»: принцип давления
// газа (удары молекул о стенку → импульс → сила → давление), основное
// уравнение МКТ p = (1/3)m₀n⟨v²⟩, температура и средняя энергия
// ⟨E⟩ = (3/2)kT, v_кв = √(3kT/m₀), изопроцессы (Бойль–Мариотт,
// Гей-Люссак, Шарль) и закон Дальтона p = p₁ + p₂.
//
// МОДЕЛЬНЫЙ масштаб (для наглядности, одинаков во всех сценах):
//   коробка 4×2.25 м на 1 м глубины (V до 9 м³, S стенки = 2.25 м²);
//   «молекула» — шар r = 0.11 м, m₀ = 0.2 кг (у Дальтона тяжёлая 2m₀);
//   модельная «постоянная Больцмана» k = 4 мДж/К: T = 300 K даёт
//   v_кв = √(3kT/m₀) ≈ 4.2 м/с — все формулы ТОЧНЫЕ, масштаб крупный.
//
// 2D-симуляция ↔ 3D-формулы: ⟨v²_3D⟩ = (3/2)·⟨v²_2D⟩ (равнораспределение
// по степеням свободы); тогда p = (1/3)m₀n⟨v²_3D⟩ = (1/2)m₀n⟨v²_2D⟩ —
// ровно то, что измеряет датчик стенки в плоской модели, а термостат
// держит ⟨v²_2D⟩ = 2kT/m₀. Давление измеряется «честно»: логируются
// импульсы ударов о ПРАВУЮ стенку (датчик), p = ΣΔp/(S·Δt_окна).
//
// Модель разреженного газа с УПРУГИМИ столкновениями молекул между
// собой (постулат МКТ: «взаимодействуют друг с другом» — виден на
// канве: шары скачут друг от друга). Столкновения пары сохраняют её
// суммарный импульс — поток к стенке не меняют, поэтому p = nkT
// остаётся верным. Шары мелкие относительно коробки (r/W ≈ 1.25%,
// занято ~4% площади): газ разреженный, вириальная добавка
// исключённого объёма ~8% — на панели скрыта флуктуациями окна
// измерения (при крупных шарах и занятой площади 19% она давала
// +50% — плотный газ, не школьная модель).
#include "phys/gas_sim.hpp"
#include "phys/scenes.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <memory>
#include <numbers>
#include <string>
#include <vector>

namespace phys::scenes {
namespace {

double get(const std::map<std::string, double>& in, const char* name,
           double def) {
    const auto it = in.find(name);
    return it == in.end() ? def : it->second;
}

double clampTo(const ParamField& f, double v) {
    return std::min(std::max(v, f.min), f.max);
}

// Поршень: последнее тело — грань (JS рисует тарелку по её x).
void addPiston(World& w, SceneMeta& meta) {
    Body p;
    p.setMass(0.0);
    p.radius = 0.05;
    w.addBody(p);
    meta.bodies.push_back({"поршень", 0.0, 0.05, true, kGrey, kGrey,
                           kGrey, false, "", 0.0});
}

} // namespace

// == Принцип давления газа: удары молекул о стенку ==
// Молекулы-шары летают в закрытой коробке, каждая упруго бьётся о
// стенки. ДАТЧИК правой стенки: каждый удар передаёт импульс
// 2m₀|vx|; по окну 1 с — средняя сила F̄ = ΣΔp/Δt и давление
// p = F̄/S. Панель: p по окну (флуктуирует — удары случайны) против
// теории p = (1/3)m₀n⟨v²⟩; накопительное среднее сходится к ней.
SceneMeta buildGasPressure(World& w, const GasPressureParams& p) {
    const int N = p.N;
    const double V = kBoxW * kBoxH * kDepth;
    const double n = (double)N / V;                       // м⁻³
    const double v2 = 2.0 * kBoltz * p.T / kMol;          // ⟨v²_2D⟩
    const double vKv = std::sqrt(3.0 * kBoltz * p.T / kMol);
    const double pT = n * kBoltz * p.T;                   // = nkT

    SceneMeta meta;
    auto sim = addMolecules(w, meta, N, 0, v2, v2, p.seed ? p.seed : 20261205u, kBoxW);
    sim->v2OfT = [v2](double, int) { return v2; };
    meta.stepHook = [sim](World& world, double t) {
        sim->step(world, 0, (int)world.count(), t, 1.0 / 240.0);
    };

    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "N = %d молекул в коробке 4×2.25×1 м (V = 9 м³, "
                  "n = %.1f 1/м³), T = %.0f К → v_кв = %.1f м/с; датчик "
                  "правой стенки: p = F̄/S, S = 2.25 м²; каждый удар — "
                  "импульс 2m₀|vx|; среднее по окну 1 с → p ≈ %.1f Па",
                  N, n, p.T, vKv, pT);
    meta.id = "gas_pressure";
    meta.section = "mkt";
    meta.title = "Принцип давления газа";
    meta.subtitle = sub;
    meta.notes = "Давление газа не «сила пружинки», а СТАТИСТИКА ударов: "
                 "отдельный удар краток и случаен, но за секунду их "
                 "десятки — средняя сила постоянна. Смотри, как давление "
                 "по окну 1 с флуктуирует, а накопительное среднее "
                 "сходится к теории nkT. Поменяй T (быстрее молекулы — "
                 "жёстче и чаще удары) или N (плотнее газ). Молекулы "
                 "сталкиваются и между собой — упруго (постулат МКТ): "
                 "столкновение пары сохраняет её суммарный импульс, "
                 "поток к стенке не меняется. Шары мелкие относительно "
                 "коробки (занято ~4% площади) — газ разреженный: "
                 "измерение сходится к p = nkT (добавка конечного "
                 "размера ~8% — меньше флуктуаций окна).";
    meta.theory = "Давление газа рождается ударами молекул о стенки "
                  "сосуда. Молекула массы m₀, летящая к стенке со "
                  "скоростью vx, отскакивает упруго и передаёт стенке "
                  "импульс Δp = 2m₀|vx|. Ударов в секунду z ~ (1/4)n⟨v⟩S "
                  "— пропорционально концентрации n и скорости. "
                  "Усреднение по ударам (молекул много, направления "
                  "хаотичны) даёт F̄ = ΣΔp/Δt и p = F̄/S. Статистическое "
                  "усреднение квадратов скоростей даёт основное "
                  "уравнение МКТ: p = (1/3)m₀n⟨v²⟩ = nkT — давление "
                  "пропорционально концентрации и средней энергии "
                  "молекул. Молекулы сталкиваются и между собой, но "
                  "эти удары упругие и сохраняют суммарный импульс "
                  "пары — на поток к стенке они не влияют (потому "
                  "формула идеального газа и работает). Флуктуации "
                  "давления заметны лишь потому, "
                  "что в модели всего десятки молекул (в 1 м³ воздуха "
                  "их ~10²⁵ — флуктуации ничтожны).";
    meta.formulas = {
        {"Δp = 2m₀|vx|", "импульс, передаваемый стенке за один удар"},
        {"p = F̄/S", "давление = средняя сила на единицу площади"},
        {"p = (1/3)m₀n⟨v²⟩", "основное уравнение МКТ идеального газа"},
        {"p = nkT", "та же формула через T (⟨E⟩ = (3/2)kT)"},
    };
    meta.integrator = "step-hook (кинетическая модель газа)";
    meta.dt = 1.0 / 240.0;
    meta.duration = p.duration;
    meta.sampleEvery = 8; // 30 к/с
    meta.hudValues = {
        {"N", (double)N}, {"T", p.T}, {"m0", kMol}, {"k", kBoltz},
        {"V", V}, {"S", sim->S}, {"vKv", vKv}, {"pT", pT},
        {"W", kBoxW}, {"H", kBoxH},
    };
    meta.fields = {
        {"N", "молекул N", "", 20, 70, 1, (double)N},
        {"T", "температура T", "К", 200, 600, 25, p.T},
        {"duration", "длительность (0 — авто)", "с", 0, 10, 0.5,
         p.duration},
    };
    meta.frameLabels = {"p_win", "p_theory", "p_avg", "n_hits"};
    meta.frameValues = [sim, V, N](const std::vector<Body>& bs, double t) {
        return std::vector<double>{
            sim->pWin(t, -1), pTheory(bs, 0, N, *sim, V),
            sim->pAvg(t, -1), (double)sim->nHits};
    };
    meta.totalEnergy = [N](const std::vector<Body>& bs) {
        double e = 0.0;
        for (int q = 0; q < N; ++q) {
            const Body& b = bs[q];
            e += 0.5 * b.mass *
                 (b.vel.x * b.vel.x + b.vel.y * b.vel.y);
        }
        return e;
    };
    return meta;
}

// == Основное уравнение МКТ: p = (1/3)m₀n⟨v²⟩ ==
// Прогон с РАЗГОНОМ: v_кв растёт линейно от v1 до v2 → ⟨v²⟩ и p растут
// квадратично (v ×2 → p ×4). Измерение (окно) ложится на теорию.
// Ползунок N: новый прогон с другой концентрацией → p ∝ n.
SceneMeta buildGasMktEq(World& w, const GasMktEqParams& p) {
    const int N = p.N;
    const double V = kBoxW * kBoxH * kDepth;
    const double n = (double)N / V;
    const double dur = p.duration;

    SceneMeta meta;
    auto sim = addMolecules(w, meta, N, 0, 2.0 * p.v1 * p.v1 / 3.0, 0.0,
                            p.seed ? p.seed : 20261206u, kBoxW);
    // ⟨v²_2D⟩ = (2/3)v_кв² — термостат ведёт по линейному рампу v_кв(t).
    sim->v2OfT = [v1 = p.v1, v2 = p.v2, dur](double t, int) {
        const double v = v1 + (v2 - v1) * std::min(t / dur, 1.0);
        return 2.0 * v * v / 3.0;
    };
    meta.stepHook = [sim](World& world, double t) {
        sim->step(world, 0, (int)world.count(), t, 1.0 / 240.0);
    };

    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "N = %d (n = %.1f 1/м³); разгон v_кв: %.1f → %.1f м/с "
                  "(линейно) → ⟨v²⟩ ×%.1f → p ×%.1f; измерение окна 1 с "
                  "ложится на p = (1/3)m₀n⟨v²⟩",
                  N, n, p.v1, p.v2, (p.v2 * p.v2) / (p.v1 * p.v1),
                  (p.v2 * p.v2) / (p.v1 * p.v1));
    meta.id = "gas_mkt_eq";
    meta.section = "mkt";
    meta.title = "Основное уравнение МКТ";
    meta.subtitle = sub;
    meta.notes = "Кривая p(t) — Вогнутая: скорость растёт линейно, а "
                 "давление — квадратично (удары и чаще, и сильнее). "
                 "Уменьши вдвое N на ползунке — вся кривая опустится "
                 "вдвое (p ∝ n). Синяя линия измерения гуляет вокруг "
                 "жёлтой теории — это статистика десятков молекул.";
    meta.theory = "Основное уравнение МКТ связывает макро (давление p) "
                  "с микро (масса m₀, концентрация n, средний квадрат "
                  "скорости ⟨v²⟩): p = (1/3)m₀n⟨v²⟩. Вывод — из ударов "
                  "о стенку: каждая молекула передаёт импульс "
                  "пропорционально своей скорости, число ударов — тоже "
                  "пропорционально скорости, отсюда v². Через среднюю "
                  "энергию ⟨E⟩ = (3/2)kT уравнение принимает вид "
                  "p = nkT. Следствия: давление растёт линейно по "
                  "концентрации и КВАДРАТИЧНО по скорости молекул.";
    meta.formulas = {
        {"p = (1/3)m₀n⟨v²⟩", "основное уравнение МКТ (идеальный газ)"},
        {"p = nkT", "эквивалент через температуру"},
        {"v_кв = √(3kT/m₀)", "среднеквадратичная скорость"},
        {"⟨E⟩ = (3/2)kT", "средняя кинетическая энергия молекулы"},
    };
    meta.integrator = "step-hook (кинетическая модель газа)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 8;
    meta.hudValues = {
        {"N", (double)N}, {"n", n}, {"m0", kMol}, {"k", kBoltz},
        {"v1", p.v1}, {"v2", p.v2}, {"V", V}, {"S", sim->S},
        {"W", kBoxW}, {"H", kBoxH},
    };
    meta.fields = {
        {"N", "молекул N", "", 16, 64, 2, (double)N},
        {"v1", "v_кв в начале", "м/с", 1.5, 3.5, 0.25, p.v1},
        {"v2", "v_кв в конце", "м/с", 3.5, 7.0, 0.25, p.v2},
        {"duration", "длительность (0 — авто)", "с", 0, 10, 0.5, dur},
    };
    meta.frameLabels = {"p_win", "p_theory", "v_kv"};
    meta.frameValues = [sim, V, N, v1 = p.v1, v2 = p.v2, dur]
                       (const std::vector<Body>& bs, double t) {
        const double v = v1 + (v2 - v1) * std::min(t / dur, 1.0);
        return std::vector<double>{
            sim->pWin(t, -1), pTheory(bs, 0, N, *sim, V), v};
    };
    meta.totalEnergy = [N](const std::vector<Body>& bs) {
        double e = 0.0;
        for (int q = 0; q < N; ++q) {
            const Body& b = bs[q];
            e += 0.5 * b.mass *
                 (b.vel.x * b.vel.x + b.vel.y * b.vel.y);
        }
        return e;
    };
    return meta;
}

// == Температура → скорость → давление ==
// Нагрев T1 → T2 (линейно): молекулы ускоряются, v_кв = √(3kT/m₀) ∝ √T,
// а давление p = nkT растёт ЛИНЕЙНО по T. Термометр на канве; панель:
// измерение против p_theory = nkT(t); подписи v_кв и ⟨E⟩ = (3/2)kT.
SceneMeta buildGasTemperature(World& w, const GasTemperatureParams& p) {
    const int N = p.N;
    const double V = kBoxW * kBoxH * kDepth;
    const double n = (double)N / V;
    const double dur = p.duration;
    const double vKv1 = std::sqrt(3.0 * kBoltz * p.T1 / kMol);
    const double vKv2 = std::sqrt(3.0 * kBoltz * p.T2 / kMol);

    SceneMeta meta;
    auto sim = addMolecules(w, meta, N, 0, 2.0 * kBoltz * p.T1 / kMol, 0.0,
                            p.seed ? p.seed : 20261207u, kBoxW);
    const auto TOfT = [T1 = p.T1, T2 = p.T2, dur](double t) {
        return T1 + (T2 - T1) * std::min(t / dur, 1.0);
    };
    sim->v2OfT = [TOfT](double t, int) {
        return 2.0 * kBoltz * TOfT(t) / kMol;
    };
    meta.stepHook = [sim](World& world, double t) {
        sim->step(world, 0, (int)world.count(), t, 1.0 / 240.0);
    };

    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "N = %d, V = 9 м³ (const); нагрев T: %.0f → %.0f К; "
                  "v_кв = √(3kT/m₀): %.1f → %.1f м/с (∝√T); p = nkT: "
                  "%.1f → %.1f Па (∝T)",
                  N, p.T1, p.T2, vKv1, vKv2, n * kBoltz * p.T1,
                  n * kBoltz * p.T2);
    meta.id = "gas_temperature";
    meta.section = "mkt";
    meta.title = "Температура → скорость → давление";
    meta.subtitle = sub;
    meta.notes = "Смотри на две зависимости сразу: скорость молекул "
                 "растёт как √T (на графике — вогнуто), а давление — "
                 "линейно по T. Термометр на канве показывает текущую "
                 "T; шары заметно ускоряются к концу прогона.";
    meta.theory = "Температура — мера средней кинетической энергии "
                  "молекул: ⟨E⟩ = (3/2)kT, где k — постоянная Больцмана. "
                  "Отсюда среднеквадратичная скорость v_кв = √(3kT/m₀): "
                  "лёгкие молекулы при той же T быстрее (водород при "
                  "300 К ~1900 м/с, кислород ~480 м/с). Подставляя в "
                  "основное уравнение МКТ, получаем p = nkT: при "
                  "постоянном объёме давление растёт ЛИНЕЙНО с "
                  "температурой, хотя скорость — лишь как √T. В модели "
                  "модельное k = 4 мДж/К (масштаб для наглядности).";
    meta.formulas = {
        {"⟨E⟩ = (3/2)kT", "средняя кинетическая энергия молекулы"},
        {"v_кв = √(3kT/m₀)", "среднеквадратичная скорость"},
        {"p = nkT", "давление через концентрацию и температуру"},
        {"T = t°C + 273", "шкала Кельвина (абсолютный нуль = −273°C)"},
    };
    meta.integrator = "step-hook (кинетическая модель газа)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 8;
    meta.hudValues = {
        {"N", (double)N}, {"T1", p.T1}, {"T2", p.T2}, {"k", kBoltz},
        {"m0", kMol}, {"vKv1", vKv1}, {"vKv2", vKv2}, {"S", sim->S},
        {"W", kBoxW}, {"H", kBoxH}, {"pT1", n * kBoltz * p.T1},
        {"pT2", n * kBoltz * p.T2},
    };
    meta.fields = {
        {"N", "молекул N", "", 16, 64, 2, (double)N},
        {"T1", "температура T₁", "К", 200, 300, 10, p.T1},
        {"T2", "температура T₂", "К", 350, 600, 10, p.T2},
        {"duration", "длительность (0 — авто)", "с", 0, 10, 0.5, dur},
    };
    meta.frameLabels = {"p_win", "p_theory", "T"};
    meta.frameValues = [sim, V, N, TOfT](const std::vector<Body>& bs,
                                        double t) {
        return std::vector<double>{
            sim->pWin(t, -1), pTheory(bs, 0, N, *sim, V), TOfT(t)};
    };
    meta.totalEnergy = [N](const std::vector<Body>& bs) {
        double e = 0.0;
        for (int q = 0; q < N; ++q) {
            const Body& b = bs[q];
            e += 0.5 * b.mass *
                 (b.vel.x * b.vel.x + b.vel.y * b.vel.y);
        }
        return e;
    };
    return meta;
}

// == Изотерма (Бойль–Мариотт): pV = const при T = const ==
// Два состояния: V₁ (поршень стоит) → быстрый переход → V₂ (стоит).
// Панель: кривые состояния p = NkT/V и V; отношения p/p₁ (×2) и V/V₁
// (÷2), произведение pV — прямая const. Термостат держит T (⟨v²⟩).
SceneMeta buildGasIsotherm(World& w, const GasIsothermParams& p) {
    const int N = p.N;
    const double W1 = p.V1 / (kBoxH * kDepth); // ширина в начале, м
    const double W2 = p.V2 / (kBoxH * kDepth);
    const double dur = p.duration;
    const double pV = (double)N * kBoltz * p.T; // = const, Па·м³
    const double v2 = 2.0 * kBoltz * p.T / kMol;

    SceneMeta meta;
    auto sim = addMolecules(w, meta, N, 0, v2, 0.0, p.seed ? p.seed : 20261208u, W1);
    sim->dampDrift = true; // гасить когерентную моду после перехода
    addPiston(w, meta);
    // МЕДЛЕННОЕ НЕПРЕРЫВНОЕ сжатие (было: два состояния + быстрый
    // переход 8% длительности — «почему меняется резко?»). Поршень
    // ползёт 80% длительности с паузами на краях: точка состояния
    // НЕПРЕРЫВНО ползёт по гиперболе p(V); приборы p и V справа
    // внизу показывают изменение. Непрерывно движущийся поршень в газе БЕЗ
    // столкновений раскачивает когерентный пучок (ускорение Ферми) —
    // переход идёт РАВНОМЕРНЫМ масштабом x (газ сжимается вместе с
    // коробкой), дрейф гасят термостат и dampDrift.
    const double t1 = 0.08 * dur, dTr = 0.80 * dur;
    const auto WOfT = [W1, W2, t1, dTr](double t) {
        if (t <= t1) return W1;
        if (t >= t1 + dTr) return W2;
        return W1 + (W2 - W1) * (t - t1) / dTr;
    };
    const double uR = (W2 - W1) / dTr; // скорость поршня в переходе
    sim->xR = [WOfT](double t) { return WOfT(t); };
    sim->vR = [W1, W2, t1, dTr, uR](double t) {
        return (t > t1 && t < t1 + dTr) ? uR : 0.0;
    };
    sim->v2OfT = [v2](double, int) { return v2; };
    meta.stepHook = [sim, N, t1, dTr](World& world, double t) {
        // Тело поршня — ВЕРХ штока: рамка вида охватывает груз сверху
        world.body(N).pos = {sim->xR(t), kBoxH + 0.32};
        world.body(N).vel = {sim->vR(t), 0.0};
        // Переход: сжатие РАВНОМЕРНЫМ масштабом x (газ сжимается вместе
        // с коробкой) — иначе молекулы наваливаются кучей на поршень
        // (в газе без столкновений неравномерность не разглаживается).
        if (t > t1 && t < t1 + dTr) {
            const double x0 = sim->xR(t), x1 = sim->xR(t + 1.0 / 240.0);
            if (x0 > 1e-9) {
                const double ks = x1 / x0;
                for (int q = 0; q < N; ++q)
                    world.body(q).pos.x *= ks;
            }
        }
        sim->step(world, 0, N, t, 1.0 / 240.0);
    };

    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "N = %d, T = %.0f К (const, термостат); медленное сжатие "
                  "V₁ = %.1f → V₂ = %.1f м³; p = NkT/V: %.1f → %.1f Па; "
                  "pV = NkT = %.1f Па·м³ = const; приборы справа внизу: p и V",
                  N, p.T, p.V1, p.V2, pV / p.V1, pV / p.V2, pV);
    meta.id = "gas_isotherm";
    meta.section = "mkt";
    meta.title = "Изотерма: pV = const";
    meta.subtitle = sub;
    meta.notes = "Смотри на панель: при сжатии В ДВА РАЗА давление "
                 "вырастает В ДВА РАЗА. На панели — изотерма, как в "
                 "теории: ГИПЕРБОЛА p = NkT/V; точка состояния НЕПРЕРЫВНО "
                 "ползёт по ней вверх при сжатии (вдвое меньше V — вдвое "
                 "больше p). Приборы справа внизу, как в PhET: ЖЁЛТЫЙ столбик — "
                 "давление p, ЗЕЛЁНЫЙ — объём V. Смотри, как при "
                 "медленном сжатии p РАСТЁТ, а V ПАДАЕТ — это и есть "
                 "гипербола Бойля–Мариотта (pV = const). "
                 "На канве — почему давление растёт: молекулы те же и "
                 "бьют так же сильно (T = const), но стенка ближе — "
                 "удары ЧАЩЕ (n = N/V вдвое больше).";
    meta.theory = "Изотермический процесс — изменение объёма при "
                  "постоянной температуре (m = const, T = const). "
                  "Закон Бойля–Мариотта: pV = const — при сжатии газа "
                  "вдвое давление растёт вдвое. Микрокартинка: скорость "
                  "молекул не меняется (удары той же силы), но "
                  "концентрация n = N/V растёт — ударов на стенку в "
                  "секунду становится больше, p = nkT растёт обратно "
                  "пропорционально V. График p(V) — гипербола; "
                  "семейство изотерм: чем выше T, тем ДАЛЬШЕ гипербола "
                  "от начала координат (ползунок T перестраивает на "
                  "другую изотерму). Сжатие нагревало бы газ (работа "
                  "поршня), поэтому в модели термостат отводит "
                  "выделяющуюся теплоту — T = const.";
    meta.formulas = {
        {"pV = const", "закон Бойля–Мариотта (T = const, m = const)"},
        {"p₁V₁ = p₂V₂", "равенство состояний до и после"},
        {"p = nkT", "микрокартинка: n растёт → p растёт"},
        {"A_газа = νRT·ln(V₂/V₁)", "работа при изотермическом сжатии"},
    };
    meta.integrator = "step-hook (кинетическая модель газа)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 8;
    meta.hudValues = {
        {"N", (double)N}, {"T", p.T}, {"V1", p.V1}, {"V2", p.V2},
        {"p1", pV / p.V1}, {"p2", pV / p.V2}, {"pV", pV},
        {"k", kBoltz}, {"S", sim->S}, {"W", W1}, {"H", kBoxH},
    };
    // T — ПЕРВЫМ (константа процесса — ползунок; 200–600 К: разные
    // изотермы семейства; 600 К — предел туннелирования не достигается)
    meta.fields = {
        {"T", "температура T", "К", 200, 600, 25, p.T},
        {"N", "молекул N", "", 16, 64, 2, (double)N},
        {"V1", "объём V₁", "м³", 6, 9, 0.5, p.V1},
        {"V2", "объём V₂", "м³", 3, 6, 0.25, p.V2},
        {"duration", "длительность (0 — авто)", "с", 0, 10, 0.5, dur},
    };
    // Давление — КРИВАЯ СОСТОЯНИЯ p = NkT/V(t) (панель рисует отношения
    // p/p₁ и V/V₁ и их произведение — прямая const): измерение датчиком
    // у движущегося поршня в газе без столкновений не бывает чистым
    // (когерентные моды), принцип измерения показывают сцены с
    // неподвижным ящиком (gas_pressure, gas_isochor и др.).
    meta.frameLabels = {"p", "V"};
    meta.frameValues = [sim, N, T = p.T](const std::vector<Body>&,
                                        double t) {
        const double V = sim->xR(t) * kBoxH * kDepth;
        return std::vector<double>{(double)N * kBoltz * T / V, V};
    };
    meta.totalEnergy = [N](const std::vector<Body>& bs) {
        double e = 0.0;
        for (int q = 0; q < N; ++q) {
            const Body& b = bs[q];
            e += 0.5 * b.mass *
                 (b.vel.x * b.vel.x + b.vel.y * b.vel.y);
        }
        return e;
    };
    return meta;
}

// == Изобара (Гей-Люссак): V/T = const при p = const ==
// Два состояния: (T₁, V₁) → нагрев + расширение → (T₂, V₂),
// p = const (груз на поршне задаёт давление). Панель: V/V₁ и T/T₁
// растут вместе (×1.8), отношение — прямая const. Поршень поднимается.
SceneMeta buildGasIsobar(World& w, const GasIsobarParams& p) {
    const int N = p.N;
    // Предохранитель: при слабом грузе и большом N нагрев поднял бы
    // поршень выше поля зрения (вид авто-подгоняется, молекулы стали
    // бы точками) — эффективные T ограничиваем шириной 6.5 м; в
    // подзаголовке печатаются ФАКТИЧЕСКИЕ значения
    constexpr double kMaxW = 6.5;
    const double Tcap = kMaxW * kBoxH * kDepth * p.p / ((double)N * kBoltz);
    const double T1 = std::min(p.T1, Tcap);
    const double T2 = std::min(p.T2, Tcap);
    const double V1 = (double)N * kBoltz * T1 / p.p; // м³
    const double V2 = (double)N * kBoltz * T2 / p.p;
    const double W1 = V1 / (kBoxH * kDepth), W2 = V2 / (kBoxH * kDepth);
    const double dur = p.duration;

    SceneMeta meta;
    auto sim = addMolecules(w, meta, N, 0, 2.0 * kBoltz * T1 / kMol,
                            0.0, p.seed ? p.seed : 20261209u, W1);
    sim->dampDrift = true; // гасить когерентную моду после перехода
    addPiston(w, meta);
    // МЕДЛЕННЫЙ НЕПРЕРЫВНЫЙ нагрев (было: два состояния + быстрый
    // переход 8% длительности): T ползёт 80% времени, поршень
    // поднимается плавно — точка состояния непрерывно ползёт по
    // прямой V(T); приборы V и T справа внизу показывают изменение.
    // равномерным масштабом x (см. комментарий изотермы), дрейф
    // гасят термостат и dampDrift.
    const double t1 = 0.08 * dur, dTr = 0.80 * dur;
    const auto TOfT = [T1, T2, t1, dTr](double t) {
        if (t <= t1) return T1;
        if (t >= t1 + dTr) return T2;
        return T1 + (T2 - T1) * (t - t1) / dTr;
    };
    const double uR = (W2 - W1) / dTr; // скорость поршня в переходе
    sim->xR = [N, pL = p.p, TOfT](double t) {
        return (double)N * kBoltz * TOfT(t) / pL / (kBoxH * kDepth);
    };
    sim->vR = [W1, W2, t1, dTr, uR](double t) {
        return (t > t1 && t < t1 + dTr) ? uR : 0.0;
    };
    sim->v2OfT = [TOfT](double t, int) {
        return 2.0 * kBoltz * TOfT(t) / kMol;
    };
    meta.stepHook = [sim, N, t1, dTr](World& world, double t) {
        // Тело поршня — ВЕРХ штока (груз в кадре, см. изотерму)
        world.body(N).pos = {sim->xR(t), kBoxH + 0.32};
        world.body(N).vel = {sim->vR(t), 0.0};
        // Переход: расширение РАВНОМЕРНЫМ масштабом x (без кучи)
        if (t > t1 && t < t1 + dTr) {
            const double x0 = sim->xR(t), x1 = sim->xR(t + 1.0 / 240.0);
            if (x0 > 1e-9) {
                const double ks = x1 / x0;
                for (int q = 0; q < N; ++q)
                    world.body(q).pos.x *= ks;
            }
        }
        sim->step(world, 0, N, t, 1.0 / 240.0);
    };

    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "N = %d, груз на поршне: p = %.0f Па (const, ползунок); "
                  "медленный нагрев T₁ = %.0f → T₂ = %.0f К, поршень "
                  "поднимается: V₁ = %.1f → V₂ = %.1f м³; V/T = Nk/p = "
                  "const; приборы справа внизу: V и T",
                  N, p.p, T1, T2, V1, V2);
    meta.id = "gas_isobar";
    meta.section = "mkt";
    meta.title = "Изобара: V/T = const";
    meta.subtitle = sub;
    meta.notes = "Поршень не закреплён: его держит только груз. При "
                 "нагреве удары молекул становятся сильнее — поршень "
                 "приподнимается, объём растёт ровно настолько, чтобы "
                 "давление осталось равно нагрузке. На панели — "
                 "изобара, как в теории: ПРЯМАЯ V = NkT/p, выходящая "
                 "из абсолютного нуля; точка состояния НЕПРЕРЫВНО "
                 "ползёт по ней вверх при нагреве. Приборы справа внизу, как в PhET: ЗЕЛЁНЫЙ столбик — объём V, "
                 "КОРАЛЛОВЫЙ — температура T. Смотри, как при медленном "
                 "нагреве ОБА растут ВМЕСТЕ (V/T = const — прямая "
                 "Гей-Люссака). Ползунок p в параметрах меняет НАКЛОН "
                 "прямой.";
    meta.theory = "Изобарный процесс — изменение объёма при постоянном "
                  "давлении (m = const, p = const). Закон Гей-Люссака: "
                  "V/T = const — при нагреве от 250 до 450 К объём "
                  "растёт во столько же раз. Микрокартинка: нагретые "
                  "молекулы бьют сильнее — поршень (груз задаёт силу) "
                  "поднимается, концентрация падает — и давление "
                  "возвращается к p = mg/S. Поэтому V ∝ T. График V(T) — "
                  "прямая через абсолютный нуль (экстраполяция); чем "
                  "меньше нагрузка p, тем БОЛЬШЕ наклон прямой.";
    meta.formulas = {
        {"V/T = const", "закон Гей-Люссака (p = const, m = const)"},
        {"V₁/V₂ = T₁/T₂", "равенство состояний до и после"},
        {"V = NkT/p", "объём под постоянной нагрузкой p"},
        {"p = mg/S", "нагрузка поршня задаёт давление"},
    };
    meta.integrator = "step-hook (кинетическая модель газа)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 8;
    meta.hudValues = {
        {"N", (double)N}, {"p", p.p}, {"T1", T1}, {"T2", T2},
        {"V1", V1}, {"V2", V2}, {"k", kBoltz}, {"S", sim->S},
        {"W", W2}, {"H", kBoxH},
    };
    // p — ПЕРВЫМ (константа процесса — ползунок, о котором просили;
    // меняет наклон прямой V(T))
    meta.fields = {
        {"p", "нагрузка поршня p", "Па", 4, 12, 0.5, p.p},
        {"N", "молекул N", "", 16, 64, 2, (double)N},
        {"T1", "температура T₁", "К", 200, 300, 10, T1},
        {"T2", "температура T₂", "К", 350, 600, 10, T2},
        {"duration", "длительность (0 — авто)", "с", 0, 10, 0.5, dur},
    };
    // V и T — кривые состояния (панель: V/V₁ и T/T₁ растут ВМЕСТЕ —
    // обе ×1.8, отношение — прямая const; давление = нагрузке = const).
    meta.frameLabels = {"V", "T"};
    meta.frameValues = [sim, TOfT](const std::vector<Body>&,
                                      double t) {
        const double V = sim->xR(t) * kBoxH * kDepth;
        return std::vector<double>{V, TOfT(t)};
    };
    meta.totalEnergy = [N](const std::vector<Body>& bs) {
        double e = 0.0;
        for (int q = 0; q < N; ++q) {
            const Body& b = bs[q];
            e += 0.5 * b.mass *
                 (b.vel.x * b.vel.x + b.vel.y * b.vel.y);
        }
        return e;
    };
    return meta;
}

// == Изохора (Шарль): p/T = const при V = const ==
// Закрытая жёсткая коробка (V = const): нагрев T₁ → T₂ → молекулы бьют
// сильнее и чаще → p = nkT растёт линейно. Манометр на канве; панель:
// p и T растут вместе, p/T = const (пунктир).
SceneMeta buildGasIsochor(World& w, const GasIsochorParams& p) {
    const int N = p.N;
    const double V = p.V;                    // м³ (ползунок)
    const double W = V / (kBoxH * kDepth);  // ширина коробки
    const double n = (double)N / V;
    const double dur = p.duration;

    SceneMeta meta;
    auto sim = addMolecules(w, meta, N, 0, 2.0 * kBoltz * p.T1 / kMol, 0.0,
                            p.seed ? p.seed : 20261210u, W);
    const auto TOfT = [T1 = p.T1, T2 = p.T2, dur](double t) {
        return T1 + (T2 - T1) * std::min(t / dur, 1.0);
    };
    sim->v2OfT = [TOfT](double t, int) {
        return 2.0 * kBoltz * TOfT(t) / kMol;
    };
    meta.stepHook = [sim](World& world, double t) {
        sim->step(world, 0, (int)world.count(), t, 1.0 / 240.0);
    };

    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "N = %d, V = %.2f м³ (жёсткая коробка, ползунок V); "
                  "медленный нагрев T: %.0f → %.0f К; p = nkT: %.1f → "
                  "%.1f Па — растёт ЛИНЕЙНО; p/T = nk = const; приборы справа "
                  "вверху: p и T",
                  N, V, p.T1, p.T2, n * kBoltz * p.T1, n * kBoltz * p.T2);
    meta.id = "gas_isochor";
    meta.section = "mkt";
    meta.title = "Изохора: p/T = const";
    meta.subtitle = sub;
    meta.notes = "Объём изменить нельзя — коробка жёсткая, поршня "
                 "нет. При нагреве молекулы ускоряются (v_кв ∝ √T) и "
                 "бьют в стенки сильнее и чаще — давление растёт, как "
                 "показывает ЖЁЛТЫЙ столбик манометра. На панели — изохора, "
                 "как в теории: ПРЯМАЯ p = nkT, выходящая из "
                 "абсолютного нуля; точка состояния НЕПРЕРЫВНО ползёт "
                 "по ней вверх при нагреве. Приборы справа внизу, как в PhET: ЖЁЛТЫЙ столбик — давление p "
                 "(по теории p = nkT — ровный линейный рост), "
                 "КОРАЛЛОВЫЙ — температура T. Смотри, как при медленном "
                 "нагреве T растёт и p тянется за ним (p/T = const — "
                 "прямая Шарля).";
    meta.theory = "Изохорный процесс — изменение давления при "
                  "постоянном объёме (m = const, V = const). Закон "
                  "Шарля: p/T = const — при нагреве от 250 до 450 К "
                  "давление растёт в 450/250 = 1.8 раза. Микрокартинка: "
                  "концентрация не меняется (n = const), но молекулы "
                  "летают быстрее — каждый удар сильнее и ударов больше. "
                  "График p(T) — прямая, выходящая из абсолютного нуля "
                  "(0 К); семейство изохор: чем меньше V, тем круче "
                  "прямая. На этом принципе работают газовые термометры "
                  "и манометры; взрыв баллона при нагреве — та же "
                  "физика: p = nkT растёт неограниченно, стенки не "
                  "выдерживают.";
    meta.formulas = {
        {"p/T = const", "закон Шарля (V = const, m = const)"},
        {"p₁/p₂ = T₁/T₂", "равенство состояний до и после"},
        {"p = nkT", "микрокартинка: n const, T растёт → p растёт"},
        {"p₂ = p₁·T₂/T₁", "расчёт давления после нагрева"},
    };
    meta.integrator = "step-hook (кинетическая модель газа)";
    meta.dt = 1.0 / 240.0;
    meta.duration = dur;
    meta.sampleEvery = 8;
    meta.hudValues = {
        {"N", (double)N}, {"T1", p.T1}, {"T2", p.T2}, {"k", kBoltz},
        {"m0", kMol}, {"V", V}, {"S", sim->S}, {"W", W},
        {"H", kBoxH}, {"pT1", n * kBoltz * p.T1},
        {"pT2", n * kBoltz * p.T2},
    };
    // V — ПЕРВЫМ (константа процесса — ползунок, о котором просили);
    // T₂ до 600 К: v_rms ≤ 4.9 м/с — встречи пар за шаг 1/240 с не
    // туннелируют (v_отн < 24 м/с при 2r = 0.1 м)
    meta.fields = {
        {"V", "объём V", "м³", 6.75, 10.8, 0.45, V},
        {"N", "молекул N", "", 16, 64, 2, (double)N},
        {"T1", "температура T₁", "К", 200, 300, 10, p.T1},
        {"T2", "температура T₂", "К", 350, 600, 10, p.T2},
        {"duration", "длительность (0 — авто)", "с", 0, 10, 0.5, dur},
    };
    meta.frameLabels = {"p_win", "p_theory", "T"};
    meta.frameValues = [sim, V, N, TOfT](const std::vector<Body>& bs,
                                        double t) {
        return std::vector<double>{
            sim->pWin(t, -1), pTheory(bs, 0, N, *sim, V), TOfT(t)};
    };
    meta.totalEnergy = [N](const std::vector<Body>& bs) {
        double e = 0.0;
        for (int q = 0; q < N; ++q) {
            const Body& b = bs[q];
            e += 0.5 * b.mass *
                 (b.vel.x * b.vel.x + b.vel.y * b.vel.y);
        }
        return e;
    };
    return meta;
}

// == Закон Дальтона: p = p₁ + p₂ ==
// Смесь ДВУХ «газов»: N₁ голубых (m₀) и N₂ оранжевых (2m₀). При одной T
// тяжёлые летают медленнее (v ∝ 1/√m), но каждый вид создаёт своё
// парциальное давление; полное — СУММА (стенке всё равно, кто бьёт).
SceneMeta buildGasDalton(World& w, const GasDaltonParams& p) {
    const int N1 = p.N1, N2 = p.N2;
    const double V = kBoxW * kBoxH * kDepth;
    const double v21 = 2.0 * kBoltz * p.T / kMolHeavy; // тяжёлые: ⟨v²⟩/2
    const double v20 = 2.0 * kBoltz * p.T / kMol;

    SceneMeta meta;
    auto sim = addMolecules(w, meta, N1, N2, v20, v21, p.seed ? p.seed : 20261211u, kBoxW);
    sim->v2OfT = [v20, v21](double, int sp) {
        return sp == 0 ? v20 : v21;
    };
    meta.stepHook = [sim, N1, N2](World& world, double t) {
        sim->step(world, 0, N1 + N2, t, 1.0 / 240.0);
    };

    char sub[512];
    std::snprintf(sub, sizeof(sub),
                  "смесь: N₁ = %d (m₀ = 0.2 кг) + N₂ = %d (2m₀); T = "
                  "%.0f К; тяжёлые медленнее в √2 раз, но парциальные "
                  "давления складываются: p = p₁ + p₂ ≈ %.1f Па",
                  N1, N2, p.T,
                  (double)(N1 + N2) * kBoltz * p.T / V);
    meta.id = "gas_dalton";
    meta.section = "mkt";
    meta.title = "Закон Дальтона: p = p₁ + p₂";
    meta.subtitle = sub;
    meta.notes = "Оранжевые шары вдвое тяжелее — при той же T летают "
                 "медленнее (v ∝ 1/√m₀). Стенке всё равно, какая "
                 "молекула бьёт: полное давление — сумма парциальных. "
                 "На панели p₁ и p₂ по отдельности и их сумма (пунктир). "
                 "Компоненты сталкиваются между собой, но парциальные "
                 "давления просто складываются — идеальная смесь.";
    meta.theory = "Закон Дальтона: давление смеси газов равно сумме "
                  "парциальных давлений компонент: p = p₁ + p₂ + … "
                  "Каждая компонента ведёт себя так, будто занимает "
                  "весь объём сама: молекулы не мешают друг другу "
                  "(идеальный газ — взаимодействий нет), а стенке "
                  "безразлично, кто передаёт импульс. Отсюда воздух — "
                  "смесь: p ≈ 78% p(N₂) + 21% p(O₂) + … Парциальное "
                  "давление кислорода в воздухе ~21 кПа. В модели "
                  "голубые молекулы легче оранжевых вдвое — но и тех, "
                  "и других достаточно для статистики.";
    meta.formulas = {
        {"p = p₁ + p₂ + …", "закон Дальтона: сумма парциальных давлений"},
        {"p₁ = n₁kT", "парциальное давление компоненты 1"},
        {"v_кв = √(3kT/m₀)", "при той же T тяжёлые медленнее"},
        {"n = n₁ + n₂", "полная концентрация смеси"},
    };
    meta.integrator = "step-hook (кинетическая модель газа)";
    meta.dt = 1.0 / 240.0;
    meta.duration = p.duration;
    meta.sampleEvery = 8;
    meta.hudValues = {
        {"N1", (double)N1}, {"N2", (double)N2}, {"T", p.T},
        {"m1", kMol}, {"m2", kMolHeavy}, {"k", kBoltz}, {"V", V},
        {"S", sim->S}, {"W", kBoxW}, {"H", kBoxH},
        {"pSum", (double)(N1 + N2) * kBoltz * p.T / V},
    };
    meta.fields = {
        {"N1", "голубых N₁", "", 16, 48, 2, (double)N1},
        {"N2", "оранжевых N₂", "", 16, 48, 2, (double)N2},
        {"T", "температура T", "К", 200, 600, 25, p.T},
        {"duration", "длительность (0 — авто)", "с", 0, 10, 0.5,
         p.duration},
    };
    meta.frameLabels = {"p1_win", "p2_win", "p_theory"};
    meta.frameValues = [sim, V, N1, N2](const std::vector<Body>& bs,
                                        double t) {
        return std::vector<double>{
            sim->pWin(t, 0), sim->pWin(t, 1),
            pTheory(bs, 0, N1 + N2, *sim, V)};
    };
    meta.totalEnergy = [N1, N2](const std::vector<Body>& bs) {
        double e = 0.0;
        for (int q = 0; q < N1 + N2; ++q) {
            const Body& b = bs[q];
            e += 0.5 * b.mass *
                 (b.vel.x * b.vel.x + b.vel.y * b.vel.y);
        }
        return e;
    };
    return meta;
}

// ---- Параметры из формы (клампинг по диапазонам полей сборок) ----

GasPressureParams makeGasPressureParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildGasPressure(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    GasPressureParams p;
    p.seed = (unsigned)get(in, "seed", 0);
    p.N = (int)field("N", get(in, "N", p.N));
    p.T = field("T", get(in, "T", p.T));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

GasMktEqParams makeGasMktEqParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildGasMktEq(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    GasMktEqParams p;
    p.seed = (unsigned)get(in, "seed", 0);
    p.N = (int)field("N", get(in, "N", p.N));
    p.v1 = field("v1", get(in, "v1", p.v1));
    p.v2 = field("v2", get(in, "v2", p.v2));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

GasTemperatureParams makeGasTemperatureParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildGasTemperature(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    GasTemperatureParams p;
    p.seed = (unsigned)get(in, "seed", 0);
    p.N = (int)field("N", get(in, "N", p.N));
    p.T1 = field("T1", get(in, "T1", p.T1));
    p.T2 = field("T2", get(in, "T2", p.T2));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

GasIsothermParams makeGasIsothermParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildGasIsotherm(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    GasIsothermParams p;
    p.seed = (unsigned)get(in, "seed", 0);
    p.N = (int)field("N", get(in, "N", p.N));
    p.T = field("T", get(in, "T", p.T));
    p.V1 = field("V1", get(in, "V1", p.V1));
    p.V2 = field("V2", get(in, "V2", p.V2));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

GasIsobarParams makeGasIsobarParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildGasIsobar(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    GasIsobarParams p;
    p.seed = (unsigned)get(in, "seed", 0);
    p.N = (int)field("N", get(in, "N", p.N));
    p.T1 = field("T1", get(in, "T1", p.T1));
    p.T2 = field("T2", get(in, "T2", p.T2));
    p.p = field("p", get(in, "p", p.p));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

GasIsochorParams makeGasIsochorParams(
    const std::map<std::string, double>& in) {
    World w;
    const auto def = buildGasIsochor(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    GasIsochorParams p;
    p.seed = (unsigned)get(in, "seed", 0);
    p.N = (int)field("N", get(in, "N", p.N));
    p.T1 = field("T1", get(in, "T1", p.T1));
    p.T2 = field("T2", get(in, "T2", p.T2));
    p.V = field("V", get(in, "V", p.V));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

GasDaltonParams makeGasDaltonParams(const std::map<std::string, double>& in) {
    World w;
    const auto def = buildGasDalton(w);
    const auto field = [&](const char* name, double v) {
        for (const auto& f : def.fields)
            if (f.name == name) return clampTo(f, v);
        return v;
    };
    GasDaltonParams p;
    p.seed = (unsigned)get(in, "seed", 0);
    p.N1 = (int)field("N1", get(in, "N1", p.N1));
    p.N2 = (int)field("N2", get(in, "N2", p.N2));
    p.T = field("T", get(in, "T", p.T));
    p.duration = field("duration", get(in, "duration", p.duration));
    return p;
}

} // namespace phys::scenes
