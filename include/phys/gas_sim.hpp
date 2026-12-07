// Кинетическая модель газа (МКТ / Термодинамика): коробка, молекулы-
// шары, датчик ударов о стенку, термостат и поршень. Вынесено из
// scenes_mkt.cpp: разделу «Термодинамика» (адиабата, первый закон,
// цикл тепловой машины, выравнивание температур) нужны те же
// молекулы и та же честная манера измерения давления.
//
// МОДЕЛЬНЫЙ масштаб (для наглядности, одинаков во всех сценах):
//   коробка 4×2.25 м на 1 м глубины (V до 9 м³, S стенки = 2.25 м²);
//   «молекула» — шар r = 0.05 м, m₀ = 0.2 кг (у Дальтона тяжёлая 2m₀);
//   модельная «постоянная Больцмана» k = 4 мДж/К: T = 300 K даёт
//   v_кв = √(3kT/m₀) ≈ 4.2 м/с — все формулы ТОЧНЫЕ, масштаб крупный.
//
// 2D-симуляция ↔ 3D-формулы: ⟨v²_3D⟩ = (3/2)·⟨v²_2D⟩ (равнораспределение
// по степеням свободы); тогда p = (1/3)m₀n⟨v²_3D⟩ = (1/2)m₀n⟨v²_2D⟩ —
// ровно то, что измеряет датчик стенки в плоской модели, а термостат
// держит ⟨v²_2D⟩ = 2kT/m₀.
#pragma once
#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <numbers>
#include <vector>

#include "phys/body.hpp"
#include "phys/scenes.hpp"
#include "phys/world.hpp"

namespace phys::scenes {

// ---- Константы модели (все газовые сцены) ----
constexpr double kPi = std::numbers::pi;
constexpr double kBoxW = 4.0;     // ширина коробки (жёсткие сцены), м
constexpr double kBoxH = 2.25;    // высота коробки, м
constexpr double kDepth = 1.0;    // «глубина» сосуда → S стенки = H·1, м
constexpr double kRmol = 0.05;    // радиус молекулы-шара, м (разреженность ~4%)
constexpr double kMol = 0.2;      // масса лёгкой молекулы m₀, кг
constexpr double kMolHeavy = 0.4; // тяжёлая молекула (Дальтон), кг
constexpr double kBoltz = 4.0e-3; // модельная «постоянная Больцмана», Дж/К
constexpr double kWindow = 1.0;   // окно измерения давления, с

// Палитра: молекулы голубые, тяжёлые (Дальтон) — оранжевые, датчик
// правой стенки — жёлтый акцент, поршень — серый.
constexpr const char* kGas1 = "#5aa8e8";
constexpr const char* kGas2 = "#ffb347";
constexpr const char* kSensor = "#ffd166";
constexpr const char* kGrey = "#8a94a6";

// Детерминированный ГПСЧ (LCG): экспорт воспроизводим бит в бит.
struct Lcg {
    unsigned s;
    double operator()() {
        s = s * 1664525u + 1013904223u;
        return (s >> 8) / 16777216.0; // [0, 1)
    }
};

// Удар о датчик-стенку: момент, импульс (Н·с), вид молекулы.
struct GasHit {
    double t, imp;
    int sp;
};

// Состояние кинетической модели: живёт между шагами, делится между
// stepHook (ведёт молекулы) и frameValues (считает показания).
struct GasSim {
    std::function<double(double)> xR; // правая стенка (грань поршня), м
    std::function<double(double)> vR; // её скорость (0 — жёсткая), м/с
    std::vector<GasHit> hits;         // лог датчика
    long nHits = 0;
    double S = kBoxH * kDepth;        // площадь стенки, м²
    int nSp0 = 0;                     // молекул вида 0 (лёгкие)
    // Сторона ДАТЧИКА давления: +1 — правая стенка (жёсткие сцены),
    // −1 — ЛЕВАЯ (поршневые сцены: у движущегося поршня импульсный
    // поток завышен конечной скоростью сжатия; в квазистатике
    // давление на всех стенках одинаково — меряем на неподвижной).
    int sensor = 1;
    // Гасить дрейф центра масс (роль столкновений): нужен ПОРШНЕВЫМ
    // сценам — без него быстрый переход раскачивает когерентную моду
    // «весь газ летит туда-сюда», которая без столкновений не
    // затухает никогда. В сценах с датчиком НЕ включать: вычитание
    // дрейфа съедает измеряемый поток к стенке (p_avg падал на 30%).
    bool dampDrift = false;
    // ⟨v²_2D⟩-цель термостата по видам (t, вид) → держит T(t); 0 — нет.
    std::function<double(double, int)> v2OfT;

    int spOf(int q) const { return q < nSp0 ? 0 : 1; }

    // Один шаг молекулярной динамики: полёт → стенки (упруго, лог
    // импульса у датчика) → пары (упруго, любое отношение масс) →
    // термостат (подгоняет ⟨v²⟩ вида к цели T(t)).
    void step(World& world, int i0, int nMol, double t, double dt) {
        Body* bs = &world.body(i0);
        const double xr = xR(t), ur = vR(t);
        for (int q = 0; q < nMol; ++q) {
            Body& b = bs[q];
            b.pos.x += b.vel.x * dt;
            b.pos.y += b.vel.y * dt;
        }
        // Стенки. Левая/пол/потолок — жёсткие; правая — ПОРШЕНЬ
        // (упруго о движущуюся стенку: vx' = 2u − vx).
        for (int q = 0; q < nMol; ++q) {
            Body& b = bs[q];
            if (b.pos.x < kRmol) {
                if (sensor < 0 && b.vel.x < 0.0) {
                    hits.push_back({t, -2.0 * b.mass * b.vel.x,
                                    spOf(q)});
                    ++nHits;
                }
                b.pos.x = 2.0 * kRmol - b.pos.x;
                b.vel.x = -b.vel.x;
            }
            const double lim = xr - kRmol;
            if (b.pos.x > lim) {
                if (b.vel.x > ur) {
                    if (sensor > 0) { // датчик на правой стенке — лог
                        hits.push_back({t, 2.0 * b.mass *
                                             (b.vel.x - ur), spOf(q)});
                        ++nHits;
                    }
                    b.vel.x = 2.0 * ur - b.vel.x; // отражение — всегда
                }
                b.pos.x = lim - (b.pos.x - lim);
                if (b.pos.x > lim) b.pos.x = lim;
            }
            if (b.pos.y < kRmol) {
                b.pos.y = 2.0 * kRmol - b.pos.y;
                b.vel.y = -b.vel.y;
            }
            if (b.pos.y > kBoxH - kRmol) {
                b.pos.y = 2.0 * (kBoxH - kRmol) - b.pos.y;
                b.vel.y = -b.vel.y;
            }
        }
        // Пары: УПРУГИЕ столкновения молекул. Столкновение пары
        // сохраняет её суммарный импульс: поток к стенке не меняется
        // (идеальный газ), поэтому p = nkT остаётся верным; небольшая
        // вириальная добавка (~8% при занятой площади 4%) скрыта
        // флуктуациями окна измерения. Формула — для любого
        // отношения масс (Дальтон: 2m₀).
        const double dmin = 2.0 * kRmol;
        for (int i = 0; i < nMol; ++i)
            for (int j = i + 1; j < nMol; ++j) {
                Body& a = bs[i];
                Body& c = bs[j];
                const double dx = c.pos.x - a.pos.x,
                             dy = c.pos.y - a.pos.y;
                const double d2 = dx * dx + dy * dy;
                if (d2 >= dmin * dmin || d2 <= 0.0) continue;
                const double d = std::sqrt(d2), nx = dx / d, ny = dy / d;
                const double rvn = (c.vel.x - a.vel.x) * nx +
                                   (c.vel.y - a.vel.y) * ny;
                if (rvn < 0.0) {
                    const double m1 = a.mass, m2 = c.mass;
                    const double jn = -2.0 * m1 * m2 / (m1 + m2) * rvn;
                    a.vel.x -= jn / m1 * nx; a.vel.y -= jn / m1 * ny;
                    c.vel.x += jn / m2 * nx; c.vel.y += jn / m2 * ny;
                }
                // разведение перекрытия по обратным массам
                const double ov = dmin - d, mt = a.mass + c.mass;
                a.pos.x -= nx * ov * (c.mass / mt);
                a.pos.y -= ny * ov * (c.mass / mt);
                c.pos.x += nx * ov * (a.mass / mt);
                c.pos.y += ny * ov * (a.mass / mt);
            }
        // Термостат и выравнивание: 1) (поршневые сцены) убираем дрейф
        // ЦЕНТРА МАСС вида; 2) держим тепловую ⟨v²⟩ вида на цели
        // v2OfT(t, sp). В фазах с неподвижными стенками дрейф ≈ 0 и
        // вычитание ничего не меняет.
        for (int sp = 0; sp < 2; ++sp) {
            double sx = 0.0, sy = 0.0, sum = 0.0;
            int cnt = 0;
            for (int q = 0; q < nMol; ++q)
                if (spOf(q) == sp) {
                    const Body& b = bs[q];
                    sx += b.vel.x; sy += b.vel.y;
                    sum += b.vel.x * b.vel.x + b.vel.y * b.vel.y;
                    ++cnt;
                }
            if (!cnt) continue;
            const double vt2 = v2OfT ? v2OfT(t, sp) : 0.0;
            if (dampDrift) { // поршневые сцены: снять когерентную моду
                const double vcx = sx / cnt, vcy = sy / cnt;
                sum -= cnt * (vcx * vcx + vcy * vcy);
                const double f = (vt2 > 0.0 && sum > 0.0)
                                     ? std::sqrt(vt2 * cnt / sum) : 1.0;
                for (int q = 0; q < nMol; ++q)
                    if (spOf(q) == sp) {
                        Body& b = bs[q];
                        b.vel.x = (b.vel.x - vcx) * f;
                        b.vel.y = (b.vel.y - vcy) * f;
                    }
                continue;
            }
            if (vt2 <= 0.0 || sum <= 0.0) continue;
            const double f = std::sqrt(vt2 * cnt / sum);
            for (int q = 0; q < nMol; ++q)
                if (spOf(q) == sp) {
                    Body& b = bs[q];
                    b.vel.x *= f;
                    b.vel.y *= f;
                }
        }
    }

    // Давление по окну (вид sp; −1 — все молекулы): ΣΔp/(S·Δt).
    double pWin(double t, int sp) const {
        double sum = 0.0;
        for (const auto& h : hits)
            if ((sp < 0 || h.sp == sp) && h.t > t - kWindow && h.t <= t)
                sum += h.imp;
        return sum / (S * kWindow);
    }
    // Накопительное среднее с начала прогона (для t → 0 окно пусто).
    double pAvg(double t, int sp) const {
        if (t <= 1e-9) return 0.0;
        double sum = 0.0;
        for (const auto& h : hits)
            if (sp < 0 || h.sp == sp) sum += h.imp;
        return sum / (S * t);
    }
};

// «Теоретическое» давление из МГНОВЕННЫХ скоростей кадров:
// p = Σ_видов (1/2)·m_в·n_в·⟨v²_2D⟩ — равно (1/3)m₀n⟨v²_3D⟩.
inline double pTheory(const std::vector<Body>& bs, int i0, int nMol,
                      const GasSim& sim, double V) {
    double s0 = 0.0, s1 = 0.0;
    int c0 = 0, c1 = 0;
    for (int q = 0; q < nMol; ++q) {
        const Body& b = bs[q];
        const double v2 = b.vel.x * b.vel.x + b.vel.y * b.vel.y;
        if (sim.spOf(q) == 0) { s0 += v2; ++c0; }
        else { s1 += v2; ++c1; }
    }
    const double m0 = bs[i0].mass;
    double p = 0.0;
    if (c0) p += 0.5 * m0 * (c0 / V) * (s0 / c0);
    if (c1) p += 0.5 * bs[i0 + sim.nSp0].mass * (c1 / V) * (s1 / c1);
    return p;
}

// Одна точка RSA (2 draws на первую попытку + по 2 на каждую следующую
// — поток ГПСЧ тот же, что был в addMolecules всегда: экспорт стабилен).
inline Vec2 rsaOne(Lcg& rng, const std::vector<Vec2>& taken,
                   double xLo, double wX) {
    double bx = xLo + rng() * wX,
           by = kRmol + rng() * (kBoxH - 2 * kRmol), bestD = -1.0;
    for (int t = 0; t < 200; ++t) {
        const double x = xLo + rng() * wX,
                     y = kRmol + rng() * (kBoxH - 2 * kRmol);
        double dmin = 1e18;
        for (const auto& q : taken)
            dmin = std::min(dmin, std::hypot(x - q.x, y - q.y));
        if (dmin > bestD) { bestD = dmin; bx = x; by = y; }
        if (dmin >= 2 * kRmol) break;
    }
    return {bx, by};
}

// Случайный расклад без пересечений (RSA — метод отбраковки: точка
// принимается, пока не заденет уже принятую; иначе берётся наименее
// конфликтная из 200 попыток). Диапазон x задаёт вызывающий — так
// «Второе начало» кладёт ГОРЯЧИЙ газ в левую половину, ХОЛОДНЫЙ — в
// правую (до смешения).
inline std::vector<Vec2> placeRSA(Lcg& rng, int n,
                                 double xLo, double wX) {
    std::vector<Vec2> taken;
    taken.reserve(n);
    for (int i = 0; i < n; ++i)
        taken.push_back(rsaOne(rng, taken, xLo, wX));
    return taken;
}

// Заполнить коробку молекулами-шарами: СЛУЧАЙНЫЙ расклад (RSA — сетка
// была видна глазу, а виды ложились «слоями»), скорости — по видовым
// целям ⟨v²_2D⟩. Вид — ПО ИНДЕКСУ тела (spOf, парциальные Дальтона).
inline std::shared_ptr<GasSim> addMolecules(World& w, SceneMeta& meta,
                                            int nSp0, int nSp1,
                                            double v20, double v21,
                                            unsigned seed, double W) {
    const int N = nSp0 + nSp1;
    Lcg rng{seed};
    std::vector<Vec2> pos;   // принятые центры (для отбраковки RSA)
    pos.reserve(N);
    for (int i = 0; i < N; ++i) {
        const bool sp0 = i < nSp0;
        Body b;
        b.setMass(sp0 ? kMol : kMolHeavy);
        b.radius = kRmol;
        b.pos = rsaOne(rng, pos, kRmol, W - 2 * kRmol);
        pos.push_back(b.pos);
        const double v = std::sqrt(sp0 ? v20 : v21);
        const double th = 2.0 * kPi * rng();
        b.vel = {v * std::cos(th), v * std::sin(th)};
        w.addBody(b);
        meta.bodies.push_back({sp0 ? "молекула" : "молекула 2m₀",
                               b.mass, kRmol, false,
                               sp0 ? kGas1 : kGas2, sp0 ? kGas1 : kGas2,
                               sp0 ? kGas1 : kGas2, false, "ball", 0.0});
    }
    auto sim = std::make_shared<GasSim>();
    sim->nSp0 = nSp0;
    sim->xR = [W](double) { return W; };
    sim->vR = [](double) { return 0.0; };
    return sim;
}

} // namespace phys::scenes
