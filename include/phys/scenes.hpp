// physengine: сборки физических сцен — единая точка настройки World для
// демо, экспорта и интерактивного сервера. Каждая сцена = структура
// параметров (что вводит пользователь) + сборка build* (тела, силы,
// интегратор) + мета-описание SceneMeta (что рисовать, какие поля формы).
#pragma once
#include "phys/world.hpp"
#include "phys/integrator_verlet.hpp"
#include <functional>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace phys::scenes {

struct BodyMeta {
    std::string label;    // подпись в плеере
    double mass = 1.0;
    double radius = 0.0;  // радиус отрисовки, м
    bool isStatic = false; // неподвижное тело (якорь пружины)
    std::string color;    // hex: ядро тела
    std::string halo;     // hex: ореол свечения
    std::string trail;    // hex: след траектории
};

// Поле формы параметра: подпись, единицы, диапазон и шаг. value —
// фактическое значение параметра сцены (по нему форма и валидация).
struct ParamField {
    std::string name, label, unit;
    double min = 0.0, max = 1.0, step = 1.0, value = 0.0;
};

struct SceneMeta {
    std::string id;        // stars | oscillator | ballistics
    std::string title;     // имя вкладки
    std::string subtitle;  // метод и параметры (строкой)
    std::string notes;     // что наблюдать в прогоне
    std::string integrator;
    double dt = 1.0 / 240.0;
    double duration = 10.0;
    int sampleEvery = 4;   // базовый кадр каждые N шагов (экспорт может увеличить)
    bool hasGround = false; // рисовать линию земли y = 0
    std::vector<BodyMeta> bodies;
    std::vector<std::pair<int, int>> springs; // зигзаг-пружины (индексы тел)
    std::vector<ParamField> fields; // редактируемые параметры (форма UI)
    // Полная энергия системы в текущем состоянии (та же формула, что в CSV).
    std::function<double(const std::vector<Body>&)> totalEnergy;
    // Условие досрочной остановки (баллистика: тело ниже земли).
    std::function<bool(const std::vector<Body>&, double t)> stopWhen;
};

// --- Параметры сцен (СИ, если не указано иное). duration = 0 — авто. ---

// Двойная звезда: vFactor — множитель к круговой скорости (1 = круговая
// орбита, < 1 — эллипс с падением к периболю, до 1.2 — вытянутый эллипс).
struct StarsParams {
    double m1 = 2.0, m2 = 1.0;   // массы, усл. ед.
    double separation = 4.0;     // расстояние между звёздами, м
    double vFactor = 1.0;        // × круговая скорость
    double duration = 0.0;       // с; 0 = 1.1 периода
};

// Пружинный осциллятор: груз на пружине с якорем и вязким затуханием.
struct OscParams {
    double mass = 1.0;           // кг
    double k = 1.0;              // Н/м
    double x0 = 1.0;             // начальное смещение, м
    double v0 = 0.0;             // начальная скорость, м/с
    double damping = 0.0;        // вязкое затухание c, кг/с
    double duration = 0.0;       // с; 0 = 3 периода
};

// Баллистика: бросок с квадратичным сопротивлением воздуха.
struct BalParams {
    double mass = 0.145;         // кг (бейсбольный мяч)
    double v0 = 44.7;            // начальная скорость, м/с
    double angleDeg = 27.0;      // угол броска, °
    double height = 1.7;         // высота броска, м
    double k2 = 0.00115;         // квадратичное сопротивление, кг/м
    double g = 9.81;             // м/с² (1.62 — Луна, 3.71 — Марс)
    double duration = 0.0;       // с; 0 = до земли (максимум 30 с)
};

// Значения из формы (карта может быть неполной или пустой) → параметры
// сцены. Числа клампятся по диапазонам meta.fields соответствующей сборки,
// поэтому сборка с дефолтами — единственный источник диапазонов.
StarsParams makeStarsParams(const std::map<std::string, double>& in);
OscParams makeOscParams(const std::map<std::string, double>& in);
BalParams makeBalParams(const std::map<std::string, double>& in);

// Сборки сцен: настраивают World и возвращают мета-описание с фактическими
// значениями параметров (диапазоны полей формы — здесь же).
SceneMeta buildBinaryStars(World& w, const StarsParams& p = {});
SceneMeta buildOscillator(World& w, const OscParams& p = {});
SceneMeta buildBallistics(World& w, const BalParams& p = {});

// Точка входа CLI и сервера: собрать сцену по идентификатору с параметрами
// формы. false — сцена неизвестна.
bool buildScene(const std::string& id, const std::map<std::string, double>& params,
                World& world, SceneMeta& meta);

// Порядок сцен в UI (вкладки).
inline std::vector<std::string> sceneIds() {
    return {"stars", "oscillator", "ballistics"};
}

} // namespace phys::scenes
