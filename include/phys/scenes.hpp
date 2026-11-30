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

// Строка блока «Теория»: формула + расшифровка величин.
struct FormulaNote {
    std::string formula; // например "v = v₀ + at"
    std::string meaning; // «v — конечная скорость, м/с; …»
};

// Что рисовать поверх сцены (кроме тел и следов).
enum class Overlay {
    None,          // чистая сцена
    Ground,        // линия земли y=0 со штриховкой (броски, падение)
    River,         // берега реки: линия y=0 (старт) и y=riverWidth (финиш)
    CircleAxes,    // центр окружности + радиус-линия к телу (окружность)
};

struct SceneMeta {
    std::string id;        // uniform | avg_speed | accel | free_fall | ...
    std::string title;     // имя вкладки-подраздела
    std::string section;   // id раздела: kinematics | mechanics
    std::string subtitle;  // метод и параметры (строкой)
    std::string notes;     // что наблюдать в прогоне
    std::string theory;    // краткая теория (абзац, для панели «Теория»)
    std::vector<FormulaNote> formulas; // формулы темы
    std::string integrator;
    double dt = 1.0 / 240.0;
    double duration = 10.0;
    int sampleEvery = 4;   // базовый кадр каждые N шагов (экспорт может увеличить)
    Overlay overlay = Overlay::None;
    double riverWidth = 0.0;   // Overlay::River: ширина реки, м
    bool showVelocity = false; // стрелка скорости у каждого тела
    bool showAccel = false;    // стрелка ускорения (для равноускоренного/окружности)
    std::string accelSymbol = "a"; // подпись ускорения: "a" или "g" (тяготение)
    // Метка запуска (броски): вектор v₀ в точке старта + дуга угла α.
    // v0 <= 0 — метка не рисуется; angleDeg — угол вектора к горизонту
    // (0 = чисто горизонтальный бросок, дуга угла не рисуется).
    double launchV0 = 0.0;
    double launchAngleDeg = 0.0;
    // Вертикальные линии-разделители (средняя скорость: граница двух
    // участков пути): x-координата в мире + подпись над линией.
    std::vector<std::pair<double, std::string>> markers;
    // Overlay::CircleAxes: точный центр окружности в мире. NaN — UI
    // оценивает сам (средним по кадрам; при нецелом числе оборотов
    // оценка смещена, поэтому сцена задаёт центр явно).
    double circleCenterX = 0.0;
    double circleCenterY = 0.0;
    double circleRadius = 0.0; // 0 — UI возьмёт из кадра 0
    std::vector<BodyMeta> bodies;
    std::vector<std::pair<int, int>> springs; // зигзаг-пружины (индексы тел)
    std::vector<ParamField> fields; // редактируемые параметры (форма UI)
    // Полная энергия системы в текущем состоянии (та же формула, что в CSV).
    std::function<double(const std::vector<Body>&)> totalEnergy;
    // Условие досрочной остановки (баллистика: тело ниже земли).
    std::function<bool(const std::vector<Body>&, double t)> stopWhen;
};

// Каталог разделов для UI: id → заголовок. Раздел = верхний уровень
// вкладок, сцена внутри раздела = подраздел. Порядок — порядок в UI.
struct SectionInfo {
    std::string id;
    std::string title;
};

inline std::vector<SectionInfo> sections() {
    return {
        {"kinematics", "Кинематика"},
        {"mechanics", "Механика"},
    };
}

inline std::string sectionTitle(const std::string& sectionId) {
    for (const auto& s : sections())
        if (s.id == sectionId) return s.title;
    return sectionId;
}

// --- Параметры сцен (СИ, если не указано иное). duration = 0 — авто. ---

// == Раздел «Кинематика» (подготовка к ЦТ) ==

// Равномерное прямолинейное движение: L = v·t.
struct UniformParams {
    double v0 = 10.0;            // скорость, м/с
    double duration = 12.0;      // длительность участка, с
};

// Средняя скорость пути: v_ср = L_общ / t_общ (два участка с разными v).
struct AvgSpeedParams {
    double v1 = 10.0;            // скорость 1-го участка, м/с
    double v2 = 30.0;            // скорость 2-го участка, м/с
    double t1 = 6.0;             // длительность 1-го участка, с (S₁ = v₁t₁)
    double t2 = 2.0;             // длительность 2-го участка, с (S₂ = v₂t₂)
    double pause = 0.0;          // остановка между участками, с
};

// Равноускоренное прямолинейное движение: v = v₀ + at, S = v₀t + at²/2.
struct AccelParams {
    double v0 = 5.0;             // начальная скорость, м/с
    double a = 2.0;              // ускорение, м/с²
    double duration = 0.0;       // с; 0 = до полной остановки + запас
};

// Равнозамедленное движение: a против v₀, движение ДО ПОЛНОЙ
// ОСТАНОВКИ (сила выключается при v = 0 — без разворота).
// t_ост = v₀/a, тормозной путь S = v₀²/(2a).
struct DecelParams {
    double v0 = 20.0;            // начальная скорость, м/с
    double a = 4.0;              // тормозное ускорение (a > 0), м/с²
};

// Движение с разворотом: торможение до остановки, затем разгон
// в обратную сторону той же силой. v(t) = v₀ − at на всём отрезке,
// путь и перемещение различаются после точки разворота.
struct UTurnParams {
    double v0 = 15.0;            // начальная скорость, м/с
    double a = 3.0;              // ускорение (a > 0), м/с²
    double duration = 0.0;       // с; 0 = авто (разворот + разгон назад)
};

// Свободное падение по вертикали: h = gt²/2, v = √(2gh).
struct FreeFallParams {
    double height = 20.0;        // высота, м
    double v0 = 0.0;             // начальная скорость (±, вверх/вниз), м/с
    double g = 9.81;             // м/с²
};

// Горизонтальный бросок: t_пад = √(2h/g), S = v₀·t_пад.
struct HorizThrowParams {
    double v0 = 15.0;            // горизонтальная скорость, м/с
    double height = 20.0;        // высота броска, м
    double g = 9.81;             // м/с²
};

// Бросок под углом к горизонту (с земли на землю):
// S = v₀²·sin(2α)/g, h_max = (v₀·sin α)²/(2g).
struct AngledThrowParams {
    double v0 = 25.0;            // начальная скорость, м/с
    double angleDeg = 40.0;      // угол к горизонту, °
    double g = 9.81;             // м/с²
};

// Сложение скоростей: переправа через реку. v_абс = v_отн + v_пер;
// снос/traектория зависит от курсового угла лодки.
struct RiverCrossingParams {
    double boatSpeed = 4.0;      // скорость лодки относительно воды, м/с
    double boatAngleDeg = 90.0;  // курс лодки (90° — поперёк реки), °
    double current = 2.0;        // скорость течения, м/с
    double width = 100.0;        // ширина реки, м
};

// Равномерное движение по окружности: v = 2πR/T, a = v²/R.
struct CircularParams {
    double radius = 8.0;         // радиус, м
    double period = 6.0;         // период обращения, с
    double turns = 1.6;          // сколько оборотов показать
};

// == Раздел «Механика» (демо движка) ==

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
UniformParams makeUniformParams(const std::map<std::string, double>& in);
AvgSpeedParams makeAvgSpeedParams(const std::map<std::string, double>& in);
AccelParams makeAccelParams(const std::map<std::string, double>& in);
FreeFallParams makeFreeFallParams(const std::map<std::string, double>& in);
HorizThrowParams makeHorizThrowParams(const std::map<std::string, double>& in);
AngledThrowParams makeAngledThrowParams(const std::map<std::string, double>& in);
RiverCrossingParams makeRiverCrossingParams(const std::map<std::string, double>& in);
CircularParams makeCircularParams(const std::map<std::string, double>& in);
StarsParams makeStarsParams(const std::map<std::string, double>& in);
OscParams makeOscParams(const std::map<std::string, double>& in);
BalParams makeBalParams(const std::map<std::string, double>& in);

// Сборки сцен: настраивают World и возвращают мета-описание с фактическими
// значениями параметров (диапазоны полей формы — здесь же).
SceneMeta buildUniform(World& w, const UniformParams& p = {});
SceneMeta buildAvgSpeed(World& w, const AvgSpeedParams& p = {});
SceneMeta buildAccel(World& w, const AccelParams& p = {});
SceneMeta buildDecel(World& w, const DecelParams& p = {});
SceneMeta buildUTurn(World& w, const UTurnParams& p = {});
SceneMeta buildFreeFall(World& w, const FreeFallParams& p = {});
SceneMeta buildHorizThrow(World& w, const HorizThrowParams& p = {});
SceneMeta buildAngledThrow(World& w, const AngledThrowParams& p = {});
SceneMeta buildRiverCrossing(World& w, const RiverCrossingParams& p = {});
SceneMeta buildCircular(World& w, const CircularParams& p = {});
SceneMeta buildBinaryStars(World& w, const StarsParams& p = {});
SceneMeta buildOscillator(World& w, const OscParams& p = {});
SceneMeta buildBallistics(World& w, const BalParams& p = {});

// Точка входа CLI и сервера: собрать сцену по идентификатору с параметрами
// формы. false — сцена неизвестна.
bool buildScene(const std::string& id, const std::map<std::string, double>& params,
                World& world, SceneMeta& meta);

// Все сцены в порядке UI (разделы — sections(), сцены внутри — подряд).
inline std::vector<std::string> sceneIds() {
    return {
        // Кинематика
        "uniform", "avg_speed", "accel", "decel", "uturn", "free_fall",
        "horiz_throw", "angled_throw", "river_crossing", "circular",
        // Механика
        "stars", "oscillator", "ballistics",
    };
}

} // namespace phys::scenes
