// phys_engine: сборки физических сцен — единая точка настройки World для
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
    // Узел цепочки пружин (последовательное соединение): маленькая точка
    // вместо полноразмерного маркера тела.
    bool isJoint = false;
    // Форма тела (динамика): "" — точка-маркер; "block" — брусок
    // (физический размер: длина 2·radius, высота radius); "pulley" —
    // шкив блока (обод + ось, нить входит по касательной к ободу);
    // "cabin" — кабина лифта (короб, pos — потолок, трос вверх).
    std::string shape;
    // Поворот бруска (°): брусок на наклонной плоскости лежит вдоль неё
    // (физика держит его параллельно плоскости — поворот постоянный).
    double rotDeg = 0.0;
    // Статика — балка рычага (shape "beam"): плечи A (в минус местной
    // оси) и B (в плюс, м) и толщина t (м). Поворот — ПО КАДРАМ (rotations
    // ниже): рычаг вращается вокруг оси — pos тела = точка оси.
    double beamA = 0.0, beamB = 0.0, beamT = 0.0;
    // Статика — пластина (shape "plate"): контур в МЕСТНЫХ координатах
    // (м), pos тела = полюс контура, поворот — по кадрам (rotations).
    std::vector<Vec2> poly = {};
    // Буква «O» у оси вращения тела (ось рычага, шкив, штырь, подвес,
    // полюс Паппа) — как на чертеже в конспекте.
    bool axisO = false;
    // «Рождение/смерть» (разрыв снаряда): тело рисуется при
    // bornAt ≤ t < diesAt; 0 — ограничения нет. Позиция скрытого тела
    // остаётся в кадрах (заморожена в точке разрыва) — рамка вида и
    // графики p(t) не ломаются, след рисуется только видимым кадрам.
    double bornAt = 0.0, diesAt = 0.0;
};

// Стрелка силы у тела (динамика): подпись и цвет фиксированы на всю сцену,
// величина и направление — на каждый записанный кадр (forceValues ниже).
struct ForceVec {
    int body = 0;
    std::string label;    // подпись: "F", "mg", "N", "T", "F_тр"
    std::string color;    // hex
    // Якорь стрелки: смещение от ЦЕНТРА тела (в метрах). По умолчанию —
    // центр; давление и реакции удобнее рисовать из МЕСТА КОНТАКТА:
    // P₁ — на верху тележки (брусок давит сверху), N₂ — у пола.
    double ax = 0.0;
    double ay = 0.0;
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

// Дуга момента силы (статика): вокруг оси тела body (точка оси вращения).
// Знаки — ПРАВИЛО КОНСПЕКТА: по часовой стрелке — ПЛЮС, против — МИНУС.
// Величина (Н·м, со знаком) — на каждый кадр (momentValues ниже).
struct MomentVec {
    int body = 0;
    std::string label;    // подпись: "M₁", "M₂"
    std::string color;    // hex
};

// Криволинейная дорожка (статика, три вида равновесия): парабола
// y = y0 + s·k·x² (kind 0 — яма, s=+1: стенки вверх; kind 1 — горка,
// s=−1: скат вниз; kind 2 — плоскость, k игнорируется) на отрезке
// [x0, x1] + подпись вида равновесия у дорожки.
struct TrackSpec {
    int kind = 0;
    double y0 = 0.0, k = 0.3, x0 = -4.5, x1 = 4.5;
    std::string label;
};

// Плечо силы (статика): размерная линия ВДОЛЬ балки тела body от точки
// from до to (местная ось балки, м) — d₁, d₂, l₁, l₂. Вращается вместе
// с балкой (поворот из кадра). side — сторона отступа от балки.
struct ArmDim {
    int body = 0;
    double from = 0.0, to = 1.0;
    std::string label;
    double side = 1.0;
};

// Груз на нити под балкой (статика): нить от точки балки body (местная
// координата at вдоль оси балки, м — точка подвеса) вниз до тела to
// (груз). Нить отвесна — груз висит ровно под точкой подвеса на балке.
struct HangString {
    int body = 0;   // балка (ось её вращения — тело pos)
    double at = 0.0; // точка подвеса на оси балки, м
    int to = 0;     // груз на нити
};

// Гидростатика: столб жидкости в сосуде (рисует UI: полупрозрачная
// заливка + светлая поверхность). x0<x1, y0<y1 — ГРАНИЦЫ ЖИДКОСТИ в
// мире, м; уровень — либо y1 (статичный), либо тело surfaceBody (его
// y = текущий уровень, x игнорируется). wallTop — верх стенок сосуда
// (стенки рисуются от y0 до wallTop), walls=false — стенки не рисовать
// (сообщающиеся сосуды рисуют свой U-контур сами).
struct TankSpec {
    double x0 = 0.0, y0 = 0.0, x1 = 0.0, y1 = 0.0;
    double wallTop = 0.0;
    bool walls = true;
    std::string name;    // «вода», «масло», «ртуть» (подпись у поверхности)
    std::string color;   // hex заливки
    double rho = 1000.0; // кг/м³ — подпись у поверхности
    int surfaceBody = -1; // тело-уровень: y тела = текущий уровень
    int bottomBody = -1;  // тело-дно: y тела = текущее ДНО столба
                         // (масло над границей раздела в U-трубке)
    bool liquid = true;  // false — рисовать стенки/рамку, жидкость —
                         // ветка сцены (пресс: уровень = тарелка поршня)
};

// Гидростатика: поршень в цилиндре — тарелка (x0..x1, толщина) + шток
// вверх с рукоятью. Тело body: y = ЦЕНТР тарелки (x игнорируется).
struct PistonSpec {
    double x0 = 0.0, x1 = 0.0;
    double thickness = 0.12; // толщина тарелки, м
    double rodW = 0.07;       // ширина штока, м
    double rodLen = 0.6;      // шток вверх от центра тарелки, м
    double topPlate = 0.0;   // перекладина-площадка ВЕРХУ штока, м
                              // (0 — узкая Т-рукоять; >0 — площадка,
                              //  на неё ставится груз, как на тарелку)
    int body = -1;
    std::string label;         // подпись у штока: «S₁», «S₂»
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
    // Нити (нерастяжимые связи): прямые линии между телами (нить, стержень,
    // трос через блок). В отличие от пружин — не деформируются на рисунке.
    std::vector<std::pair<int, int>> ropes;
    // Наклонная плоскость (inclineDeg > 0): линия под углом к горизонту от
    // точки (0,0) вверх + штриховка; земля y = 0. inclineLen — длина
    // линии по горизонтали.
    double inclineDeg = 0.0;
    double inclineLen = 0.0;
    // Стол (tableH > 0): линия столешницы на высоте tableH слева от x = 0
    // (на краю — блок/ось) + земля y = 0.
    double tableH = 0.0;
    // Статика: потолок (ceilH > 0) — линия y = ceilH со штриховкой вверх
    // (блоки: кронштейн шкива, подвес рычага).
    double ceilH = 0.0;
    // Статика: криволинейные дорожки (три вида равновесия).
    std::vector<TrackSpec> tracks;
    // Статика: стойка-треугольник ПОД осью балки (рычаг на опоре).
    bool pedestal = false;
    // Статика: плечи сил (размерные линии вдоль балки).
    std::vector<ArmDim> armDims;
    // Статика: линия действия силы + плечо-перпендикуляр от оси к линии
    // (сцена «момент силы»): по первой силе каталога на её теле.
    bool armPerp = false;
    // Статика: грузы на НИТЯХ под балкой (правило моментов, ЦТ системы,
    // ломаный стержень) — рисуются UI из hangStrings.
    std::vector<HangString> hangStrings;
    // Статика: рычажные направляющие ВМЕСТО осей x/y — стрелки у оси
    // вращения O: СПРАВА от оси ВНИЗ, СЛЕВА — ВВЕРХ (положительные
    // направления сил: обе дают момент ПО ЧАСОВОЙ «+»; обратные — «−»).
    bool leverAxes = false;
    // Статика: дуги моментов вокруг осей (знаки: по часовой — плюс).
    std::vector<MomentVec> momentVecs;
    // Гидростатика: сосуды с жидкостями + поршни (рисует UI).
    std::vector<TankSpec> hydroTanks;
    std::vector<PistonSpec> hydroPistons;
    // Гидростатика: статичные числа для HUD-строки (ключ → значение):
    // ρ жидкостей, размеры брусков и т.п. — UI считает по кадру сам.
    std::vector<std::pair<std::string, double>> hudValues;
    std::vector<ParamField> fields; // редактируемые параметры (форма UI)
    // Каталог стрелок сил сцены (динамика): подписи и цвета фиксированы,
    // значения — на каждый записанный кадр (Н, в осях мира).
    std::vector<ForceVec> forceVecs;
    // Параллелограмм сил (равнодействующая): пунктирные стороны строятся
    // по первым двум векторам каталога, третий — диагональ из тела.
    bool forceParallelogram = false;
    // Оси координат x/y у левого-нижнего угла видимой области —
    // ориентация движения (динамика, кроме «круговых» сцен).
    bool axes = false;
    // Промежуток пути s: размерная линия вдоль пути тела от старта до
    // конца (как S/L в кинематике). Индексы тел; -1 — не показывать.
    int pathDimBody = -1;
    int pathDimBody2 = -1;
    // Размерные линии s — ГОРИЗОНТАЛЬНО и ниже всей сцены (под плоскостью),
    // не вдоль пути (стек: парабола бруска пересекала сцену).
    bool pathDimBelow = false;
    // Имя второй размерной линии (по умолчанию «s₂»; у блока груз идёт
    // ВНИЗ — его путь обозначают h).
    std::string pathDimName2;
    // Направления осей в мире, °: по умолчанию x — вправо, y — вверх.
    // Наклонная плоскость: x — ВДОЛЬ плоскости, по ходу движения
    // (вниз, влево), y — перпендикулярно плоскости (от поверхности).
    double axesXDeg = 0.0;
    double axesYDeg = 90.0;
    // Цвет стрелки и подписи скорости (пустой — обычный зелёный).
    std::string velColor;
    std::function<std::vector<Vec2>(const std::vector<Body>&, double t)>
        forceValues;
    // Статика: моменты каталога momentVecs на каждый кадр (Н·м, со знаком:
    // по часовой — плюс) и повороты тел (°, по часовой — плюс, вокруг pos
    // тела) для балок/пластин — пишутся в кадры экспортёром.
    std::function<std::vector<double>(const std::vector<Body>&, double t)>
        momentValues;
    std::function<std::vector<double>(const std::vector<Body>&, double t)>
        rotations;
    // Программные тела (лифт): вызывается прогоном перед каждым шагом —
    // сцена двигает кабину по расписанию, меняя pos/vel статичного тела.
    std::function<void(World&, double t)> stepHook;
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
        {"dynamics", "Динамика"},
        {"statics", "Статика"},
        {"hydro", "Гидростатика"},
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

// == Раздел «Динамика» (силы, законы Ньютона — по конспекту «Динамика») ==

// Равнодействующая двух сил под углами: F = √(Fx² + Fy²), a = F/m.
// Тело на гладкой плоскости; силы постоянны, тело разгоняется по линии
// равнодействующей.
struct NetForceParams {
    double m = 2.0;          // кг
    double F1 = 10.0;        // модуль силы 1, Н
    double a1Deg = 0.0;      // угол силы 1 к горизонту, °
    double F2 = 8.0;         // модуль силы 2, Н
    double a2Deg = 60.0;     // угол силы 2 к горизонту, °
    double duration = 0.0;   // с; 0 = авто (до выезда за 20 м)
};

// Третий закон Ньютона: пара равных противоположных сил при взаимодействии
// двух тележек; ускорения a = F/m разные при разных массах.
struct ThirdLawParams {
    double m1 = 2.0;         // кг — левая тележка
    double m2 = 4.0;         // кг — правая тележка
    double F = 6.0;          // Н — сила взаимодействия
    double tPush = 1.0;      // с — длительность взаимодействия
    double duration = 0.0;   // с; 0 = авто
};

// Сила упругости (закон Гука): груз на пружинах. conn: 0 — параллельное
// соединение (k = k₁ + k₂), 1 — последовательное (1/k = 1/k₁ + 1/k₂).
// Растяжение в равновесии x = mg/k_экв — сравнить соединения.
struct HookeParams {
    double m = 1.0;          // кг
    double g = 9.81;         // м/с² — свободное падение (поле)
    double k1 = 20.0;        // Н/м
    double k2 = 30.0;        // Н/м
    int conn = 0;            // 0 — параллельно, 1 — последовательно
    double duration = 0.0;   // с; 0 = авто (несколько периодов)
};

// Трение покоя и скольжения: прилагаемая сила F постоянна и действует
// под углом α к горизонту: Fx = F·cosα тянет, Fy = F·sinα приподнимает —
// реакция опоры N = mg − F·sinα. Пока Fx ≤ μN брусок покоится (трение
// покоя = Fx), после срыва — скольжение с F_тр = μN и a = (Fx − μN)/m.
struct FrictionParams {
    double m = 2.0;          // кг
    double mu = 0.3;         // коэффициент трения
    double F = 12.0;         // Н — прилагаемая сила (постоянная)
    double angleDeg = 30.0;  // ° — угол силы к горизонту (вверх)
    double g = 9.81;         // м/с²
    double duration = 0.0;   // с; 0 = авто
};

// Наклонная плоскость (проекции сил): mg строго вниз, N перпендикулярно
// плоскости, a = g(sinα − μ·cosα); при tgα ≤ μ брусок покоится.
struct InclineParams {
    double angleDeg = 30.0;  // угол плоскости к горизонту, °
    double mu = 0.2;         // коэффициент трения
    double m = 2.0;          // кг
    double g = 9.81;         // м/с²
};

// Тело на теле: брусок на тележке. Трение между ними — пара сил
// (III закон). Тяга на брусок: пока F ≤ μm₁g(m₁+m₂)/m₂ едут вместе,
// иначе брусок проскальзывает ВПЕРЁД. Тяга на тележку: пока
// F ≤ μg(m₁+m₂) едут вместе, иначе тележка вырывается, брусок отстаёт
// и падает сзади.
struct StackParams {
    double m1 = 1.0;         // кг — брусок (сверху)
    double m2 = 3.0;         // кг — тележка (снизу)
    double mu = 0.3;         // трение между бруском и тележкой
    double F = 6.0;          // Н — сила тяги
    int forceOn = 0;         // 0 — тяга на брусок, 1 — на тележку
    double g = 9.81;         // м/с²
};

// Связанные тела: брусок на столе, нить через блок, висящий груз.
// a = (m₂g − μm₁g)/(m₁ + m₂), T = m₂(g − a) — нить невесома, блок идеален.
struct AtwoodParams {
    double m1 = 2.0;         // кг — брусок на столе
    double m2 = 1.0;         // кг — висящий груз
    double mu = 0.1;         // трение бруска о стол
    double g = 9.81;         // м/с²
};

// Вес тела: груз на пружинных весах в лифте. Кабина едет по программе
// (разгон → равномерно → торможение); вес P = k·x видно по пружине,
// P = m(g ± a): перегрузка при разгоне вверх, невесомость при a = g вниз.
struct ElevatorParams {
    double m = 2.0;          // кг — груз
    double a = 3.0;          // м/с² — ускорение лифта (±, > 0 — вверх)
    double k = 60.0;         // Н/м — жёсткость весов
    double g = 9.81;         // м/с²
};

// Закон всемирного тяготения: F = G·M·m/r², g = GM/R², g_h = gR²/(R+h)².
// Тело падает на планету с высоты h — сила растёт по мере приближения.
struct GravParams {
    double g = 10.0;         // м/с² — ускорение у поверхности (GM = gR²)
    double m = 1.0;          // кг — пробное тело
    double h = 12.0;         // м — высота старта над поверхностью
};

// Спутники: v = √(GM/r) — круговая скорость (h = 0 — первая космическая
// v₁ = √(gR)); vf < 1 — эллипс с падением к поверхности, vf > 1 —
// вытянутый эллипс. Период — III закон Кеплера: T = 2π√(r³/GM).
struct OrbitParams {
    double hR = 0.5;         // высота старта в радиусах планеты
    double vf = 1.0;         // множитель к круговой скорости
};

// Поворот машины: трение покоя шин — центростремительная сила,
// mv²/R ≤ μmg; v_max = √(μgR). При превышении — занос наружу.
struct CarTurnParams {
    double R = 10.0;         // м — радиус поворота
    double v = 8.0;          // м/с — скорость
    double mu = 0.8;         // трение шин о дорогу
};

// Вертикальная окружность: тело на нити (только растяжение, при малой
// скорости провисает и падает) или на стержне (подпирает). Полный оборот
// на нити: v_низ ≥ √(5gR); на стержне: v_низ ≥ √(4gR).
struct VertCircleParams {
    double R = 2.5;          // м — радиус окружности
    double v0 = 12.0;        // м/с — скорость в нижней точке
    int link = 0;            // 0 — нить, 1 — стержень
};

// == Раздел «Статика» (равновесие, моменты, рычаги — по конспекту) ==

// Три вида равновесия: шарики на дорожках (яма/горка/плоскость) выведены
// из положения равновесия одним и тем же смещением x0: в яме возникает
// возвращающая сила (устойчивое), на горке — уводящая (неустойчивое),
// на плоскости силы вдоль дорожки нет (безразличное).
struct EquilibriumParams {
    double m = 1.0;          // кг — каждый шарик
    double x0 = 1.6;         // м — смещение (вывод из равновесия)
    double k = 0.35;         // 1/м — кривизна ямы/горки (y = y0 ± kx²)
    double g = 9.81;         // м/с²
    double duration = 0.0;   // с; 0 = авто (период колебаний в яме)
};

// Равновесие сил (ΣF = 0): шар на двух наклонных пружинах. Растянутые
// пружины тянут под углами, сумма T₁ + T₂ + mg = 0; смещённый шар
// возвращается и затухает — равновесие устойчивое.
struct ForceBalanceParams {
    double m = 2.0;          // кг
    double k1 = 40.0;       // Н/м — левая пружина
    double k2 = 40.0;       // Н/м — правая пружина
    double spread = 2.4;    // м — половина базы якорей
    double H = 3.0;         // м — высота якорей над равновесием
    double x0 = 0.8;         // м — начальное смещение (вывод из равновесия)
    double g = 9.81;         // м/с²
    double duration = 0.0;   // с; 0 = авто (несколько периодов)
};

// Момент силы: сила F приложена к рычагу на расстоянии d от оси под
// углом β к балке (90° — перпендикуляр, максимальное плечо d). Плечо —
// перпендикуляр от оси к линии действия силы; M = ±F·d·sinβ (по часовой
// стрелке — плюс). Рычаг раскручивается: ε = M/I.
struct MomentParams {
    double F = 10.0;        // Н — приложенная сила
    double d = 1.6;         // м — расстояние от оси до точки приложения
    double betaDeg = -90.0;  // ° — угол силы к балке (−90 — по часовой, M>0)
    double mBeam = 2.0;     // кг — масса рычага (масштаб инерции)
    double duration = 0.0;   // с; 0 = авто (разгон до оборота)
};

// Правило моментов (рычаг): грузы m₁ и m₂ на плечах d₁ (в минус) и d₂
// (в плюс). M₁ = −m₁g·d₁·cosθ (против часовой), M₂ = +m₂g·d₂·cosθ; при
// m₁d₁ = m₂d₂ — ΣM = 0, рычаг в равновесии, иначе поворачивается в
// сторону большего по модулю момента и зависает тяжёлым концом вниз.
struct LeverParams {
    double m1 = 3.0;         // кг — левый груз
    double m2 = 2.0;         // кг — правый груз
    double d1 = 1.6;         // м — левое плечо
    double d2 = 1.2;         // м — правое плечо
    double theta0Deg = 8.0;  // ° — начальный наклон (толчок)
    double g = 9.81;         // м/с²
    double duration = 0.0;   // с; 0 = авто (успокоение)
};

// Неподвижный блок: груз на одной ветви троса, силу F тянут за другую.
// Блок лишь меняет НАПРАВЛЕНИЕ силы: равновесие при F = mg (выигрыша нет).
// F ≠ mg — груз идёт вверх/вниз с a = (F − mg)/m.
struct FixedPulleyParams {
    double m = 2.0;          // кг — груз
    double F = 19.62;        // Н — сила на свободном конце (mg = 19.62)
    double g = 9.81;         // м/с²
    double duration = 0.0;   // с; 0 = авто
};

// Подвижный блок: груз на оси блока, трос двумя ветвями держит его —
// равновесие при F = mg/2 (выигрыш в силе ×2), но конец троса уходит
// ВДВОЕ дальше груза (золотое правило механики).
struct MovablePulleyParams {
    double m = 3.0;          // кг — груз на оси блока
    double F = 16.0;        // Н — сила на свободном конце (mg/2 = 14.7)
    double g = 9.81;         // м/с²
    double duration = 0.0;   // с; 0 = авто
};

// Наклонная плоскость (простой механизм): брусок удерживается силой F
// вдоль плоскости; F = mg·sinα << mg — выигрыш в силе, проигрыш в пути
// L = h/sinα (золотое правило: F·L = mg·h). F < mg·sinα — скользит вниз.
struct InclineHoldParams {
    double angleDeg = 30.0;  // ° — угол плоскости к горизонту
    double m = 2.0;          // кг
    double F = 9.81;         // Н — удерживающая сила вдоль плоскости
    double g = 9.81;         // м/с²
    double duration = 0.0;   // с; 0 = авто
};

// Центр тяжести системы тел: два груза на лёгком стержне, подвес в
// точке на смещении pivotOff от центра стержня. ЦТ системы делит стержень
// в отношении l₁/l₂ = m₂/m₁; подвес в ЦТ — равновесие при любом угле
// (безразличное), иначе стержень поворачивается ЦТ под точку подвеса.
struct ComBeamParams {
    double m1 = 3.0;         // кг — левый груз
    double m2 = 1.0;         // кг — правый груз
    double L = 4.0;          // м — длина стержня (грузы на концах)
    double pivotOff = 0.6;   // м — смещение подвеса от ЦТ (в плюс к m₂)
    double theta0Deg = 10.0; // ° — начальный толчок
    double g = 9.81;         // м/с²
    double duration = 0.0;   // с; 0 = авто
};

// Центр тяжести пластины: kind 0 — прямоугольная пластина с квадратным
// вырезом (метод отрицательных масс: ЦТ = (m₁x₁ − m₂x₂)/(m₁ − m₂));
// kind 1 — полукольцо (ЦТ на 2R/π от центра — ВНЕ материала дуги).
// Пластина на штыре: качается и поворачивается ЦТ под точку подвеса.
struct ComPlateParams {
    int kind = 0;            // 0 — пластина с вырезом, 1 — полукольцо
    double R = 2.0;          // м — полукольцо: радиус дуги
    double w = 4.0;          // м — пластина: сторона квадрата
    double cut = 2.0;        // м — сторона выреза (правый верхний угол)
    double rho = 1.0;        // кг/м² — поверхностная плотность
    double theta0Deg = 14.0; // ° — начальный толчок
    double g = 9.81;         // м/с²
    double duration = 0.0;   // с; 0 = авто
};

// Теорема Паппа: плоская фигура вращается вокруг лежащей в её плоскости
// оси и заметает тело вращения: V = S·L (S — площадь, L = 2πρ — путь
// ЦТ). kind 0 — полукруг → шар (V = 4πR³/3); 1 — прямоугольник w×h
// (низ на оси) → цилиндр (V = πh²w); 2 — треугольник w×h (катет на
// оси) → конус (V = πh²w/3); 3 — круг радиуса r, центр на высоте R
// (ось фигуру НЕ пересекает) → тор (V = 2π²Rr²). Вращение равномерное.
struct PappusParams {
    int kind = 0;            // 0 полукруг/шар, 1 прямоуг./цилиндр,
                             // 2 треуг./конус, 3 круг/тор
    double R = 2.5;          // м — полукруг: радиус; тор: радиус оси ЦТ
    double w = 2.4;          // м — прямоугольник/треугольник: основание
    double h = 1.6;          // м — прямоугольник/треугольник: высота
    double r = 0.8;          // м — тор: радиус круга (трубы)
    double T = 6.0;          // с — время полуоборота (заметания)
};

// ЦТ ломаного стержня: два однородных звена l₁ (от подвеса) и l₂ под
// углом излома β между ними (β = 180° — прямой стержень, 90° — Г-образный).
// ЦТ — по звеньям (каждое однородное — ЦТ в середине) как ЦТ системы
// тел; подвешенный за конец стержень поворачивается ЦТ под точку
// подвеса. θ₀ — начальный угол первого звена к горизонтали (по часовой +).
struct BentRodParams {
    double l1 = 2.0;          // м — первое звено (от подвеса)
    double l2 = 1.4;          // м — второе звено (под углом β к первому)
    double bendDeg = 90.0;    // ° — угол излома между звеньями
    double rho = 1.0;         // кг/м — погонная плотность (оба звена)
    double theta0Deg = 20.0;  // ° — начальный толчок
    double g = 9.81;          // м/с²
    double duration = 0.0;    // с; 0 = авто
};

// == Раздел «Гидростатика» (теория: давление, Паскаль, сообщающиеся
// сосуды, пресс, Архимед, плавание тел) ==

// Гидростатическое давление: зонд опускается в закрытый бак,
// p = p₀ + ρg·h, p₀ = F/S — давление поршня на поверхность.
struct HydroPressureParams {
    double liquid = 0.0; // 0 вода, 1 масло, 2 ртуть
    double H = 4.0;      // глубина бака, м
    double F = 400.0;   // сила на поршне, Н
    double S = 0.25;    // площадь поршня, м²
    double g = 9.81;
    double duration = 10.0;
};

// Сообщающиеся сосуды (U-трубка): kind 0 — одна жидкость, уровни
// выравниваются; kind 1 — вода слева + масло справа: в равновесии
// ρ₁·(h₁ − y) = ρ₂·(h₂ − y) от уровня границы раздела y.
struct VesselsParams {
    double kind = 0.0;
    double rho2 = 800.0; // масло справа, кг/м³ (kind 1)
    double dh = 1.2;     // начальная разность уровней, м
    double duration = 12.0;
};

// Гидравлический пресс: F₁/S₁ = F₂/S₂ (Паскаль), S₁h₁ = S₂h₂
// (несжимаемая жидкость), F₁h₁ = F₂h₂ (золотое правило механики).
struct PressParams {
    double F1 = 200.0;   // сила на малом поршне, Н
    double d1 = 0.2;     // диаметр малого цилиндра, м
    double d2 = 0.8;     // диаметр большого цилиндра, м
    double h1 = 0.2;     // ход малого поршня, м
    double duration = 10.0;
};

// Закон Архимеда: брусок на пружине динамометра опускают в жидкость.
// F_A = ρ_ж·g·V, вес в жидкости P = mg·(1 − ρ_ж/ρ_т).
struct ArchimedesParams {
    double rhoB = 2700.0; // плотность бруска (алюминий), кг/м³
    double liquid = 0.0; // 0 вода, 1 масло, 2 ртуть
    double a = 0.4;      // ребро куба-бруска, м
    double g = 9.81;
    double duration = 9.0; // кран стартует низко — ролик короткий
};

// Плавание бруска: падение в жидкость + затухающие колебания,
// равновесие V_погр/V = ρ_т/ρ_ж (точная динамика в stepHook:
// m·a = mg − ρ_ж·g·V_погр(h) − c·v, дно — неупругая опора).
struct FloatParams {
    double rhoB = 600.0; // дерево, кг/м³
    double liquid = 0.0; // 0 вода, 1 масло, 2 ртуть
    double a = 0.8;      // ребро куба-бруска, м
    double g = 9.81;
    double duration = 12.0;
};

// Плавание в трёх жидкостях: один брусок в воде, масле и ртути —
// погружение V_погр/V = ρ_т/ρ_ж у каждой своё.
struct FloatLiquidsParams {
    double rhoB = 600.0;
    double a = 0.8;
    double g = 9.81;
    double duration = 12.0;
};

// Условия плавания: три бруска одной жидкости — ρ_т < ρ_ж плавает,
// ρ_т > ρ_ж тонет (в равновесии mg = ρ_ж·g·V_погр).
struct FloatCondParams {
    double rho1 = 240.0;  // пробка, кг/м³
    double rho2 = 900.0;  // лёд, кг/м³
    double rho3 = 7800.0; // сталь, кг/м³
    double liquid = 0.0;
    double a = 0.8;
    double g = 9.81;
    double duration = 12.0;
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

// == Раздел «Импульс» (подготовка к ЦТ) ==

// Импульс тела p = mv: две тележки без внешних сил — импульсы постоянны
// (равные при m₁v₁ = m₂v₂), общий импульс системы — векторная сумма.
struct MomentumBasicsParams {
    double m1 = 2.0, v1 = 1.0;    // тележка 1: кг, м/с (v равные — p ∝ m)
    double m2 = 4.0, v2 = 1.0;    // тележка 2
    double duration = 0.0;        // с; 0 = 6
};

// Импульс силы: FΔt = Δp — постоянная сила F действует τ секунд,
// p(t) = Ft растёт линейно, после — свободный ход (p = const).
struct ImpulseForceParams {
    double m = 2.0;              // тележка, кг
    double F = 2.0;              // постоянная сила, Н
    double tau = 2.5;             // время действия силы, с
    double duration = 0.0;        // с; 0 = 6
};

// Абсолютно упругий удар о закреплённую стенку: |p| сохраняется,
// угол падения = угол отражения, стенке передан Δp = 2mv·cosα.
struct ElasticWallParams {
    double m = 0.5;              // шар, кг
    double v = 4.0;              // скорость, м/с
    double alphaDeg = 25.0;      // угол к НОРМАЛИ стенки, °
    double duration = 0.0;        // с; 0 = 3.4
};

// Центральное абсолютно упругое столкновение двух шаров: ЗСИ + ЗСЭ,
// при m₁ = m₂ шары обмениваются скоростями (бильярд).
struct ElasticCollisionParams {
    double m1 = 2.0, v1 = 2.0;    // шар 1 (догоняет)
    double m2 = 2.0, v2 = 0.0;    // шар 2
    double duration = 0.0;        // с; 0 = 2.6
};

// Абсолютно неупругий удар (автосцепка): тела соединяются и движутся
// вместе, импульс сохраняется, Eк теряется на деформацию.
struct InelasticCollisionParams {
    double m1 = 2.0, v1 = 3.0;    // вагон 1 (догоняет)
    double m2 = 1.0, v2 = 0.0;    // вагон 2
    double duration = 0.0;        // с; 0 = 2.6
};

// Сохранение ПРОЕКЦИИ импульса: камень падает на движущуюся тележку —
// вертикальные силы (mg, N) не меняют p_x: Mv = (M+m)u.
struct MomentumProjectionParams {
    double M = 3.0;               // тележка, кг
    double m = 0.5;              // камень, кг
    double v = 2.0;              // скорость тележки, м/с
    double duration = 0.0;        // с; 0 = 3
};

// Векторный метод ЗСИ: снаряд (одно тело) летит и в t_b РАЗРЫВАЕТСЯ на
// три осколка: два лёгких — вверх/вниз под θ, тяжёлый — вперёд;
// p = p₁ + p₂ + p₃ — многоугольник импульсов (снаряд скрыт diesAt,
// осколки рождены bornAt — до разрыва они «сидят» в точке разрыва).
struct MomentumVectorParams {
    double v = 2.0;               // скорость снаряда, м/с
    double m1 = 1.0, m2 = 1.0;    // лёгкие осколки (вверх/вниз), кг
    double m3 = 2.0;               // тяжёлый осколок (вперёд), кг
    double thetaDeg = 35.0;        // разлёт лёгких от горизонтали, °
    double duration = 0.0;         // с; 0 = 2.3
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
NetForceParams makeNetForceParams(const std::map<std::string, double>& in);
ThirdLawParams makeThirdLawParams(const std::map<std::string, double>& in);
HookeParams makeHookeParams(const std::map<std::string, double>& in);
FrictionParams makeFrictionParams(const std::map<std::string, double>& in);
InclineParams makeInclineParams(const std::map<std::string, double>& in);
StackParams makeStackParams(const std::map<std::string, double>& in);
AtwoodParams makeAtwoodParams(const std::map<std::string, double>& in);
ElevatorParams makeElevatorParams(const std::map<std::string, double>& in);
GravParams makeGravParams(const std::map<std::string, double>& in);
OrbitParams makeOrbitParams(const std::map<std::string, double>& in);
CarTurnParams makeCarTurnParams(const std::map<std::string, double>& in);
VertCircleParams makeVertCircleParams(const std::map<std::string, double>& in);
StarsParams makeStarsParams(const std::map<std::string, double>& in);
OscParams makeOscParams(const std::map<std::string, double>& in);
BalParams makeBalParams(const std::map<std::string, double>& in);
MomentumBasicsParams makeMomentumBasicsParams(
    const std::map<std::string, double>& in);
ImpulseForceParams makeImpulseForceParams(
    const std::map<std::string, double>& in);
ElasticWallParams makeElasticWallParams(
    const std::map<std::string, double>& in);
ElasticCollisionParams makeElasticCollisionParams(
    const std::map<std::string, double>& in);
InelasticCollisionParams makeInelasticCollisionParams(
    const std::map<std::string, double>& in);
MomentumProjectionParams makeMomentumProjectionParams(
    const std::map<std::string, double>& in);
MomentumVectorParams makeMomentumVectorParams(
    const std::map<std::string, double>& in);
EquilibriumParams makeEquilibriumParams(const std::map<std::string, double>& in);
ForceBalanceParams makeForceBalanceParams(const std::map<std::string, double>& in);
MomentParams makeMomentParams(const std::map<std::string, double>& in);
LeverParams makeLeverParams(const std::map<std::string, double>& in);
FixedPulleyParams makeFixedPulleyParams(const std::map<std::string, double>& in);
MovablePulleyParams makeMovablePulleyParams(const std::map<std::string, double>& in);
InclineHoldParams makeInclineHoldParams(const std::map<std::string, double>& in);
ComBeamParams makeComBeamParams(const std::map<std::string, double>& in);
ComPlateParams makeComPlateParams(const std::map<std::string, double>& in);
PappusParams makePappusParams(const std::map<std::string, double>& in);
BentRodParams makeBentRodParams(const std::map<std::string, double>& in);
HydroPressureParams makeHydroPressureParams(
    const std::map<std::string, double>& in);
VesselsParams makeVesselsParams(const std::map<std::string, double>& in);
PressParams makePressParams(const std::map<std::string, double>& in);
ArchimedesParams makeArchimedesParams(
    const std::map<std::string, double>& in);
FloatParams makeFloatParams(const std::map<std::string, double>& in);
FloatLiquidsParams makeFloatLiquidsParams(
    const std::map<std::string, double>& in);
FloatCondParams makeFloatCondParams(const std::map<std::string, double>& in);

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
SceneMeta buildNetForce(World& w, const NetForceParams& p = {});
SceneMeta buildThirdLaw(World& w, const ThirdLawParams& p = {});
SceneMeta buildHooke(World& w, const HookeParams& p = {});
SceneMeta buildFriction(World& w, const FrictionParams& p = {});
SceneMeta buildIncline(World& w, const InclineParams& p = {});
SceneMeta buildStack(World& w, const StackParams& p = {});
SceneMeta buildAtwood(World& w, const AtwoodParams& p = {});
SceneMeta buildElevator(World& w, const ElevatorParams& p = {});
SceneMeta buildGrav(World& w, const GravParams& p = {});
SceneMeta buildOrbit(World& w, const OrbitParams& p = {});
SceneMeta buildCarTurn(World& w, const CarTurnParams& p = {});
SceneMeta buildVertCircle(World& w, const VertCircleParams& p = {});
SceneMeta buildBinaryStars(World& w, const StarsParams& p = {});
SceneMeta buildOscillator(World& w, const OscParams& p = {});
SceneMeta buildBallistics(World& w, const BalParams& p = {});
SceneMeta buildMomentumBasics(World& w, const MomentumBasicsParams& p = {});
SceneMeta buildImpulseForce(World& w, const ImpulseForceParams& p = {});
SceneMeta buildElasticWall(World& w, const ElasticWallParams& p = {});
SceneMeta buildElasticCollision(World& w, const ElasticCollisionParams& p = {});
SceneMeta buildInelasticCollision(
    World& w, const InelasticCollisionParams& p = {});
SceneMeta buildMomentumProjection(
    World& w, const MomentumProjectionParams& p = {});
SceneMeta buildMomentumVector(World& w, const MomentumVectorParams& p = {});
SceneMeta buildEquilibrium(World& w, const EquilibriumParams& p = {});
SceneMeta buildForceBalance(World& w, const ForceBalanceParams& p = {});
SceneMeta buildMoment(World& w, const MomentParams& p = {});
SceneMeta buildLever(World& w, const LeverParams& p = {});
SceneMeta buildFixedPulley(World& w, const FixedPulleyParams& p = {});
SceneMeta buildMovablePulley(World& w, const MovablePulleyParams& p = {});
SceneMeta buildInclineHold(World& w, const InclineHoldParams& p = {});
SceneMeta buildComBeam(World& w, const ComBeamParams& p = {});
SceneMeta buildComPlate(World& w, const ComPlateParams& p = {});
SceneMeta buildPappus(World& w, const PappusParams& p = {});
SceneMeta buildBentRod(World& w, const BentRodParams& p = {});
SceneMeta buildHydroPressure(World& w, const HydroPressureParams& p = {});
SceneMeta buildVessels(World& w, const VesselsParams& p = {});
SceneMeta buildPress(World& w, const PressParams& p = {});
SceneMeta buildArchimedes(World& w, const ArchimedesParams& p = {});
SceneMeta buildFloatBlock(World& w, const FloatParams& p = {});
SceneMeta buildFloatLiquids(World& w, const FloatLiquidsParams& p = {});
SceneMeta buildFloatCond(World& w, const FloatCondParams& p = {});

// Давление p = F/S: человек на снегу в ботинках и на лыжах. Сила
// давления одна (F = mg), площадь опоры разная: две подошвы
// 2·(0.30×0.12) = 720 см², две лыжи 2·(L·0.10). Снег выдерживает
// p ≤ p_max: перегруз — квазистатическое проваливание (экспонента).
struct SnowShoesParams {
    double m = 60.0;     // масса человека, кг
    double Lski = 1.65;  // длина одной лыжи, м
    double pSnow = 4.0;  // предел прочности снега, кПа
    double g = 9.81;
    double duration = 6.0;
};
SnowShoesParams makeSnowShoesParams(
    const std::map<std::string, double>& in);
SceneMeta buildSnowShoes(World& w, const SnowShoesParams& p = {});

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
        // Динамика
        "net_force", "third_law", "hooke", "friction", "incline", "stack",
        "atwood", "elevator", "gravitation", "orbit", "car_turn",
        "vert_circle",
        // Статика
        "equilibrium", "force_balance", "moment", "levers", "fixed_pulley",
        "movable_pulley", "incline_hold", "com_beam", "com_plate",
        "bent_rod", "pappus",
        // Гидростатика
        "hydro_pressure", "vessels", "press", "archimedes",
        "float_block", "float_liquids", "float_conditions",
        // Импульс
        "momentum_basics", "impulse_force", "elastic_wall",
        "elastic_collision", "inelastic_collision", "momentum_projection",
        "momentum_vector",
        // Механика
        "stars", "oscillator", "ballistics",
    };
}

} // namespace phys::scenes
