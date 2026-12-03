// phys_engine: CLI. Каркас + демо + экспорт + интерактивный сервер.
// Полный парсер .scene-файлов появляется в блоке A (см. docs/DESIGN.md).
#include "phys/exporter.hpp"
#include "phys/integrator_verlet.hpp"
#include "phys/scenes.hpp"
#include "phys/server.hpp"
#include "ui_html.hpp" // сгенерирован tools/embed_html.py из tools/interactive.html
#include <cstdio>
#include <cstdlib>
#include <map>
#include <memory>
#include <string>
#include <vector>

#if defined(_WIN32)
#ifndef NOMINMAX // иначе windows.h объявляет макросы min/max,
#define NOMINMAX // конфликтующие со std::min/std::max
#endif
#include <windows.h> // SetConsoleOutputCP (UTF-8 в консоли)
#endif

namespace demo_stars {
struct DemoConfig;                 // определён в src/demo_stars.cpp
int run(const DemoConfig& cfg);    // полная конфигурация
int runWithOutdir(const std::string& outDir); // демо с заданным каталогом вывода
}

namespace {

// Экспорт траекторий сцены в JSON. Доп. пары аргументов «ключ число» —
// значения полей формы сцены (клампятся по диапазонам): например
// «phys_engine export hooke out.json conn 1».
int exportScene(const std::string& sceneId, const std::string& path,
                int argc, char** argv) {
    std::map<std::string, double> params;
    for (int i = 4; i + 1 < argc; i += 2)
        params[argv[i]] = std::atof(argv[i + 1]);

    phys::World world;
    phys::scenes::SceneMeta meta;
    if (!phys::scenes::buildScene(sceneId, params, world, meta)) {
        std::printf("export: неизвестная сцена '%s'\n", sceneId.c_str());
        return 2;
    }

    std::FILE* f = std::fopen(path.c_str(), "w");
    if (!f) {
        std::printf("export: не открыть '%s' для записи\n", path.c_str());
        return 1;
    }
    const std::string json = phys::exportSceneJson(meta, world);
    std::fwrite(json.data(), 1, json.size(), f);
    std::fclose(f);
    std::printf("export: %s — %ld кадров → %s\n", sceneId.c_str(),
                static_cast<long>(meta.duration / (meta.dt * 4)) + 1, path.c_str());
    return 0;
}

void usage() {
    std::printf(
        "phys_engine — учебный физический движок\n"
        "использование:\n"
        "  phys_engine              smoke-тест (свободное падение)\n"
        "  phys_engine demo [--outdir DIR]        демо «двойная звезда» (PNG+CSV)\n"
        "  phys_engine export <сцена> <out.json> [ключ значение …]  JSON сцены\n"
        "  phys_engine serve [--port N]           интерактивный UI (N=0 — авто)\n"
        "сцены: кинематика — uniform | avg_speed | accel | decel | uturn |\n"
        "       free_fall | horiz_throw | angled_throw | river_crossing | circular\n"
        "       динамика — net_force | third_law | hooke | friction | incline |\n"
        "       stack | atwood | elevator | gravitation | orbit | car_turn |\n"
        "       vert_circle\n"
        "       механика — stars | oscillator | ballistics\n");
}

} // namespace

int main(int argc, char** argv) {
#if defined(_WIN32)
    // Кириллица в консоли: исходники в UTF-8, а кодовая страница консоли
    // Windows по умолчанию CP866/CP1251 — переключаем на UTF-8.
    SetConsoleOutputCP(65001);
#endif
    if (argc > 1) {
        const std::string mode = argv[1];
        if (mode == "demo") {
            // phys_engine demo [--outdir DIR]
            std::string outDir = "output";
            for (int i = 2; i < argc - 1; ++i)
                if (std::string(argv[i]) == "--outdir") outDir = argv[i + 1];
            return demo_stars::runWithOutdir(outDir);
        }
        if (mode == "export") {
            // phys_engine export <scene> <out.json> [key value ...]
            if (argc < 4) {
                usage();
                return 2;
            }
            return exportScene(argv[2], argv[3], argc, argv);
        }
        if (mode == "serve") {
            // phys_engine serve [--port N] — N=0/нет — свободный порт.
            int port = 0;
            for (int i = 2; i < argc - 1; ++i)
                if (std::string(argv[i]) == "--port") port = std::atoi(argv[i + 1]);
            return phys::server::run(port, phys::server::kUiHtml);
        }
        if (mode == "help" || mode == "--help" || mode == "-h") {
            usage();
            return 0;
        }
        std::printf("phys_engine: неизвестный режим '%s'\n", argv[1]);
        usage();
        return 2;
    }

    // Smoke: свободное падение 1 с, сравнение с аналитикой.
    phys::World world;
    phys::Body b;
    b.pos = {0.0, 1.0};
    b.vel = {0.5, 0.0};
    b.setMass(2.0);
    world.addBody(b);
    world.setForces([](std::vector<phys::Body>& bodies) {
        for (auto& body : bodies)
            body.applyForce(phys::Vec2{0.0, -9.81 * body.mass});
    });
    world.setIntegrator(std::make_unique<phys::VelocityVerlet>());

    const double dt = 1.0 / 240.0;
    for (int i = 0; i < 240; ++i) world.step(dt); // 1 секунда
    const auto& after = world.bodies()[0];
    // Свободное падение с высоты 1 м: y(1с) = 1 - g/2 ≈ -3.905.
    std::printf("phys_engine smoke: y(1s) = %.3f (аналитика -3.905), x(1s) = %.3f\n",
                after.pos.y, after.pos.x);
    return 0;
}
