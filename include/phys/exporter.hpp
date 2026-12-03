// phys_engine: прогон сцены и сериализация траекторий в JSON.
// Единый код для CLI export и интерактивного сервера: числа в плеере,
// CSV и MP4 считаются одним и тем же ядром World + интегратор.
#pragma once
#include "phys/scenes.hpp"
#include <string>

namespace phys {

struct ExportOpts {
    int sampleEvery = 4; // кадр каждые N шагов интегратора (4 → 60 к/с)
};

/// Прогоняет сцену в world до meta.duration (или meta.stopWhen) и
/// возвращает JSON: мета сцены, поля формы, кадры [t, [[x,y,vx,vy]...], E],
/// E0, driftMax, nFrames.
std::string exportSceneJson(const scenes::SceneMeta& meta, World& world,
                            const ExportOpts& opts = {});

} // namespace phys
