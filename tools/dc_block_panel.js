// ---------- Электрический ток: панели графиков (раздел dc) ----------
// Времянные ряды (tdSeriesPlot) и диаграммы состояния (drawElXY):
// ВАХ I(U) для резистора/диода, колокол P(R) с максимумом ε²/4r,
// делитель U₁+U₂ = U, токи ветвей I = I₁+I₂, ступени источников,
// нагрев T/R/Q, ионизация (рост-плато-спад), Ричардсон и приборы.
function drawDcPanel(scene, w, h) {
  const n = scene.frames.length;
  if (n < 2) return;
  const hud = (scene.hydro && scene.hydro.hud) || scene.hud || {};
  const vals = scene.frameVals || [];
  const ch = i => vals.map(v => (v && v[i] !== undefined) ? v[i] : 0);
  const kk = Math.min(n - 1, Math.round(state.frame));

  // ВАХ: I(U) — прямая резистора или излом диода (пунктир — модель)
  if (scene.id === "dc_ohm") {
    const diode = (hud.mode || 0) >= 0.5;
    return drawElXY(scene, ch(0), ch(1), U =>
      diode ? (U > 0.6 ? (U - 0.6) / (hud.Rd || 5) : 0)
            : U / (hud.R || 20),
      "U, В", "I, А",
      diode ? "ВАХ диода: порог 0.6 В, обратная ветвь — ноль"
            : `ВАХ резистора: I = U/${hud.R || 20}`,
      false, w, h,
      [["U", ch(0)[kk], "#5aa8e8", "В"],
       ["I", ch(1)[kk], "#ff9d2e", "А"]]);
  }

  // Энергобаланс: P(R) — колокол с пунктиром теории, точка текущая
  if (scene.id === "dc_balance") {
    const emf = hud.emf || 10, r = hud.r || 2;
    return drawElXY(scene, ch(0), ch(1),
      R => emf * emf * R / ((R + r) * (R + r)),
      "R, Ом", "P, Вт",
      `P = ε²R/(R+r)² · пунктир: P_max = ε²/4r = ${hud.Pmax || 12.5} Вт при R = r`,
      false, w, h,
      [["R", ch(0)[kk], "#8b96b3", "Ом"],
       ["P_пол", ch(1)[kk], "#ffd166", "Вт"],
       ["P_пот", ch(2)[kk], "#ff7b72", "Вт"],
       ["η", ch(4)[kk], "#5aa8e8", ""]]);
  }

  // Времянные ряды по сценам
  let series = [], units = "";
  if (scene.id === "dc_current") {
    series = [
      { arr: ch(0), color: "#ffd166", lbl: "q" },
      { arr: ch(1), color: "#ff9d2e", lbl: "I" },
      { arr: ch(2), color: "#5aa8e8", lbl: "I_ср" },
    ];
    units = "q Кл; I А";
  } else if (scene.id === "dc_density") {
    series = [
      { arr: ch(0).map(v => v * 1000), color: "#5aa8e8", lbl: "v" },
      { arr: ch(1), color: "#ff9d2e", lbl: "I" },
      { arr: ch(2).map(v => v / 1e6), color: "#ffd166", lbl: "j" },
    ];
    units = "v мм/с; I А; j А/мм²";
  } else if (scene.id === "dc_resistance") {
    series = [
      { arr: ch(1), color: "#ff7b72", lbl: "R" },
      { arr: ch(2), color: "#5aa8e8", lbl: "I" },
    ];
    units = "R Ом; I А";
  } else if (scene.id === "dc_series") {
    series = [
      { arr: ch(0), color: "#ffd166", lbl: "I" },
      { arr: ch(1), color: "#ff7b72", lbl: "U₁" },
      { arr: ch(2), color: "#5aa8e8", lbl: "U₂" },
    ];
    units = "I А; U В";
  } else if (scene.id === "dc_parallel") {
    series = [
      { arr: ch(0), color: "#ffd166", lbl: "I = I₁+I₂" },
      { arr: ch(1), color: "#ff7b72", lbl: "I₁" },
      { arr: ch(2), color: "#5aa8e8", lbl: "I₂" },
    ];
    units = "I, А";
  } else if (scene.id === "dc_full") {
    series = [
      { arr: ch(1), color: "#ffd166", lbl: "I" },
      { arr: ch(2), color: "#5aa8e8", lbl: "U_кл" },
      { arr: ch(2).map(() => hud.emf || 12), color: "#e8f1ff",
        lbl: "ε", dash: true },
    ];
    units = "I А; U В";
  } else if (scene.id === "dc_batteries") {
    series = [
      { arr: ch(0), color: "#ff7b72", lbl: "ε_экв" },
      { arr: ch(1), color: "#ffd166", lbl: "I" },
      { arr: ch(2), color: "#5aa8e8", lbl: "U_кл" },
    ];
    units = "ε В; I А";
  } else if (scene.id === "dc_joule") {
    series = [
      { arr: ch(0), color: "#ff7b72", lbl: "T" },
      { arr: ch(2), color: "#5aa8e8", lbl: "R" },
      { arr: ch(3), color: "#e8f1ff", lbl: "Q" },
    ];
    units = "T °C; R Ом; Q Дж";
  } else if (scene.id === "dc_electrolysis") {
    series = [
      { arr: ch(0), color: "#ffd166", lbl: "m" },
      { arr: ch(1), color: "#5aa8e8", lbl: "q", dash: true },
    ];
    units = "m мг; q Кл";
  } else if (scene.id === "dc_gas") {
    series = [
      { arr: ch(0), color: "#5aa8e8", lbl: "n" },
      { arr: ch(1), color: "#ffd166", lbl: "I" },
    ];
    units = "n пар; I пар/с";
  } else if (scene.id === "dc_vacuum") {
    series = [
      { arr: ch(0).map(v => v / 1000), color: "#ff7b72",
        lbl: "T" },
      { arr: ch(2), color: "#ffd166", lbl: "I" },
    ];
    units = "кК; А";
  } else if (scene.id === "dc_meters") {
    series = [
      { arr: ch(0), color: "#ff7b72", lbl: "U_изм" },
      { arr: ch(1), color: "#e8f1ff", lbl: "U_ист", dash: true },
      { arr: ch(2), color: "#8b96b3", lbl: "ош." },
    ];
    units = "U В; ош. %";
  } else return;
  tdSeriesPlot(scene, series, units, w, h);
}
