// ---------- Термодинамика: панель — кривые и диаграммы состояния ----
// Тепловые сцены — ВРЕМЕННЫЕ ряды (две прямые, лестница фаз, сходя-
// щиеся экспоненты, зеркальные E_k/Q, три кривые Q = ΔU + A);
// адиабата — pV с ПУНКТИРОМ изотермы (путь КРУЧЕ — сжатие греет);
// цикл — pV-прямоугольник с ЗАКРАШЕННОЙ площадью = работе за цикл.

// Диаграмма состояния (pV): пунктир-теория + измеренный путь + точка.
function drawTdState(scene, hud, ch, w, h, cfg) {
  const n = scene.frames.length;
  const kk = Math.min(n - 1, Math.round(state.frame));
  const px = cfg.xV, py = cfg.yP;
  const xa = Math.max(...px) * 1.1, ya = Math.max(...py) * 1.18;
  const mL = 40 * devicePixelRatio, mB = 16 * devicePixelRatio,
        mT = 6 * devicePixelRatio, mR = 8 * devicePixelRatio;
  const pw = w - mL - mR, ph = h - mT - mB;
  const X = v => mL + v / xa * pw, Y = v => mT + ph - v / ya * ph;
  ectx.save();
  ectx.beginPath();
  ectx.rect(mL, mT, pw, ph);
  ectx.clip();
  // теория — пунктир (изотерма стартовой T: p = NkT₁/V)
  ectx.strokeStyle = "rgba(139,150,179,0.95)";
  ectx.lineWidth = 1.6 * devicePixelRatio;
  ectx.setLineDash([5, 4]);
  ectx.beginPath();
  const x0 = xa * 0.03;
  for (let q = 0; q <= 160; q++) {
    const xv = x0 + (xa - x0) * q / 160;
    const yv = cfg.theory(xv);
    q ? ectx.lineTo(X(xv), Y(yv)) : ectx.moveTo(X(xv), Y(yv));
  }
  ectx.stroke();
  ectx.setLineDash([]);
  // измеренный путь (до текущего кадра)
  ectx.strokeStyle = "#5aa8e8";
  ectx.lineWidth = 2 * devicePixelRatio;
  ectx.beginPath();
  for (let q = 0; q <= kk; q++)
    q ? ectx.lineTo(X(px[q]), Y(py[q])) : ectx.moveTo(X(px[q]), Y(py[q]));
  ectx.stroke();
  ectx.restore();
  // текущая точка
  ectx.fillStyle = "#e8f1ff";
  ectx.strokeStyle = "#5aa8e8";
  ectx.lineWidth = 2 * devicePixelRatio;
  ectx.beginPath();
  ectx.arc(X(px[kk]), Y(py[kk]), 3.5 * devicePixelRatio, 0, Math.PI * 2);
  ectx.fill();
  ectx.stroke();
  ectx.strokeStyle = "rgba(139,150,179,0.45)";
  ectx.lineWidth = 1;
  ectx.strokeRect(mL, mT, pw, ph);
  // деления «1-2-5» из нуля
  const tick = max => {
    const raw = max / 4, pw2 = Math.pow(10, Math.floor(Math.log10(raw || 1)));
    let st = pw2 * 10;
    for (const m of [1, 2, 5, 10]) if (pw2 * m >= raw) { st = pw2 * m; break; }
    return st;
  };
  ectx.font = `${10 * devicePixelRatio}px system-ui`;
  ectx.fillStyle = "rgba(139,150,179,0.9)";
  ectx.textAlign = "right";
  ectx.textBaseline = "middle";
  for (let v = 0; v <= ya + 1e-9; v += tick(ya)) {
    const y = Y(v);
    if (y < mT - 2 || y > mT + ph + 2) continue;
    ectx.fillText(v.toFixed(0), mL - 4 * devicePixelRatio, y);
  }
  ectx.textAlign = "center";
  ectx.textBaseline = "top";
  for (let v = 0; v <= xa + 1e-9; v += tick(xa)) {
    const x = X(v);
    if (x > w - mR - 12 * devicePixelRatio) continue;
    ectx.fillText(v.toFixed(1), x, mT + ph + 4 * devicePixelRatio);
  }
  ectx.fillStyle = "rgba(139,150,179,0.9)";
  ectx.textAlign = "right";
  ectx.textBaseline = "alphabetic";
  ectx.fillText(cfg.yl, w - 4 * devicePixelRatio, mT + 8 * devicePixelRatio);
  ectx.textAlign = "left";
  ectx.fillText(cfg.xl, mL + 4 * devicePixelRatio, mT + ph - 4 * devicePixelRatio);
  ectx.textAlign = "left";
  ectx.font = `600 ${10.5 * devicePixelRatio}px system-ui`;
  ectx.fillStyle = "rgba(139,150,179,0.95)";
  ectx.fillText(cfg.tLbl, mL + 8 * devicePixelRatio, mT + 8 * devicePixelRatio);
}

// Цикл на pV: ПУНКТИР-прямоугольник теории + ЗАЛИВКА площади = A_цикла
// + измеренный путь газа поверх.
function drawTdCycle(scene, hud, ch, w, h) {
  const n = scene.frames.length;
  const kk = Math.min(n - 1, Math.round(state.frame));
  const px = ch(1), py = ch(0);               // V (теория), p (измерение)
  const V1 = hud.V1, V2 = hud.V2, pL = hud.pL, pH = hud.pH;
  const xa = V2 * 1.14, ya = pH * 1.16;
  const mL = 40 * devicePixelRatio, mB = 16 * devicePixelRatio,
        mT = 6 * devicePixelRatio, mR = 8 * devicePixelRatio;
  const pw = w - mL - mR, ph = h - mT - mB;
  const X = v => mL + v / xa * pw, Y = v => mT + ph - v / ya * ph;
  // ЗАКРАШЕННАЯ площадь цикла = полезная работа (пока фаза пройдена)
  const u = Math.min(4, kk / (n - 1) * 4);
  const full = u >= 3.99 ? 1 : 0;
  ectx.fillStyle = "rgba(255,209,102,0.16)";
  ectx.fillRect(X(V1), Y(pH), X(V2) - X(V1), Y(pL) - Y(pH));
  ectx.strokeStyle = "#ffd166";
  ectx.lineWidth = 1.2 * devicePixelRatio;
  ectx.strokeRect(X(V1), Y(pH), X(V2) - X(V1), Y(pL) - Y(pH));
  // измеренный путь газа по циклу
  ectx.strokeStyle = "#5aa8e8";
  ectx.lineWidth = 2 * devicePixelRatio;
  ectx.beginPath();
  for (let q = 0; q <= kk; q++)
    q ? ectx.lineTo(X(px[q]), Y(py[q])) : ectx.moveTo(X(px[q]), Y(py[q]));
  ectx.stroke();
  // текущая точка
  ectx.fillStyle = "#e8f1ff";
  ectx.strokeStyle = "#5aa8e8";
  ectx.beginPath();
  ectx.arc(X(px[kk]), Y(py[kk]), 3.5 * devicePixelRatio, 0, Math.PI * 2);
  ectx.fill();
  ectx.stroke();
  ectx.strokeStyle = "rgba(139,150,179,0.45)";
  ectx.lineWidth = 1;
  ectx.strokeRect(mL, mT, pw, ph);
  // деления
  const tick = max => {
    const raw = max / 4, pw2 = Math.pow(10, Math.floor(Math.log10(raw || 1)));
    let st = pw2 * 10;
    for (const m of [1, 2, 5, 10]) if (pw2 * m >= raw) { st = pw2 * m; break; }
    return st;
  };
  ectx.font = `${10 * devicePixelRatio}px system-ui`;
  ectx.fillStyle = "rgba(139,150,179,0.9)";
  ectx.textAlign = "right";
  ectx.textBaseline = "middle";
  for (let v = 0; v <= ya + 1e-9; v += tick(ya)) {
    const y = Y(v);
    if (y < mT - 2 || y > mT + ph + 2) continue;
    ectx.fillText(v.toFixed(0), mL - 4 * devicePixelRatio, y);
  }
  ectx.textAlign = "center";
  ectx.textBaseline = "top";
  for (let v = 0; v <= xa + 1e-9; v += tick(xa)) {
    const x = X(v);
    if (x > w - mR - 12 * devicePixelRatio) continue;
    ectx.fillText(v.toFixed(1), x, mT + ph + 4 * devicePixelRatio);
  }
  ectx.textAlign = "right";
  ectx.textBaseline = "alphabetic";
  ectx.fillText("p, Па", w - 4 * devicePixelRatio, mT + 8 * devicePixelRatio);
  ectx.textAlign = "left";
  ectx.fillText("V, м³", mL + 4 * devicePixelRatio, mT + ph - 4 * devicePixelRatio);
  // вершины цикла + η
  ectx.font = `600 ${10.5 * devicePixelRatio}px system-ui`;
  ectx.fillStyle = "#ffd166";
  ectx.textAlign = "center";
  ectx.fillText("площадь = A_цикла", (X(V1) + X(V2)) / 2,
                (Y(pH) + Y(pL)) / 2);
  ectx.fillStyle = "rgba(232,241,255,0.9)";
  ectx.fillText("① нагрев V₁", X(V1), Y(pH) - 6 * devicePixelRatio);
  ectx.fillText("② расширение", X(V2), Y(pH) - 6 * devicePixelRatio);
  ectx.fillText("③ охлаждение", X(V2), Y(pL) + 14 * devicePixelRatio);
  ectx.fillText("④ сжатие", X(V1), Y(pL) + 14 * devicePixelRatio);
  const eta = (100 * (hud.eta || 0)).toFixed(0),
        etaC = (100 * (hud.etaC || 0)).toFixed(0);
  ectx.fillStyle = "#7ce38b";
  ectx.textAlign = "left";
  ectx.fillText(`η = A/Q₁ = ${eta}% < η_Карно = ${etaC}%`,
                mL + 8 * devicePixelRatio, mT + 8 * devicePixelRatio);
}

function drawTdPanel(scene, w, h) {
  const n = scene.frames.length;
  if (n < 2) return;
  const fr = scene.frames;
  const hud = (scene.hydro && scene.hydro.hud) || scene.hud || {};
  const vals = scene.frameVals || [];
  const ch = i => vals.map(v => (v && v[i] !== undefined) ? v[i] : 0);
  // Диаграммы состояния
  if (scene.id === "td_adiabat")
    return drawTdState(scene, hud, ch, w, h, {
      xV: ch(1), yP: ch(0), xl: "V, м³", yl: "p, Па",
      theory: V => ((hud.N || 40) * (hud.k || 0.004) * (hud.T1 || 300)) / V,
      tLbl: "пунктир: изотерма p = NkT₁/V — адиабата идёт КРУЧЕ (сжатие греет)",
    });
  if (scene.id === "td_cycle")
    return drawTdCycle(scene, hud, ch, w, h);
  // Временные ряды
  let series = [], units = "";
  if (scene.id === "td_capacity") {
    series = [
      { arr: ch(0), color: "#ff7b72", lbl: "T_сталь" },
      { arr: ch(1), color: "#5aa8e8", lbl: "T_вода" },
    ];
    units = "T, °C";
  } else if (scene.id === "td_phases") {
    series = [{ arr: ch(0), color: "#ffd166", lbl: "T" }];
    units = "T, °C";
  } else if (scene.id === "td_balance") {
    series = [
      { arr: ch(0), color: "#ff7b72", lbl: "T_сталь" },
      { arr: ch(1), color: "#5aa8e8", lbl: "T_вода" },
      { arr: ch(2), color: "#e8f1ff", lbl: "T_равн", dash: true },
    ];
    units = "T, °C";
  } else if (scene.id === "td_mech_heat") {
    series = [
      { arr: ch(0), color: "#5aa8e8", lbl: "E_k" },
      { arr: ch(1), color: "#ffb347", lbl: "Q" },
      { arr: ch(0).map((v, k) => v + ch(1)[k]), color: "#7ce38b",
        lbl: "E_k+Q = const", dash: true },
    ];
    units = "E, Дж";
  } else if (scene.id === "td_first_law") {
    series = [
      { arr: ch(0), color: "#e8f1ff", lbl: "Q", dash: true },
      { arr: ch(1), color: "#5aa8e8", lbl: "ΔU" },
      { arr: ch(2), color: "#ffb347", lbl: "A = pΔV" },
    ];
    units = "энергия, Дж";
  } else if (scene.id === "td_second") {
    series = [
      { arr: ch(0), color: "#ff7b72", lbl: "T_лев" },
      { arr: ch(1), color: "#5aa8e8", lbl: "T_прав" },
    ];
    units = "T, К";
  } else return;
  tdSeriesPlot(scene, series, units, w, h);
}
