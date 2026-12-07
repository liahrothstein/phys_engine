// ---------- Термодинамика: приборы и сцены (раздел td) ----------
// Всё, что симулируется из конспекта «Термодинамика»: теплоёмкость,
// фазовые превращения, тепловой баланс, трение→тепло, первый закон,
// адиабата, цикл с КПД, второе начало. Тела — декорации «вещества»
// (или молекулы-шары у газовых сцен), физика — в каналах кадра.

// Термометр: трубка + шкала + «ртуть» (уровень frac ∈ [0,1]).
function tdThermo(x, yTop, yBot, frac, title, color) {
  const wT = 9 * devicePixelRatio;
  ctx.strokeStyle = "#8a94a6";
  ctx.lineWidth = 1.6 * devicePixelRatio;
  ctx.fillStyle = "rgba(12,16,32,0.72)";
  ctx.beginPath();
  ctx.roundRect(x - wT / 2, yTop, wT, yBot - yTop, wT / 2);
  ctx.fill();
  ctx.stroke();
  const f = Math.max(0, Math.min(1, frac));
  const yB = yBot - wT * 0.9, yT = yTop + wT;
  const my = yB - f * (yB - yT);
  ctx.fillStyle = color;
  ctx.fillRect(x - wT * 0.27, my, wT * 0.54, yB - my);
  ctx.beginPath();
  ctx.arc(x, yB, wT * 0.5, 0, Math.PI * 2);
  ctx.fill();
  ctx.fillStyle = "rgba(232,241,255,0.95)";
  ctx.font = `600 ${10.5 * devicePixelRatio}px system-ui`;
  ctx.textAlign = "center";
  ctx.textBaseline = "alphabetic";
  ctx.fillText(title, x, yTop - 5 * devicePixelRatio);
}

// Горелка: тумба + живое пламя (мерцает по t, высота ∝ √P).
function tdBurner(x, yTop, t, power) {
  ctx.fillStyle = "#3a4258";
  ctx.fillRect(x - 17 * devicePixelRatio, yTop,
               34 * devicePixelRatio, 9 * devicePixelRatio);
  ctx.strokeStyle = "#2c3752";
  ctx.lineWidth = 1;
  ctx.strokeRect(x - 17 * devicePixelRatio, yTop,
                 34 * devicePixelRatio, 9 * devicePixelRatio);
  const pk = Math.min(1.6, Math.sqrt((power || 1000) / 1000));
  const fl = (15 + 7 * Math.sin(t * 11 + x * 0.13)) * devicePixelRatio * pk;
  const tongues = [[-9, 0.55, "rgba(255,158,61,0.9)"],
                   [0, 1, "rgba(255,209,102,0.95)"],
                   [8, 0.7, "rgba(255,123,114,0.9)"]];
  for (const [dx, sc, col] of tongues) {
    const fx = x + dx * devicePixelRatio, hF = fl * sc;
    const g = ctx.createLinearGradient(fx, yTop, fx, yTop - hF);
    g.addColorStop(0, col);
    g.addColorStop(1, "rgba(255,240,180,0.0)");
    ctx.fillStyle = g;
    ctx.beginPath();
    ctx.moveTo(fx - 5.5 * devicePixelRatio * sc, yTop);
    ctx.quadraticCurveTo(fx - 1.5 * devicePixelRatio, yTop - hF * 0.62,
                         fx, yTop - hF);
    ctx.quadraticCurveTo(fx + 1.5 * devicePixelRatio, yTop - hF * 0.62,
                         fx + 5.5 * devicePixelRatio * sc, yTop);
    ctx.closePath();
    ctx.fill();
  }
}

// Прибор-столбик (как в PhET): чип + трубка + ртуть + значение.
function tdGauge(w, h, name, v, v1, v2, unit, color, slot) {
  const cx = w - (46 + slot * 96) * devicePixelRatio;
  const gy0 = (h - 108) * devicePixelRatio, gh = 84 * devicePixelRatio;
  const gwd = 13 * devicePixelRatio, gx = cx - gwd / 2;
  ctx.fillStyle = "rgba(12,16,32,0.82)";
  ctx.strokeStyle = "#2c3752";
  ctx.lineWidth = 1 * devicePixelRatio;
  ctx.beginPath();
  ctx.roundRect(cx - 40 * devicePixelRatio, gy0 - 30 * devicePixelRatio,
                80 * devicePixelRatio, gh + 36 * devicePixelRatio,
                8 * devicePixelRatio);
  ctx.fill();
  ctx.stroke();
  const f = Math.max(0, Math.min(1, (v - v1) / ((v2 - v1) || 1)));
  ctx.fillStyle = "rgba(232,241,255,0.08)";
  ctx.fillRect(gx, gy0, gwd, gh);
  ctx.fillStyle = color;
  ctx.fillRect(gx, gy0 + gh * (1 - f), gwd, gh * f);
  ctx.strokeStyle = "rgba(139,150,179,0.75)";
  ctx.lineWidth = 1;
  ctx.strokeRect(gx, gy0, gwd, gh);
  ctx.fillStyle = "rgba(232,241,255,0.95)";
  ctx.font = `600 ${10.5 * devicePixelRatio}px system-ui`;
  ctx.textAlign = "center";
  ctx.textBaseline = "alphabetic";
  ctx.fillText(name, cx, gy0 - 16 * devicePixelRatio);
  ctx.fillText(`${Math.abs(v) >= 100 ? v.toFixed(0) : v.toFixed(1)} ${unit}`,
               cx, gy0 - 4 * devicePixelRatio);
}

function drawTdScene(scene, st, view, w, h) {
  const hud = (scene.hydro && scene.hydro.hud) || scene.hud || {};
  const P = (x, y) => project([x, y], view, w, h);
  const t = st.t;
  const idx = Math.min(scene.frames.length - 1, Math.floor(state.frame));
  const fv = (scene.frameVals && scene.frameVals[idx]) || [];
  const val = i => +fv[i] || 0;
  const vals = scene.frameVals || [];
  const ch = i => vals.map(v => (v && v[i] !== undefined) ? v[i] : 0);

  // ---- Теплоёмкость: две горелки, два термометра, одинаковый Q ----
  if (scene.id === "td_capacity") {
    const T0 = hud.T0 || 20;
    const tMax = Math.max(...ch(0)) + 2;
    for (let k = 0; k < 2; k++) {
      const b = st.bodies[k], T = val(k);
      const gy = P(b[0], 0.42)[1];
      tdBurner(P(b[0], 0)[0], gy, t, hud.P || 1000);
      const top = P(b[0], 1.55), bot = P(b[0], 2.85);
      tdThermo(P(b[0], 0)[0], top[1], bot[1],
               (T - T0) / (tMax - T0),
               k ? `вода: ${T.toFixed(1)} °C` : `сталь: ${T.toFixed(1)} °C`,
               k ? "#5aa8e8" : "#ff7b72");
    }
    const q = P(2.35, 0.15);
    placeLabel(`Q = Pt = ${(val(2) / 1000).toFixed(1)} кДж — каждой поровну`,
               "#ffd166", q[0], q[1], 0, -1, 11);
    const cap = P(2.35, 3.1);
    placeLabel(`вода греется в ${(hud.c_w / hud.c_st).toFixed(1)} раза медленнее: c_в = ${(hud.c_w / 1000).toFixed(1)} кДж/(кг·К) против c_ст = ${hud.c_st}`,
               "#8cc8ff", cap[0], cap[1], 0, -1, 10.5);
    return;
  }

  // ---- Фазовые превращения: кастрюля с веществом + плато ----
  if (scene.id === "td_phases") {
    const T = val(0);
    const L = P(1.55, 1.5), Rr = P(3.25, 1.5),
          Rb = P(3.25, 0.42), Lb = P(1.55, 0.42);
    // содержимое по фазе
    ctx.save();
    ctx.beginPath();
    ctx.rect(L[0], L[1], Rr[0] - L[0], Rb[1] - L[1]);
    ctx.clip();
    if (T < 0.5) {          // лёд (и плавление)
      ctx.fillStyle = "rgba(168,214,255,0.88)";
      ctx.fillRect(L[0], L[1], Rr[0] - L[0], Rb[1] - L[1]);
      // «кристаллы» — решётка штрихов
      ctx.strokeStyle = "rgba(255,255,255,0.5)";
      ctx.lineWidth = 1.4 * devicePixelRatio;
      for (let q = 0; q < 7; q++) {
        const yy = L[1] + (Rb[1] - L[1]) * q / 6;
        ctx.beginPath();
        ctx.moveTo(L[0] + q * 5 * devicePixelRatio, yy);
        ctx.lineTo(Rr[0] - q * 5 * devicePixelRatio, yy + 7 * devicePixelRatio);
        ctx.stroke();
      }
    } else if (T < 99.5) {  // вода
      ctx.fillStyle = "rgba(60,130,220,0.78)";
      ctx.fillRect(L[0], L[1], Rr[0] - L[0], Rb[1] - L[1]);
    } else {                // кипение и пар
      ctx.fillStyle = "rgba(120,150,190,0.35)";
      ctx.fillRect(L[0], L[1], Rr[0] - L[0], Rb[1] - L[1]);
      for (let q = 0; q < 14; q++) {   // пузыри поднимаются
        const bx = L[0] + (0.13 + 0.74 * ((q * 37) % 17) / 17) *
                   (Rr[0] - L[0]);
        const by = Rb[1] - ((t * 60 + q * 53) % 170) / 170 *
                   (Rb[1] - L[1]);
        ctx.fillStyle = "rgba(220,240,255,0.55)";
        ctx.beginPath();
        ctx.arc(bx, by, (2.4 + (q % 3)) * devicePixelRatio, 0,
                Math.PI * 2);
        ctx.fill();
      }
    }
    ctx.restore();
    // стенки сосуда
    ctx.strokeStyle = "#8a94a6";
    ctx.lineWidth = 3.5 * devicePixelRatio;
    ctx.beginPath();
    ctx.moveTo(Lb[0], Lb[1]); ctx.lineTo(L[0], L[1]);
    ctx.lineTo(Rr[0], Rr[1]); ctx.lineTo(Rb[0], Rb[1]);
    ctx.stroke();
    // горелка под дном
    tdBurner(P(2.4, 0)[0], Rb[1] + 3 * devicePixelRatio, t, hud.P || 25000);
    // термометр справа
    const top = P(3.65, 0.6), bot = P(3.65, 2.1);
    tdThermo(P(3.65, 0)[0], top[1], bot[1],
             (T - (hud.T0 || -20)) / 145,
             `T = ${T.toFixed(0)} °C`, "#ff7b72");
    // подпись фазы
    const ph = T < -0.5 ? "лёд: c = 2.1 кДж/(кг·К)" :
               T < 0.5 ? "ПЛАВЛЕНИЕ: Q = λm — T стоит на 0 °C" :
               T < 99.5 ? "вода: c = 4.2 кДж/(кг·К)" :
               T < 100.5 ? "КИПЕНИЕ: Q = Lm — T стоит на 100 °C" :
               `пар: c = 2.1 кДж/(кг·К)`;
    placeLabel(ph, "#ffd166", P(2.4, 1.75)[0], P(2.4, 1.75)[1],
               0, -1, 11);
    placeLabel(`Q = ${(val(1) / 1000).toFixed(0)} кДж = P·t`,
               "#e8f1ff", P(2.4, 2.05)[0], P(2.4, 2.05)[1], 0, -1, 11);
    return;
  }

  // ---- Тепловой баланс: калориметр, сталь в воде ----
  if (scene.id === "td_balance") {
    // калориметр: двойные стенки + штриховка-изоляция
    const L = P(1.1, 1.42), Rr = P(3.7, 1.42),
          Rb = P(3.7, 0.28), Lb = P(1.1, 0.28);
    ctx.fillStyle = "rgba(60,130,220,0.45)";      // вода
    ctx.fillRect(L[0], L[1], Rr[0] - L[0], Rb[1] - L[1]);
    ctx.strokeStyle = "#6b7690";
    ctx.lineWidth = 3 * devicePixelRatio;
    ctx.beginPath();
    ctx.moveTo(Lb[0], Lb[1]); ctx.lineTo(L[0], L[1]);
    ctx.lineTo(Rr[0], Rr[1]); ctx.lineTo(Rb[0], Rb[1]);
    ctx.stroke();
    ctx.strokeStyle = "rgba(139,150,179,0.55)";   // изоляция
    ctx.lineWidth = 1.2 * devicePixelRatio;
    for (let q = 0; q < 22; q++) {
      const xx = L[0] + q * (Rr[0] - L[0]) / 21;
      ctx.beginPath();
      ctx.moveTo(xx - 4 * devicePixelRatio, Rb[1] + 4 * devicePixelRatio);
      ctx.lineTo(xx + 4 * devicePixelRatio, Rb[1] + 11 * devicePixelRatio);
      ctx.stroke();
    }
    placeLabel("калориметр: потерь тепла нет", "#8cc8ff",
               P(2.4, 1.62)[0], P(2.4, 1.62)[1], 0, -1, 10.5);
    // термометры над телами: сталь (тело 0) и вода (тело 1)
    const bS = st.bodies[0], bW = st.bodies[1];
    const tMax = Math.max(...ch(0)) + 10, tMin = Math.min(...ch(1)) - 5;
    const sTop = P(bS[0], 1.6), sBot = P(bS[0], 2.9);
    tdThermo(P(bS[0], 0)[0], sTop[1], sBot[1],
             (val(0) - tMin) / (tMax - tMin),
             `сталь: ${val(0).toFixed(0)} °C`, "#ff7b72");
    const wTop = P(bW[0], 1.75), wBot = P(bW[0], 2.9);
    tdThermo(P(bW[0], 0)[0], wTop[1], wBot[1],
             (val(1) - tMin) / (tMax - tMin),
             `вода: ${val(1).toFixed(1)} °C`, "#5aa8e8");
    placeLabel(`T_равн = ${val(2).toFixed(1)} °C — из ΣQ = 0`, "#e8f1ff",
               P(2.4, 3.15)[0], P(2.4, 3.15)[1], 0, -1, 11);
    return;
  }

  // ---- Трение: брусок, разметка пути, свечение тепла ----
  if (scene.id === "td_mech_heat") {
    const b = st.bodies[0];
    // земля: линия + штриховка
    const g0 = P(0, 0), g1 = P((hud.sStop || 90) + 4, 0);
    ctx.strokeStyle = "#6b7690";
    ctx.lineWidth = 3 * devicePixelRatio;
    ctx.beginPath();
    ctx.moveTo(g0[0], g0[1]); ctx.lineTo(g1[0], g1[1]);
    ctx.stroke();
    ctx.strokeStyle = "rgba(107,118,144,0.5)";
    ctx.lineWidth = 1.2 * devicePixelRatio;
    for (let x = 0; x < (hud.sStop || 90) + 4; x += 4) {
      const p = P(x, 0);
      ctx.beginPath();
      ctx.moveTo(p[0], p[1]);
      ctx.lineTo(p[0] - 8 * devicePixelRatio, p[1] + 9 * devicePixelRatio);
      ctx.stroke();
    }
    // метки пути каждые 20 м
    ctx.fillStyle = "rgba(139,150,179,0.9)";
    ctx.font = `${10 * devicePixelRatio}px system-ui`;
    ctx.textAlign = "center";
    for (let x = 0; x <= (hud.sStop || 90); x += 20) {
      const p = P(x, 0);
      ctx.fillRect(p[0] - 1, p[1] + 12 * devicePixelRatio,
                   2, 6 * devicePixelRatio);
      ctx.fillText(x + " м", p[0], p[1] + 30 * devicePixelRatio);
    }
    // стоп-линия: тормозной путь
    const sp = P(hud.sStop || 0, 0);
    ctx.strokeStyle = "#ffd166";
    ctx.lineWidth = 2 * devicePixelRatio;
    ctx.setLineDash([6, 4]);
    ctx.beginPath();
    ctx.moveTo(sp[0], sp[1] - 40 * devicePixelRatio);
    ctx.lineTo(sp[0], sp[1]);
    ctx.stroke();
    ctx.setLineDash([]);
    placeLabel(`s_торм = v₀²/(2μg) = ${(hud.sStop || 0).toFixed(0)} м`,
               "#ffd166", sp[0], sp[1] - 46 * devicePixelRatio, 0, -1, 11);
    // свечение тепла под бруском ∝ Q
    const qf = Math.min(1, val(1) / (hud.Q || 900));
    const bp = P(b[0], b[1] - 0.4);
    const gg = ctx.createRadialGradient(bp[0], bp[1], 2, bp[0], bp[1],
                                        (30 + 50 * qf) * devicePixelRatio);
    gg.addColorStop(0, `rgba(255,140,60,${0.55 * qf})`);
    gg.addColorStop(1, "rgba(255,140,60,0)");
    ctx.fillStyle = gg;
    ctx.beginPath();
    ctx.arc(bp[0], bp[1], (30 + 50 * qf) * devicePixelRatio, 0,
            Math.PI * 2);
    ctx.fill();
    // стрелка скорости над бруском
    const v = b[2];
    if (Math.abs(v) > 0.3) {
      const a0 = P(b[0], b[1] + 1.05), a1 = [a0[0] + v * 9 * devicePixelRatio, a0[1]];
      ctx.strokeStyle = "#7ce38b";
      ctx.lineWidth = 3 * devicePixelRatio;
      ctx.beginPath();
      ctx.moveTo(a0[0], a0[1]); ctx.lineTo(a1[0], a1[1]);
      ctx.stroke();
      ctx.beginPath();
      ctx.moveTo(a1[0] + 8 * devicePixelRatio, a1[1]);
      ctx.lineTo(a1[0] - 2 * devicePixelRatio, a1[1] - 5 * devicePixelRatio);
      ctx.lineTo(a1[0] - 2 * devicePixelRatio, a1[1] + 5 * devicePixelRatio);
      ctx.closePath();
      ctx.fillStyle = "#7ce38b";
      ctx.fill();
      placeLabel(`v = ${v.toFixed(1)} м/с`, "#7ce38b",
                 (a0[0] + a1[0]) / 2, a0[1] - 10 * devicePixelRatio,
                 0, -1, 11);
    }
    placeLabel(`Q = μmg·s = ${val(1).toFixed(0)} Дж → ΔT = ${(val(2) - 20).toFixed(2)} K`,
               "#ffb347", P(b[0], b[1] + 1.5)[0],
               P(b[0], b[1] + 1.5)[1], 0, -1, 11);
    return;
  }

  // ---- Газовые сцены: коробка + поршень + нагрев/изоляция ----
  if (["td_first_law", "td_adiabat", "td_cycle"].includes(scene.id)) {
    const H = hud.H || 2.25;
    const Vi = scene.id === "td_first_law" ? 4 :
               scene.id === "td_adiabat" ? 1 : 1;
    const wallX = val(Vi) / (H * 1);
    const bx0 = P(0, 0), bx1 = P(wallX, 0),
          bx2 = P(wallX, H), bx3 = P(0, H);
    // изоляция у адиабаты: штриховка снаружи
    if (scene.id === "td_adiabat") {
      ctx.strokeStyle = "rgba(255,209,102,0.75)";
      ctx.lineWidth = 1.4 * devicePixelRatio;
      const hatch = (x0, y0, x1, y1, nx, ny) => {
        for (let q = 0; q < 16; q++) {
          const f = q / 15;
          ctx.beginPath();
          ctx.moveTo(x0 + (x1 - x0) * f, y0 + (y1 - y0) * f);
          ctx.lineTo(x0 + (x1 - x0) * f - nx * 9 * devicePixelRatio,
                     y0 + (y1 - y0) * f + ny * 9 * devicePixelRatio);
          ctx.stroke();
        }
      };
      hatch(bx0[0], bx0[1], bx3[0], bx3[1], -1, 0);   // левая
      hatch(bx0[0], bx0[1], bx1[0], bx1[1], 0, 1);    // пол
      hatch(bx3[0], bx3[1], bx2[0], bx2[1], 0, 1);     // потолок
      placeLabel("Q = 0: стенки изолированы", "#ffd166",
                 P(wallX / 2, H + 0.32)[0], P(wallX / 2, H + 0.32)[1],
                 0, -1, 11);
    }
    // коробка
    ctx.strokeStyle = "#6b7690";
    ctx.lineWidth = 3.5 * devicePixelRatio;
    ctx.beginPath();
    ctx.moveTo(bx0[0], bx0[1]); ctx.lineTo(bx1[0], bx1[1]);
    ctx.lineTo(bx2[0], bx2[1]); ctx.lineTo(bx3[0], bx3[1]);
    ctx.closePath();
    ctx.stroke();
    // поршень: тарелка + шток вверх; first_law — груз на штоке
    ctx.strokeStyle = "#8a94a6";
    ctx.lineWidth = 11 * devicePixelRatio;
    ctx.beginPath();
    ctx.moveTo(bx1[0], bx1[1]); ctx.lineTo(bx2[0], bx2[1]);
    ctx.stroke();
    ctx.lineWidth = 5 * devicePixelRatio;
    ctx.beginPath();
    ctx.moveTo(bx2[0], H / 2); ctx.lineTo(bx2[0], bx2[1]);
    ctx.stroke();
    if (scene.id === "td_first_law") {
      const up = P(wallX, H + 0.42);
      const g = 22 * devicePixelRatio, gw = g * 1.7;
      ctx.fillStyle = "rgba(138,148,166,0.4)";
      ctx.fillRect(up[0] - gw / 2, up[1] - g, gw, g);
      ctx.strokeStyle = "#8a94a6";
      ctx.lineWidth = 3 * devicePixelRatio;
      ctx.strokeRect(up[0] - gw / 2, up[1] - g, gw, g);
      placeLabel("груз: p = const", "#8cc8ff", up[0] - 34 * devicePixelRatio,
                 up[1] - g / 2, 0, -1, 10.5);
    }
    // нагреватель/холодильник под коробкой
    if (scene.id === "td_first_law") {
      tdBurner(P(wallX / 2, 0)[0], bx0[1] + 3 * devicePixelRatio, t,
               20000);
      placeLabel("нагрев: Q = ΔU + A", "#ffd166",
                 P(wallX / 2, 0.14)[0], P(wallX / 2, 0.14)[1], 0, -1, 11);
    } else if (scene.id === "td_cycle") {
      const half = t < (scene.frames[scene.frames.length - 1][0] / 2);
      const cx = P(wallX / 2, 0)[0];
      if (half) tdBurner(cx, bx0[1] + 3 * devicePixelRatio, t, 20000);
      else {
        ctx.fillStyle = "rgba(90,168,232,0.5)";
        ctx.fillRect(cx - 30 * devicePixelRatio, bx0[1] + 2 * devicePixelRatio,
                     60 * devicePixelRatio, 8 * devicePixelRatio);
      }
      placeLabel(half ? "НАГРЕВАТЕЛЬ: Q₁ подводится" :
                        "ХОЛОДИЛЬНИК: Q₂ отводится",
                 half ? "#ff7b72" : "#5aa8e8",
                 P(wallX / 2, 0.14)[0], P(wallX / 2, 0.14)[1], 0, -1, 11);
    }
    // приборы: T и p
    const tMin = Math.min(...ch(scene.id === "td_first_law" ? 5 : 2)),
          tMax = Math.max(...ch(scene.id === "td_first_law" ? 5 : 2));
    tdGauge(w, h, "T", val(scene.id === "td_first_law" ? 5 : 2),
            tMin - (tMax - tMin) * 0.12, tMax + (tMax - tMin) * 0.08,
            "К", "#ff7b72", 0);
    const pMin = Math.min(...ch(0).slice(20)), pMax = Math.max(...ch(0).slice(20));
    tdGauge(w, h, "p", val(0), pMin * 0.7, pMax * 1.15, "Па", "#ffd166", 1);
    return;
  }

  // ---- Второе начало: перегородка + молекулы, окрашенные по скорости ----
  if (scene.id === "td_second") {
    const H = hud.H || 2.25;
    const Th = hud.Th || 500;
    const vMax = Math.sqrt(2 * (hud.k || 0.004) * Th / 0.2);
    // коробка
    const bx0 = P(0, 0), bx2 = P(4, H), bx3 = P(0, H), bx1 = P(4, 0);
    ctx.strokeStyle = "#6b7690";
    ctx.lineWidth = 3.5 * devicePixelRatio;
    ctx.beginPath();
    ctx.moveTo(bx0[0], bx0[1]); ctx.lineTo(bx1[0], bx1[1]);
    ctx.lineTo(bx2[0], bx2[1]); ctx.lineTo(bx3[0], bx3[1]);
    ctx.closePath();
    ctx.stroke();
    // перегородка (тает в первые полсекунды)
    if (t < 0.45) {
      const al = Math.max(0, 1 - t / 0.4);
      const pm = P(2, 0), pt = P(2, H);
      ctx.strokeStyle = `rgba(255,209,102,${al})`;
      ctx.lineWidth = 6 * devicePixelRatio;
      ctx.beginPath();
      ctx.moveTo(pm[0], pm[1]); ctx.lineTo(pt[0], pt[1]);
      ctx.stroke();
      if (al > 0.5) placeLabel("перегородку убрали →", "#ffd166",
                               pm[0], pm[1] - 14 * devicePixelRatio,
                               0, -1, 10.5);
    }
    // молекулы по скорости: синий (медленные) ↔ красный (быстрые)
    for (const b of st.bodies) {
      const v = Math.hypot(b[2], b[3]);
      const f = Math.min(1, v / vMax);
      const rC = Math.round(90 + 165 * f),
            gC = Math.round(168 - 60 * f),
            bC = Math.round(232 - 120 * f);
      const p = P(b[0], b[1]);
      const rM = ((scene.bodies[0] && scene.bodies[0].radius) || 0.05) *
                 (bx2[0] - bx0[0]) / 4;
      ctx.fillStyle = `rgb(${rC},${gC},${bC})`;
      ctx.beginPath();
      ctx.arc(p[0], p[1], rM, 0, Math.PI * 2);
      ctx.fill();
    }
    // шкала «скорость → цвет»
    const lg0 = P(0.2, H + 0.22), lg1 = P(1.5, H + 0.22);
    const grad = ctx.createLinearGradient(lg0[0], 0, lg1[0], 0);
    grad.addColorStop(0, "rgb(90,168,232)");
    grad.addColorStop(1, "rgb(255,108,112)");
    ctx.fillStyle = grad;
    ctx.fillRect(lg0[0], lg0[1] - 5 * devicePixelRatio,
                 lg1[0] - lg0[0], 5 * devicePixelRatio);
    placeLabel("медленные", "#5aa8e8", lg0[0] - 26 * devicePixelRatio,
               lg0[1], 0, -1, 9.5);
    placeLabel("быстрые", "#ff9e9a", lg1[0] + 24 * devicePixelRatio,
               lg1[1], 0, -1, 9.5);
    // приборы половин
    tdGauge(w, h, "T_лев", val(0), 250, 520, "К", "#ff7b72", 0);
    tdGauge(w, h, "T_прав", val(1), 250, 520, "К", "#5aa8e8", 1);
    return;
  }
}
