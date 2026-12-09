// ---------- Электрический ток: цепи и приборы (раздел dc) ----------
// Всё, что симулируется из конспекта «Электрический ток»: сила тока
// (q = площадь под I(t)), плотность тока (дрейф q₀nv), сопротивление
// ρl/S, закон Ома и ВАХ (резистор/диод), соединения (последовательно
// U = U₁+U₂, параллельно I = I₁+I₂), полная цепь I = ε/(R+r),
// источники ε₁±ε₂, Джоуль–Ленц с нагревом R(T), энергобаланс
// (P_max = ε²/4r при R = r, η = R/(R+r)), электролиз m = kIt, ток в
// газах (ионизация β, рекомбинация γn², плато и спад), вакуумный
// диод (термоэмиссия, реверс) и приборы (вольтметр шунтирует).
// Схемы рисуются в мировых координатах (x 0.3..4.9, y 0.3..3.1);
// провода доведены РОВНО до клемм элементов (px→мир через wx), ток
// (бегущие электроны) проходит по ВСЕМУ контуру через все элементы.

function drawDcScene(scene, st, view, w, h) {
  const hud = (scene.hydro && scene.hydro.hud) || scene.hud || {};
  const P = (x, y) => project([x, y], view, w, h);
  const t = st.t;
  const idx = Math.min(scene.frames.length - 1, Math.round(state.frame));
  const fv = (scene.frameVals && scene.frameVals[idx]) || [];
  const val = i => +fv[i] || 0;
  const dp = devicePixelRatio;
  // px→мир: горизонтальный размер элемента в мировых единицах
  // (провода стыкуются с клеммами ВПЛОТНУЮ — без «обрывков»)
  const pxW = Math.abs(P(1, 0)[0] - P(0, 0)[0]) || 1;
  const wx = px => px / pxW;
  // клеммы элементов (в мире): резистор/реостат, прибор, лампа, диод
  const trR = () => wx(37 * dp), trM = () => wx(20 * dp),
        trL = () => wx(17 * dp), trD = () => wx(18 * dp);

  // ---- Примитивы схем ----
  const wireCol = "#5268a0";
  const wire = (x0, y0, x1, y1) => {
    const a = P(x0, y0), b = P(x1, y1);
    ctx.strokeStyle = wireCol;
    ctx.lineWidth = 1.8 * dp;
    ctx.beginPath();
    ctx.moveTo(a[0], a[1]); ctx.lineTo(b[0], b[1]);
    ctx.stroke();
  };
  const wloop = pts => {         // ломаная из проводов
    for (let q = 1; q < pts.length; q++)
      wire(pts[q - 1][0], pts[q - 1][1], pts[q][0], pts[q][1]);
  };
  const dot = (x, y) => {
    const p = P(x, y);
    ctx.fillStyle = "#8fa3d9";
    ctx.beginPath();
    ctx.arc(p[0], p[1], 3.2 * dp, 0, Math.PI * 2);
    ctx.fill();
  };
  // батарея (вертикальный элемент): «+» (длинная черта) ВВЕРХ экрана,
  // клеммы (x, y±0.135); провода стыкуются с ними впритык
  const battery = (x, y, upLabel, dnLabel, uText) => {
    const m = P(x, y), pPlus = P(x, y + 0.13), pMinus = P(x, y - 0.13);
    ctx.strokeStyle = "#8a94a6";
    ctx.lineWidth = 3 * dp;
    ctx.beginPath();
    ctx.moveTo(m[0] - 11 * dp, pPlus[1]);
    ctx.lineTo(m[0] + 11 * dp, pPlus[1]);
    ctx.stroke();
    ctx.lineWidth = 5.5 * dp;
    ctx.beginPath();
    ctx.moveTo(m[0] - 7 * dp, pMinus[1]);
    ctx.lineTo(m[0] + 7 * dp, pMinus[1]);
    ctx.stroke();
    placeLabel("+", "#ff7b72", m[0] + 21 * dp, pPlus[1], 0, -1, 11);
    placeLabel("−", "#5aa8e8", m[0] + 21 * dp, pMinus[1], 0, -1, 11);
    placeLabel(upLabel, "#e8f1ff", m[0] - 20 * dp, pPlus[1] + 3 * dp,
               0, 1, 10.5);
    placeLabel(dnLabel, "#8b96b3", m[0] - 20 * dp, pMinus[1] - 3 * dp,
               0, -1, 10.5);
    if (uText) placeLabel(uText, "#e8f1ff", m[0] + 2 * dp,
                          m[1] - 36 * dp, 0, -1, 11);
  };
  // батарея (горизонтальный элемент): клеммы (x±0.145, y)
  const batteryH = (x, y, plusRight, uText) => {
    const m = P(x, y), pPlus = P(plusRight ? x + 0.13 : x - 0.13, y),
          pMinus = P(plusRight ? x - 0.13 : x + 0.13, y);
    ctx.strokeStyle = "#8a94a6";
    ctx.lineWidth = 3 * dp;
    ctx.beginPath();
    ctx.moveTo(pPlus[0], m[1] - 11 * dp);
    ctx.lineTo(pPlus[0], m[1] + 11 * dp);
    ctx.stroke();
    ctx.lineWidth = 5.5 * dp;
    ctx.beginPath();
    ctx.moveTo(pMinus[0], m[1] - 7 * dp);
    ctx.lineTo(pMinus[0], m[1] + 7 * dp);
    ctx.stroke();
    placeLabel("+", "#ff7b72", pPlus[0], m[1] - 15 * dp, 0, -1, 11);
    placeLabel("−", "#5aa8e8", pMinus[0], m[1] - 15 * dp, 0, -1, 11);
    if (uText) placeLabel(uText, "#e8f1ff", m[0], m[1] + 26 * dp,
                          0, -1, 11);
  };
  // резистор: прямоугольник по горизонтали; клеммы x±37dp
  const resistor = (x, y, lbl, valTxt, col) => {
    const p = P(x, y);
    const rw = 34 * dp, rh = 15 * dp;
    ctx.strokeStyle = "#8a94a6";
    ctx.lineWidth = 1.8 * dp;
    ctx.strokeRect(p[0] - rw, p[1] - rh, 2 * rw, 2 * rh);
    ctx.beginPath();
    for (let q = -3; q <= 3; q++) {
      ctx.moveTo(p[0] + q * rw / 4, p[1] - rh);
      ctx.lineTo(p[0] + q * rw / 4 + rw / 8, p[1] + rh);
    }
    ctx.stroke();
    placeLabel(lbl, col || "#e8f1ff", p[0], p[1] - 36 * dp, 0, -1, 11);
    if (valTxt) placeLabel(valTxt, col || "#e8f1ff", p[0],
                           p[1] + 42 * dp, 0, -1, 10.5);
  };
  // реостат: резистор + ползунок (frac 0..1 — позиция движка)
  const rheostat = (x, y, lbl, valTxt, frac, col) => {
    resistor(x, y, lbl, null, col);
    const p = P(x, y);
    const rw = 34 * dp, rh = 15 * dp;
    const sx = p[0] - rw + frac * 2 * rw;
    ctx.strokeStyle = "#ffd166";
    ctx.lineWidth = 2.2 * dp;
    ctx.beginPath();
    ctx.moveTo(sx, p[1] - rh - 14 * dp); ctx.lineTo(sx, p[1] + rh);
    ctx.stroke();
    ctx.fillStyle = "#ffd166";
    ctx.beginPath();
    ctx.moveTo(sx - 5 * dp, p[1] - rh - 14 * dp);
    ctx.lineTo(sx + 5 * dp, p[1] - rh - 14 * dp);
    ctx.lineTo(sx, p[1] - rh - 5 * dp);
    ctx.closePath();
    ctx.fill();
    if (valTxt) placeLabel(valTxt, col || "#ffd166", p[0],
                           p[1] + 42 * dp, 0, -1, 10.5);
  };
  // лампа: круг с крестом; bright 0..1 — свечение
  const lamp = (x, y, lbl, bright) => {
    const p = P(x, y);
    const r = 15 * dp;
    if (bright > 0.04) {
      const g = ctx.createRadialGradient(p[0], p[1], r * 0.4,
                                         p[0], p[1], r * (1.7 + bright));
      g.addColorStop(0, `rgba(255,209,102,${0.5 * bright})`);
      g.addColorStop(1, "rgba(255,209,102,0)");
      ctx.fillStyle = g;
      ctx.beginPath();
      ctx.arc(p[0], p[1], r * (1.7 + bright), 0, Math.PI * 2);
      ctx.fill();
    }
    ctx.strokeStyle = bright > 0.04 ? "#ffd166" : "#8a94a6";
    ctx.lineWidth = 2 * dp;
    ctx.beginPath();
    ctx.arc(p[0], p[1], r, 0, Math.PI * 2);
    ctx.moveTo(p[0] - r * 0.7, p[1] - r * 0.7);
    ctx.lineTo(p[0] + r * 0.7, p[1] + r * 0.7);
    ctx.moveTo(p[0] + r * 0.7, p[1] - r * 0.7);
    ctx.lineTo(p[0] - r * 0.7, p[1] + r * 0.7);
    ctx.stroke();
    placeLabel(lbl, "#e8f1ff", p[0], p[1] - r - 10 * dp, 0, -1, 10.5);
  };
  // прибор: круг с буквой A/V и стрелкой (frac 0..1 = доля шкалы)
  const meter = (x, y, letter, frac, valTxt, col) => {
    const p = P(x, y);
    const r = 17 * dp;
    ctx.strokeStyle = col || "#8a94a6";
    ctx.lineWidth = 2 * dp;
    ctx.beginPath();
    ctx.arc(p[0], p[1], r, 0, Math.PI * 2);
    ctx.stroke();
    ctx.fillStyle = "rgba(21,28,48,0.9)";
    ctx.fill();
    const a = Math.PI * 0.75 + frac * Math.PI * 1.5;
    ctx.strokeStyle = "#ff9d2e";
    ctx.lineWidth = 2 * dp;
    ctx.beginPath();
    ctx.moveTo(p[0], p[1]);
    ctx.lineTo(p[0] - Math.cos(a) * r * 0.8,
               p[1] + Math.sin(a) * r * 0.8);
    ctx.stroke();
    ctx.fillStyle = col || "#8a94a6";
    ctx.font = `700 ${11 * dp}px system-ui`;
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText(letter, p[0], p[1] + 5 * dp);
    if (valTxt) placeLabel(valTxt, col || "#ff9d2e", p[0],
                           p[1] + r + 13 * dp, 0, -1, 10.5);
  };
  // электроны: бегущие точки по ломаной (мировые точки); rate —
  // доля КОНТУРА в секунду: ток «проходит» всю схему целиком
  const electrons = (path, rate, nEl) => {
    if (!rate) return;
    const pts = path.map(q => P(q[0], q[1]));
    let L = 0;
    for (let q = 1; q < pts.length; q++)
      L += Math.hypot(pts[q][0] - pts[q - 1][0], pts[q][1] - pts[q - 1][1]);
    if (L < 10) return;
    const count = nEl || Math.max(6, Math.round(L / 42));
    for (let q = 0; q < count; q++) {
      const f = ((q / count + t * rate) % 1 + 1) % 1;
      const d = f * L;
      let acc = 0, k = 1;
      for (; k < pts.length; k++) {
        const seg = Math.hypot(pts[k][0] - pts[k - 1][0],
                               pts[k][1] - pts[k - 1][1]);
        if (acc + seg >= d) break;
        acc += seg;
      }
      const seg = Math.hypot(pts[k][0] - pts[k - 1][0],
                             pts[k][1] - pts[k - 1][1]) || 1;
      const u = (d - acc) / seg;
      ctx.fillStyle = "rgba(90,168,232,0.95)";
      ctx.beginPath();
      ctx.arc(pts[k - 1][0] + (pts[k][0] - pts[k - 1][0]) * u,
              pts[k - 1][1] + (pts[k][1] - pts[k - 1][1]) * u,
              2.6 * dp, 0, Math.PI * 2);
      ctx.fill();
    }
  };
  const thermo = (x, yTop, yBot, frac, label) => {
    const a = P(x, yTop), b = P(x, yBot);
    ctx.strokeStyle = "#8a94a6";
    ctx.lineWidth = 2 * dp;
    ctx.beginPath();
    ctx.moveTo(a[0], a[1]); ctx.lineTo(b[0], b[1]);
    ctx.stroke();
    ctx.fillStyle = "#ff7b72";
    ctx.beginPath();
    ctx.arc(b[0], b[1], 5.5 * dp, 0, Math.PI * 2);
    ctx.fill();
    const y = b[1] + (a[1] - b[1]) * frac;
    ctx.strokeStyle = "#ff7b72";
    ctx.lineWidth = 4 * dp;
    ctx.beginPath();
    ctx.moveTo(b[0], b[1]); ctx.lineTo(b[0], y);
    ctx.stroke();
    if (label) placeLabel(label, "#ff7b72", a[0], a[1] - 12 * dp,
                          0, -1, 10.5);
  };
  const cap = (txt, col) =>
    placeLabel(txt, col || "#e8f1ff", P(2.6, 2.93)[0], P(2.6, 2.93)[1],
               0, -1, 11);

  // ---- Сила тока: ПОЛНЫЙ контур (резистор и амперметр в цепи) ----
  if (scene.id === "dc_current") {
    const I = val(1), q = val(0), avg = val(2);
    const tr = trR(), tm = trM();
    battery(0.85, 1.55, "", "", `I₁ = ${hud.I1} А → I₂ = ${hud.I2} А`);
    resistor(2.6, 2.2, "нагрузка", null, "#8a94a6");
    meter(3.3, 0.9, "A", Math.min(1, I / 6),
          `I = ${I.toFixed(1)} А`, "#ff9d2e");
    // контур: батарея → нагрузка → вниз → амперметр → батарея
    const loop = [[0.85, 1.685], [0.85, 2.2], [2.6 - tr, 2.2],
                  [2.6 + tr, 2.2], [4.45, 2.2], [4.45, 0.9],
                  [3.3 + tm, 0.9], [3.3 - tm, 0.9], [0.85, 0.9],
                  [0.85, 1.415]];
    wloop(loop);
    dot(0.85, 2.2); dot(4.45, 2.2); dot(4.45, 0.9); dot(0.85, 0.9);
    electrons(loop, 0.05 + I * 0.025);
    const ph = t < (hud.t1 || 2) ? 1 : 2;
    cap(`фаза ${ph}: ток ${ph === 1 ? "I₁" : "I₂"} — электроны быстрее,` +
        ` заряд набирается`);
    placeLabel(`q = ${q.toFixed(2)} Кл (площадь под I(t))`,
               "#ffd166", P(3.55, 1.6)[0], P(3.55, 1.6)[1], 0, -1, 11);
    placeLabel(`I_ср = q/t = ${avg.toFixed(2)} А`, "#5aa8e8",
               P(3.55, 1.32)[0], P(3.55, 1.32)[1], 0, -1, 11);
    return;
  }

  // ---- Плотность тока: лежачий цилиндр + дрейф крупных шаров ----
  if (scene.id === "dc_density") {
    const v = val(0) * 1000, I = val(1), j = val(2) / 1e6;
    const xL = 0.85, xR = 4.35, cy = 1.55, R = 0.52;
    const aL = P(xL, cy), aR = P(xR, cy);
    const top = P(xL, cy + R), bot = P(xL, cy - R);
    const ryPx = Math.abs(P(0, cy + R)[1] - P(0, cy - R)[1]) / 2;
    const rxEll = 15 * dp;
    // «тело» цилиндра — лёгкая заливка + стенки
    ctx.fillStyle = "rgba(90,168,232,0.10)";
    ctx.beginPath();
    ctx.moveTo(aL[0], top[1]);
    ctx.lineTo(aR[0], top[1]);
    ctx.ellipse(aR[0], aR[1], rxEll, ryPx, 0, Math.PI / 2, -Math.PI / 2,
                true);
    ctx.lineTo(aL[0], bot[1]);
    ctx.ellipse(aL[0], aL[1], rxEll, ryPx, 0, -Math.PI / 2, Math.PI / 2,
                true);
    ctx.closePath();
    ctx.fill();
    ctx.strokeStyle = "#6b7690";
    ctx.lineWidth = 3 * dp;
    ctx.beginPath();
    ctx.moveTo(top[0], top[1]); ctx.lineTo(aR[0], top[1]);
    ctx.moveTo(bot[0], bot[1]); ctx.lineTo(aR[0], bot[1]);
    ctx.stroke();
    ctx.beginPath();
    ctx.ellipse(aR[0], aR[1], rxEll, ryPx, 0, 0, Math.PI * 2);
    ctx.stroke();
    // левый торец = СЕЧЕНИЕ S (жёлтый эллипс-«крышка»)
    ctx.strokeStyle = "#ffd166";
    ctx.lineWidth = 4 * dp;
    ctx.fillStyle = "rgba(255,209,102,0.20)";
    ctx.beginPath();
    ctx.ellipse(aL[0], aL[1], rxEll, ryPx, 0, 0, Math.PI * 2);
    ctx.fill();
    ctx.stroke();
    placeLabel("S", "#ffd166", aL[0], aL[1], 0, -1, 12);
    placeLabel("сечение S", "#ffd166", aL[0], bot[1] + 26 * dp,
               0, -1, 10.5);
    // подводка: цилиндр — УЧАСТОК цепи: провода доходят ВПЛОТНУЮ
    // до крайних точек эллиптических торцов (слева — к сечению S)
    const rxEw = wx(rxEll);
    wire(xL - rxEw, cy, xL - 0.42, cy);
    wire(xR + rxEw, cy, xR + 0.42, cy);
    // электроны (крупные шары) — строго ВНУТРИ цилиндра, дрейф вправо
    const vVis = 0.02 + v * 1.6;   // доли длины цилиндра в секунду
    for (let row = 0; row < 3; row++) {
      const y = cy + (row - 1) * 0.26;
      for (let q = 0; q < 6; q++) {
        const fx = ((q / 6 + 0.13 * row + t * vVis) % 1 + 1) % 1;
        const x = xL + 0.22 + fx * (xR - xL - 0.44);
        const p = P(x, y);
        ctx.fillStyle = "rgba(90,168,232,0.95)";
        ctx.beginPath();
        ctx.arc(p[0], p[1], 4.2 * dp, 0, Math.PI * 2);
        ctx.fill();
      }
    }
    cap(`дрейф электронов: v = ${v.toFixed(3)} мм/с — медленно,` +
        ` но носителей ОЧЕНЬ много`);
    placeLabel(`n = 8.5·10²⁸ м⁻³ (медь)`, "#8b96b3",
               P(2.6, 2.32)[0], P(2.6, 2.32)[1], 0, -1, 10.5);
    placeLabel(`I = q₀nvS = ${I.toFixed(2)} А`, "#ff9d2e",
               P(2.6, 0.82)[0], P(2.6, 0.82)[1], 0, -1, 11);
    placeLabel(`j = I/S = ${j.toFixed(2)} А/мм²`, "#ffd166",
               P(2.6, 0.58)[0], P(2.6, 0.58)[1], 0, -1, 11);
    return;
  }

  // ---- Сопротивление: провод-ЗМЕЕВИК разрастается (путь = l) ----
  if (scene.id === "dc_resistance") {
    const l = val(0), R = val(1), I = val(2);
    const tr = trR(), tm = trM(), tl = trL();
    battery(0.65, 1.7, "", "", `U = ${hud.U} В`);
    // змеевик: 3 горизонтальных участка (x 1.4..4.4), полный путь
    // 10.2 мировых единиц; нарисовано ровно l метров (1:1), остаток
    // пути — прямая перемычка к лампочке (схема РАЗРАСТАЕТСЯ)
    const full = [[1.4, 2.35], [4.4, 2.35], [4.4, 1.75], [1.4, 1.75],
                  [1.4, 1.15], [4.4, 1.15]];
    // накопим точки до длины l (1:1), E — текущий конец провода
    const drawn = [[1.4, 2.35]];
    let rest = l, E = [1.4, 2.35];
    for (let q = 1; q < full.length && rest > 1e-9; q++) {
      const a = full[q - 1], b = full[q];
      const d = Math.hypot(b[0] - a[0], b[1] - a[1]);
      if (d <= rest) { drawn.push(b); E = b; rest -= d; }
      else {
        const u = rest / d;
        E = [a[0] + (b[0] - a[0]) * u, a[1] + (b[1] - a[1]) * u];
        drawn.push(E); rest = 0;
      }
    }
    wloop(drawn);
    // перемычка от конца провода к лампочке (пока путь короче)
    const B = [4.4, 1.15];
    if (E[0] !== B[0] || E[1] !== B[1])
      wire(E[0], E[1], B[0], B[1]);
    dot(1.4, 2.35); dot(4.4, 1.15);
    // лампочка в конце пути + амперметр в обратном проводе
    lamp(4.72, 1.15, "лампа", Math.min(1, I * I * 0.8));
    meter(2.6, 0.55, "A", Math.min(1, I / 1.2),
          `I = ${I.toFixed(2)} А`, "#ff9d2e");
    // контур: батарея → змеевик → лампа → амперметр → батарея
    wloop([[0.65, 1.835], [0.65, 2.35], [1.4, 2.35]]);
    wloop([[4.4, 1.15], [4.72 - tl, 1.15]]);
    wloop([[4.72 + tl, 1.15], [4.72, 0.55], [2.6 + tm, 0.55]]);
    wloop([[2.6 - tm, 0.55], [0.65, 0.55], [0.65, 1.565]]);
    // ток идёт по ВСЕМУ пути: скорость — доля контура в секунду:
    // с удлинением провода круг проходится дольше (физично)
    electrons([[1.4, 2.35], ...drawn.slice(1), B, [4.72 - tl, 1.15],
               [4.72 + tl, 1.15], [4.72, 0.55], [2.6 + tm, 0.55],
               [2.6 - tm, 0.55], [0.65, 0.55], [0.65, 1.565],
               [0.65, 1.835], [0.65, 2.35], [1.4, 2.35]],
              1.55 / (l + 3.4));
    placeLabel(`l = ${l.toFixed(1)} м (путь растёт 1:1)`, "#8b96b3",
               P(2.0, 2.66)[0], P(2.0, 2.66)[1], 0, -1, 11);
    placeLabel(`R = ρl/S = ${R.toFixed(2)} Ом`, "#ff7b72",
               P(3.6, 2.66)[0], P(3.6, 2.66)[1], 0, -1, 11);
    cap("провод-змеевик УДЛИНЯЕТСЯ: R = ρl/S растёт, ток падает — " +
        "лампа тускнеет");
    return;
  }

  // ---- Закон Ома и ВАХ: резистор или диод ----
  if (scene.id === "dc_ohm") {
    const U = val(0), I = val(1);
    const diode = (hud.mode || 0) >= 0.5;
    const te = diode ? trD() : trR(), tm = trM();
    battery(0.85, 1.55, "", "", `U = ${U.toFixed(2)} В`);
    if (diode) {
      const p = P(2.6, 2.2), s = 16 * dp;
      ctx.strokeStyle = "#ff7b72";
      ctx.lineWidth = 2 * dp;
      ctx.beginPath();
      ctx.moveTo(p[0] - s, p[1] - s * 0.7);
      ctx.lineTo(p[0] - s, p[1] + s * 0.7);
      ctx.lineTo(p[0] + s, p[1]);
      ctx.closePath();
      ctx.stroke();
      ctx.beginPath();
      ctx.moveTo(p[0] + s, p[1] - s * 0.7);
      ctx.lineTo(p[0] + s, p[1] + s * 0.7);
      ctx.stroke();
      placeLabel("диод: порог 0.6 В", "#ff7b72", p[0], p[1] - 30 * dp,
                 0, -1, 11);
    } else
      resistor(2.6, 2.2, `R = ${hud.R} Ом`, null, "#ff7b72");
    meter(2.6, 0.85, "A", Math.min(1, Math.abs(I) / 1.2),
          `I = ${I.toFixed(2)} А`, "#ff9d2e");
    const loop = [[0.85, 1.685], [0.85, 2.2], [2.6 - te, 2.2],
                  [2.6 + te, 2.2], [4.45, 2.2], [4.45, 0.85],
                  [2.6 + tm, 0.85], [2.6 - tm, 0.85], [0.85, 0.85],
                  [0.85, 1.415]];
    wloop(loop);
    dot(0.85, 2.2); dot(4.45, 2.2); dot(4.45, 0.85); dot(0.85, 0.85);
    if (Math.abs(I) > 0.01)
      electrons(loop, I > 0 ? 0.1 + I * 0.05 : -(0.1 - I * 0.05));
    cap(diode ? "диод: ток только при U > 0.6 В (и только «+»)" :
                "I = U/R: прямая через ноль — и в минус (реверс тока)");
    return;
  }

  // ---- Последовательное: делитель на реостате ----
  if (scene.id === "dc_series") {
    const I = val(0), U1 = val(1), U2 = val(2);
    const frac = Math.min(1, Math.max(0, (U2 / Math.max(U1, 1e-9) - 0.2) /
                                       5.8));
    const tr = trR(), tm = trM();
    battery(0.85, 1.55, "", "", `U = ${hud.U} В`);
    resistor(2.3, 2.25, "R₁", `U₁ = ${U1.toFixed(2)} В`, "#ff7b72");
    rheostat(3.6, 2.25, "R₂ (реостат)", `U₂ = ${U2.toFixed(2)} В`, frac,
             "#5aa8e8");
    meter(3.3, 0.8, "A", Math.min(1, I / 3),
          `I = ${I.toFixed(2)} А`, "#ff9d2e");
    // главный контур: батарея → R₁ → R₂ → амперметр → батарея
    const loop = [[0.85, 1.685], [0.85, 2.25], [2.3 - tr, 2.25],
                  [2.3 + tr, 2.25], [3.6 - tr, 2.25], [3.6 + tr, 2.25],
                  [4.65, 2.25], [4.65, 0.8], [3.3 + tm, 0.8],
                  [3.3 - tm, 0.8], [0.85, 0.8], [0.85, 1.415]];
    wloop(loop);
    dot(0.85, 2.25); dot(4.65, 2.25); dot(4.65, 0.8); dot(0.85, 0.8);
    // вольтметры параллельно элементам (ветви от ИХ клемм)
    const voltm = (x, u, col) => {
      wloop([[x - tr, 2.25], [x - tr, 1.3], [x - tm, 1.3]]);
      wloop([[x + tm, 1.3], [x + tr, 1.3], [x + tr, 2.25]]);
      meter(x, 1.3, "V", Math.min(1, u / hud.U), null, col);
      dot(x - tr, 2.25); dot(x + tr, 2.25);
    };
    voltm(2.3, U1, "#ff7b72");
    voltm(3.6, U2, "#5aa8e8");
    electrons(loop, 0.05 + I * 0.04);
    cap(`последовательно: ток ОДИН (${I.toFixed(2)} А),` +
        ` U₁ + U₂ = ${(U1 + U2).toFixed(1)} В = U`);
    return;
  }

  // ---- Параллельное: две ветви ----
  if (scene.id === "dc_parallel") {
    const I = val(0), I1 = val(1), I2 = val(2);
    const tr = trR(), tm = trM(), tl = trL();
    battery(0.85, 1.915, "", "", `U = ${hud.U} В`);
    // ветвь 1 (верхняя): лампа 1 + R₁
    lamp(2.5, 2.55, "лампа 1", Math.min(1, I1 * I1 * 0.12));
    resistor(3.4, 2.55, "R₁", null, "#ff7b72");
    // ветвь 2 (нижняя): реостат R₂ + амперметр A₂ + лампа 2
    const frac = Math.min(1, Math.max(0, 1 - I2 / (I1 + I2 + 0.01)));
    rheostat(2.3, 1.55, "R₂", null, frac, "#5aa8e8");
    meter(3.2, 1.55, "A", Math.min(1, I2 / 5),
          `I₂ = ${I2.toFixed(2)} А`, "#5aa8e8");
    lamp(4.0, 1.55, "лампа 2", Math.min(1, I2 * I2 * 0.35));
    meter(2.6, 0.7, "A", Math.min(1, I / 5),
          `I = I₁+I₂ = ${I.toFixed(2)} А`, "#ffd166");
    // узлы разветвления/слияния + обе ветви + общий возврат
    wloop([[0.85, 2.05], [1.35, 2.05], [1.35, 2.55]]);
    wloop([[1.35, 2.05], [1.35, 1.55]]);
    wloop([[1.35, 2.55], [2.5 - tl, 2.55]]);
    wloop([[2.5 + tl, 2.55], [3.4 - tr, 2.55], [3.4 + tr, 2.55],
           [4.55, 2.55]]);
    wloop([[1.35, 1.55], [2.3 - tr, 1.55]]);
    wloop([[2.3 + tr, 1.55], [3.2 - tm, 1.55], [3.2 + tm, 1.55],
           [4.0 - tl, 1.55], [4.0 + tl, 1.55], [4.55, 1.55]]);
    wloop([[4.55, 2.55], [4.55, 1.55]]);
    wloop([[4.55, 1.55], [4.85, 1.55], [4.85, 0.7], [2.6 + tm, 0.7]]);
    wloop([[2.6 - tm, 0.7], [0.85, 0.7], [0.85, 1.78]]);
    dot(1.35, 2.05); dot(4.55, 1.55); dot(0.85, 0.7);
    // ток идёт по ОБЕИМ ветвям (быстрее — где ток больше)
    const tail = [[4.55, 1.55], [4.85, 1.55], [4.85, 0.7],
                  [2.6 + tm, 0.7], [2.6 - tm, 0.7], [0.85, 0.7],
                  [0.85, 1.78]];
    electrons([[0.85, 2.05], [1.35, 2.05], [1.35, 2.55],
               [4.55, 2.55], ...tail], 0.05 + I1 * 0.04);
    electrons([[0.85, 2.05], [1.35, 2.05], [1.35, 1.55],
               [4.55, 1.55], ...tail], 0.05 + I2 * 0.04);
    placeLabel(`I₁ = U/R₁ = ${I1.toFixed(2)} А — не зависит от R₂!`,
               "#ff7b72", P(2.9, 2.84)[0], P(2.9, 2.84)[1], 0, -1, 11);
    cap(`параллельно: U одинаково, токи складываются: ` +
        `${I1.toFixed(2)} + ${I2.toFixed(2)} = ${I.toFixed(2)} А`);
    return;
  }

  // ---- Полная цепь: ε, r и U_кл ----
  if (scene.id === "dc_full") {
    const R = val(0), I = val(1), Ukl = val(2);
    const frac = (R - 0.5) / 11.0;
    const tr = trR(), tm = trM();
    battery(0.85, 1.55, "", "");
    // батарея с внутренним r в пунктирном боксе
    ctx.strokeStyle = "rgba(139,150,179,0.7)";
    ctx.lineWidth = 1.2 * dp;
    ctx.setLineDash([4 * dp, 3 * dp]);
    const ba = P(0.5, 2.1), bb = P(1.2, 0.95);
    ctx.strokeRect(ba[0], ba[1], bb[0] - ba[0], bb[1] - ba[1]);
    ctx.setLineDash([]);
    placeLabel(`ε = ${hud.emf} В`, "#e8f1ff",
               P(0.85, 0.68)[0], P(0.85, 0.68)[1], 0, -1, 11);
    placeLabel("r — внутри", "#8b96b3",
               P(0.55, 2.42)[0], P(0.55, 2.42)[1], 0, -1, 10.5);
    rheostat(2.6, 2.25, "R (реостат)", `R = ${R.toFixed(1)} Ом`,
             Math.max(0.05, frac), "#ffd166");
    meter(2.6, 1.4, "V", Math.min(1, Ukl / hud.emf),
          `U_кл = ${Ukl.toFixed(2)} В`, "#5aa8e8");
    meter(3.3, 0.85, "A", Math.min(1, I / 9),
          `I = ε/(R+r) = ${I.toFixed(2)} А`, "#ff9d2e");
    const loop = [[0.85, 1.685], [0.85, 2.25], [2.6 - tr, 2.25],
                  [2.6 + tr, 2.25], [4.75, 2.25], [4.75, 0.85],
                  [3.3 + tm, 0.85], [3.3 - tm, 0.85], [0.85, 0.85],
                  [0.85, 1.415]];
    wloop(loop);
    dot(0.85, 2.25); dot(4.75, 2.25); dot(4.75, 0.85); dot(0.85, 0.85);
    // вольтметр параллельно реостату (к его клеммам)
    wloop([[2.6 - tr, 2.25], [2.6 - tr, 1.4], [2.6 - tm, 1.4]]);
    wloop([[2.6 + tm, 1.4], [2.6 + tr, 1.4], [2.6 + tr, 2.25]]);
    dot(2.6 - tr, 2.25); dot(2.6 + tr, 2.25);
    electrons(loop, 0.04 + I * 0.03);
    placeLabel(`I_кз = ε/r = ${(hud.Ikz || 12).toFixed(0)} А — ` +
               `коротить нельзя!`, "#ff7b72",
               P(1.85, 0.5)[0], P(1.85, 0.5)[1], 0, -1, 10.5);
    cap(`U_кл = ε − Ir = ${Ukl.toFixed(2)} В < ε = ${hud.emf} В` +
        ` (часть ЭДС падает внутри)`);
    return;
  }

  // ---- Источники: ε₁+ε₂ и ε₁−ε₂ ----
  if (scene.id === "dc_batteries") {
    const e = val(0), I = val(1);
    const dur = scene.frames[scene.frames.length - 1][0];
    const ph = t < dur / 3 ? 1 : t < 2 * dur / 3 ? 2 : 3;
    const tr = trR(), tm = trM();
    battery(0.8, 1.55, "ε₁", "", `ε₁ = ${hud.emf1} В, r`);
    resistor(3.2, 2.25, "R", `ε_экв = ${e.toFixed(0)} В`, "#ffd166");
    meter(3.8, 0.85, "A", Math.min(1, I / 2.5),
          `I = ${I.toFixed(2)} А`, "#ff9d2e");
    // главный контур
    const loop = [[0.8, 1.685], [0.8, 2.25], [3.2 - tr, 2.25],
                  [3.2 + tr, 2.25], [4.65, 2.25], [4.65, 0.85],
                  [3.8 + tm, 0.85], [3.8 - tm, 0.85], [0.8, 0.85],
                  [0.8, 1.415]];
    wloop(loop);
    dot(0.8, 2.25); dot(4.65, 2.25); dot(4.65, 0.85);
    // вторая батарея: в фазе 1 — перемычка, дальше — в цепи
    wloop([[0.8, 1.415], [0.8, 1.1], [1.65, 1.1], [1.65, 1.415]]);
    wloop([[1.65, 1.685], [1.65, 2.25]]);
    dot(1.65, 2.25);
    if (ph >= 2) {
      const flip = ph === 3;
      const m = P(1.65, 1.55);
      const yP = flip ? 1.42 : 1.68, yM = flip ? 1.68 : 1.42;
      const pPlus = P(1.65, yP), pMinus = P(1.65, yM);
      ctx.strokeStyle = "#8a94a6";
      ctx.lineWidth = 3 * dp;
      ctx.beginPath();
      ctx.moveTo(m[0] - 11 * dp, pPlus[1]);
      ctx.lineTo(m[0] + 11 * dp, pPlus[1]);
      ctx.stroke();
      ctx.lineWidth = 5.5 * dp;
      ctx.beginPath();
      ctx.moveTo(m[0] - 7 * dp, pMinus[1]);
      ctx.lineTo(m[0] + 7 * dp, pMinus[1]);
      ctx.stroke();
      placeLabel("+", "#ff7b72", m[0] + 21 * dp, pPlus[1], 0, -1, 11);
      placeLabel("−", "#5aa8e8", m[0] + 21 * dp, pMinus[1], 0, -1, 11);
      placeLabel(flip ? "ε₂ ПЕРЕВЁРНУТА" : "ε₂", "#e8f1ff",
                 m[0], pMinus[1] + 30 * dp, 0, -1, 10.5);
    } else {
      // фаза 1: вместо второй батареи — прямая перемычка
      wloop([[0.8, 1.415], [0.8, 1.1], [1.65, 1.1], [1.65, 2.25]]);
      placeLabel("(батарея ε₂ ещё не подключена)", "#8b96b3",
                 P(1.65, 0.92)[0], P(1.65, 0.92)[1], 0, -1, 10.5);
    }
    electrons(loop, 0.04 + Math.abs(I) * 0.04);
    cap(ph === 1 ? "фаза 1: один источник: ε = ε₁, r" :
        ph === 2 ? "фаза 2: согласованно: ε = ε₁+ε₂, r = 2r₁" :
                   `фаза 3: встречно: ε = ε₁−ε₂ = ${e.toFixed(0)} В` +
                   ` (r всё равно 2r₁)`);
    return;
  }

  // ---- Джоуль–Ленц: спираль греется ----
  if (scene.id === "dc_joule") {
    const T = val(0), I = val(1), R = val(2), Q = val(3);
    const tm = trM();
    const f = Math.max(0, Math.min(1, (T - 20) / 90));
    battery(0.85, 1.55, "", "", `U = ${hud.U} В`);
    // спираль (витки, светящиеся по T) — точки идут и в путь тока
    const zx0 = 1.9, zy = 2.1, nTurn = 9, len = 2.5;
    const heat = q => {
      const c1 = [58, 63, 82], c2 = [255, 122, 60], c3 = [255, 236, 190];
      const mix = (a, b, u) => a.map((v, i) =>
        Math.round(v + (b[i] - v) * u));
      const c = q < 0.55 ? mix(c1, c2, q / 0.55)
                         : mix(c2, c3, (q - 0.55) / 0.45);
      return `rgb(${c[0]},${c[1]},${c[2]})`;
    };
    if (f > 0.05) {
      const g = ctx.createRadialGradient(
        P(3.15, zy)[0], P(3.15, zy)[1], 8 * dp,
        P(3.15, zy)[0], P(3.15, zy)[1], (50 + f * 60) * dp);
      g.addColorStop(0, `rgba(255,140,60,${0.45 * f})`);
      g.addColorStop(1, "rgba(255,140,60,0)");
      ctx.fillStyle = g;
      ctx.beginPath();
      ctx.arc(P(3.15, zy)[0], P(3.15, zy)[1], (50 + f * 60) * dp,
              0, Math.PI * 2);
      ctx.fill();
    }
    const spiral = [[zx0, zy]];
    ctx.strokeStyle = heat(f);
    ctx.lineWidth = 2.6 * dp;
    ctx.beginPath();
    ctx.moveTo(P(zx0, zy)[0], P(zx0, zy)[1]);
    for (let q = 0; q <= nTurn * 2; q++) {
      const x = zx0 + q / (nTurn * 2) * len;
      const y = q % 2 ? zy + 0.13 : zy - 0.13;
      spiral.push([x, y]);
      ctx.lineTo(P(x, y)[0], P(x, y)[1]);
    }
    ctx.stroke();
    spiral.push([zx0 + len, zy]);
    meter(2.6, 0.85, "A", Math.min(1, I / 0.65),
          `I = ${I.toFixed(2)} А`, "#ff9d2e");
    // контур через спираль и амперметр
    wloop([[0.85, 1.685], [0.85, zy], [zx0, zy]]);
    wloop([[zx0 + len, zy], [4.65, zy], [4.65, 0.85], [2.6 + tm, 0.85]]);
    wloop([[2.6 - tm, 0.85], [0.85, 0.85], [0.85, 1.415]]);
    dot(0.85, zy); dot(4.65, zy); dot(4.65, 0.85); dot(0.85, 0.85);
    electrons([[0.85, 1.685], [0.85, zy], ...spiral, [4.65, zy],
               [4.65, 0.85], [2.6 + tm, 0.85], [2.6 - tm, 0.85],
               [0.85, 0.85], [0.85, 1.415]], 0.05 + I * 0.08);
    thermo(4.9, 2.6, 1.2, f, `T = ${T.toFixed(0)} °C`);
    placeLabel(`R = R₀(1+αΔT) = ${R.toFixed(1)} Ом`, "#5aa8e8",
               P(3.15, 1.5)[0], P(3.15, 1.5)[1], 0, -1, 11);
    placeLabel(`Q = ∫I²Rdt = ${Q.toFixed(1)} Дж`, "#e8f1ff",
               P(3.15, 1.24)[0], P(3.15, 1.24)[1], 0, -1, 11);
    cap("ток греет спираль (Джоуль–Ленц), а R металла РАСТЁТ с T");
    return;
  }

  // ---- Энергобаланс: P(R) — колокол ----
  if (scene.id === "dc_balance") {
    const R = val(0), Pw = val(1), Ppot = val(2), eta = val(4);
    const frac = (R - 0.4) / 3.6;
    const tr = trR();
    battery(0.85, 1.55, "ε", "", `ε = ${hud.emf} В, r = ${hud.r} Ом`);
    rheostat(2.6, 2.25, "R", `R = ${R.toFixed(2)} Ом`,
             Math.max(0.05, frac), "#ffd166");
    const loop = [[0.85, 1.685], [0.85, 2.25], [2.6 - tr, 2.25],
                  [2.6 + tr, 2.25], [4.65, 2.25], [4.65, 0.85],
                  [0.85, 0.85], [0.85, 1.415]];
    wloop(loop);
    dot(0.85, 2.25); dot(4.65, 2.25); dot(4.65, 0.85); dot(0.85, 0.85);
    // источник греется при R < r (потери I²r)
    const hot = Math.max(0, 1 - R / hud.r);
    if (hot > 0.05) {
      const g = ctx.createRadialGradient(
        P(0.85, 1.55)[0], P(0.85, 1.55)[1], 6 * dp,
        P(0.85, 1.55)[0], P(0.85, 1.55)[1], 46 * dp);
      g.addColorStop(0, `rgba(255,122,114,${0.5 * hot})`);
      g.addColorStop(1, "rgba(255,122,114,0)");
      ctx.fillStyle = g;
      ctx.beginPath();
      ctx.arc(P(0.85, 1.55)[0], P(0.85, 1.55)[1], 46 * dp, 0,
              Math.PI * 2);
      ctx.fill();
    }
    electrons(loop, 0.04 + (hud.emf / (R + hud.r)) * 0.02);
    // столбики-приборы P_пол и η — НАД нижним проводом
    const bar = (x, yTop, yBot, frac2, lbl, txt, col) => {
      const a = P(x, yTop), b = P(x, yBot);
      ctx.strokeStyle = "#8a94a6";
      ctx.lineWidth = 1.6 * dp;
      ctx.strokeRect(Math.min(a[0], b[0]) - 7 * dp, b[1], 14 * dp,
                     a[1] - b[1]);
      const hh = (a[1] - b[1]) * Math.max(0, Math.min(1, frac2));
      ctx.fillStyle = col;
      ctx.fillRect(Math.min(a[0], b[0]) - 7 * dp, a[1] - hh, 14 * dp, hh);
      placeLabel(lbl, col, a[0], a[1] - 11 * dp, 0, -1, 10.5);
      placeLabel(txt, col, b[0], b[1] + 13 * dp, 0, -1, 10.5);
    };
    bar(3.6, 1.7, 1.1, Pw / (hud.Pmax || 12.5), "P_пол",
        `${Pw.toFixed(2)} Вт`, "#ffd166");
    bar(4.2, 1.7, 1.1, eta, "η", `${(eta * 100).toFixed(0)}%`,
        "#5aa8e8");
    placeLabel(`P_пот = I²r = ${Ppot.toFixed(2)} Вт (греет источник)`,
               "#ff7b72", P(2.6, 0.58)[0], P(2.6, 0.58)[1], 0, -1, 10.5);
    const near = Math.abs(R - hud.r) < 0.25;
    cap(near ? "R = r: максимум P_пол = ε²/4r, но η = 50%!" :
               `R растёт к r = ${hud.r}: P_пол — колокол, η растёт`);
    return;
  }

  // ---- Электролиз: ионы строго в жидкости, катод неподвижен ----
  if (scene.id === "dc_electrolysis") {
    const m = val(0);
    const x0 = 1.0, x1 = 4.2, y0 = 0.85, y1 = 2.55;
    const a = P(x0, y1), b = P(x1, y0);
    // жидкость — НЕ доверху (уровень ниже кромки стенок)
    const aq = P(x0, y1 - 0.1);
    ctx.fillStyle = "rgba(90,168,232,0.14)";
    ctx.fillRect(aq[0], aq[1], b[0] - a[0], b[1] - aq[1]);
    ctx.strokeStyle = "#6b7690";
    ctx.lineWidth = 3 * dp;
    ctx.beginPath();
    ctx.moveTo(a[0], a[1] - 8 * dp); ctx.lineTo(a[0], b[1]);
    ctx.lineTo(b[0], b[1]); ctx.lineTo(b[0], a[1] - 8 * dp);
    ctx.stroke();
    // электроды: анод (плюс) и катод (минус) — катод НЕПОДВИЖЕН
    const ax = x0 + 0.35, cx = x1 - 0.35;
    const dep = Math.min(0.2, m * 0.03);   // осадок растёт ВЛЕВО
    ctx.strokeStyle = "#8a94a6";
    ctx.lineWidth = 5 * dp;
    const ay0 = P(ax, y1 - 0.18), ay1 = P(ax, y0 + 0.18);
    const cy0 = P(cx, y1 - 0.18), cy1 = P(cx, y0 + 0.18);
    ctx.beginPath(); ctx.moveTo(ay0[0], ay0[1]); ctx.lineTo(ay1[0], ay1[1]); ctx.stroke();
    ctx.beginPath(); ctx.moveTo(cy0[0], cy0[1]); ctx.lineTo(cy1[0], cy1[1]); ctx.stroke();
    if (m > 0.05) {
      const d0 = P(cx - dep, y1 - 0.18), d1 = P(cx - dep, y0 + 0.18);
      ctx.strokeStyle = "#d98a4a";
      ctx.lineWidth = 5 * dp;
      ctx.beginPath();
      ctx.moveTo(d0[0], d0[1]); ctx.lineTo(d1[0], d1[1]);
      ctx.stroke();
    }
    placeLabel("анод +", "#ff7b72", P(1.0, 2.58)[0], P(1.0, 2.58)[1],
               0, -1, 10.5);
    placeLabel("катод −", "#5aa8e8", P(4.2, 2.58)[0], P(4.2, 2.58)[1],
               0, -1, 10.5);
    // ионы: катионы (синие) несут металл К ОСАДКУ на катоде,
    // анионы (оранжевые) — к аноду; строго ВНУТРИ жидкости
    const kx = cx - dep - 0.06;
    for (let q = 0; q < 8; q++) {
      const f1 = (q * 0.131 + t * 0.13) % 1;
      const f2 = (q * 0.147 + 0.5 + t * 0.11) % 1;
      const y1i = y0 + 0.2 + (q % 4) * 0.5;
      const y2i = y0 + 0.35 + (q % 3) * 0.62;
      if (y1i < y1 - 0.25 && y2i < y1 - 0.25) {
        const p1 = P(ax + 0.15 + f1 * (kx - ax - 0.2), y1i);
        ctx.fillStyle = "#5aa8e8";
        ctx.beginPath();
        ctx.arc(p1[0], p1[1], 3.2 * dp, 0, Math.PI * 2);
        ctx.fill();
        const p2 = P(kx - 0.05 - f2 * (kx - ax - 0.25), y2i);
        ctx.fillStyle = "#ff9d2e";
        ctx.beginPath();
        ctx.arc(p2[0], p2[1], 3.2 * dp, 0, Math.PI * 2);
        ctx.fill();
      }
    }
    // ЦЕПЬ: батарея и амперметр под ванной, провода — к электродам
    const tmE = trM();
    batteryH(2.6, 0.52, false, null);
    meter(3.6, 0.52, "A", Math.min(1, hud.I / 4),
          `I = ${hud.I} А`, "#ff9d2e");
    // левый обход: батарея «+» → анод (вверх, вокруг ванны)
    wloop([[2.45, 0.52], [0.62, 0.52], [0.62, 2.75], [1.35, 2.75],
           [1.35, 2.37]]);
    // правый обход: катод → амперметр → батарея «−»
    wloop([[3.85, 2.37], [3.85, 2.75], [4.55, 2.75], [4.55, 0.52],
           [3.6 + tmE, 0.52], [3.6 - tmE, 0.52], [2.75, 0.52]]);
    dot(0.62, 0.52); dot(4.55, 0.52); dot(2.45, 0.52); dot(2.75, 0.52);
    electrons([[2.45, 0.52], [0.62, 0.52], [0.62, 2.75], [1.35, 2.75],
               [1.35, 2.37], [ax, 2.37], [ax, y0 + 0.18],
               [cx, y0 + 0.18], [cx, 2.37], [3.85, 2.37], [3.85, 2.75],
               [4.55, 2.75], [4.55, 0.52], [3.6 + tmE, 0.52],
               [3.6 - tmE, 0.52], [2.75, 0.52]], 0.05 + hud.I * 0.05);
    placeLabel(`m = kIt = ${m.toFixed(2)} мг — линейно!`, "#ffd166",
               P(2.6, 2.66)[0], P(2.6, 2.66)[1], 0, -1, 11);
    cap("катионы несут металл к катоду: m = kIt (закон Фарадея)");
    return;
  }

  // ---- Ток в газах: ионизатор, пары, плато ----
  if (scene.id === "dc_gas") {
    const n = val(0), I = val(1);
    const dur = scene.frames[scene.frames.length - 1][0];
    const on = t < dur * 0.65;
    const x0 = 1.0, x1 = 4.2, y0 = 0.95, y1 = 2.35;
    const a = P(x0, y1), b = P(x1, y0);
    ctx.strokeStyle = "#6b7690";
    ctx.lineWidth = 3 * dp;
    ctx.strokeRect(a[0], a[1], b[0] - a[0], b[1] - a[1]);
    // электроды ВИСЯТ с потолка трубки (провода идут поверху)
    const eax = x0 + 0.3, ecx = x1 - 0.3;
    ctx.strokeStyle = "#8a94a6";
    ctx.lineWidth = 5 * dp;
    const ay = P(eax, (y0 + y1) / 2 - 0.1), cy = P(ecx, (y0 + y1) / 2 - 0.1);
    ctx.beginPath(); ctx.moveTo(ay[0], P(eax, y1)[1]); ctx.lineTo(ay[0], ay[1]); ctx.stroke();
    ctx.beginPath(); ctx.moveTo(cy[0], P(ecx, y1)[1]); ctx.lineTo(cy[0], cy[1]); ctx.stroke();
    placeLabel("+", "#ff7b72", ay[0] - 13 * dp, ay[1], 0, -1, 12);
    placeLabel("−", "#5aa8e8", cy[0] + 13 * dp, cy[1], 0, -1, 12);
    // ионизатор: УФ-луч СВЕРХУ — фиолетовый
    if (on) {
      const g = ctx.createLinearGradient(0, a[1] - 18 * dp, 0, a[1] + 30 * dp);
      g.addColorStop(0, "rgba(186,104,255,0.55)");
      g.addColorStop(1, "rgba(186,104,255,0)");
      ctx.fillStyle = g;
      ctx.fillRect(P(2.3, 0)[0], a[1] - 18 * dp, P(2.9, 0)[0] - P(2.3, 0)[0],
                   48 * dp);
      placeLabel("ионизатор (УФ): β пар/с", "#cf9bff",
                 P(2.6, 2.52)[0], P(2.6, 2.52)[1], 0, -1, 10.5);
    } else
      placeLabel("ионизатор ВЫКЛЮЧЕН", "#8b96b3",
                 P(2.6, 2.52)[0], P(2.6, 2.52)[1], 0, -1, 10.5);
    // пары ионов: «+» дрейфует к «−» (справа), «−» — к «+» (слева)
    const nShow = Math.min(26, Math.round(n * 0.7));
    for (let q = 0; q < nShow; q++) {
      const fPlus = (q * 0.37 + t * 0.10) % 1;
      const fx = x0 + 0.3 + (0.15 + fPlus * 0.7) * (x1 - x0 - 0.6);
      const fy = y0 + 0.25 + ((q * 0.618) % 1) * (y1 - y0 - 0.5);
      const pp = P(fx, fy);
      ctx.fillStyle = "#ff7b72";
      ctx.beginPath(); ctx.arc(pp[0] - 7 * dp, pp[1], 2.6 * dp, 0, Math.PI * 2); ctx.fill();
      ctx.fillStyle = "#5aa8e8";
      ctx.beginPath(); ctx.arc(pp[0] + 7 * dp, pp[1], 2.6 * dp, 0, Math.PI * 2); ctx.fill();
    }
    // ЦЕПЬ: батарея и амперметр под трубкой, провода — к электродам
    const tmG = trM();
    batteryH(2.6, 0.55, false, null);
    meter(3.55, 0.55, "A", Math.min(1, I / 35),
          `I = n/τ = ${I.toFixed(1)} (пар/с)`, "#ffd166");
    wloop([[2.45, 0.55], [0.62, 0.55], [0.62, 2.62], [eax, 2.62],
           [eax, y1]]);
    wloop([[ecx, y1], [ecx, 2.62], [4.55, 2.62], [4.55, 0.55],
           [3.55 + tmG, 0.55], [3.55 - tmG, 0.55], [2.75, 0.55]]);
    dot(0.62, 0.55); dot(4.55, 0.55); dot(2.45, 0.55); dot(2.75, 0.55);
    placeLabel(`n = ${n.toFixed(1)} пар в объёме`, "#5aa8e8",
               P(2.6, 0.78)[0], P(2.6, 0.78)[1], 0, -1, 11);
    cap(on ? "ионизация → рост к плато: β = n/τ + γn²" :
             "ионизатора нет: рекомбинация γn² гасит ток (спад)");
    return;
  }

  // ---- Вакуумный диод ----
  if (scene.id === "dc_vacuum") {
    const T = val(0), U = val(1), I = val(2);
    const dur = scene.frames[scene.frames.length - 1][0];
    const rev = t >= dur * 7 / 9;
    const c = P(2.6, 1.75), r = 55 * dp;
    ctx.strokeStyle = "#6b7690";
    ctx.lineWidth = 2.6 * dp;
    ctx.beginPath();
    ctx.arc(c[0], c[1], r, 0, Math.PI * 2);
    ctx.stroke();
    ctx.fillStyle = "rgba(21,28,48,0.35)";
    ctx.fill();
    // катод: раскалённая спираль (накал по T)
    const f = Math.max(0, Math.min(1, (T - 300) / 2100));
    const kx = c[0] - r * 0.45, ky = c[1];
    if (f > 0.1) {
      const g = ctx.createRadialGradient(kx, ky, 2 * dp, kx, ky,
                                         r * (0.3 + f * 0.5));
      g.addColorStop(0, `rgba(255,${120 + f * 100},60,${0.6 * f})`);
      g.addColorStop(1, "rgba(255,120,60,0)");
      ctx.fillStyle = g;
      ctx.beginPath(); ctx.arc(kx, ky, r * (0.3 + f * 0.5), 0, Math.PI * 2); ctx.fill();
    }
    ctx.strokeStyle = f > 0.1 ? "#ffb347" : "#8a94a6";
    ctx.lineWidth = 2.4 * dp;
    ctx.beginPath();
    for (let q = 0; q <= 6; q++)
      q % 2 ? ctx.lineTo(kx, ky - r * 0.32 + q * r * 0.107)
            : ctx.lineTo(kx + 4 * dp, ky - r * 0.32 + q * r * 0.107);
    ctx.stroke();
    placeLabel("катод (накал)", "#ffb347", kx - 20 * dp,
               c[1] + r * 0.72, 0, -1, 10.5);
    placeLabel(`T = ${T.toFixed(0)} К`, "#ff7b72", kx - 20 * dp,
               c[1] + r * 0.72 + 14 * dp, 0, -1, 10.5);
    // анод: пластина
    const ax = c[0] + r * 0.55;
    ctx.strokeStyle = "#8a94a6";
    ctx.lineWidth = 4.5 * dp;
    ctx.beginPath();
    ctx.moveTo(ax, c[1] - r * 0.3); ctx.lineTo(ax, c[1] + r * 0.3);
    ctx.stroke();
    placeLabel("анод", "#8b96b3", ax - 20 * dp,
               c[1] - r * 0.62, 0, -1, 10.5);
    // электроны летят катод → анод при I > 0
    if (I > 0.02) {
      for (let q = 0; q < 14; q++) {
        const f2 = (q * 0.171 + t * 0.55) % 1;
        const ex = kx + f2 * (ax - kx - 6 * dp);
        const ey = c[1] + (q % 7 - 3) * r * 0.11;
        ctx.fillStyle = "rgba(90,168,232,0.95)";
        ctx.beginPath();
        ctx.arc(ex, ey, 2.4 * dp, 0, Math.PI * 2);
        ctx.fill();
      }
    }
    // батарея — ГОРИЗОНТАЛЬНО в разрыве нижнего провода
    batteryH(2.6, 0.62, !rev, rev ? "Uₐ = −100 В (реверс)" :
                                   "Uₐ = +100 В");
    wire(0.95, 1.75, c[0] - r, c[1]);
    wire(c[0] + r, c[1], 4.25, 1.75);
    wire(4.25, 1.75, 4.25, 0.62);
    wire(4.25, 0.62, 2.75, 0.62);
    wire(2.45, 0.62, 0.95, 0.62);
    wire(0.95, 0.62, 0.95, 1.75);
    dot(0.95, 1.75); dot(4.25, 1.75);
    if (rev) {
      const m = P(2.6, 0.62);
      ctx.strokeStyle = "#ff7b72";
      ctx.lineWidth = 2.4 * dp;
      ctx.beginPath();
      ctx.moveTo(m[0] - 30 * dp, m[1] + 22 * dp);
      ctx.lineTo(m[0] + 30 * dp, m[1] + 22 * dp);
      ctx.stroke();
      placeLabel("×", "#ff7b72", m[0] + 36 * dp, m[1] + 22 * dp, 0, -1, 12);
    }
    placeLabel(rev ? "поле запирает: I = 0" :
               `термоэмиссия: I = ${I.toFixed(2)} А`,
               "#ffd166", P(2.6, 2.85)[0], P(2.6, 2.85)[1], 0, -1, 11);
    cap(rev ? "РЕВЕРС: батарея перевёрнута — электронам нельзя" :
              "накал катода: электроны вырываются (Ричардсон)");
    return;
  }

  // ---- Приборы: вольтметр шунтирует ----
  if (scene.id === "dc_meters") {
    const Uizm = val(0), Uist = val(1), err = val(2);
    const dur = scene.frames[scene.frames.length - 1][0];
    const ph = t < dur / 3 ? 1 : t < 2 * dur / 3 ? 2 : 3;
    const rvTxt = ph === 1 ? "R_V = R/10 (плохой)" :
                  ph === 2 ? "R_V = R" : "R_V = 1 МОм (хороший)";
    const tr = trR(), tm = trM();
    battery(0.85, 1.55, "", "", `U = ${hud.U} В`);
    resistor(3.6, 0.85, "R", null, "#8a94a6");
    meter(1.9, 0.85, "A", 0.5, null, "#ff9d2e");
    placeLabel(`R_A = ${hud.RA} Ом`, "#ff9d2e",
               P(1.9, 1.15)[0], P(1.9, 1.15)[1], 0, -1, 10.5);
    // вольтметр параллельно R (ветвь от клемм R вверх к прибору)
    meter(3.6, 1.6, "V", Math.min(1, Uizm / 10),
          `U_изм = ${Uizm.toFixed(2)} В`,
          ph === 1 ? "#ff7b72" : "#5aa8e8");
    wloop([[3.6 + tr, 0.85], [3.6 + tr, 1.6], [3.6 + tm, 1.6]]);
    wloop([[3.6 - tm, 1.6], [3.6 - tr, 1.6], [3.6 - tr, 0.85]]);
    dot(3.6 - tr, 0.85); dot(3.6 + tr, 0.85);
    // контур: батарея → (сверху) → R → амперметр → батарея
    const loop = [[0.85, 1.685], [0.85, 2.3], [4.65, 2.3], [4.65, 0.85],
                  [3.6 + tr, 0.85], [3.6 - tr, 0.85], [1.9 + tm, 0.85],
                  [1.9 - tm, 0.85], [0.85, 0.85], [0.85, 1.415]];
    wloop(loop);
    dot(0.85, 2.3); dot(4.65, 2.3); dot(4.65, 0.85); dot(0.85, 0.85);
    electrons(loop, 0.06);
    placeLabel(rvTxt, ph === 1 ? "#ff7b72" : "#5aa8e8",
               P(3.6, 2.0)[0], P(3.6, 2.0)[1], 0, -1, 10.5);
    placeLabel(`U_ист = ${Uist.toFixed(2)} В (без вольтметра)`,
               "#e8f1ff", P(2.6, 2.5)[0], P(2.6, 2.5)[1], 0, -1, 11);
    placeLabel(`ошибка: ${err.toFixed(1)}%`,
               err > 10 ? "#ff7b72" : "#5aa8e8",
               P(2.6, 2.72)[0], P(2.6, 2.72)[1], 0, -1, 11);
    cap(ph === 1 ? "плохой вольтметр ШУНТИРУЕТ R: U_изм сильно меньше" :
                   "большое R_V почти не ответвляет ток: U_изм = U_ист");
    return;
  }
}
