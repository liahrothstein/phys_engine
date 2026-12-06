#!/usr/bin/env python3
"""phys_engine: сборка самодостаточного RT-плеера из JSON-экспортов сцен.

phys_engine export <scene> <out.json>  →  tools/make_viewer.py → viewer.html

JSON сжимается в типизированные массивы (Float32Array через base64):
координаты кадров лягут в один плоский буфер на сцену — файл плеера
получается в ~4 раза меньше, чем с сырым JSON, и парсится мгновенно.
Результат — один HTML без внешних зависимостей: открывается двойным
кликом, работает офлайн.

Использование:
    python3 tools/make_viewer.py output/rt/*.json -o output/rt/viewer.html
"""
import argparse
import base64
import json
import struct
import sys
from pathlib import Path


def pack_scene(data: dict) -> dict:
    """Кадры [[t,[[x,y,vx,vy,rot?],...],E,moments?],...] → мета + буферы."""
    frames = data["frames"]
    n = len(frames)
    nb = len(frames[0][1]) if n else 0
    # Статика: поворот тел — 5-й элемент тела (по часовой — плюс, °).
    has_rot = nb > 0 and len(frames[0][1][0]) > 4

    times = [f[0] for f in frames]
    energies = [f[2] for f in frames]

    # Позиции/скорости (+поворот): [frame][body][stride] → плоский массив.
    # «Ленивая статика»: пишем смещение тела один раз, только если оно
    # ДЕЙСТВИТЕЛЬНО не двигается за прогон (кабина лифта — статичное
    # тело, но едет по программе — её пишем в каждом кадре).
    stride = 5 if has_rot else 4
    static = [bool(b.get("isStatic")) for b in data["bodies"]]
    for bi in range(nb):
        if not static[bi]:
            continue
        b0 = frames[0][1][bi]
        x0, y0 = b0[0], b0[1]
        # Балка рычага: ПОЗИЦИЯ оси фиксирована, но ПОВОРОТ меняется —
        # без проверки rot плеер замораживал рычаг в начальном угле.
        r0 = b0[4] if len(b0) > 4 else None
        for fr in frames:
            b = fr[1][bi]
            if abs(b[0] - x0) > 1e-9 or abs(b[1] - y0) > 1e-9:
                static[bi] = False
                break
            if r0 is not None and (len(b) <= 4 or abs(b[4] - r0) > 1e-9):
                static[bi] = False
                break
    flat = [0.0] * (n * nb * stride)
    for fi, fr in enumerate(frames):
        for bi, body in enumerate(fr[1]):
            if static[bi] and fi > 0:
                continue  # координаты якоря уже в кадре 0
            off = (fi * nb + bi) * stride
            vals = body[:stride]
            flat[off:off + stride] = vals + [0.0] * (stride - len(vals))

    # Векторы сил (динамика): fr[3] = [[dx,dy],...] → плоский буфер
    # [frame][vec][2] по каталогу forceVecs.
    force_vecs = data.get("forceVecs", [])
    nf = len(force_vecs)
    forces = [0.0] * (n * nf * 2)
    if nf:
        for fi, fr in enumerate(frames):
            vals = fr[3] if len(fr) > 3 else []
            for vi in range(nf):
                off = (fi * nf + vi) * 2
                if vi < len(vals):
                    forces[off:off + 2] = vals[vi]

    # Моменты (статика): fr[4] = [m1, ...] по каталогу momentVecs
    # (Н·м, со знаком: по часовой — плюс).
    moment_vecs = data.get("momentVecs", [])
    nm = len(moment_vecs)
    moments = [0.0] * (n * nm)
    if nm:
        for fi, fr in enumerate(frames):
            vals = fr[4] if len(fr) > 4 else []
            for mi in range(nm):
                if mi < len(vals):
                    moments[fi * nm + mi] = vals[mi]

    # МКТ: fr[последний] = [p_win, ...] по каталогу frameLabels —
    # «показания датчика» на каждый кадр (панель и подписи сцен МКТ).
    frame_labels = data.get("frameLabels", [])
    nfv = len(frame_labels)
    framevals = [0.0] * (n * nfv)
    if nfv:
        fv_slot = 3 + (1 if nf else 0) + (1 if nm else 0)
        for fi, fr in enumerate(frames):
            vals = fr[fv_slot] if len(fr) > fv_slot else []
            for vi in range(nfv):
                if vi < len(vals):
                    framevals[fi * nfv + vi] = vals[vi]

    def b64(arr):
        return base64.b64encode(struct.pack(f"<{len(arr)}f", *arr)).decode()

    # Река: исходные векторы для разложения (считаем из полей формы).
    river = {}
    fields = {f["name"]: f["value"] for f in data.get("fields", [])}
    if data.get("overlay") == "river" and "boatSpeed" in fields:
        import math
        beta = math.radians(fields.get("boatAngleDeg", 90))
        river = {
            "riverBoatVel": [fields["boatSpeed"] * math.cos(beta),
                              fields["boatSpeed"] * math.sin(beta)],
            "riverCurrentVel": [fields.get("current", 0), 0],
        }
    return {
        "title": data["title"],
        "section": data.get("section", ""),
        "subtitle": data["subtitle"],
        "notes": data["notes"],
        "theory": data.get("theory", ""),
        "formulas": data.get("formulas", []),
        "integrator": data["integrator"],
        "fps": data["fps"],
        "overlay": data.get("overlay", "ground" if data.get("hasGround") else "none"),
        "riverWidth": data.get("riverWidth", 0),
        "showVelocity": data.get("showVelocity", False),
        "showAccel": data.get("showAccel", False),
        "accelSymbol": data.get("accelSymbol", "a"),
        "launchV0": data.get("launchV0", 0),
        "launchAngleDeg": data.get("launchAngleDeg", 0),
        "markers": data.get("markers", []),
        "circleCenter": data.get("circleCenter", None),
        "circleRadius": data.get("circleRadius", 0),
        "springs": data.get("springs", []),
        "ropes": data.get("ropes", []),
        "inclineDeg": data.get("inclineDeg", 0),
        "inclineLen": data.get("inclineLen", 0),
        "tableH": data.get("tableH", 0),
        "forceParallelogram": bool(data.get("forceParallelogram", False)),
        "axes": bool(data.get("axes", False)),
        "pathDimBelow": bool(data.get("pathDimBelow", False)),
        "pathDimName2": data.get("pathDimName2", ""),
        "axesXDeg": float(data.get("axesXDeg", 0.0) or 0.0),
        "axesYDeg": float(data.get("axesYDeg", 90.0)),
        "velColor": data.get("velColor", ""),
        # ВАЖНО: без «or -1» — нулевой индекс тела (первое тело!) —
        # falsy в Python и терялся: s у трения/наклонной/блока пропадала
        "pathDimBody": int(data.get("pathDimBody", -1)),
        "pathDimBody2": int(data.get("pathDimBody2", -1)),
        "forceVecs": force_vecs,
        "bodies": data["bodies"],
        # Статика: мебель и каталоги сцен статики
        "ceilH": data.get("ceilH", 0),
        "pedestal": bool(data.get("pedestal", False)),
        "armPerp": bool(data.get("armPerp", False)),
        "leverAxes": bool(data.get("leverAxes", False)),
        "hangStrings": data.get("hangStrings", []),
        "tracks": data.get("tracks", []),
        "armDims": data.get("armDims", []),
        "momentVecs": moment_vecs,
        # Гидростатика: сосуды/поршни/HUD-числа (целиком, как в JSON)
        "hydro": data.get("hydro", None),
        # HUD-числа прочих разделов (импульс: массы, p, u, t_c…)
        "hud": data.get("hud", None),
        **river,
        "nFrames": n,
        "times": b64(times),
        "energies": b64(energies),
        "coords": b64(flat),
        "staticMask": static,
        "hasRot": has_rot,
        "E0": data["E0"],
        **({"forces": b64(forces)} if nf else {}),
        **({"moments": b64(moments)} if nm else {}),
        # МКТ: каталог и значения каналов кадра
        "frameLabels": frame_labels,
        **({"frameVals": b64(framevals)} if nfv else {}),
    }


def unpack_js() -> str:
    """JS-код распаковки: base64 → Float32Array → интерфейс кадров."""
    return r"""
function decodeF32(b64) {
  // base64 → байты → битовое представление (Uint32) → те же биты как float.
  const bin = atob(b64), n = bin.length >> 2;
  const u32 = new Uint32Array(n);
  for (let i = 0; i < n; i++)
    u32[i] = (bin.charCodeAt(i*4) | (bin.charCodeAt(i*4+1)<<8)
         | (bin.charCodeAt(i*4+2)<<16)) + bin.charCodeAt(i*4+3) * 0x1000000;
  return new Float32Array(u32.buffer);
}
function makeScene(raw) {
  const times = decodeF32(raw.times), energies = decodeF32(raw.energies);
  const coords = decodeF32(raw.coords);
  const forcesArr = raw.forces ? decodeF32(raw.forces) : null;
  const momentsArr = raw.moments ? decodeF32(raw.moments) : null;
  const fvArr = raw.frameVals ? decodeF32(raw.frameVals) : null;
  const nb = raw.bodies.length, n = raw.nFrames, nf = (raw.forceVecs || []).length;
  const stride = raw.hasRot ? 5 : 4; // +rot (°, по часовой — плюс)
  const nm = (raw.momentVecs || []).length;
  const nfv = (raw.frameLabels || []).length;
  // Разворачиваем кадры: [[x,y,vx,vy,rot?]×nb]×n (статичные копируем из
  // кадра 0). Силы — 4-й элемент кадра, моменты (статика) — 5-й.
  const frames = [];
  for (let fi = 0; fi < n; fi++) {
    const bodies = [];
    for (let bi = 0; bi < nb; bi++) {
      const src = (raw.staticMask[bi] && fi > 0) ? 0 : fi;
      const off = (src * nb + bi) * stride;
      const b = [coords[off], coords[off+1], coords[off+2], coords[off+3]];
      if (stride === 5) b.push(coords[off+4]);
      bodies.push(b);
    }
    const frame = [times[fi], bodies, energies[fi]];
    if (nf) {
      const fvals = [];
      for (let vi = 0; vi < nf; vi++) {
        const off = (fi * nf + vi) * 2;
        fvals.push([forcesArr[off], forcesArr[off + 1]]);
      }
      frame.push(fvals);
    }
    if (nm) {
      // моменты — 5-й элемент кадра: если сил нет, пустой массив сил
      // занимает слот 4 (frameState ждёт моменты именно на месте 5)
      if (!nf) frame.push([]);
      const mvals = [];
      for (let mi = 0; mi < nm; mi++) mvals.push(momentsArr[fi * nm + mi]);
      frame.push(mvals);
    }
    if (nfv) {
      // МКТ: значения каналов кадра — ПОСЛЕДНИЙ слот (после сил/моментов)
      if (!nf) frame.push([]);
      if (!nm) frame.push([]);
      const vvals = [];
      for (let vi = 0; vi < nfv; vi++) vvals.push(fvArr[fi * nfv + vi]);
      frame.push(vvals);
    }
    frames.push(frame);
  }
  const ret = {
    id: raw.id, title: raw.title, section: raw.section, subtitle: raw.subtitle,
    notes: raw.notes, theory: raw.theory, formulas: raw.formulas || [],
    integrator: raw.integrator, fps: raw.fps,
    overlay: raw.overlay, riverWidth: raw.riverWidth || 0,
    showVelocity: !!raw.showVelocity, showAccel: !!raw.showAccel,
    accelSymbol: raw.accelSymbol || "a",
    launchV0: raw.launchV0 || 0, launchAngleDeg: raw.launchAngleDeg || 0,
    markers: raw.markers || [],
    circleCenter: raw.circleCenter || null, circleRadius: raw.circleRadius || 0,
    riverBoatVel: raw.riverBoatVel || null,
    riverCurrentVel: raw.riverCurrentVel || null,
    springs: raw.springs || [], ropes: raw.ropes || [],
    inclineDeg: raw.inclineDeg || 0, inclineLen: raw.inclineLen || 0,
    tableH: raw.tableH || 0,
    forceParallelogram: !!raw.forceParallelogram,
    axes: !!raw.axes,
    pathDimBelow: !!raw.pathDimBelow,
    pathDimName2: raw.pathDimName2 || "",
    axesXDeg: raw.axesXDeg === undefined ? 0 : raw.axesXDeg,
    axesYDeg: raw.axesYDeg === undefined ? 90 : raw.axesYDeg,
    velColor: raw.velColor || "",
    pathDimBody: raw.pathDimBody === undefined ? -1 : raw.pathDimBody,
    pathDimBody2: raw.pathDimBody2 === undefined ? -1 : raw.pathDimBody2,
    forceVecs: raw.forceVecs || [],
    ceilH: raw.ceilH || 0,
    pedestal: !!raw.pedestal,
    armPerp: !!raw.armPerp,
    leverAxes: !!raw.leverAxes,
    hangStrings: raw.hangStrings || [],
    tracks: raw.tracks || [],
    armDims: raw.armDims || [],
    momentVecs: raw.momentVecs || [],
    hydro: raw.hydro || null, // сосуды/поршни/HUD-числа гидростатики
    hud: raw.hud || null, // HUD-числа прочих разделов (импульс)
    frameLabels: raw.frameLabels || [], // МКТ: каталог каналов кадра
    frameVals: null, // заполняется ниже: [кадр][канал]
    bodies: raw.bodies, frames, E0: raw.E0,
  };
  if (nfv) // МКТ: каналы кадра отдельной матрицей [кадр][канал]
    ret.frameVals = frames.map(f => f[f.length - 1]);
  return ret;
}
window.PHYS_SCENES = {};
for (const raw of RAW_SCENES_LIST)
  window.PHYS_SCENES[raw.id] = makeScene(raw);
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("json_files", nargs="+", type=Path,
                    help="JSON-файлы сцен (phys_engine export)")
    ap.add_argument("-o", "--out", type=Path, required=True,
                    help="итоговый HTML-файл")
    args = ap.parse_args()

    template = Path(__file__).parent / "viewer_template.html"
    html = template.read_text(encoding="utf-8")

    raws = []
    for p in args.json_files:
        data = json.loads(p.read_text(encoding="utf-8"))
        packed = pack_scene(data)
        packed["id"] = data["id"]
        raws.append(packed)

    payload = ("window.RAW_SCENES_LIST = "
               + json.dumps(raws, ensure_ascii=False, separators=(",", ":"))
               + ";\n" + unpack_js())
    marker = "// __SCENES_DATA__"
    if marker not in html:
        sys.exit(f"шаблон {template} не содержит маркер {marker}")
    html = html.replace(marker, payload, 1)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(html, encoding="utf-8")
    size = args.out.stat().st_size
    print(f"плеер: {args.out} — {len(raws)} сцен, {size/1024:.0f} КиБ")


if __name__ == "__main__":
    main()
