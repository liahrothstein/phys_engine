#!/usr/bin/env python3
"""physengine: сборка самодостаточного RT-плеера из JSON-экспортов сцен.

physengine export <scene> <out.json>  →  tools/make_viewer.py → viewer.html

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
    """Кадры [[t,[[x,y,vx,vy],...],E],...] → мета + Float32-буферы."""
    frames = data["frames"]
    n = len(frames)
    nb = len(frames[0][1]) if n else 0

    times = [f[0] for f in frames]
    energies = [f[2] for f in frames]

    # Позиции/скорости: [frame][body][4] → плоский массив.
    # «Ленивая статика»: пишем смещение тела один раз, только если оно
    # ДЕЙСТВИТЕЛЬНО не двигается за прогон (кабина лифта — статичное
    # тело, но едет по программе — её пишем в каждом кадре).
    static = [bool(b.get("isStatic")) for b in data["bodies"]]
    for bi in range(nb):
        if not static[bi]:
            continue
        x0, y0 = frames[0][1][bi][0], frames[0][1][bi][1]
        for fr in frames:
            if abs(fr[1][bi][0] - x0) > 1e-9 or abs(fr[1][bi][1] - y0) > 1e-9:
                static[bi] = False
                break
    flat = [0.0] * (n * nb * 4)
    for fi, fr in enumerate(frames):
        for bi, body in enumerate(fr[1]):
            if static[bi] and fi > 0:
                continue  # координаты якоря уже в кадре 0
            off = (fi * nb + bi) * 4
            flat[off:off + 4] = body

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
        **river,
        "nFrames": n,
        "times": b64(times),
        "energies": b64(energies),
        "coords": b64(flat),
        "staticMask": static,
        "E0": data["E0"],
        **({"forces": b64(forces)} if nf else {}),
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
  const nb = raw.bodies.length, n = raw.nFrames, nf = (raw.forceVecs || []).length;
  // Разворачиваем кадры: [[x,y,vx,vy]×nb]×n (статичные копируем из кадра 0).
  // Силы — 4-й элемент кадра: [[dx,dy]×nf] (динамика).
  const frames = [];
  for (let fi = 0; fi < n; fi++) {
    const bodies = [];
    for (let bi = 0; bi < nb; bi++) {
      const src = (raw.staticMask[bi] && fi > 0) ? 0 : fi;
      const off = (src * nb + bi) * 4;
      bodies.push([coords[off], coords[off+1], coords[off+2], coords[off+3]]);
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
    frames.push(frame);
  }
  return {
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
    bodies: raw.bodies, frames, E0: raw.E0,
  };
}
window.PHYS_SCENES = {};
for (const raw of RAW_SCENES_LIST)
  window.PHYS_SCENES[raw.id] = makeScene(raw);
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("json_files", nargs="+", type=Path,
                    help="JSON-файлы сцен (physengine export)")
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
