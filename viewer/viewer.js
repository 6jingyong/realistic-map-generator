"use strict";
const ui = Object.fromEntries(
  ["seed", "variant", "resolution", "scale", "layer", "status", "map", "overview",
   "cases", "caseInfo", "legend", "inspect", "stats"].map(id => [id, document.getElementById(id)])
);
let W=globalThis.TERRAIN_WORLDS ?? {};
if (globalThis.TERRAIN_WORLDS_GZIP) {
  const raw=Uint8Array.from(atob(globalThis.TERRAIN_WORLDS_GZIP),c=>c.charCodeAt(0));
  const stream=new Blob([raw]).stream().pipeThrough(new DecompressionStream("gzip"));
  const ready=new Response(stream).text().then(text=>{W=JSON.parse(text);});
  ready.then(start).catch(()=>{document.getElementById("status").textContent="样例数据无法解压。";});
}

const scales = { medium: [60, 40], large: [150, 100], huge: [360, 180] };
const thresholds = [-4000, -2000, -200, 0, 150, 600, 1300, 2600, 4300];
const elev = ["#142c4b", "#22476b", "#3e7097", "#8ab9bb", "#9eb986", "#759762",
              "#a4a075", "#b39777", "#a4847c", "#eee0cc"];
const plates = ["#8caf9b", "#b486b0", "#a89ac9", "#e3a26e", "#b8b36c", "#5ea6ad", "#aeb7d5",
                "#8e9c64", "#df886f", "#7b9ec8", "#d5b1ce", "#aba197", "#e2a1a3", "#89b2d5"];
const boundary = ["", "#f3b25c", "#72daef", "#ddd1db"];
const geology = ["#234665", "#739175", "#d38569", "#d3ba7e", "#89b9b8", "#e7d2b1", "#d8a0cf"];
const cache = new Map();
const wrap = lon => ((lon + 180) % 360 + 360) % 360 - 180;
const variantNames = {
  old: "V0.17 基线", drift: "V0.21 边缘迁移", macro: "宏观迁移 · 全图重算",
  advect: "宏观迁移 · 局部重算", rifted: "V0.22 宏观裂谷"
};
let active, view, center = [0, 0], caseRows = [];
let pin = null;

function rgb(hex) {
  return hex.match(/\w{2}/g).map(x => parseInt(x, 16));
}
const palettes = Object.fromEntries([["elev", elev], ["plates", plates], ["boundary", boundary],
  ["geology", geology], ["crust", ["#234665", "#b7b590", "#e8ad70", "#d88fa9"]]]
  .map(([name, colors]) => [name, colors.map(x => x && rgb(x))]));

function options(element, rows, preferred) {
  element.replaceChildren(...rows.map(([value, label]) => new Option(label, value)));
  if (rows.some(([value]) => String(value) === String(preferred))) element.value = preferred;
}
function bytes(b64) {
  return Uint8Array.from(atob(b64), char => char.charCodeAt(0));
}
function selectWorld(reset) {
  const family = W[ui.seed.value];
  if (!family) return;
  const previous = ui.resolution.value;
  const available = Object.keys(family.variants);
  const setting = available.includes(ui.variant.value) ? ui.variant.value : "auto";
  options(ui.variant, [["auto", "按验证结果选择"], ...available.map(value => [value, variantNames[value]])], setting);
  const requested = setting === "auto" ? family.auto : setting;
  const mode = available.includes(requested) ? requested : available[0];
  options(ui.resolution, Object.keys(family.variants[mode]).map(x => [x, x + " × " + x / 2]), previous);
  const key = [ui.seed.value, mode, ui.resolution.value].join("-");
  if (!cache.has(key)) {
    const world = family.variants[mode][ui.resolution.value];
    const data = bytes(world.elevation);
    cache.set(key, { ...world, mode, width: +ui.resolution.value, h: +ui.resolution.value / 2,
      elevations: new DataView(data.buffer), cells: bytes(world.cells) });
  }
  active = cache.get(key);
  if (reset) {
    const preferred = active.cases.find(c => c.kind === "宽根半岛") ?? active.cases[0];
    center = preferred ? [...preferred.coordinates] : [0, 0];
    pin = null;
    ui.inspect.textContent = "点击地图查看地块。";
  }
  caseRows = active.cases;
  options(ui.cases, [["", "选择案例"], ...caseRows.map((c, i) => [i, c.label])], "");
  ui.caseInfo.textContent = "";
  ui.status.textContent = "种子 " + ui.seed.value + " · " + variantNames[mode] +
    " · " + (family.validated ? (family.auto !== "old" ? "迁移通过双分辨率比较" : "双分辨率比较保留基线") : "自定义导出");
  const m = active.metrics;
  const stats = [["陆地", m.land.toFixed(1) + "%"], ["最大大陆占陆地", m.largest.toFixed(1) + "%"],
    ["大陆架占外海", m.shelf.toFixed(1) + "%"], ["板块数", m.plates],
    ["独立大型陆块", m.components], ["地壳迁移事件", m.events]];
  ui.stats.replaceChildren(...stats.flatMap(([label, value]) => {
    const term = document.createElement("dt"), detail = document.createElement("dd");
    term.textContent = label; detail.textContent = value;
    return [term, detail];
  }));
  draw();
}
function elevationColor(z) {
  const bin = thresholds.findIndex(t => z < t);
  return palettes.elev[bin === -1 ? elev.length - 1 : bin];
}
function cellIndex(lon, lat) {
  const x = Math.floor((wrap(lon) + 180) * active.width / 360);
  const y = Math.min(active.h - 1, Math.max(0, Math.floor((90 - lat) * active.h / 180)));
  return x + y * active.width;
}
function color(i, layer) {
  const z = active.elevations.getInt16(2 * i, true);
  const plate = active.cells[3 * i], mask = active.cells[3 * i + 1], form = active.cells[3 * i + 2];
  if (layer === "plate") return palettes.boundary[(mask >> 1) & 3] || palettes.plates[plate % plates.length];
  if (layer === "crust") return palettes.crust[(mask >> 3) || (mask & 1)];
  if (layer === "geology" && z > 0) return palettes.geology[form];
  return elevationColor(z);
}
function canvasMap(canvas, frame, layer, width) {
  const height = Math.round(width * frame.height / frame.width);
  canvas.width = width;
  canvas.height = height;
  const context = canvas.getContext("2d"), img = context.createImageData(width, height);
  for (let y = 0; y < height; y++) for (let x = 0; x < width; x++) {
    const i = cellIndex(frame.left + (x + .5) * frame.width / width, frame.top - (y + .5) * frame.height / height);
    const c = color(i, layer);
    const p = 4 * (x + y * width);
    img.data[p] = c[0]; img.data[p + 1] = c[1]; img.data[p + 2] = c[2]; img.data[p + 3] = 255;
  }
  context.putImageData(img, 0, 0);
  return context;
}
function draw() {
  if (!active) return;
  const [width, height] = scales[ui.scale.value];
  const whole = width === 360;
  const latitude = Math.max(-90 + height / 2, Math.min(90 - height / 2, center[1]));
  view = { left: whole ? -180 : center[0] - width / 2, top: latitude + height / 2, width, height };
  const global = { left: -180, top: 90, width: 360, height: 180 };
  const context = canvasMap(ui.map, view, ui.layer.value, active.width);
  const overview = canvasMap(ui.overview, global, "terrain", 360);
  if (!whole) {
    overview.strokeStyle = "#ffe19a";
    overview.lineWidth = 2;
    const left = wrap(view.left) + 180, top = 90 - view.top;
    overview.strokeRect(left, top, width, height);
    if (left + width > 360) overview.strokeRect(left - 360, top, width, height);
  }
  if (pin) {
    const x = ((pin[0] - view.left) % 360 + 360) % 360;
    const y = view.top - pin[1];
    if (x <= width && y >= 0 && y <= height) {
      context.beginPath();
      context.arc(x * ui.map.width / width, y * ui.map.height / height, 4, 0, 2 * Math.PI);
      context.strokeStyle = "#fff2b5";
      context.lineWidth = 1.6;
      context.stroke();
    }
  }
  const layer = ui.layer.value;
  const entries = layer === "plate" ? [[boundary[1], "汇聚"], [boundary[2], "张裂"], [boundary[3], "弱法向运动"]]
    : layer === "crust" ? [["#234665", "海洋地壳"], ["#b7b590", "大陆地壳"], ["#e8ad70", "分离陆块"], ["#d88fa9", "接合陆块"]]
    : layer === "geology" ? geology.slice(1).map((c, i) => [c, ["普通陆地", "造山带", "高原", "盆地", "火山弧", "热点"][i]])
    : [[elev[1], "深海"], [elev[3], "大陆架和浅海"], [elev[4], "低地"], [elev[7], "高地"], [elev[9], "高山"]];
  ui.legend.replaceChildren(...entries.map(([c, title]) => {
    const element = document.createElement("li"), swatch = document.createElement("span");
    swatch.className = "swatch"; swatch.style.backgroundColor = c;
    element.append(swatch, title);
    return element;
  }));
}
function pointOn(event, canvas, frame) {
  const r = canvas.getBoundingClientRect();
  return [wrap(frame.left + (event.clientX - r.left) * frame.width / r.width),
          frame.top - (event.clientY - r.top) * frame.height / r.height];
}
ui.seed.addEventListener("change", () => selectWorld(true));
ui.variant.addEventListener("change", () => selectWorld(true));
ui.resolution.addEventListener("change", () => selectWorld(false));
ui.scale.addEventListener("change", draw);
ui.layer.addEventListener("change", draw);
ui.map.addEventListener("click", event => {
  if (!active) return;
  pin = pointOn(event, ui.map, view);
  const i = cellIndex(...pin), z = active.elevations.getInt16(2 * i, true);
  ui.inspect.textContent = pin.map(v => v.toFixed(2) + "°").join(" / ") + " · 高程 " + z + " m · 板块 " +
    (active.cells[3 * i] + 1) + " · " + ((active.cells[3 * i + 1] & 1) ? "大陆地壳" : "海洋地壳");
  draw();
});
ui.overview.addEventListener("click", event => {
  if (!active) return;
  if (ui.scale.value === "huge") ui.scale.value = "medium";
  center = pointOn(event, ui.overview, {left: -180, top: 90, width: 360, height: 180});
  draw();
});
ui.overview.addEventListener("keydown", event => {
  const offsets = { ArrowLeft: [-6, 0], ArrowRight: [6, 0], ArrowUp: [0, 6], ArrowDown: [0, -6] };
  if (!offsets[event.key] || !active) return;
  event.preventDefault();
  if (ui.scale.value === "huge") ui.scale.value = "medium";
  center = [wrap(center[0] + offsets[event.key][0]), center[1] + offsets[event.key][1]];
  draw();
});
ui.cases.addEventListener("change", () => {
  if (ui.cases.value === "") return;
  const c = caseRows[Number(ui.cases.value)];
  center = [...c.coordinates];
  pin = [...center];
  ui.scale.value = "medium";
  ui.caseInfo.textContent = c.details;
  draw();
});
function start() {
options(ui.seed, Object.keys(W).map(seed => [seed, seed]), 42);
if (Object.keys(W).length) selectWorld(true);
else ui.status.textContent = "缺少世界数据。请解压完整归档，或使用导出命令生成 worlds.js。";

}
if (!globalThis.TERRAIN_WORLDS_GZIP) start();
