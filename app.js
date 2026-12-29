const byId = (id) => document.getElementById(id);
const enabled = (group) => group.querySelector('[aria-pressed="true"]');
function choose(button) {
  for (const other of button.parentElement.querySelectorAll("button")) {
    other.setAttribute("aria-pressed", String(button === other));
  }
}

function orbit(section) {
  const image = section.querySelector("img");
  const canvas = section.querySelector("canvas");
  const hint = section.querySelector(".hint");
  const pin = section.querySelector(".pin");
  const reset = section.querySelector(".reset");
  const toggle = section.querySelector(".toggle");
  const model = section.querySelector(".model");
  let view,
    active = false,
    failed = false,
    latest,
    pointer;
  function fallback() {
    failed = true;
    section.classList.remove("live");
    pin.hidden = true;
    reset.hidden = true;
    canvas.removeAttribute("tabindex");
    canvas.setAttribute("aria-hidden", "true");
    hint.textContent = "Still preview";
  }
  function size() {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    view?.resize(model.clientWidth * dpr, model.clientHeight * dpr);
  }
  async function update() {
    const key = enabled(toggle).dataset.mode;
    image.alt = key === "planet" ? "World 22 seen from orbit" : "A cutaway of World 22 with its inner core";
    section.classList.remove("located");
    pin.hidden = true;
    if (key !== latest) image.src = "previews/" + key + ".webp";
    latest = key;
    if (!active || failed) return;
    section.classList.remove("live");
    reset.hidden = false;
    reset.disabled = true;
    hint.textContent = "Loading 3D…";
    try {
      if (!view) {
        const { viewer } = await import("./renderer.js" + new URL(import.meta.url).search);
        if (key !== latest) return;
        view ??= viewer(canvas);
        size();
      }
      await view.show(key);
      if (latest !== key || failed) return;
      section.classList.add("live");
      pin.hidden = key !== "planet";
      reset.disabled = false;
      canvas.tabIndex = 0;
      canvas.setAttribute(
        "aria-label",
        image.alt + ". Drag or use the arrow keys to turn. Home resets the view.",
      );
      hint.innerHTML = '<svg aria-hidden="true"><use href="#turn"/></svg> Drag to turn';
    } catch (err) {
      if (err.name !== "AbortError" && latest === key) fallback();
    }
  }
  function start() {
    if (active || failed) return;
    active = true;
    if (!window.DecompressionStream || !canvas.getContext("webgl2", { alpha: true, antialias: true }))
      return fallback();
    update();
  }
  const observer = new IntersectionObserver((entries) => {
    if (entries.some((e) => e.isIntersecting)) {
      observer.disconnect();
      start();
    }
  });
  observer.observe(section);
  new ResizeObserver(size).observe(model);
  canvas.addEventListener("webglcontextlost", fallback);
  for (const button of toggle.children)
    button.onclick = () => {
      if (button === enabled(toggle)) return;
      choose(button);

      update();
    };
  pin.onclick = () => {
    view.locate(section.dataset.centre.split(",").map(Number));
    section.classList.add("located");
    hint.textContent = "Region at centre";
  };
  function unpin() {
    if (!section.classList.contains("located")) return;
    section.classList.remove("located");
    hint.innerHTML = '<svg aria-hidden="true"><use href="#turn"/></svg> Drag to turn';
  }
  reset.onclick = () => {
    unpin();
    view?.reset();
  };

  canvas.onpointerdown = (e) => {
    if (!e.isPrimary || e.button !== 0) return;
    canvas.setPointerCapture(e.pointerId);
    pointer = e;
  };
  canvas.onlostpointercapture = () => {
    pointer = null;
  };
  canvas.onpointermove = (e) => {
    if (!pointer || pointer.pointerId !== e.pointerId) return;
    unpin();
    const factor = 4 / canvas.clientWidth;
    view.rotate((e.clientX - pointer.clientX) * factor, (e.clientY - pointer.clientY) * factor);
    pointer = e;
  };
  canvas.onkeydown = (e) => {
    unpin();
    if (e.key === "Home") view.reset();
    else {
      const delta = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowDown: [0, 1], ArrowUp: [0, -1] }[e.key];
      if (!delta) return;
      view.rotate(delta[0] * 0.18, delta[1] * 0.18);
    }
    e.preventDefault();
  };
}
orbit(byId("globe"));

// Stable star positions keep the background still when the viewport changes.
const sky = document.querySelector(".stars");
if (sky)
  new ResizeObserver(() => {
    const ctx = sky.getContext("2d");
    const width = (sky.width = sky.clientWidth * 2);
    const height = (sky.height = sky.clientHeight * 2);
    let seed = 22;
    const rand = () => (seed = (Math.imul(1664525, seed) + 1013904223) >>> 0) / 4294967296;
    for (let i = 0; i < (width * height) / 5100; i++) {
      const x = rand() * width,
        y = rand() * height;
      ctx.fillStyle = "rgba(195,229,248," + (0.12 + 0.57 * rand()) * (x < width * 0.46 ? 0.54 : 1) + ")";
      ctx.beginPath();
      ctx.arc(x, y, 0.45 + 1.45 * Math.pow(rand(), 4), 0, Math.PI * 2);
      ctx.fill();
    }
  }).observe(sky.parentElement);

for (const button of document.querySelectorAll("[data-copy]")) {
  const source = byId(button.dataset.copy);
  const label = button.textContent;
  let timer;
  button.onclick = async () => {
    clearTimeout(timer);
    try {
      await navigator.clipboard.writeText(source.textContent);
      button.textContent = "Copied";
    } catch {
      const range = document.createRange();
      range.selectNodeContents(source);
      const selection = getSelection();
      selection.removeAllRanges();
      selection.addRange(range);
      button.textContent = "Selected · copy manually";
    }
    timer = setTimeout(() => (button.textContent = label), 2600);
  };
}

function commands() {
  const seed = byId("seed");
  const output = byId("commands");
  const copy = document.querySelector('[data-copy="commands"]');
  copy.disabled = !seed.validity.valid;
  if (copy.disabled) {
    output.textContent = "Choose a whole number from 0 to 4294967295.";
    byId("next").textContent = "";
    return;
  }
  const n = seed.valueAsNumber;
  const lines = [{ op: "create", seed: n }];
  if (byId("globe-option").checked) lines.push({ op: "planet", face: 32 });
  if (byId("chem-option").checked) {
    lines.push({ op: "chemistry", spacing_km: 24 }, { op: "survey" });
  }
  lines.push({ op: "biomes" });
  output.textContent = [
    "git clone https://github.com/newjordan/world-physics.git",
    "cd world-physics",
    "cargo build --release --locked",
    "target/release/world-physics agent world-" + n + " <<'JSON'",
    ...lines.map((line) => JSON.stringify(line)),
    "JSON",
  ].join("\n");
  byId("next").textContent =
    "Open world-" +
    n +
    "/atlas.html. Use a new directory for each run." +
    (byId("chem-option").checked
      ? " The survey can take several minutes. Open world-" +
        n +
        "/chemistry-24/chemistry.html to explore the cores."
      : "");
}
byId("build").addEventListener("input", commands);
byId("random").onclick = () => {
  byId("seed").value = Math.floor(Math.random() * 4294967296);
  commands();
};
commands();

const map = byId("region-map");
const picker = byId("biome");
const context = map.getContext("2d");
const colors = [
  "225678",
  "3287a6",
  "42ac9d",
  "4799a9",
  "d6b381",
  "e3f4f8",
  "998978",
  "648051",
  "79a450",
  "a8a672",
  "386e5b",
  "a5bc61",
  "e5b66a",
  "a3975a",
  "6f9c50",
  "357447",
  "1e6650",
  "c9a640",
  "898d35",
  "176853",
];
const sample = byId("sample");
const filters = ["river", "dry_cave", "flooded_cave"];
let world, demo, selected, featureIndex;
function select(x, y, mode = sample.value === "probe" ? "probe" : "") {
  const { width, height, cells, cover, rocks, seed } = world;
  x = Math.max(0, Math.min(x, width - 1));
  y = Math.max(0, Math.min(y, height - 1));
  selected = [x, y];
  const [elevation, temp, rain, flow, k, r] = cells[y * width + x];
  picker.value = k;
  sample.value = mode;
  for (const option of sample.options) {
    if (filters.includes(option.value)) option.disabled = !featureIndex.get(option.value).has(k);
  }
  const cursor = byId("cursor");
  cursor.hidden = false;
  cursor.style.left = ((x + 0.5) * 100) / width + "%";
  cursor.style.top = ((y + 0.5) * 100) / height + "%";
  const rows = [
    ["Cell · east, south", x + ", " + y],
    ["Elevation", elevation.toLocaleString("en-US") + " m"],
    ["Mean temperature", temp / 10 + " °C"],
    ["Annual rain", rain.toLocaleString("en-US") + " mm"],
    ["Outflow", (flow / 31557.6).toLocaleString("en-US", { maximumFractionDigits: 2 }) + " m³/s"],
    ["Surface rock", rocks[r]],
  ];
  byId("readings").replaceChildren(
    ...rows.map(([name, value]) => {
      const pair = document.createElement("div");
      const label = document.createElement("dt"),
        reading = document.createElement("dd");
      label.textContent = name;
      reading.textContent = value;
      pair.append(label, reading);
      return pair;
    }),
  );
  map.setAttribute(
    "aria-label",
    cover[k] + " at " + x + ", " + y + ". Arrow keys move a kilometre. Shift moves ten.",
  );
  const request =
    mode === "probe"
      ? { op: "probe", points_m: [[x * 1000 + 500, y * 1000 + 500]] }
      : {
          op: "slice",
          biome: cover[k],
          feature: mode || undefined,
          near: selected,
          out: (mode || "cell") + "-" + x + "-" + y,
        };
  byId("request").textContent = JSON.stringify(request);
  byId("sample-note").textContent =
    mode === "probe"
      ? "Read ground height, surface direction, water depth and material at the cell centre without exporting a slice."
      : mode
        ? "The marker shows the nearest match in this biome. Click the map to select terrain again."
        : world.features
          ? "Choose a river or cave to jump to the nearest match in this biome."
          : "This atlas predates the feature index. Terrain and ground probes are available.";
  byId("session").textContent = "target/release/world-physics agent world-" + seed;
  byId("atlas").href = "world-22.html#cell=" + x + "," + y + (mode ? "&sample=" + mode : "");
}

function load(data) {
  const { width, height, cells, cover, seed, seal, rocks } = data;
  const seen = new Set();
  const image = context.createImageData(width, height);
  for (let i = 0; i < cells.length; i++) {
    const [z, t, rain, flow, k, r] = cells[i];
    if (
      ![z, t, rain, flow, k, r].every(Number.isInteger) ||
      !colors[k] ||
      typeof cover[k] !== "string" ||
      typeof rocks[r] !== "string"
    )
      throw Error("Invalid cell");
    seen.add(k);
    const x = i % width;
    const shade = Math.max(
      0.65,
      Math.min(1.35, 1 + ((x === width - 1 ? z : cells[i + 1][0]) - (x === 0 ? z : cells[i - 1][0])) / 920),
    );
    for (let c = 0; c < 3; c++)
      image.data[i * 4 + c] = parseInt(colors[k].slice(c * 2, c * 2 + 2), 16) * shade;
    image.data[i * 4 + 3] = 255;
  }
  // Older local atlases lack the optional feature arrays. Never apply
  // the demonstration world's cave coordinates to a different region.
  const index = new Map();
  for (const name of filters) {
    const byBiome = new Map();
    const ids = data.features ? data.features[name] : [];
    if (!Array.isArray(ids) || ids.length > cells.length) throw Error("Invalid feature index");
    for (const i of ids) {
      if (!Number.isInteger(i) || i < 0 || i >= cells.length) throw Error("Invalid feature cell");
      const k = cells[i][4];
      if (!byBiome.has(k)) byBiome.set(k, []);
      byBiome.get(k).push(i);
    }
    index.set(name, byBiome);
  }
  featureIndex = index;
  context.putImageData(image, 0, 0);
  world = data;
  byId("map-title").textContent = "World " + seed;
  picker.replaceChildren(
    ...Array.from(seen)
      .sort((a, b) => cover[a].localeCompare(cover[b]))
      .map((k) => new Option(cover[k], k)),
  );
  picker.disabled = sample.disabled = false;
  byId("atlas").hidden = seal !== demo.seal || seed !== demo.seed;
  byId("restore").hidden = data === demo;
  select(120, 88, "");
}
picker.onchange = () => {
  let best = Infinity,
    x,
    y;
  world.cells.forEach((c, i) => {
    if (c[4] !== Number(picker.value)) return;
    const a = i % world.width,
      b = Math.floor(i / world.width);
    const distance = (selected[0] - a) ** 2 + (selected[1] - b) ** 2;
    if (distance < best) {
      best = distance;
      x = a;
      y = b;
    }
  });
  select(x, y, "");
};
sample.onchange = () => {
  const mode = sample.value;
  const ids = featureIndex.get(mode)?.get(Number(picker.value));
  if (!ids) {
    select(...selected, mode);
    return;
  }
  // Match the CLI's squared distance and row-major tie break.
  let best = Infinity,
    cell = Infinity;
  for (const i of ids) {
    const d = (selected[0] - (i % world.width)) ** 2 + (selected[1] - Math.floor(i / world.width)) ** 2;
    if (d < best || (d === best && i < cell)) {
      best = d;
      cell = i;
    }
  }
  select(cell % world.width, Math.floor(cell / world.width), mode);
};
map.onclick = (event) => {
  if (!world) return;
  const box = map.getBoundingClientRect();
  select(
    Math.floor(((event.clientX - box.left) * world.width) / box.width),
    Math.floor(((event.clientY - box.top) * world.height) / box.height),
  );
};
map.onkeydown = (event) => {
  const delta = { ArrowUp: [0, -1], ArrowDown: [0, 1], ArrowLeft: [-1, 0], ArrowRight: [1, 0] }[event.key];
  if (!world || !delta) return;
  const step = event.shiftKey ? 10 : 1;
  select(selected[0] + delta[0] * step, selected[1] + delta[1] * step);
  event.preventDefault();
};
const status = byId("message");
const local = byId("local");
local.disabled = true;
local.onchange = async () => {
  const file = local.files[0];
  if (!file) return;
  try {
    if (file.size > 16000000) throw Error();
    const json = JSON.parse(await file.text());
    if (
      json.format !== "world-physics-atlas-1" ||
      json.width !== 240 ||
      json.height !== 176 ||
      json.cell_m !== 1000 ||
      !Number.isInteger(json.seed) ||
      json.seed < 0 ||
      json.seed > 4294967295 ||
      !Array.isArray(json.cells) ||
      json.cells.length !== 42240 ||
      !Array.isArray(json.cover) ||
      !Array.isArray(json.rocks)
    )
      throw Error();
    load({
      ...json,
      cells: json.cells.map(([z, t, rain, , , flow, , k, , , rock]) => [z, t, rain, flow, k, rock[0]]),
      rocks: json.rocks.map((r) => r.name),
    });
    status.textContent = "Showing your local region. The globe above is World 22.";
  } catch {
    status.textContent = "Choose a world.json generated by World Physics. Your previous map is still open.";
  }
  local.value = "";
};
byId("restore").onclick = () => {
  load(demo);
  status.textContent = "Your file stays in this browser.";
};
try {
  demo = await (await fetch("region.json")).json();
  load(demo);
  local.disabled = false;
} catch {
  status.textContent = "The regional data could not load. Try the offline atlas.";
  picker.replaceChildren(new Option("Map unavailable"));
}
