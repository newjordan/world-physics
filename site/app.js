const landscapes = {
  amber_wood: [
    "Maples glow orange among the firs and oaks. Follow the edge of the forest to a narrow strip of sand.",
    "512 m",
    8,
    549,
    "1",
  ],
  bluewater_cove: [
    "A ridge of exposed rock splits the lake in two. Turn the scene to find the tiny stand of trees on the shore.",
    "1,152 m",
    12,
    122,
    "2.3",
  ],
  high_divide: [
    "Climb above the tree line. Switch to voxels to see how the high ridge breaks into a staircase of rock.",
    "2,304 m",
    24,
    253,
    "2",
  ],
  snowline: [
    "Look for flecks of white on the firs as the forest gives way to a cold, open hillside.",
    "512 m",
    8,
    229,
    "0.9",
  ],
  sunlit_bay: [
    "A sandy beach curves along the edge of open woodland. Turn the scene to see the layers beneath the shore.",
    "800 m",
    10,
    309,
    "1.4",
  ],
};

const byId = (id) => document.getElementById(id);
const enabled = (group) => group.querySelector('[aria-pressed="true"]');
function choose(button) {
  for (const other of button.parentElement.querySelectorAll("button")) {
    other.setAttribute("aria-pressed", String(button === other));
  }
}

function interactive(section, globe) {
  const image = section.querySelector("img");
  const canvas = section.querySelector("canvas");
  const hint = section.querySelector(".hint");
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
    const mode = enabled(toggle).dataset.mode;
    const place = enabled(document.querySelector(".places"));
    const key = globe ? mode : place.dataset.place + "-" + mode;
    if (globe) {
      image.alt =
        mode === "planet" ? "World 22 seen from orbit" : "A cutaway of World 22 with its glowing core";
    } else {
      image.alt = place.textContent + " with " + mode + " terrain";
    }
    if (key !== latest) image.src = "previews/" + key + ".webp";
    latest = key;
    if (!active || failed) return;
    section.classList.remove("live");
    reset.hidden = false;
    reset.disabled = true;
    hint.textContent = "Loading 3D…";
    try {
      if (!view) {
        const { viewer } = await import("./renderer.js");
        if (key !== latest) return;
        view ??= viewer(canvas, globe);
        size();
      }
      await view.show(key);
      if (latest !== key || failed) return;
      section.classList.add("live");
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
    if (!window.DecompressionStream || !document.createElement("canvas").getContext("webgl2"))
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
  reset.onclick = () => view?.reset();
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
    const factor = 4 / canvas.clientWidth;
    view.rotate((e.clientX - pointer.clientX) * factor, (e.clientY - pointer.clientY) * factor);
    pointer = e;
  };
  canvas.onkeydown = (e) => {
    if (e.key === "Home") view.reset();
    else {
      const delta = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowDown: [0, 1], ArrowUp: [0, -1] }[e.key];
      if (!delta) return;
      view.rotate(delta[0] * 0.18, delta[1] * 0.18);
    }
    e.preventDefault();
  };
  return update;
}

interactive(byId("globe"), true);
const showPlace = interactive(byId("tile"), false);
const sites = Array.from(document.querySelectorAll("[data-place]"));
function select(button) {
  const key = button.dataset.place;
  const [story, width, block, count, size] = landscapes[key];
  choose(button);
  byId("number").textContent = "0" + (sites.indexOf(button) + 1) + " / 05";
  byId("name").textContent = button.textContent;
  byId("story").textContent = story;
  byId("span").textContent = width;
  byId("block").textContent = block + " m";
  byId("props").textContent = count;
  byId("sample").href = key + ".zip";
  byId("sample").setAttribute("aria-label", "Download " + button.textContent + " ZIP");
  byId("size").textContent = "ZIP · " + size + " MiB · 2 GLBs + 1 VOX";
  showPlace();
}
for (const button of sites)
  button.onclick = () => {
    select(button);
    history.replaceState(null, "", "#" + button.dataset.place);
  };
function openSharedSite() {
  const button = sites.find((b) => b.dataset.place === location.hash.slice(1));
  if (button) {
    select(button);
    byId("landscapes").scrollIntoView();
  }
}
openSharedSite();
addEventListener("hashchange", openSharedSite);

// Stable star positions keep the background still when the viewport changes.
const sky = document.querySelector(".stars");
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
