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
    const mode = toggle && enabled(toggle).dataset.mode;
    const key = globe ? mode : toggle ? section.dataset.scene + "-" + mode : "prop-" + section.dataset.item;
    if (globe) {
      image.alt =
        mode === "planet" ? "World 22 seen from orbit" : "A cutaway of World 22 with its glowing core";
    } else {
      image.alt = byId("name").textContent + (mode ? " with " + mode + " terrain" : " in 3D");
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
        const { viewer } = await import("./renderer.js" + new URL(import.meta.url).search);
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
  for (const button of toggle?.children ?? [])
    button.onclick = () => {
      if (button === enabled(toggle)) return;
      choose(button);
      if (!globe) remember();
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

const tile = byId("tile");
const choices = document.querySelector(".places");
const toggle = tile?.querySelector(".toggle");
const dialog = byId("specimen");
const copy = byId("copy");
const address = byId("address");
let confirmation;

function shareLink() {
  if (dialog) return new URL("nature.html#" + byId("object").dataset.item, location.href).href;
  const path = tile.dataset.scene.replaceAll("_", "-") + ".html";
  const url = new URL(path, location.href);
  if (enabled(toggle).dataset.mode === "stepped") url.hash = "voxels";
  return url.href;
}

function clearCopy() {
  clearTimeout(confirmation);
  address.hidden = true;
  copy.querySelector("span").textContent = "Copy link";
}
copy.hidden = false;
copy.onclick = async () => {
  clearCopy();
  const link = shareLink();
  try {
    await navigator.clipboard.writeText(link);
    if (link !== shareLink()) return;
    copy.querySelector("span").textContent = "Copied!";
    confirmation = setTimeout(clearCopy, 2600);
  } catch {
    if (link !== shareLink()) return;
    address.hidden = false;
    address.value = link;
    address.focus();
    address.select();
  }
};

// Old #amber_wood bookmarks still open in the gallery. Links copied by
// visitors go to a standalone page and retain the selected terrain style.
function remember() {
  clearCopy();
  const voxels = enabled(toggle).dataset.mode === "stepped";
  const hash = choices ? tile.dataset.scene + (voxels ? "-voxels" : "") : voxels ? "voxels" : "";
  if (choices) byId("scene-link").href = shareLink();
  history.replaceState(null, "", location.pathname + location.search + (hash ? "#" + hash : ""));
}
function setMode(stepped) {
  choose(toggle.querySelector(stepped ? "[data-mode=stepped]" : "[data-mode=smooth]"));
}

// Reuse one canvas for the whole collection. No 3D downloads until a
// visitor opens a model. A shared fragment points to the static card too.
function collection() {
  const cards = Array.from(document.querySelectorAll(".specimens li"));
  const filters = document.querySelector(".filters");
  function filter(button) {
    choose(button);
    const group = button.dataset.group;
    for (const card of cards) card.hidden = group !== "all" && card.dataset.group !== group;
  }
  filters.hidden = false;
  for (const button of filters.children) button.onclick = () => filter(button);
  if (!dialog.showModal) return;

  const object = byId("object");
  const show = interactive(object, false);
  function preview(card) {
    clearCopy();
    if (card.hidden) filter(filters.firstElementChild);
    const name = card.querySelector("h2").textContent;
    byId("name").textContent = name;
    byId("measure").textContent =
      card.querySelector("p").textContent +
      " · " +
      card.dataset.blocks +
      " voxels · " +
      card.dataset.step +
      " m per block";
    byId("bytes").textContent = card.dataset.size;
    byId("sample").href = card.querySelector("a").href;
    byId("sample").setAttribute("aria-label", "Download ZIP for " + name);
    object.dataset.item = card.id;
    if (!dialog.open) dialog.showModal();
    show();
  }
  for (const card of cards) {
    const button = card.querySelector("button");
    button.hidden = false;
    button.onclick = () => {
      history.pushState({ preview: card.id }, "", "#" + card.id);
      preview(card);
    };
  }
  function followLink() {
    const card = cards.find((c) => "#" + c.id === location.hash);
    if (card) preview(card);
    else dialog.close();
  }
  dialog.querySelector(".dismiss").onclick = () => dialog.close();
  dialog.addEventListener("close", () => {
    if (dialog.open || location.hash !== "#" + object.dataset.item) return;
    if (history.state?.preview === object.dataset.item) history.back();
    else history.replaceState(null, "", location.pathname + location.search);
  });
  dialog.addEventListener("click", (event) => {
    if (event.target !== dialog) return;
    const rect = dialog.getBoundingClientRect();
    if (
      event.clientX < rect.left ||
      event.clientX > rect.right ||
      event.clientY < rect.top ||
      event.clientY > rect.bottom
    )
      dialog.close();
  });
  addEventListener("hashchange", followLink);
  followLink();
}

if (dialog) collection();
else if (choices) {
  const catalog = JSON.parse(byId("catalog").textContent);
  function select(button) {
    const place = catalog.find((p) => p.id === button.dataset.place);
    choose(button);
    tile.dataset.scene = place.id;
    byId("number").textContent = "World 22   /   " + place.number;
    byId("name").textContent = place.title;
    byId("scene-link").href = shareLink();
    byId("story").textContent = place.story;
    byId("span").textContent = place.width;
    byId("block").textContent = place.block;
    byId("props").textContent = place.count;
    byId("sample").href = place.id + ".zip";
    byId("sample").setAttribute("aria-label", "Download ZIP for " + place.title);
    byId("bytes").textContent = place.size;
    showPlace();
  }
  for (const button of choices.children)
    button.onclick = () => {
      if (enabled(choices) === button) return;
      select(button);
      remember();
    };
  function openSharedSite() {
    const id = location.hash.slice(1).replace(/-voxels$/, "");
    const button = Array.from(choices.children).find((b) => b.dataset.place === id);
    if (button) {
      clearCopy();
      setMode(location.hash.endsWith("-voxels"));
      select(button);
      byId("landscapes").scrollIntoView();
    }
  }
  interactive(byId("globe"), true);
  const showPlace = interactive(tile, false);
  openSharedSite();
  addEventListener("hashchange", openSharedSite);
} else {
  const showPlace = interactive(tile, false);
  function openSharedStyle() {
    if (location.hash && location.hash !== "#voxels") return;
    clearCopy();
    setMode(location.hash === "#voxels");
    // Sync the poster even if the browser cannot start the 3D viewer.
    showPlace();
  }
  openSharedStyle();
  addEventListener("hashchange", openSharedStyle);
}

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
