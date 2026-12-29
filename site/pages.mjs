import { readFileSync, statSync, writeFileSync } from "node:fs";

const base = "https://newjordan.github.io/world-physics/";
const stories = {
  amber_wood:
    "Maples glow orange among the firs and oaks. Follow the edge of the forest to a narrow strip of sand.",
  bluewater_cove:
    "A ridge of exposed rock splits the lake in two. Turn the scene to find the tiny stand of trees on the shore.",
  high_divide:
    "Climb above the tree line. Switch to voxels to see how the high ridge breaks into a staircase of rock.",
  snowline: "Look for flecks of white on the firs as the forest gives way to a cold, open hillside.",
  sunlit_bay:
    "A sandy beach curves along the edge of open woodland. Turn the scene to see the layers beneath the shore.",
};

// All markup and copy come from this folder. Only measurements and the five
// allowlisted scene IDs come from the pinned World 22 kit.
function render(file, fields) {
  return readFileSync(file, "utf8").replace(/{{(\w+)}}/g, (_, key) => {
    if (!Object.hasOwn(fields, key)) throw Error("Missing " + key + " in " + file);
    return fields[key];
  });
}

export function pages(out, kit, version) {
  const places = kit.sites.map(({ id, width_m, step_m, instance_count }, i) => {
    if (!Object.hasOwn(stories, id)) throw Error("Unknown landscape " + id);
    const bytes = statSync(out + "/" + id + ".zip").size;
    return {
      id,
      title: id.replaceAll("_", " ").replace(/\b\w/g, (letter) => letter.toUpperCase()),
      file: id.replaceAll("_", "-") + ".html",
      number: "0" + (i + 1) + " / 05",
      story: stories[id],
      width: width_m.toLocaleString("en-US") + " m",
      block: step_m + " m",
      count: instance_count,
      size: Math.round((10 * bytes) / 1048576) / 10,
    };
  });
  const common = {
    version,
    icons: readFileSync("icons.svg", "utf8"),
    footer: readFileSync("footer.html", "utf8"),
  };
  const landscape = (place, tag) =>
    render("landscape.html", {
      ...place,
      heading:
        tag === "h1"
          ? `<h1 id="name">${place.title}</h1>`
          : `<h3><a id="scene-link" href="${place.file}"><span id="name">${place.title}</span> <svg aria-hidden="true"><use href="#arrow"/></svg></a></h3>`,
      loading: tag === "h1" ? "eager" : "lazy",
    });
  const home = render("index.html", {
    ...common,
    catalog: JSON.stringify(places).replaceAll("<", "\\u003c"),
    buttons: places
      .map(({ id, title }, i) => `<button data-place="${id}" aria-pressed="${i === 0}">${title}</button>`)
      .join("\n"),
    links: places.map((p) => `<a href="${p.file}">${p.title}</a>`).join(" · "),
    landscape: landscape(places[0], "h3"),
  });
  writeFileSync(out + "/index.html", home);
  for (const place of places) {
    const others = places
      .filter((p) => p.id !== place.id)
      .map(
        (p) => `
      <a href="${p.file}">
        <img src="previews/${p.id}-smooth.webp" width="1180" height="926" alt="" loading="lazy">
        <strong>${p.title}</strong><svg aria-hidden="true"><use href="#arrow"/></svg>
      </a>`,
      )
      .join("");
    writeFileSync(
      out + "/" + place.file,
      render("scene.html", {
        ...common,
        ...place,
        others,
        url: base + place.file,
        image: base + "previews/" + place.id + ".jpg",
        landscape: landscape(place, "h1"),
      }),
    );
  }
}
