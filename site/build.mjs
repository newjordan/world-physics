// Assemble the public demo from the actual CLI, with no bundled scene packs.
import { build } from "esbuild";
import { execFileSync } from "node:child_process";
import { createHash } from "node:crypto";
import { copyFileSync, existsSync, mkdirSync, readFileSync, writeFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { resolve } from "node:path";
import { gzipSync } from "node:zlib";

process.chdir(fileURLToPath(new URL(".", import.meta.url)));
const out = "../target/simulator-site";
const binary = "../target/release/world-physics";
const digest = (path) => createHash("sha256").update(readFileSync(path)).digest("hex");
const source = "../target/simulator-inputs/" + digest(binary).slice(0, 16);
for (const path of [out, out + "/models", out + "/previews", source]) mkdirSync(path, { recursive: true });
const onlyCode = process.argv.includes("--code-only");
const region = source + "/world-22";
function request(action) {
  const result = JSON.parse(
    execFileSync(resolve(binary), ["agent", resolve(region), JSON.stringify(action)], {
      cwd: "..",
      encoding: "utf8",
      stdio: ["ignore", "pipe", "inherit"],
    }),
  );
  if (!result.ok) throw Error(result.error);
}
if (!existsSync(region + "/world.bin")) request({ op: "create", seed: 22 });
if (!existsSync(region + "/planet/planet.json")) request({ op: "planet", face: 32 });
const planet = JSON.parse(readFileSync(region + "/planet/planet.json"));
const atlas = JSON.parse(readFileSync(region + "/world.json"));
if (planet.realm.seal !== atlas.seal || planet.seed !== atlas.seed)
  throw Error("Mismatched globe and atlas");
if (!onlyCode) {
  for (const key of ["planet", "cutaway"]) {
    const glb = readFileSync(region + "/planet/" + key + ".glb");
    writeFileSync(out + "/models/" + key + ".bin", gzipSync(glb, { level: 9 }));
  }
  for (const [input, output] of [
    ["atlas.html", "world-22.html"],
    ["planet/region.png", "region.png"],
  ]) {
    copyFileSync(region + "/" + input, out + "/" + output);
  }
  // The detailed chemistry grid is an independent, much slower simulation.
  const name = "cores-22-24.json";
  const dist = "../dist/v0.5.0/" + name;
  const chemistry = existsSync(dist) ? dist : source + "/" + name;
  if (!existsSync(chemistry))
    execFileSync("curl", [
      "-fsSL",
      "--retry",
      "3",
      "-o",
      chemistry,
      "https://github.com/newjordan/world-physics/releases/download/v0.5.0/" + name,
    ]);
  if (digest(chemistry) !== "3592e719fa4f43aa65259ee5a8f74749ee1932602bac85aebc4e76c2bba18862")
    throw Error("Unexpected chemical survey");
  const viewer = source + "/chemistry-22-24.html";
  if (!existsSync(viewer)) execFileSync(resolve(binary), ["cores", chemistry, viewer]);
  copyFileSync(viewer, out + "/chemistry-22-24.html");
}
const cells = atlas.cells.map(([z, t, rain, , , flow, , cover, , , rock]) => [
  z,
  t,
  rain,
  flow,
  cover,
  rock[0],
]);
writeFileSync(
  out + "/region.json",
  JSON.stringify({
    seed: atlas.seed,
    seal: atlas.seal,
    width: atlas.width,
    height: atlas.height,
    cover: atlas.cover,
    features: atlas.features,
    rocks: atlas.rocks.map((r) => r.name),
    cells,
  }),
);
for (const name of ["style.css", "app.js", "mark.svg"]) copyFileSync(name, out + "/" + name);
for (const family of ["dm-sans", "manrope"]) {
  const base = "node_modules/@fontsource-variable/" + family;
  copyFileSync(base + "/files/" + family + "-latin-wght-normal.woff2", out + "/" + family + ".woff2");
  copyFileSync(base + "/LICENSE", out + "/" + family + "-LICENSE.txt");
}
copyFileSync("node_modules/three/LICENSE", out + "/three-LICENSE.txt");
copyFileSync("../LICENSE", out + "/LICENSE.txt");
writeFileSync(out + "/.nojekyll", "");
await build({
  entryPoints: ["renderer.js"],
  outfile: out + "/renderer.js",
  format: "esm",
  target: "es2022",
  bundle: true,
  minify: true,
  legalComments: "inline",
});
// Avoid pairing a new page with cached gallery code from the previous deployment.
const version = createHash("sha256");
for (const name of ["app.js", "renderer.js", "style.css"]) version.update(readFileSync(out + "/" + name));
const fields = {
  version: version.digest("hex").slice(0, 12),
  icons: readFileSync("icons.svg", "utf8"),
  water: (planet.maps.water_area_fraction * 100).toFixed(1),
  radius: Math.round(planet.radius_m / 1000).toLocaleString("en-US"),
  gravity: planet.gravity_earth.toFixed(2),
  day: planet.day_hours,
  seal: atlas.seal,
  centre: planet.realm.glb_centre.join(","),
};
const template = readFileSync("index.html", "utf8");
writeFileSync(
  out + "/index.html",
  template.replace(/{{(\w+)}}/g, (_, key) => {
    if (!Object.hasOwn(fields, key)) throw Error("Unknown field " + key);
    return fields[key];
  }),
);
console.log("Built " + out);
