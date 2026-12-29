// Assemble a static site from the published kit. No service or CDN is used at runtime.
import { pages } from "./pages.mjs";
import { build } from "esbuild";
import { execFileSync } from "node:child_process";
import { createHash } from "node:crypto";
import { copyFileSync, existsSync, mkdirSync, readFileSync, writeFileSync } from "node:fs";
import { fileURLToPath } from "node:url";
import { gzipSync } from "node:zlib";

process.chdir(fileURLToPath(new URL(".", import.meta.url)));
const out = "../target/showcase";
const cache = "../target/showcase-inputs";
for (const dir of [out, cache, out + "/models", out + "/previews"]) mkdirSync(dir, { recursive: true });
function release(tag, name, digest) {
  const dist = "../dist/" + tag + "/" + name;
  const path = existsSync(dist) ? dist : cache + "/" + name;
  if (!existsSync(path)) {
    execFileSync("curl", [
      "--fail",
      "--location",
      "--retry",
      "3",
      "--output",
      path,
      "https://github.com/newjordan/world-physics/releases/download/" + tag + "/" + name,
    ]);
  }
  if (createHash("sha256").update(readFileSync(path)).digest("hex") !== digest) {
    throw Error("Unexpected release contents in " + path);
  }
  return path;
}

const zip = release(
  "v0.11.0",
  "world-22-models.zip",
  "faf46875c1d193aa235fb4f81cba5221beefb0f2e3f06940e49a90fe88584599",
);
const read = (name) => execFileSync("unzip", ["-p", zip, name], { maxBuffer: 16 * 1024 * 1024 });
const kit = JSON.parse(read("catalog.json"));
const { models } = JSON.parse(read(kit.props));
if (!process.argv.includes("--code-only")) {
  const model = (key, file) =>
    writeFileSync(out + "/models/" + key + ".bin", gzipSync(read(file), { level: 9 }));
  for (const { id } of models) model("prop-" + id, "props/models/" + id + ".glb");
  model("planet", kit.planet);
  model("cutaway", kit.cutaway);
  for (const site of kit.sites) {
    for (const mode of ["smooth", "stepped"]) model(site.id + "-" + mode, site[mode]);
  }
  execFileSync("python3", ["samples.py", zip, out]);
  for (const [name, digest] of Object.entries({
    "world-22.html": "e2c85e8289b5c9f685904ed1fca6b68d97587d6a713a0fea8bd7de91c4a0fc52",
    "chemistry-22-24.html": "11bf66e49642aa40f6eee22c01d916ce3809b7525962309bb6befdfc0b36d1dd",
  }))
    copyFileSync(release("v0.5.0", name, digest), out + "/" + name);
}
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
pages(out, kit, version.digest("hex").slice(0, 12), models);
console.log("Built " + out);
