// Independent readers for the model library, overlays and assembled habitats.
import fs from "node:fs";
import path from "node:path";
import assert from "node:assert/strict";
import validator from "gltf-validator";
import { GLTFLoader } from "three/examples/jsm/loaders/GLTFLoader.js";
import { VOXLoader } from "three/examples/jsm/loaders/VOXLoader.js";
import { Color, Vector3 } from "three";
import { PNG } from "pngjs";

const root = process.argv[2];
if (!root) throw Error("Supply a prop kit directory");
const read = (file) => fs.readFileSync(path.join(root, file));
// The world kit keeps the same model library under props/. Its Godot
// scenes use batched placements, so only the standalone GLBs are combined.
const world = fs.existsSync(path.join(root, "planet", "planet.json"));
const prefix = world ? "props/" : "";
const kit = JSON.parse(read(prefix + "models.json"));
const planet = world ? JSON.parse(read("planet/planet.json")) : null;
assert.equal(kit.format, "world-physics-props-1");
assert.equal(kit.models.length, 12);
const models = new Map();
let checked = 0;
function near(actual, expected, tol = 1e-5) {
  assert(Math.abs(actual - expected) < tol, actual + " != " + expected);
}
async function load(name) {
  const bytes = Uint8Array.from(read(name));
  const { issues } = await validator.validateBytes(bytes);
  if (issues.numErrors + issues.numWarnings)
    console.error(name, issues.messages.slice(0, 3));
  assert.equal(issues.numErrors + issues.numWarnings, 0);
  const { scene } = await new GLTFLoader().parseAsync(bytes.buffer, "");
  checked++;
  return scene;
}
for (const m of kit.models) {
  const n = m.side,
    pitch = m.step_m,
    file = prefix + "models/" + m.id;
  const { chunks } = new VOXLoader().parse(
    Uint8Array.from(read(file + ".vox")).buffer,
  );
  assert.equal(chunks.length, 1);
  const { size, data, palette } = chunks[0];
  assert.deepEqual(size, { x: n, y: n, z: n });
  assert.equal(data.length, m.blocks * 4);
  const cells = new Uint8Array(n ** 3);
  let height = 0,
    radius = 0;
  // Reorder the VOX into positive GLB axes (east, up, south).
  for (let i = 0; i < data.length; i += 4) {
    const x = data[i],
      y = data[i + 2],
      z = n - 1 - data[i + 1],
      id = data[i + 3];
    assert(x < n && y < n && z >= 0 && id > 0);
    const key = x + n * (y + n * z);
    assert.equal(cells[key], 0);
    cells[key] = id;
    height = Math.max(height, y + 1);
    const extent = (x) => Math.abs(x + 0.5 - n / 2) + 0.5;
    if (!y) radius = Math.max(radius, Math.hypot(extent(x), extent(z)) * pitch);
  }
  near(radius, m.root_radius_m);
  assert.equal(height, m.height_blocks);
  // Each outward unit face must appear exactly once with its voxel's sRGB.
  const faces = new Map();
  for (const [i, id] of cells.entries()) {
    if (!id) continue;
    const color = palette[id],
      rgb = ((color & 255) << 16) | (color & 0xff00) | ((color >> 16) & 255);
    for (let k = 0; k < 3; k++)
      for (const sign of [-1, 1]) {
        const other = (Math.floor(i / n ** k) % n) + sign;
        if (other < 0 || other >= n || !cells[i + sign * n ** k])
          faces.set(i * 6 + 2 * k + (sign > 0), rgb);
      }
  }
  const scene = await load(file + ".glb");
  assert.equal(scene.children.length, 1);
  const obj = scene.children[0];
  assert.equal(obj.name, m.id);
  assert(obj.isMesh && obj.material.vertexColors);
  const geo = obj.geometry,
    {
      index,
      attributes: { position, normal, color },
    } = geo;
  const vector = (attr, i) =>
    new Vector3().fromBufferAttribute(attr, index.getX(i));
  assert.equal(index.count, m.quads * 6);
  for (let j = 0; j < index.count; j += 6) {
    const norm = vector(normal, j),
      k = norm.toArray().findIndex((v) => v !== 0);
    const sign = norm.getComponent(k) > 0;
    const ink = (i) =>
      new Color().fromBufferAttribute(color, index.getX(i)).getHex();
    const rgb = ink(j);
    const corners = [];
    for (let i = j; i < j + 6; i++) {
      assert.equal(ink(i), rgb);
      assert(norm.equals(vector(normal, i)));
      const p = vector(position, i)
        .divideScalar(pitch)
        .add(new Vector3(n / 2, 0, n / 2));
      near(p.distanceTo(p.clone().round()), 0);
      corners.push(p.round());
    }
    for (let i of [0, 3]) {
      const [a, b, c] = corners.slice(i, i + 3).map((v) => v.clone());
      assert(b.sub(a).cross(c.sub(a)).normalize().equals(norm));
    }
    const lo = corners.reduce((a, v) => a.min(v), corners[0].clone()).toArray();
    const hi = corners.reduce((a, v) => a.max(v), corners[0].clone()).toArray();
    assert.equal(lo[k], hi[k]);
    if (sign) lo[k]--;
    else hi[k]++;
    for (let z = lo[2]; z < hi[2]; z++)
      for (let y = lo[1]; y < hi[1]; y++)
        for (let x = lo[0]; x < hi[0]; x++) {
          const key = 6 * (x + n * (y + n * z)) + 2 * k + sign;
          assert.equal(faces.get(key), rgb);
          assert(faces.delete(key));
        }
  }
  assert.equal(faces.size, 0);
  assert.equal(PNG.sync.read(read(file + ".png")).colorType, 6);
  models.set(m.id, { geo, radius });
}
assert.equal(models.size, 12);

const scenes = path.join(root, "scenes");
const used = new Set();
let total = 0;
for (const slug of fs.existsSync(scenes) ? fs.readdirSync(scenes) : []) {
  if (slug === ".gdignore") continue;
  const tile = "tiles/" + slug + "/",
    site = "scenes/" + slug + "/";
  const info = JSON.parse(read(tile + "tile.json")),
    s = info.surface;
  if (world) {
    assert.equal(info.seal, planet.realm.seal);
    assert.equal(info.seed, planet.seed);
  }
  const manifest = JSON.parse(read((world ? tile : site) + "placements.json")),
    ps = manifest.instances;
  assert.equal(manifest.format, "world-physics-habitat-1");
  assert.equal(manifest.prop_seed, kit.seed);
  assert.equal(manifest.world_seed, info.seed);
  for (const key of ["side", "step_m", "origin_m", "seal"])
    assert.deepEqual(manifest[key], info[key]);
  const n = info.side,
    d = info.step_m,
    blocks = read(tile + "blocks.bin");
  const h = read(tile + s.raw),
    mask = PNG.sync.read(read(tile + s.water)).data;
  const unique = new Set();
  for (const p of ps) {
    used.add(p.model);
    const u = p.x / d + n / 2,
      v = p.z / d + n / 2,
      x = Math.floor(u),
      y = Math.floor(v);
    const key = x + n * y;
    assert(!unique.has(key));
    unique.add(key);
    const z = p.voxel_y / d;
    assert(Number.isInteger(z) && z > 0 && z < n);
    assert.equal(blocks[key + (z - 1) * n * n], p.material);
    assert(p.material >= 8);
    for (let a = z; a < n; a++) assert.equal(blocks[key + a * n * n], 0);
    const margin = Math.min(u - x, v - y, 1 - u + x, 1 - v + y) * d;
    const radius = models.get(p.model).radius * p.scale;
    assert(radius > 0 && radius < margin);
    const i = Math.floor(2 * u),
      j = Math.floor(2 * v),
      fx = 2 * u - i,
      fy = 2 * v - j;
    const [a, b, c, e] = [0, 1, s.side, s.side + 1].map((offset) => {
      const k = i + s.side * j + offset;
      assert.equal(mask[4 * k], 0);
      return (
        s.height_base_m +
        (h.readUInt16LE(k * 2) * s.height_range_m) / 65535 -
        info.origin_m[2]
      );
    });
    const first = fx + fy <= 1;
    const ground = first
      ? a * (1 - fx - fy) + b * fx + c * fy
      : e * (fx + fy - 1) + b * (1 - fy) + c * (1 - fx);
    const slope =
      (first ? Math.hypot(b - a, c - a) : Math.hypot(e - c, e - b)) /
      s.spacing_m;
    assert(slope <= 0.8);
    near(p.smooth_y, ground - 0.01 - 0.65 * radius * slope);
  }
  for (const [overlay, joined, height] of [
    ["habitat.glb", "smooth.glb", "smooth_y"],
    ["habitat-voxels.glb", "voxels.glb", "voxel_y"],
  ]) {
    const merged = await load(site + joined);
    const habitat = merged.getObjectByName("Habitat");
    if (world && !ps.length) {
      assert.equal(habitat, undefined);
      assert(
        read(site + joined).equals(
          read(tile + (height === "smooth_y" ? "surface.glb" : "terrain.glb")),
        ),
      );
      continue;
    }
    assert(merged.children.length >= 2);
    const groups = world ? [habitat] : [await load(site + overlay), habitat];
    for (const group of groups) {
      assert.equal(group.children.length, ps.length);
      const seen = new Map();
      for (const [i, obj] of group.children.entries()) {
        const p = ps[i];
        assert(obj.isMesh && obj.material.vertexColors);
        assert.equal(obj.name, p.model + "_" + i);
        near(obj.position.distanceTo(new Vector3(p.x, p[height], p.z)), 0);
        for (const v of obj.scale.toArray()) near(v, p.scale);
        near(obj.quaternion.y, Math.sin(p.yaw_radians / 2));
        near(obj.quaternion.w, Math.cos(p.yaw_radians / 2));
        if (!seen.has(p.model)) {
          const original = models.get(p.model).geo;
          for (const key of ["position", "normal", "color"])
            assert.deepEqual(
              obj.geometry.attributes[key].array,
              original.attributes[key].array,
            );
          assert.deepEqual(obj.geometry.index.array, original.index.array);
          seen.set(p.model, obj.geometry);
        }
        assert.equal(seen.get(p.model), obj.geometry);
      }
    }
  }
  total += ps.length;
  console.log(slug, ps.length, "placements on both surfaces");
}
console.log(
  checked,
  "valid GLBs,",
  total,
  "instances of",
  used.size,
  "distinct models",
);
