// Run against each exported planet. Node has no native ImageBitmap so
// decode the embedded PNG blobs with pngjs for the Three.js loader.
import fs from "node:fs";
import path from "node:path";
import assert from "node:assert/strict";
import validator from "gltf-validator";
import { PNG } from "pngjs";
import { GLTFLoader } from "three/examples/jsm/loaders/GLTFLoader.js";
import { VOXLoader } from "three/examples/jsm/loaders/VOXLoader.js";
import { Color, Vector3, RepeatWrapping, ClampToEdgeWrapping } from "three";
globalThis.self = globalThis;
globalThis.createImageBitmap = async (blob) =>
  PNG.sync.read(Buffer.from(await blob.arrayBuffer()));
if (process.argv.length === 2)
  throw Error("Pass one or more planet directories");
const pi = Math.PI;
const near = (a, b, tol = 1e-5) =>
  assert(Math.abs(a - b) < tol, a + " != " + b);
function planetCell(lon, lat, n) {
  const x = Math.cos(lat) * Math.cos(lon),
    y = Math.cos(lat) * Math.sin(lon),
    z = Math.sin(lat);
  const normals = [x, -x, y, -y, z, -z];
  const max = Math.max(...normals),
    face = normals.indexOf(max);
  const at = (v) =>
    Math.max(
      0,
      Math.min(n - 1, Math.floor((0.5 + (Math.atan(v / max) * 2) / pi) * n)),
    );
  const i = at([y, -y, -x, x, y, y][face]),
    j = at([z, z, z, z, -x, x][face]);
  return (face * n + j) * n + i;
}
for (const dir of process.argv.slice(2)) {
  const read = (file) => fs.readFileSync(path.join(dir, file));
  const info = JSON.parse(read("planet.json")),
    m = info.maps,
    v = info.voxels;
  const region = JSON.parse(read("region.json"));
  assert.equal(region.seed, info.seed);
  assert.equal(region.seal, info.realm.seal);
  assert.equal(region.width * region.cell_m, info.realm.width_m);
  assert.equal(region.height * region.cell_m, info.realm.height_m);
  const local = PNG.sync.read(read("region.png"));
  assert.equal(local.width, region.width);
  assert.equal(local.height, region.height);
  assert.equal(region.cells.length, region.width * region.height);
  for (const [elevation, cover, rock, rain, temp] of region.cells) {
    assert(region.covers[cover] && region.rocks[rock]);
    assert(Number.isFinite(elevation + rain + temp));
  }
  const crust = JSON.parse(read("crust.json"));
  assert.equal(info.format, "world-physics-planet-1");
  assert.equal(crust.format, "world-physics-crust-1");
  assert.equal(crust.seed, info.seed);
  assert.equal(crust.face, info.face);
  assert.equal(crust.rows.length, 6 * info.face ** 2);
  assert.equal(crust.melts_wt_pct.length, 24);
  for (const melt of crust.melts_wt_pct)
    for (const type of ["ridge", "arc"]) {
      assert.equal(melt[type].length, crust.oxide_order.length);
      assert(melt[type].every(Number.isFinite));
    }
  let area = 0;
  for (const row of crust.rows) {
    assert.equal(row.length, crust.fields.length);
    const g = Object.fromEntries(crust.fields.map((name, i) => [name, row[i]]));
    assert(
      g.area_sr > 0 && g.crust_m >= 0 && g.sediment_m >= 0 && g.floor_m >= 0,
    );
    assert.equal(g.margin === "land", g.ground_m >= 0);
    assert.equal(g.margin === "shelf", g.ground_m < 0 && g.ground_m >= -140);
    if (g.ground_m < -140) assert(["slope", "deep"].includes(g.margin));
    assert(crust.melts_wt_pct[g.floor_epoch]);
    area += g.area_sr;
  }
  near(area, 4 * pi, 1e-9);
  const { width: w, height: h } = m;
  const heights = read("height.r16"),
    cells = read("cells.r16");
  const image = (file) => PNG.sync.read(read(file), { skipRescale: true });
  const height = image("height.png"),
    water = image("water.png"),
    mr = image("metallic-roughness.png");
  assert.equal(height.depth, 16);
  assert.equal(water.depth, 8);
  assert.equal(heights.length, 2 * w * h);
  assert.equal(cells.length, 2 * w * h);
  let wet = 0,
    total = 0;
  for (let y = 0; y < h; y++) {
    const lat = (0.5 - (y + 0.5) / h) * pi;
    for (let x = 0; x < w; x++) {
      const i = y * w + x,
        lon = ((x + 0.5) / w - 0.5) * 2 * pi;
      assert.equal(height.data[4 * i], heights.readUInt16LE(2 * i));
      assert.equal(cells.readUInt16LE(2 * i), planetCell(lon, lat, info.face));
      const mask = water.data[4 * i];
      assert([0, 128, 255].includes(mask));
      assert.equal(mr.data[4 * i + 1], mask ? 72 : 224);
      assert.equal(mr.data[4 * i + 2], 0);
      if (mask) wet += Math.cos(lat);
      total += Math.cos(lat);
    }
  }
  near(wet / total, m.water_area_fraction, 1e-9);
  const { glb_centre, glb_east, glb_north, longitude_deg, latitude_deg } =
    info.realm;
  near(
    new Vector3(...glb_east)
      .cross(new Vector3(...glb_north))
      .distanceTo(new Vector3(...glb_centre)),
    0,
  );
  near((Math.atan2(glb_centre[0], glb_centre[2]) * 180) / pi, longitude_deg);
  near((Math.asin(glb_centre[1]) * 180) / pi, latitude_deg);
  async function mesh(file) {
    const bytes = Uint8Array.from(read(file));
    const { issues } = await validator.validateBytes(bytes);
    if (issues.numErrors + issues.numWarnings)
      console.error(file, issues.messages.slice(0, 3));
    assert.equal(issues.numErrors + issues.numWarnings, 0);
    const { scene } = await new GLTFLoader().parseAsync(bytes.buffer, "");
    assert.equal(scene.children.length, 1);
    return scene.children[0];
  }
  const globe = await mesh("planet.glb");
  const { position, normal, uv } = globe.geometry.attributes;
  const index = globe.geometry.index;
  assert.equal(index.count, 3 * m.mesh_triangles);
  const tex = globe.material.map;
  assert.equal(tex.wrapS, RepeatWrapping);
  assert.equal(tex.wrapT, ClampToEdgeWrapping);
  assert(!tex.flipY);
  assert.deepEqual(tex.image.data, image("albedo.png").data);
  assert.deepEqual(globe.material.roughnessMap.image.data, mr.data);
  const point = (i) => new Vector3().fromBufferAttribute(position, i);
  for (let i = 0; i < position.count; i++) {
    const a = point(i),
      r = a.length(),
      lon = (uv.getX(i) - 0.5) * 2 * pi,
      lat = (0.5 - uv.getY(i)) * pi;
    assert(Math.abs(r - 1) <= m.max_radial_offset + 1e-6);
    a.normalize();
    near(a.x, Math.cos(lat) * Math.sin(lon));
    near(a.z, Math.cos(lat) * Math.cos(lon));
    near(a.y, Math.sin(lat));
    const n = new Vector3().fromBufferAttribute(normal, i);
    near(n.length(), 1);
    assert(a.dot(n) > 0);
  }
  for (let k = 0; k < index.count; k += 3) {
    const a = point(index.getX(k)),
      b = point(index.getX(k + 1)),
      c = point(index.getX(k + 2));
    assert(b.sub(a).cross(c.sub(a)).dot(a) > 0);
  }
  const raw = read("materials.bin"),
    n = v.side;
  assert.equal(raw.length, n ** 3);
  near(v.radius_blocks * v.step_m, info.radius_m);
  function vox(name) {
    const { chunks } = new VOXLoader().parse(
      Uint8Array.from(read(name)).buffer,
    );
    assert.equal(chunks.length, 1);
    const { data, size, palette } = chunks[0];
    assert.deepEqual(size, { x: n, y: n, z: n });
    const grid = new Uint8Array(raw.length);
    for (let k = 0; k < data.length; k += 4) {
      const i = data[k] + n * (n - 1 - data[k + 1] + n * data[k + 2]);
      assert.equal(grid[i], 0);
      assert(data[k + 3] > 0);
      grid[i] = data[k + 3];
    }
    return { grid, palette };
  }
  const whole = vox("planet.vox"),
    cut = vox("cutaway.vox");
  assert.deepEqual(whole.palette, cut.palette);
  const counts = new Uint32Array(256);
  let faces = 0;
  for (let i = 0; i < raw.length; i++) {
    const x = i % n,
      y = Math.floor(i / n) % n,
      z = Math.floor(i / (n * n));
    const m = raw[i],
      paint = whole.grid[i];
    counts[m]++;
    assert.equal(m === 0, paint === 0);
    const removed = Math.min(x, y, z) >= n / 2;
    assert.equal(cut.grid[i], removed ? 0 : paint);
    const r =
      Math.hypot(x + 0.5 - n / 2, y + 0.5 - n / 2, z + 0.5 - n / 2) * v.step_m;
    if (r < info.inner_core_radius_m) assert.equal(m, 7);
    else if (r < info.core_radius_m) assert.equal(m, 4);
    else if (r < info.radius_m - info.lower_mantle_depth_m) assert.equal(m, 6);
    else if (r < info.radius_m - info.transition_depth_m) assert.equal(m, 5);
    if (!m) continue;
    const neighbours = [i - 1, i + 1, i - n, i + n, i - n * n, i + n * n];
    if (neighbours.some((k) => !raw[k])) assert(paint >= 128);
    else assert.equal(paint, m);
    if (!removed) for (const k of neighbours) if (!cut.grid[k]) faces++;
  }
  for (const row of v.materials) assert.equal(counts[row.id], row.count);
  const layer = await mesh("cutaway.glb");
  assert(layer.material.vertexColors);
  const geo = layer.geometry,
    attrs = geo.attributes,
    idx = geo.index;
  assert.equal(idx.count, 6 * v.cutaway_quads);
  let areaSum = 0;
  const vec = (attr, j) => new Vector3().fromBufferAttribute(attr, idx.getX(j));
  for (let j = 0; j < idx.count; j += 3) {
    const [a, b, c] = [0, 1, 2].map((k) =>
      vec(attrs.position, j + k).multiplyScalar(v.radius_blocks),
    );
    const norm = vec(attrs.normal, j);
    // The first sample just behind each face belongs to its original voxel.
    const q = a
      .clone()
      .add(b)
      .add(c)
      .divideScalar(3)
      .addScaledVector(norm, -0.5)
      .addScalar(n / 2)
      .floor();
    const id = cut.grid[q.x + n * (q.z + n * q.y)];
    assert(id > 0);
    const color = cut.palette[id];
    const rgb =
      ((color & 255) << 16) | (color & 0xff00) | ((color >>> 16) & 255);
    assert.equal(
      new Color().fromBufferAttribute(attrs.color, idx.getX(j)).getHex(),
      rgb,
    );
    const cross = b.sub(a).cross(c.sub(a));
    areaSum += cross.length() / 2;
    near(cross.normalize().dot(norm), 1);
  }
  near(areaSum, faces, 0.05);
  console.log(
    info.seed,
    crust.rows.length,
    "crust cells,",
    faces,
    "outer and cut faces, both GLBs valid",
  );
}
