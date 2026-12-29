// Verify each pair of independently decoded height maps against the imported
// GLB, the source material grid and the water mask. See CONTRIBUTING.md.
import fs from "node:fs";
import path from "node:path";
import assert from "node:assert/strict";
import validator from "gltf-validator";
import { GLTFLoader } from "three/examples/jsm/loaders/GLTFLoader.js";
import { Color, Vector3 } from "three";
import { PNG } from "pngjs";

if (process.argv.length === 2)
  throw Error("Provide at least one surface export directory");
for (const dir of process.argv.slice(2)) {
  const read = (file) => fs.readFileSync(path.join(dir, file));
  const m = JSON.parse(read("tile.json")),
    s = m.surface,
    n = s.side,
    step = s.spacing_m;
  const width = step * (n - 1);
  assert.equal(s.format, "world-physics-surface-1");
  assert.equal(n, m.side * 2 + 1);
  assert.deepEqual(s.origin_m, m.origin_m.slice(0, 2));
  assert.equal(width, m.side * m.step_m);
  const png = (file, depth, type) => {
    const p = PNG.sync.read(read(file), { skipRescale: true });
    assert.deepEqual(
      [p.width, p.height, p.depth, p.colorType],
      [n, n, depth, type],
    );
    return p.data;
  };
  const height = png(s.height, 16, 0),
    color = png(s.color, 8, 2),
    mask = png(s.water, 8, 0);
  const raw = read(s.raw),
    blocks = read("blocks.bin");
  assert.equal(raw.length, n * n * 2);
  const bytes = Uint8Array.from(read(s.mesh));
  const report = await validator.validateBytes(bytes);
  if (report.issues.numErrors + report.issues.numWarnings)
    console.log(report.issues.messages.slice(0, 2));
  assert.equal(report.issues.numErrors + report.issues.numWarnings, 0);
  const { scene } = await new GLTFLoader().parseAsync(bytes.buffer, "");
  const land = scene.getObjectByName("Ground").geometry;
  const { position, normal, uv, color: ink } = land.attributes;
  assert.equal(position.count, n * n);
  assert.equal(land.index.count, (n - 1) ** 2 * 6);
  const tolerance = s.height_range_m / 131070 + 0.002;
  const approx = (a, b, e = 1e-6) =>
    assert(Math.abs(a - b) <= e, `${a} differs from ${b} by more than ${e}`);
  const wet = (i) => mask[i * 4] !== 0;
  let waterPoints = 0,
    maxError = 0;
  for (let i = 0; i < n * n; i++) {
    const x = i % n,
      y = Math.floor(i / n);
    assert.equal(raw.readUInt16LE(2 * i), height[4 * i]);
    const elevation =
      s.height_base_m + (height[4 * i] * s.height_range_m) / 65535;
    const yMesh = position.getY(i) + m.origin_m[2];
    approx(elevation, yMesh, tolerance);
    maxError = Math.max(maxError, Math.abs(elevation - yMesh));
    assert.equal(position.getX(i), x * step - width / 2);
    assert.equal(position.getZ(i), y * step - width / 2);
    approx(uv.getX(i), x / (n - 1));
    // Three flips V only when sampling textures. Imported GLB coordinates are raw.
    approx(uv.getY(i), y / (n - 1));
    const v = new Vector3().fromBufferAttribute(normal, i);
    approx(v.length(), 1);
    assert(v.y > 0);
    const c = new Color().fromBufferAttribute(ink, i).convertLinearToSRGB();
    for (const [channel, value] of [c.r, c.g, c.b].entries())
      approx(value * 255, color[i * 4 + channel], 0.01);
    assert([0, 128, 255].includes(mask[i * 4]));
    if (wet(i)) waterPoints++;
    // At odd samples inspect all matching voxel centres. Caves can
    // remove solids below ground but never put solid rock above it.
    if (x % 2 && y % 2) {
      const k = (x - 1) / 2 + (m.side * (y - 1)) / 2;
      for (let z = 0; z < m.side; z++) {
        const b = blocks[k + m.side * m.side * z];
        if ((z + 0.5) * m.step_m > position.getY(i) + 0.002) {
          assert(b === 0 || b === 1 || b === 2);
          if (b) assert.equal(mask[i * 4], b === 1 ? 255 : 128);
        }
      }
    }
  }
  const sea = scene.getObjectByName("Water")?.geometry;
  assert.equal(Boolean(sea), waterPoints > 0);
  let waterIndex = 0,
    landIndex = 0;
  for (let y = 0; y < n - 1; y++)
    for (let x = 0; x < n - 1; x++) {
      const a = y * n + x,
        b = a + n;
      for (const tri of [
        [a, b, a + 1],
        [a + 1, b, b + 1],
      ]) {
        for (const i of tri) assert.equal(land.index.getX(landIndex++), i);
        if (!tri.some(wet)) continue;
        for (const i of tri) {
          const id = sea.index.getX(waterIndex++),
            p = sea.attributes.position;
          assert.equal(position.getX(i), p.getX(id));
          assert.equal(position.getZ(i), p.getZ(id));
          if (wet(i)) {
            assert(p.getY(id) >= position.getY(i));
            if (mask[4 * i] === 255) approx(p.getY(id) + m.origin_m[2], 0);
          } else assert(p.getY(id) <= position.getY(i));
        }
      }
    }
  assert.equal(waterIndex, sea?.index.count ?? 0);
  // Skirts are separate so that importing only Ground is sufficient
  // for adjoining terrain. Every wall triangle faces out of the crop.
  for (const name of ["GroundSides", "WaterSides"]) {
    const wall = scene.getObjectByName(name)?.geometry;
    if (name === "WaterSides" && !wall) continue;
    const p = wall.attributes.position,
      normal = wall.attributes.normal;
    const point = (i) =>
      new Vector3().fromBufferAttribute(p, wall.index.getX(i));
    for (let i = 0; i < wall.index.count; i += 3) {
      const a = point(i),
        b = point(i + 1),
        c = point(i + 2);
      const outward = new Vector3().fromBufferAttribute(
        normal,
        wall.index.getX(i),
      );
      for (const q of [a, b, c]) approx(q.dot(outward), width / 2, 1e-4);
      assert(b.sub(a).cross(c.sub(a)).dot(outward) > 0);
    }
    if (name === "GroundSides") {
      // The top strip of each side must meet the ground to the last bit.
      const bands = p.count / (4 * n);
      assert(Number.isInteger(bands));
      for (let j = 0; j < n; j++) {
        const ids = [j, j * n + n - 1, n * n - 1 - j, n * (n - 1 - j)];
        for (const [edge, id] of ids.entries()) {
          const v = new Vector3().fromBufferAttribute(
            p,
            (edge * n + j) * bands,
          );
          assert(v.equals(new Vector3().fromBufferAttribute(position, id)));
        }
      }
    }
  }
  console.log(
    dir,
    n * n,
    "samples,",
    waterPoints,
    "wet, max error",
    maxError.toFixed(5),
    "m",
  );
}
