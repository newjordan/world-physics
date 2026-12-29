// Optional interoperability test for exported tile directories. See CONTRIBUTING.md.
// Read the files through external loaders and compare each face in grid units.
// No private engine data or simulator executable is needed.
import fs from "node:fs";
import path from "node:path";
import assert from "node:assert/strict";
import validator from "gltf-validator";
import { VOXLoader } from "three/examples/jsm/loaders/VOXLoader.js";
import { GLTFLoader } from "three/examples/jsm/loaders/GLTFLoader.js";
import { Vector3 } from "three";
if (process.argv.length === 2)
  throw new Error("Provide at least one tile directory");
const bytes = (fn) => new Uint8Array(fs.readFileSync(fn));
for (const dir of process.argv.slice(2)) {
  const file = (f) => path.join(dir, f);
  const t = JSON.parse(fs.readFileSync(file("tile.json"), "utf8")),
    n = t.side;
  const raw = bytes(file("blocks.bin")),
    pal = new Map(t.palette.map((p) => [p.id, p]));
  assert.equal(raw.length, n ** 3);
  const { chunks } = new VOXLoader().parse(bytes(file("terrain.vox")).buffer);
  assert.equal(chunks.length, 1);
  const { size, data, palette } = chunks[0];
  assert.deepEqual(size, { x: n, y: n, z: n });
  // Convert the north-positive VOX Y coordinate back to grid rows.
  const paint = new Uint8Array(n ** 3);
  for (let i = 0; i < data.length; i += 4) {
    const x = data[i],
      y = n - 1 - data[i + 1],
      z = data[i + 2],
      m = data[i + 3],
      j = x + n * (y + n * z);
    assert(x < n && y >= 0 && z < n && m > 0 && raw[j] > 0 && paint[j] === 0);
    if (m >= 64) assert(raw[j] >= 8);
    else if (m >= 40) assert.equal(raw[j], m < 48 ? 1 : 2);
    else assert.equal(raw[j], m);
    paint[j] = m;
  }
  const counts = new Uint32Array(256),
    shown = new Uint32Array(256);
  for (let j = 0; j < raw.length; j++) {
    counts[raw[j]]++;
    shown[paint[j]]++;
    assert.equal(raw[j] === 0, paint[j] === 0);
  }
  for (const [id, p] of pal) {
    assert.equal(shown[id], p.display_blocks);
    assert.equal(counts[id], p.blocks);
    assert.deepEqual(
      [
        palette[id] & 255,
        (palette[id] >>> 8) & 255,
        (palette[id] >>> 16) & 255,
      ],
      p.srgb,
    );
  }
  const b = bytes(file("terrain.glb"));
  const v = await validator.validateBytes(b);
  if (v.issues.numErrors || v.issues.numWarnings)
    console.log(v.issues.messages.slice(0, 2));
  assert.equal(v.issues.numErrors + v.issues.numWarnings, 0);
  const g = await new GLTFLoader().parseAsync(b.buffer, "");
  // Represent each expected unit face by one integer. Each cell owns
  // six successive addresses, ordered by axis and outward direction.
  let quads = 0,
    area = 0;
  const wanted = new Set();
  const water = (m) => m === 1 || m === 2 || (m >= 40 && m <= 55);
  for (let j = 0; j < paint.length; j++)
    if (paint[j]) {
      const point = [j % n, Math.floor(j / n) % n, Math.floor(j / n / n)];
      for (let k = 0; k < 3; k++)
        for (let s of [-1, 1]) {
          const other = point[k] + s,
            right = other < 0 || other >= n ? 0 : paint[j + s * n ** k];
          if (!right || (water(right) && !water(paint[j])))
            wanted.add(j * 6 + 2 * k + (s > 0));
        }
    }
  const total = wanted.size;
  g.scene.traverse((obj) => {
    if (!obj.isMesh) return;
    const {
      index,
      attributes: { position, normal },
    } = obj.geometry;
    const id = obj.material.userData.palette_id;
    assert.equal(obj.material.name, pal.get(id).name);
    assert.equal(
      obj.material.color.getHex(),
      parseInt(
        pal
          .get(id)
          .srgb.map((c) => c.toString(16).padStart(2, "0"))
          .join(""),
        16,
      ),
    );
    assert.equal(index.count % 6, 0);
    quads += index.count / 6;
    const get = (i) =>
      new Vector3().fromBufferAttribute(position, index.getX(i));
    const space = (p) => [
      p.x / t.step_m + n / 2,
      p.z / t.step_m + n / 2,
      p.y / t.step_m,
    ];
    // Check both triangles of each rectangle against the loaded normals.
    // Then remove every unit face under it from the expected set. Any
    // missing, overlapping or displaced rectangles fail the check.
    for (let i = 0; i < index.count; i += 6) {
      let verts = [];
      for (let h of [i, i + 3]) {
        let a = get(h),
          bb = get(h + 1),
          c = get(h + 2);
        verts.push(space(a), space(bb), space(c));
        const v = bb.sub(a).cross(c.sub(a));
        area += v.length() / 2 / t.step_m ** 2;
        v.normalize();
        for (let r = 0; r < 3; r++)
          assert(
            v.distanceTo(
              new Vector3().fromBufferAttribute(normal, index.getX(h + r)),
            ) < 1e-10,
          );
      }
      let lo = [0, 1, 2].map((k) => Math.min(...verts.map((x) => x[k]))),
        hi = [0, 1, 2].map((k) => Math.max(...verts.map((x) => x[k])));
      const k = lo.findIndex((v, k) => v === hi[k]);
      assert(k >= 0);
      const sign = normal.getComponent(index.getX(i), [0, 2, 1][k]) > 0;
      if (sign) lo[k]--;
      else hi[k]++;
      for (let z = lo[2]; z < hi[2]; z++)
        for (let y = lo[1]; y < hi[1]; y++)
          for (let x = lo[0]; x < hi[0]; x++) {
            const j = x + n * (y + n * z);
            assert.equal(paint[j], id);
            assert(wanted.delete(j * 6 + 2 * k + sign));
          }
    }
  });
  assert.equal(quads, t.quads);
  assert.equal(wanted.size, 0);
  assert.equal(area, total);
  console.log(
    dir,
    data.length / 4,
    "voxels",
    total,
    "faces",
    t.quads,
    "quads",
    v.issues.numWarnings,
    "warnings",
  );
}
