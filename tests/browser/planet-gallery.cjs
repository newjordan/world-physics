// Check a file:// release with local Chromium. No server or network is needed.
const assert = require("node:assert/strict");
const { chromium } = require("playwright");
const fs = require("node:fs"),
  path = require("node:path");
const { pathToFileURL } = require("node:url");
async function check(root) {
  const browser = await chromium.launch({
    executablePath: process.env.CHROMIUM_PATH,
    args: ["--enable-unsafe-swiftshader"],
  });
  const url = pathToFileURL(path.join(root, "index.html")).href;
  try {
    for (const width of [1400, 920, 390, 320]) {
      const page = await browser.newPage({ viewport: { width, height: 870 } });
      page.setDefaultTimeout(15000);
      const fail = [];
      page.on("pageerror", (e) => fail.push(e.message));
      page.on("request", (r) => {
        if (/^https?:/.test(r.url())) fail.push(r.url());
      });
      const fallback = width === 320;
      if (fallback)
        await page.addInitScript(() => {
          const get = HTMLCanvasElement.prototype.getContext;
          HTMLCanvasElement.prototype.getContext = function (name, ...args) {
            return name === "webgl2" ? null : get.call(this, name, ...args);
          };
        });
      await page.goto(url);
      const seedButtons = page.locator("#worlds button");
      const count = await seedButtons.count();
      assert(count > 0);
      const wait = async () => {
        await page.waitForFunction(() => ready);
        assert.deepEqual(fail, []);
        assert.equal(
          await page.evaluate(() => document.documentElement.scrollWidth),
          width,
        );
      };
      const open = async (i) => {
        await seedButtons.nth(i).click();
        await wait();
      };
      const save = async (action) => {
        // Allow each browser download gesture to finish before the next one.
        await new Promise((r) => setTimeout(r, 150));
        const result = page.waitForEvent("download");
        await action();
        return fs.readFileSync(await (await result).path());
      };
      const click = (id) => page.locator("#" + id).click();
      const pixels = async () =>
        page.evaluate(() => {
          draw();
          const data = new Uint8Array(canvas.width * canvas.height * 4);
          gl.readPixels(
            0,
            0,
            canvas.width,
            canvas.height,
            gl.RGBA,
            gl.UNSIGNED_BYTE,
            data,
          );
          if (gl.getError() !== gl.NO_ERROR) throw Error("WebGL error");
          let occupied = 0,
            red = 0;
          for (let i = 0; i < data.length; i += 4)
            if (data[i + 3]) {
              occupied++;
              red += data[i];
            }
          return { ratio: occupied / (canvas.width * canvas.height), red };
        });
      await wait();
      for (let i = 0; i < (width === 1400 ? count : 1); i++) {
        if (i) await open(i);
        const seed = await page.evaluate(() => current.info.seed);
        const read = (file) =>
          fs.readFileSync(path.join(root, String(seed), file));
        const info = JSON.parse(read("planet.json")),
          r = JSON.parse(read("region.json"));
        const match = async (name, action) =>
          assert((await save(action)).equals(read(name)), name);
        assert.equal(
          await page.locator("#title").textContent(),
          "World " + seed,
        );
        if (fallback) {
          assert(await page.locator("#still").isVisible());
          assert(
            await page
              .locator("#still")
              .evaluate((img) => img.naturalWidth === 512),
          );
          assert(await page.locator('[data-mode="cut"]').isDisabled());
        } else {
          const disk = await pixels();
          assert(disk.ratio > 0.12 && disk.red > 0);
          await page.locator("#view").focus();
          const start = await page.evaluate(() => probe.pixel[0]);
          await page.keyboard.press("ArrowRight");
          assert.notEqual(start, await page.evaluate(() => probe.pixel[0]));
          await click("plus");
          assert((await pixels()).ratio > disk.ratio);
          await click("reset");
          assert.equal(start, await page.evaluate(() => probe.pixel[0]));
          const box = await page.locator("#view").boundingBox();
          await page.mouse.click(
            box.x + 0.6 * box.width,
            box.y + 0.51 * box.height,
          );
          assert.notEqual(start, await page.evaluate(() => probe.pixel[0]));
          await page.mouse.move(
            box.x + box.width * 0.5,
            box.y + box.height * 0.5,
          );
          await page.mouse.down();
          await page.mouse.move(
            box.x + box.width * 0.4,
            box.y + box.height * 0.42,
            { steps: 3 },
          );
          await page.mouse.up();
          const probe = JSON.parse(await save(() => click("site")));
          const [x, y] = probe.pixel,
            k = y * info.maps.width + x;
          assert.equal(read("cells.r16").readUInt16LE(2 * k), probe.cell_id);
          const chem = JSON.parse(read("crust.json"));
          assert.equal(chem.rows[probe.cell_id][3], probe.column.plate);
          assert.equal(
            chem.melts_wt_pct[probe.epoch][probe.melt][0],
            probe.oxide_wt_pct.SiO2,
          );
          assert.equal(
            info.maps.height_base_m +
              (info.maps.height_range_m *
                read("height.r16").readUInt16LE(k * 2)) /
                65535,
            probe.ground_m,
          );
          await click("reset");
          await page.locator('[data-mode="plates"]').click();
          assert.notEqual((await pixels()).red, disk.red);
          await page.locator('[data-mode="cut"]').click();
          assert((await pixels()).ratio > 0.1);
          assert(await page.locator("#layers").isVisible());
          if (width === 1400) {
            await match("cutaway.glb", () => click("saveGlb"));
            await match("cutaway.vox", () => click("saveVox"));
          }
          await page.locator('[data-mode="surface"]').click();
        }
        await match("planet.glb", () => click("saveGlb"));
        if (width === 1400) {
          await match("planet.vox", () => click("saveVox"));
          if (i === 0) {
            await match("LICENSE", () => click("license"));
            const names = await page
              .locator("#files option")
              .evaluateAll((a) => a.map((o) => o.value).filter(Boolean));
            for (const name of names)
              await match(name, () => page.selectOption("#files", name));
          }
        }
        await click("locate");
        const tile = JSON.parse(read("landing/tile.json"));
        assert.equal(tile.seal, r.seal);
        assert.deepEqual(
          await page.evaluate(() => locationData.cell),
          tile.requested_cell,
        );
        if (width === 1400)
          for (const file of ["terrain.vox", "terrain.glb", "surface.glb"]) {
            await match("landing/" + file, () =>
              page.locator('[data-sample="' + file + '"]').click(),
            );
          }
        await page.locator("#map").click();
        await page.locator("#map").press("ArrowRight");
        const anchor = JSON.parse(await save(() => click("anchor")));
        const [x, y] = anchor.cell;
        const row = r.cells[y * r.width + x];
        assert.equal(anchor.height_m, row[0]);
        assert.equal(anchor.cover, r.covers[row[1]]);
        assert.equal(anchor.rock, r.rocks[row[2]]);
        const delta = Math.acos(
          anchor.glb_direction.reduce(
            (t, v, i) => t + v * info.realm.glb_centre[i],
            0,
          ),
        );
        assert(
          Math.abs(
            delta * info.radius_m -
              1000 * Math.hypot(x + 0.5 - r.width / 2, y + 0.5 - r.height / 2),
          ) < 1e-3,
        );
        assert.equal(
          await page.locator("#command").textContent(),
          "world-physics voxels " +
            seed +
            " " +
            x +
            " " +
            y +
            " tile-" +
            seed +
            "-" +
            x +
            "-" +
            y +
            " 32 64 --surface",
        );
        assert(
          await page
            .locator("#terrain")
            .evaluate((d) => d.scrollWidth <= d.clientWidth),
        );
        await page.keyboard.press("Escape");
        await wait();
      }
      if (width === 1400 && count > 1) {
        // Change worlds before image decoding completes.
        await page.evaluate(() => {
          select(worlds[0]);
          select(worlds[1]);
          select(worlds[0]);
        });
        await wait();
        assert(await page.evaluate(() => probe.seed === worlds[0].info.seed));
      }
      console.log(
        width + " px, " + (fallback ? "still preview" : "WebGL 2") + " OK",
      );
      await page.close();
    }
  } finally {
    await browser.close();
  }
}
check(process.argv[2]).catch((err) => {
  console.error(err);
  process.exitCode = 1;
});
