// Run with Playwright and its Chromium browser on an unpacked release.
// The asset files in the pack are the oracle for every browser download.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const { chromium } = require("playwright");

async function exercise(root) {
  const url = pathToFileURL(path.join(root, "index.html")).href;
  const slugs = fs
    .readdirSync(root)
    .filter((d) => fs.existsSync(path.join(root, d, "tile.json")));
  const fine = fs.existsSync(path.join(root, slugs[0], "surface.glb"));
  const browser = await chromium.launch({
    executablePath: process.env.CHROMIUM_PATH,
    args: ["--enable-unsafe-swiftshader"],
  });
  try {
    for (const width of [1400, 980, 390, 320]) {
      const page = await browser.newPage({
        viewport: { width, height: width > 1000 ? 950 : 860 },
      });
      page.setDefaultTimeout(12000);
      const failures = [];
      page.on("pageerror", (e) => failures.push(e.message));
      page.on("request", (r) => {
        if (/^https?:/.test(r.url())) failures.push(r.url());
      });
      await page.goto(url);
      const ready = async () => {
        await page.waitForFunction(
          () =>
            !document.getElementById("hint").textContent.includes("Preparing"),
        );
        assert.deepEqual(failures, []);
        assert(await page.locator("#view").isVisible());
        assert.equal(
          await page.evaluate(() => document.documentElement.scrollWidth),
          width,
        );
      };
      const menu = page.locator("nav button");
      await ready();
      assert.equal(await menu.count(), slugs.length);
      assert.equal(await page.locator("#maps").isVisible(), fine);
      const click = async (id) => {
        await page.locator("#" + id).click();
        await ready();
      };
      const select = async (i) => {
        await menu.nth(i).click();
        await ready();
        assert.equal(await menu.nth(i).getAttribute("aria-pressed"), "true");
      };
      const check = async (file) => {
        const btn = page.locator('[data-file="' + file + '"]').first();
        const download = page.waitForEvent("download");
        await btn.click();
        const slug = await page.evaluate(() => current.slug);
        assert(slugs.includes(slug));
        const received = fs.readFileSync(await (await download).path());
        assert(
          received.equals(fs.readFileSync(path.join(root, slug, file))),
          file,
        );
      };
      if (width === 1400) {
        // Measure actual draw calls, even when Chromium uses software rendering.
        const paint = async () =>
          page.evaluate(() => {
            draw();
            const p = new Uint8Array(canvas.width * canvas.height * 4);
            gl.readPixels(
              0,
              0,
              canvas.width,
              canvas.height,
              gl.RGBA,
              gl.UNSIGNED_BYTE,
              p,
            );
            let count = 0,
              sum = 0;
            for (let i = 3; i < p.length; i += 4)
              if (p[i]) {
                count++;
                sum += p[i - 2];
              }
            if (count < 20000 || gl.getError())
              throw Error("Empty or invalid GL frame");
            return [count, sum];
          });
        const initial = await paint();
        await click("water");
        assert.notDeepEqual(await paint(), initial);
        await click("water");
        await page.locator("#view").press("ArrowRight");
        assert.notDeepEqual(await paint(), initial);
        await click("plus");
        await click("minus");
        await click("reset");
        assert.deepEqual(await paint(), initial);
        for (let i = 0; i < slugs.length; i++) {
          await select(i);
          const original = await paint();
          if (fine) {
            await check("surface.glb");
            for (const file of [
              "height.png",
              "height.r16",
              "color.png",
              "water.png",
            ])
              await check(file);
            await click("voxel");
            assert.notDeepEqual(await paint(), original);
          }
          const wet = await page.evaluate(() =>
            current.meta.palette.some(
              (p) => (p.id === 1 || p.id === 2) && p.blocks > 0,
            ),
          );
          assert.equal(await page.locator("#water").isEnabled(), wet);
          await check("terrain.glb");
          await check("terrain.vox");
          if (fine) {
            await click("smooth");
            assert.deepEqual(await paint(), original);
          }
        }
        await page.locator("summary").click();
        await check("tile.json");
        await check("blocks.bin");
        await check("LICENSE");
      } else {
        await select(slugs.length - 1);
        if (fine) await click("voxel");
        await page.locator("summary").click();
        await ready();
      }
      assert.deepEqual(failures, []);
      await page.close();
      console.log(width, "px passed");
    }
    const p = await browser.newPage();
    await p.addInitScript(() => {
      HTMLCanvasElement.prototype.getContext = () => null;
    });
    await p.goto(url);
    assert(await p.locator("#still").isVisible());
    assert(await p.locator("#view").isHidden());
    await p.locator("#still").evaluate((el) => el.decode());
    console.log("Static preview passed");
  } finally {
    await browser.close();
  }
}
if (!process.argv[2]) throw Error("Provide an unpacked gallery directory");
exercise(path.resolve(process.argv[2])).catch((e) => {
  console.error(e);
  process.exitCode = 1;
});
