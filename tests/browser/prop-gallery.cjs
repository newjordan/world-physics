// Run on an unpacked kit. Test local downloads against the generator's bytes.
const fs = require("node:fs");
const path = require("node:path");
const { pathToFileURL } = require("node:url");
const assert = require("node:assert/strict");
const { chromium } = require("playwright");

async function check(root) {
  const file = (name) => path.join(root, name);
  const url = pathToFileURL(file("index.html")).href;
  const catalog = JSON.parse(fs.readFileSync(file("models.json")));
  const browser = await chromium.launch({
    executablePath: process.env.CHROMIUM_PATH,
    args: ["--enable-unsafe-swiftshader"],
  });
  try {
    for (const width of [1280, 768, 390, 320]) {
      const page = await browser.newPage({ viewport: { width, height: 850 } });
      const failures = [];
      page.setDefaultTimeout(10000);
      page.on("pageerror", (e) => failures.push(e.message));
      page.on("request", (r) => {
        if (/^https?:/.test(r.url())) failures.push(r.url());
      });
      if (width === 320)
        await page.addInitScript(
          () => (HTMLCanvasElement.prototype.getContext = () => null),
        );
      await page.goto(url);
      assert.equal(
        await page.evaluate(() => document.documentElement.scrollWidth),
        width,
      );
      const filters = page.locator("#filters button");
      for (const i of [1, 2, 3, 0]) {
        await filters.nth(i).click();
        assert.equal(
          await page.locator("article:visible").count(),
          [12, 6, 3, 3][i],
        );
      }
      async function save(locator) {
        // Pace the series of 36 individual saves to avoid browser download throttling.
        await new Promise((resolve) => setTimeout(resolve, 160));
        const download = page.waitForEvent("download");
        await locator.click();
        return fs.readFileSync(await (await download).path());
      }
      const paint = () =>
        page.evaluate(() => {
          draw();
          const pixels = new Uint8Array(canvas.width * canvas.height * 4);
          gl.readPixels(
            0,
            0,
            canvas.width,
            canvas.height,
            gl.RGBA,
            gl.UNSIGNED_BYTE,
            pixels,
          );
          if (gl.getError() !== gl.NO_ERROR) throw Error("WebGL error");
          return pixels.reduce((n, c, i) => n + (i % 4 === 3 && c > 0), 0);
        });
      for (const [i, m] of catalog.models.entries()) {
        if (width !== 1280 && i !== 0) break;
        await page.locator("button.inspect").nth(i).click();
        assert.equal(await page.locator("#title").innerText(), m.name);
        if (width === 320) {
          assert(await page.locator("#still").isVisible());
          assert(
            await page
              .locator("#still")
              .evaluate((img) => img.naturalWidth > 0),
          );
        } else {
          const initial = await paint();
          assert(initial > 1500);
          await page.keyboard.press("ArrowRight");
          assert.notEqual(await paint(), initial);
        }
        if (width === 1280 || width === 320)
          for (const ext of ["glb", "vox", "png"]) {
            const data = await save(
              page.locator('#links a[download$=".' + ext + '"]'),
            );
            assert(
              data.equals(fs.readFileSync(file("models/" + m.id + "." + ext))),
            );
          }
        await page.keyboard.press("Escape");
        assert.equal(await page.locator("dialog").isVisible(), false);
      }
      assert.deepEqual(
        JSON.parse(await save(page.locator("#catalog"))),
        catalog,
      );
      assert(
        (await save(page.locator("#license"))).equals(
          fs.readFileSync(file("LICENSE")),
        ),
      );
      assert.deepEqual(failures, []);
      console.log(width, "px field guide OK");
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
