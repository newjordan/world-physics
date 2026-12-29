// Exercise a local build or the published site with the same assertions.
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { withBrowser, root } from "./browser.mjs";
const names = ["amber_wood", "bluewater_cove", "high_divide", "snowline", "sunlit_bay"];

await withBrowser(async (browser, base) => {
  for (const width of [1440, 820, 390, 320]) {
    const fallback = width === 320;
    const page = await browser.newPage({ viewport: { width, height: 850 }, hasTouch: width === 390 });
    const errors = [];
    page.on("pageerror", (err) => errors.push(err.message));
    page.on("response", (r) => {
      if (r.status() >= 400) errors.push(r.url());
    });
    if (fallback)
      await page.addInitScript(() => {
        const get = HTMLCanvasElement.prototype.getContext;
        HTMLCanvasElement.prototype.getContext = function (type, ...args) {
          return type === "webgl2" ? null : get.call(this, type, ...args);
        };
      });
    const ready = async (id) => {
      if (!fallback) await page.waitForSelector("#" + id + ".live");
      else await page.locator("#" + id + " img").evaluate((img) => img.decode());
      assert.ok(await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth));
    };
    await page.goto(base);
    await page.evaluate(() => document.fonts.ready);
    await ready("globe");
    const globe = page.locator("#globe canvas");
    if (width === 1440) {
      const before = await globe.screenshot();
      await globe.press("ArrowRight");
      assert.ok(!before.equals(await globe.screenshot()), "Keyboard turns the globe");
      await page.locator("#globe .reset").click();
      assert.ok(before.equals(await globe.screenshot()), "Reset restores the camera");
    }
    await page.locator("[data-mode=cutaway]").click();
    await ready("globe");
    assert.match(await page.locator("#globe img").getAttribute("src"), /cutaway/);
    await page.locator(".intro .sub").click();
    await ready("tile");
    for (const key of width === 1440 || fallback ? names : ["bluewater_cove"]) {
      await page.locator("[data-place=" + key + "]").click();
      for (const mode of ["smooth", "stepped"]) {
        await page.locator("[data-mode=" + mode + "]").click();
        await ready("tile");
        assert.equal(
          await page.locator("#tile img").getAttribute("src"),
          "previews/" + key + "-" + mode + ".webp",
        );
        assert.equal(await page.locator("#sample").getAttribute("href"), key + ".zip");
      }
      if (width === 1440) {
        const [file] = await Promise.all([page.waitForEvent("download"), page.locator("#sample").click()]);
        assert.equal(file.suggestedFilename(), key + ".zip");
        assert.ok((await readFile(await file.path())).equals(await readFile(root + key + ".zip")));
      }
    }
    if (width === 390) {
      await page.reload();
      await ready("tile");
      assert.equal(await page.locator("#name").innerText(), "Bluewater Cove");
    }
    assert.equal(await page.locator(".kits .button").count(), 3);
    assert.deepEqual(errors, []);
    console.log(width, "px", fallback ? "static fallback" : "interactive", "OK");
    await page.close();
  }
}, process.argv[2]);
