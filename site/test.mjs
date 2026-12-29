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
    // Simulate a denied clipboard in the narrow view without touching the user's clipboard.
    await page.addInitScript((denied) => {
      Object.defineProperty(navigator, "clipboard", {
        value: {
          async writeText(data) {
            if (denied) throw new Error("Not allowed");
            window.copiedLink = data;
          },
        },
      });
    }, fallback);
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
      await page.locator("#copy").click();
      const shared = base + key.replaceAll("_", "-") + ".html#voxels";
      assert.equal(await page.locator("#scene-link").evaluate((a) => a.href), shared);
      if (fallback) {
        assert.equal(await page.locator("#address").inputValue(), shared);
        assert.ok(await page.locator("#address").isVisible());
      } else {
        await page.getByText("Copied!", { exact: true }).waitFor();
        assert.equal(await page.evaluate(() => window.copiedLink), shared);
      }
      if (width === 1440) {
        const [file] = await Promise.all([page.waitForEvent("download"), page.locator("#sample").click()]);
        assert.equal(file.suggestedFilename(), key + ".zip");
        assert.ok((await readFile(await file.path())).equals(await readFile(root + key + ".zip")));
      }
    }
    if (width === 390) {
      await page.reload();
      // The browser may restore scroll at the Copy link button below the lazy viewer.
      await page.locator("#tile").scrollIntoViewIfNeeded();
      await ready("tile");
      assert.equal(await page.locator("#name").innerText(), "Bluewater Cove");
      assert.equal(
        await page.locator("#tile img").getAttribute("src"),
        "previews/bluewater_cove-stepped.webp",
      );
      await page.goto(base + "#high_divide");
      await page.locator("#tile[data-scene=high_divide].live").waitFor();
      await ready("tile");
      assert.equal(await page.locator("#name").innerText(), "High Divide");
      const model = page.locator("#tile canvas");
      await model.press("ArrowLeft");
      await page.locator("[data-mode=stepped]").click();
      await ready("tile");
      const rotated = await model.screenshot();
      await page.locator("#tile .reset").click();
      assert.ok(!rotated.equals(await model.screenshot()), "Angle survives changing style");
    }
    assert.equal(await page.locator(".kits .button").count(), 3);
    if (width === 1440 || fallback) {
      for (const key of names) {
        const file = key.replaceAll("_", "-") + ".html";
        await page.goto(base + file + "#voxels");
        await ready("tile");
        assert.equal(await page.locator("#sample").getAttribute("href"), key + ".zip");
        assert.equal(
          await page.locator("#tile img").getAttribute("src"),
          "previews/" + key + "-stepped.webp",
        );
        assert.ok((await page.title()).includes(await page.locator("h1").innerText()));
        assert.equal(
          await page.locator("link[rel=canonical]").getAttribute("href"),
          "https://newjordan.github.io/world-physics/" + file,
        );
        assert.equal(
          await page.locator('meta[property="og:image"]').getAttribute("content"),
          "https://newjordan.github.io/world-physics/previews/" + key + ".jpg",
        );
        assert.equal(await page.locator(".others a").count(), 4);
        await page.locator(".opening summary").click();
        assert.match(await page.locator(".opening").innerText(), /terrain\.vox/);
        await page.locator("[data-mode=smooth]").click();
        await ready("tile");
        assert.equal(page.url(), base + file);
        assert.equal(
          await page.locator("#tile img").getAttribute("src"),
          "previews/" + key + "-smooth.webp",
        );
        assert.equal(await page.locator("a#sample").getAttribute("download"), "");
      }
      await page.locator(".others a").first().click();
      await ready("tile");
      assert.equal(await page.locator("h1").innerText(), "Amber Wood");
    }
    await collection(page, base, width, ready);
    assert.deepEqual(errors, []);
    console.log(width, "px", fallback ? "static fallback" : "interactive", "OK");
    await page.close();
  }
  // A shared link works without loading the renderer, JavaScript or the planet.
  const plain = await browser.newPage({ javaScriptEnabled: false, viewport: { width: 390, height: 840 } });
  const html = await plain.goto(base + "snowline.html");
  assert.equal(html.status(), 200);
  assert.equal(await plain.locator("h1").innerText(), "Snowline");
  assert.equal(await plain.locator("#sample").getAttribute("href"), "snowline.zip");
  assert.equal(await plain.locator("#tile img").getAttribute("src"), "previews/snowline-smooth.webp");
  assert.ok(!(await plain.locator("#copy").isVisible()));
  await plain.goto(base + "nature.html#fir");
  assert.equal(await plain.locator(".specimens a:visible").count(), 12);
  assert.equal(await plain.locator("#fir a").getAttribute("href"), "fir.zip");
  assert.equal(await plain.locator(".portrait button:visible").count(), 0);
  await plain.close();
  console.log("Standalone HTML without JavaScript OK");
}, process.argv[2]);

async function collection(page, base, width, ready) {
  const url = base + "nature.html";
  const requests = [];
  page.on("request", (r) => {
    if (r.url().includes("/models/prop-")) requests.push(r.url());
  });
  if (width === 390) await page.locator(".nature-link").tap();
  else await page.goto(url);
  await page.waitForURL(url);
  for (const [group, count] of [
    ["trees", 6],
    ["plants", 3],
    ["rocks", 3],
    ["all", 12],
  ]) {
    await page.locator(".filters [data-group=" + group + "]").click();
    assert.equal(await page.locator(".specimens li:visible").count(), count);
  }
  assert.equal(requests.length, 0, "Browsing stills should never download 3D files");
  async function download(selector, name) {
    const [file] = await Promise.all([page.waitForEvent("download"), page.locator(selector).click()]);
    assert.equal(file.suggestedFilename(), name);
    assert.ok((await readFile(await file.path())).equals(await readFile(root + name)));
  }
  if (width === 1440) await download(".bundle a[download]", "nature.zip");
  const ids =
    width === 1440
      ? await page.locator(".specimens li").evaluateAll((items) => items.map((i) => i.id))
      : ["maple"];
  for (const id of ids) {
    const card = page.locator("#" + id);
    if (width === 390) await card.locator("button").tap();
    else await card.locator("button").click();
    await ready("object");
    assert.equal(page.url(), url + "#" + id);
    assert.equal(await page.locator("#name").innerText(), await card.locator("h2").innerText());
    assert.equal(await page.locator("#object img").getAttribute("src"), "previews/prop-" + id + ".webp");
    assert.equal(await page.locator("#sample").evaluate((a) => a.href), base + id + ".zip");
    if (width === 1440) await download("#sample", id + ".zip");
    if (id === "maple") {
      await page.locator("#copy").click();
      if (width === 320) assert.equal(await page.locator("#address").inputValue(), url + "#maple");
      else {
        await page.getByText("Copied!", { exact: true }).waitFor();
        assert.equal(await page.evaluate(() => window.copiedLink), url + "#maple");
      }
    }
    if (width === 390) await page.goBack();
    else await page.keyboard.press("Escape");
    await page.waitForURL(url);
    await page.locator("dialog").waitFor({ state: "hidden" });
  }
  if (width === 320) assert.equal(requests.length, 0);
  await page.goto(url + "#basalt");
  await page.locator("#object[data-item=basalt]").waitFor();
  await ready("object");
  assert.equal(await page.locator("#name").innerText(), "Basalt columns");
  await page.locator(".dismiss").click();
  await page.waitForURL(url);
}
