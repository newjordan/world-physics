// Exercise the same public interactions locally and on GitHub Pages.
import assert from "node:assert/strict";
import { readFile } from "node:fs/promises";
import { root, withBrowser } from "./browser.mjs";
const sample = JSON.parse(await readFile(root + "region.json"));
await withBrowser(async (browser, base) => {
  for (const width of [1440, 820, 390, 320]) {
    const fallback = width === 320;
    const page = await browser.newPage({ viewport: { width, height: 850 }, hasTouch: width === 390 });
    const errors = [];
    page.on("pageerror", (error) => errors.push(error.message));
    page.on("response", (response) => {
      if (response.status() >= 400) errors.push(response.url());
    });
    await page.addInitScript((fallback) => {
      Object.defineProperty(navigator, "clipboard", {
        value: {
          async writeText(data) {
            if (fallback) throw Error("denied");
            window.copied = data;
          },
        },
      });
      if (fallback) {
        const get = HTMLCanvasElement.prototype.getContext;
        HTMLCanvasElement.prototype.getContext = function (kind, ...args) {
          return kind === "webgl2" ? null : get.call(this, kind, ...args);
        };
      }
    }, fallback);
    await page.goto(base);
    await page.evaluate(() => document.fonts.ready);
    const fit = async () =>
      assert.ok(
        await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth),
        "Overflow at " + width,
      );
    const ready = async () => {
      if (fallback) await page.locator("#globe img").evaluate((img) => img.decode());
      else await page.waitForSelector("#globe.live");
      await fit();
    };
    await ready();
    if (!fallback) {
      const globe = page.locator("#globe canvas");
      const before = await globe.screenshot();
      await page.locator(".pin").click();
      await page.locator("#globe.located").waitFor();
      assert.ok(!before.equals(await globe.screenshot()));
      await globe.press("ArrowLeft");
      await page.locator(".reset").click();
      assert.ok(before.equals(await globe.screenshot()));
    }
    await page.locator("[data-mode=cutaway]").click();
    await ready();
    assert.match(await page.locator("#globe img").getAttribute("src"), /cutaway/);
    await page.locator("#biome:enabled").waitFor();
    assert.equal(await page.locator("#biome option").count(), new Set(sample.cells.map((c) => c[4])).size);
    await page.locator("#biome").selectOption({ label: "forest" });
    const request = async () => JSON.parse(await page.locator("#request").innerText());
    const chosen = await request();
    assert.equal(chosen.biome, "forest");
    const [x, y] = chosen.near;
    assert.equal(sample.cover[sample.cells[y * sample.width + x][4]], "forest");
    await page.locator("#region-map").press("ArrowRight");
    assert.deepEqual((await request()).near, [x + 1, y]);
    await page.locator('[data-copy="request"]').click();
    const copied = await page.evaluate(() => window.copied || getSelection().toString());
    assert.deepEqual(JSON.parse(copied), await request());
    await page.locator("#seed").fill("-1");
    const copy = page.locator('[data-copy="commands"]');
    assert.ok(await copy.isDisabled());
    await page.locator("#seed").fill("41");
    await page.locator("#globe-option").uncheck();
    await page.locator("#chem-option").check();
    const commands = await page.locator("#commands").innerText();
    assert.match(commands, /agent world-41/);
    assert.deepEqual(
      commands
        .split("\n")
        .filter((s) => s.startsWith("{"))
        .map((s) => JSON.parse(s).op),
      ["create", "chemistry", "biomes"],
    );
    await fit();
    if (width === 1440) {
      // A local map replaces only the region. No file contents leave the browser.
      const local = {
        ...sample,
        format: "world-physics-atlas-1",
        seed: 41,
        cell_m: 1000,
        rocks: sample.rocks.map((name) => ({ name })),
        cells: sample.cells.map(([z, t, rain, flow, k, r]) => [z, t, rain, 0, 0, flow, null, k, 0, 0, [r]]),
      };
      await page
        .locator("#local")
        .setInputFiles({
          name: "world.json",
          mimeType: "application/json",
          buffer: Buffer.from(JSON.stringify(local)),
        });
      await page.locator("#restore").waitFor();
      assert.match(await page.locator("#session").innerText(), /world-41/);
      assert.ok(await page.locator("#atlas").isHidden());
      await page.locator("#restore").click();
      await page
        .locator("#local")
        .setInputFiles({ name: "invalid.json", mimeType: "application/json", buffer: Buffer.from("{}") });
      await page.getByText(/previous map/).waitFor();
    }
    const cell = (await request()).near;
    await page.locator("#atlas").click();
    await page.locator("#requests summary").click();
    const input = await page.locator("#agentLines").inputValue();
    assert.deepEqual(
      input.split("\n").map((line) => JSON.parse(line).cell),
      [cell, cell],
    );
    const [download] = await Promise.all([
      page.waitForEvent("download"),
      page.locator("#saveRequests").click(),
    ]);
    assert.equal(await readFile(await download.path(), "utf8"), input + "\n");
    await page.locator("#map").press("ArrowDown");
    assert.notEqual(await page.locator("#agentLines").inputValue(), input);
    await fit();
    await page.goto(base + "chemistry-22-24.html");
    assert.equal(JSON.parse(await page.locator("#cores").textContent()).columns.length, 70);
    assert.deepEqual(errors, []);
    console.log(width, "px", fallback ? "still preview" : "3D", "map, agent, atlas and chemistry OK");
    await page.close();
  }
}, process.argv[2]);
