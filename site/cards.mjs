// Create a wide link image for each landscape from the same 3D scene as the page.
import { root, withBrowser } from "./browser.mjs";
import { readFile } from "node:fs/promises";

const home = await readFile(root + "index.html", "utf8");
const places = JSON.parse(
  home.match(/<script id="catalog" type="application\/json">([\s\S]*?)<\/script>/)[1],
);
await withBrowser(async (browser, base) => {
  const page = await browser.newPage({ viewport: { width: 1200, height: 630 } });
  await page.route(base, (route) =>
    route.fulfill({
      contentType: "text/html",
      body: `
    <!doctype html><html lang="en">
    <head>
      <meta charset="utf-8">
      <link rel="stylesheet" href="style.css">
      <style>
        body{height:100vh;overflow:hidden;background:radial-gradient(ellipse 61% 102% at 74% 48%,#225b5a 0%,#103138 50%,#07151e 95%)}
        main{position:absolute;left:70px;top:59px;width:440px;z-index:1}
        .logo{display:flex;align-items:center;gap:11px;font:750 33px Manrope;letter-spacing:-.04em}
        .logo img{margin-left:-5px}
        .label{margin-top:80px;font:700 20px DM;letter-spacing:.1em}
        h1{font:790 83px/1.04 Manrope;letter-spacing:-.05em;margin:14px 0 21px}
        p{font:540 28px DM;color:#cae0e5;letter-spacing:-.02em}
        footer{position:absolute;bottom:61px;color:var(--mint);font:650 24px DM;left:70px}
        canvas{position:absolute;width:700px;right:17px;top:40px;filter:drop-shadow(0 18px 30px #001c26a8)}
      </style>
    </head>
    <body>
      <main>
        <div class="logo"><img alt="" src="mark.svg" width="54" height="54"> World Physics</div>
        <div class="label">World 22</div>
        <h1></h1>
        <p></p>
      </main>
      <canvas width="1400" height="1100"></canvas>
      <footer>Free 3D scene &nbsp; / &nbsp; GLB + VOX</footer>
    </body></html>`,
    }),
  );
  await page.goto(base);
  await page.evaluate(async () => {
    const { viewer } = await import("./renderer.js");
    const canvas = document.querySelector("canvas");
    const studio = viewer(canvas, false);
    studio.resize(canvas.width, canvas.height);
    window.renderCard = async (place) => {
      document.querySelector(".label").textContent = "World 22   /   " + place.number;
      document.querySelector("h1").textContent = place.title;
      document.querySelector("p").textContent = place.width + " across · " + place.block + " blocks";
      await studio.show(place.id + "-smooth");
      await document.fonts.ready;
    };
  });
  for (const place of places) {
    await page.evaluate((place) => window.renderCard(place), place);
    await page.screenshot({ path: root + "previews/" + place.id + ".jpg", type: "jpeg", quality: 94 });
  }

  // The same lit GLB renders appear on the collection page.
  await page.evaluate(async () => {
    document.querySelector("canvas").remove();
    document.querySelector(".label").textContent = "World 22   /   Collection";
    document.querySelector("h1").textContent = "Plants and rocks";
    document.querySelector("p").textContent = "12 free voxel models";
    document.querySelector("footer").textContent = "GLB + VOX + PNG";
    const layout = [
      ["fir", 485, 44, 443],
      ["palm", 834, 110, 390],
      ["maple", 675, 105, 423],
      ["granite", 495, 356, 222],
      ["shrub", 842, 395, 184],
      ["cactus", 962, 313, 244],
    ];
    await Promise.all(
      layout.map(async ([id, left, top, width]) => {
        const img = new Image();
        img.src = "previews/prop-" + id + ".webp";
        img.style.cssText = `position:absolute;left:${left}px;top:${top}px;width:${width}px;filter:drop-shadow(0 16px 18px #00161ce0)`;
        document.body.append(img);
        await img.decode();
      }),
    );
    await document.fonts.ready;
  });
  await page.screenshot({ path: root + "previews/nature.jpg", type: "jpeg", quality: 94 });
});
