// Compose the cover and two share graphics from the models with no UI overlays.
import { root, withBrowser } from "./browser.mjs";
await withBrowser(async (browser, base) => {
  const page = await browser.newPage({ viewport: { width: 1280, height: 640 } });
  await page.goto(base);
  await page.waitForSelector("#globe.live");
  await page.evaluate(async () => {
    const sky = document.querySelector(".sky");
    sky.innerHTML = `
      <canvas class="stars" aria-hidden="true"></canvas>
      <div class="copy">
        <div class="over"><img src="mark.svg" width="65" height="65"> OPEN SOURCE &nbsp; / &nbsp; WORLD 22</div>
        <h1>World Physics</h1>
        <div class="tagline">A planet you can take apart.</div>
        <div class="formats">Blender <i></i> Godot <i></i> GLB <i></i> VOX</div>
      </div>
      <canvas id="ball" width="1080" height="1080"></canvas>
      <canvas id="forest" width="980" height="770"></canvas>`;
    const style = document.createElement("style");
    style.textContent = `
      header,main>section,footer{display:none}
      .sky{height:640px;padding:0;background:radial-gradient(ellipse 53% 86% at 80% 46%,#164051,#0b2333 50%,transparent 94%),linear-gradient(135deg,#06121a,#081c25)}
      .copy{position:absolute;left:75px;top:148px;z-index:2}
      .over,.formats{display:flex;align-items:center}
      .over{margin-left:-6px;gap:14px;letter-spacing:.14em;font:700 19px DM;color:var(--mint)}
      h1{font:800 95px/1.11 Manrope;letter-spacing:-.053em;margin:22px 0 12px}
      .tagline{font:500 43px/1.35 DM;letter-spacing:-.034em;color:#d2e6ed}
      .formats{font:600 25px DM;color:var(--mint);gap:21px;margin-top:52px}
      .formats i{height:5px;width:5px;background:var(--mint);border-radius:50%}
      #ball,#forest{position:absolute}
      #ball{width:535px;right:20px;top:-1px;filter:drop-shadow(-8px -6px 26px #62d7ff27)}
      #forest{width:440px;right:180px;bottom:-20px;filter:drop-shadow(0 7px 18px #020b14b0)}
    `;
    document.head.append(style);
    const canvas = document.querySelector(".stars");
    const ctx = canvas.getContext("2d");
    canvas.width = 2560;
    canvas.height = 1280;
    let s = 15;
    const random = () => (s = Math.imul(16807, s) >>> 0) / 4294967296;
    for (let i = 0; i < 850; i++) {
      ctx.fillStyle = "rgba(194,230,255," + (random() * 0.52 + 0.12) + ")";
      ctx.beginPath();
      ctx.arc(random() * 2560, random() * 1280, 0.6 + random() ** 5 * 2, 0, 2 * Math.PI);
      ctx.fill();
    }
    const { viewer } = await import("./renderer.js");
    for (const [id, key] of [
      ["ball", "cutaway"],
      ["forest", "amber_wood-smooth"],
    ]) {
      const layer = document.getElementById(id);
      const view = viewer(layer, id === "ball");
      view.resize(layer.width, layer.height);
      await view.show(key);
    }
    await document.fonts.ready;
    await document.querySelector(".over img").decode();
  });
  const shoot = (name) => page.screenshot({ path: root + name + ".jpg", type: "jpeg", quality: 95 });
  await shoot("world-22");

  // Recompose the two independent 3D views for a square post and a vertical story.
  await page.evaluate(() => {
    const style = document.createElement("style");
    style.textContent = `
      .sky{height:100vh;background:radial-gradient(ellipse 67% 50% at 66% 46%,#194655,#0a2130 54%,transparent 96%),#06141e}
      .copy{inset:0;display:flex;flex-direction:column;align-items:center;text-align:center}
      .over{position:absolute;top:45px;font:740 40px Manrope;color:#fafcf6;gap:11px;letter-spacing:-.04em}
      .over img{width:60px;height:60px}
      h1{position:absolute;top:121px;margin:0;font-size:71px;letter-spacing:-.044em}
      .tagline{position:absolute;bottom:102px;font:700 35px Manrope;color:var(--mint)}
      .formats{position:absolute;bottom:55px;margin:0;color:#c4d8dd;font:500 28px DM;letter-spacing:.01em}
      #ball{width:676px;right:80px;top:214px}
      #forest{width:540px;left:57px;bottom:129px}
      @media (min-height:1500px) {
        .over{top:166px;font-size:51px}
        .over img{width:80px;height:80px}
        h1{top:308px;font-size:112px;max-width:850px;line-height:1.03}
        .tagline{bottom:256px;font-size:42px}
        .formats{bottom:190px;font-size:36px}
        #ball{width:906px;right:6px;top:613px}
        #forest{width:730px;left:20px;bottom:330px}
      }`;
    document.head.append(style);
    document.querySelector(".over").lastChild.replaceWith("World Physics");
    document.querySelector("h1").innerHTML = "A planet you can <em>take apart.</em>";
    document.querySelector(".tagline").textContent = "Explore in 3D and download free assets";
    document.querySelector(".formats").textContent = "newjordan.github.io/world-physics";
  });
  for (const [name, height] of [
    ["square", 1080],
    ["vertical", 1920],
  ]) {
    await page.setViewportSize({ width: 1080, height });
    await page.evaluate(() => document.fonts.ready);
    await shoot("world-22-" + name);
  }
});
