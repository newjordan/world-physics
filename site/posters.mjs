// Render static previews with the same cameras and GLBs used by site visitors.
import { writeFile } from "node:fs/promises";
import { root, withBrowser } from "./browser.mjs";
await withBrowser(async (browser, base) => {
  const page = await browser.newPage();
  page.on("console", (msg) => {
    if (msg.type() === "error") console.error(msg.text());
  });
  await page.route(base, (route) =>
    route.fulfill({ contentType: "text/html", body: "<title>Studio</title>" }),
  );
  await page.goto(base);
  for (const key of ["planet", "cutaway"]) {
    const url = await page.evaluate(async (key) => {
      const { viewer } = await import("./renderer.js");

      const canvas = document.createElement("canvas");
      const studio = viewer(canvas);
      studio.resize(1180, 1180);
      await studio.show(key);
      const data = canvas.toDataURL("image/webp", 0.91);
      canvas.getContext("webgl2").getExtension("WEBGL_lose_context")?.loseContext();
      return data;
    }, key);
    if (!url.startsWith("data:image/webp;base64,")) throw Error("Missing WebP encoder");
    const bytes = Buffer.from(url.split(",")[1], "base64");
    if (bytes.length < 6000) throw Error("Empty preview for " + key);
    await writeFile(root + "previews/" + key + ".webp", bytes);
    console.log(key, bytes.length);
  }
});
