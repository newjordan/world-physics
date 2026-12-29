import { chromium } from "playwright";
import { createServer } from "node:http";
import { readFile } from "node:fs/promises";
import { extname, resolve, sep } from "node:path";
import { fileURLToPath } from "node:url";
export const root = fileURLToPath(new URL("../target/simulator-site/", import.meta.url));

export async function withBrowser(run, remote) {
  const server = createServer(async (request, response) => {
    const { pathname } = new URL(request.url, "http://localhost");
    const path = resolve(root, "." + (pathname.endsWith("/") ? pathname + "index.html" : pathname));
    try {
      if (!path.startsWith(resolve(root) + sep)) throw Error();
      const file = await readFile(path);
      const mime = {
        ".html": "text/html",
        ".js": "text/javascript",
        ".css": "text/css",
        ".svg": "image/svg+xml",
        ".woff2": "font/woff2",
        ".jpg": "image/jpeg",
        ".webp": "image/webp",
        ".json": "application/json",
        ".png": "image/png",
      };
      response.writeHead(200, { "Content-Type": mime[extname(path)] || "application/octet-stream" });
      response.end(file);
    } catch {
      response.writeHead(404).end();
    }
  });
  if (!remote) await new Promise((done) => server.listen(0, "127.0.0.1", done));
  let browser;
  try {
    browser = await chromium.launch({
      executablePath: process.env.CHROMIUM_PATH,
      args: ["--enable-unsafe-swiftshader"],
    });
    await run(browser, remote || "http://127.0.0.1:" + server.address().port + "/");
  } finally {
    await browser?.close();
    server.close();
  }
}
