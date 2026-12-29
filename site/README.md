# World Physics on GitHub Pages

[Explore World 22](https://newjordan.github.io/world-physics/) in a browser. Each landscape has its own page, including [Amber Wood](https://newjordan.github.io/world-physics/amber-wood.html) and [its voxel view](https://newjordan.github.io/world-physics/amber-wood.html#voxels). The [plants and rocks collection](https://newjordan.github.io/world-physics/nature.html) loads a single model on demand when visitors open a preview. The site serves its own fonts, previews, models and JavaScript. It falls back to still renders if WebGL 2 is unavailable.

## Rebuild the site

Use Node.js 22 or later, Python 3.10 or later, curl, unzip and Chromium. From the repository root run

```sh
cd site
npm ci --ignore-scripts
npm run build
npm test
python3 -m http.server --directory ../target/showcase --bind 127.0.0.1 8000
```

Open [the preview](http://127.0.0.1:8000/). Set `CHROMIUM_PATH` to a local Chromium executable before building and testing, or run `npx playwright install chromium` after installing dependencies. The build uses Playwright to render the poster images and cover from the actual 3D models. For a quick pass on text and styles after a full build, use `node build.mjs --code-only`.

The inputs are pinned to the published v0.11.0 models ZIP and v0.5.0 atlases. The build reads them from `dist/<tag>` when available and fetches missing inputs into `target/showcase-inputs`. It verifies the SHA-256 digests before use. No Rust build or local planet cache is needed.

- `samples.py` copies each pair of scene meshes, the terrain VOX, placement manifest and license into an individual ZIP. It also packages the original GLB, VOX, transparent PNG and license for each plant and rock, individually and as a set.
- `pages.mjs` builds the gallery, five scene pages and nature collection from the kit catalog. Edit `landscape.html` for the shared preview and download controls, or `scene.html` for the individual pages. The collection uses `nature.html` and `specimen.html`.
- `renderer.js` reads gzip-compressed GLBs. It keeps both terrain presentations at the original relative scale, with a display camera for each view.
- `posters.mjs` renders the still images, `cards.mjs` creates the 1200 × 630 link previews and `cover.mjs` renders the wide, square and vertical artwork. `media.py` packages the three cover images with the original Blender and Godot screenshots, captions and credits. Copy the reviewed cover to `docs/world-22.jpg` when updating the repository banner.
- `test.mjs` checks interactive and fallback views, responsive layouts, keyboard input, links with and without clipboard access, static HTML without JavaScript, the collection filters, model previews and downloaded ZIPs.

## Check the published build

GitHub Pages serves the root of the `gh-pages` branch. Only the reviewed contents of `target/showcase`, including `.nojekyll` and the licenses, belong on that branch. Keep the editable sources on `main`. To compare the live page against your matching build, run this from `site` after deployment.

```sh
npm test -- https://newjordan.github.io/world-physics/
```

The project assets carry the [MIT license](../LICENSE). The build includes the Three.js MIT notice and the SIL Open Font License files for DM Sans and Manrope. The site uses no analytics or third-party embeds.
