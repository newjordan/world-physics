import {
  AmbientLight,
  Box3,
  Color,
  DirectionalLight,
  HemisphereLight,
  InstancedMesh,
  OrthographicCamera,
  PCFShadowMap,
  Scene,
  Vector3,
  WebGLRenderer,
} from "three";
import { GLTFLoader } from "three/addons/loaders/GLTFLoader.js";

// Use the original GLB geometry, materials and instance transforms for both
// interactive views and stills. Group repeated trees into a single draw call.
function batch(root) {
  const habitat = root.getObjectByName("Habitat");
  if (!habitat) return;
  const groups = new Map();
  for (const item of habitat.children) {
    if (!item.isMesh) continue;
    if (!groups.has(item.geometry)) groups.set(item.geometry, []);
    groups.get(item.geometry).push(item);
  }
  for (const [geometry, items] of groups) {
    const batch = new InstancedMesh(geometry, items[0].material, items.length);
    items.forEach((item, i) => {
      item.updateMatrix();
      batch.setMatrixAt(i, item.matrix);
      habitat.remove(item);
    });
    habitat.add(batch);
  }
}

function dispose(root) {
  const resources = new Set();
  root.traverse((item) => {
    if (!item.isMesh) return;
    if (item.isInstancedMesh) item.dispose();
    resources.add(item.geometry);
    for (const mat of [item.material].flat()) {
      resources.add(mat);
      if (mat.map) resources.add(mat.map);
      if (mat.roughnessMap) resources.add(mat.roughnessMap);
    }
  });
  for (const resource of resources) {
    resource.image?.close?.();
    resource.dispose();
  }
}

async function getModel(key, signal) {
  const response = await fetch("models/" + key + ".bin", { signal });
  if (!response.ok) throw Error("Failed to load " + key);
  const stream = response.body.pipeThrough(new DecompressionStream("gzip"));
  const bytes = await new Response(stream).arrayBuffer();
  return (await new GLTFLoader().parseAsync(bytes, "")).scene;
}

// The empty corners of a tree's bounding box can make it look tiny. Fit
// the actual vertices in a sphere so turning the model never crops it.
function propRadius(root, center) {
  let squared = 0;
  const point = new Vector3();
  root.traverse((mesh) => {
    if (!mesh.isMesh) return;
    const positions = mesh.geometry.attributes.position;
    for (let i = 0; i < positions.count; i++) {
      point.fromBufferAttribute(positions, i).applyMatrix4(mesh.matrixWorld);
      squared = Math.max(squared, point.distanceToSquared(center));
    }
  });
  return Math.sqrt(squared);
}

export function viewer(canvas, planet) {
  const renderer = new WebGLRenderer({ canvas, antialias: true, alpha: true });
  const scene = new Scene();
  const camera = new OrthographicCamera(-1, 1, 1, -1, 0.01, 20);
  const sun = new DirectionalLight(planet ? 0xfff1d9 : 0xfff1ce, planet ? 4.3 : 2.55);
  sun.position.set(-3.2, 4.5, planet ? 2.7 : 2.1);
  scene.add(sun, new HemisphereLight(0xe4f6ff, 0x818c99, planet ? 0.15 : 1.55));
  const rim = new DirectionalLight(0x74deff, 3.3);
  if (planet) {
    scene.add(rim);
  } else {
    renderer.shadowMap.enabled = true;
    renderer.shadowMap.type = PCFShadowMap;
    sun.castShadow = true;
    Object.assign(sun.shadow.camera, { left: -1.6, right: 1.6, top: 1.6, bottom: -1.6, near: 1, far: 11 });
    sun.shadow.mapSize.set(1536, 1536);
    sun.shadow.normalBias = 0.002;
    sun.shadow.bias = -0.00015;
    renderer.shadowMap.autoUpdate = false;
  }
  const fill = new AmbientLight(new Color(0xcee5ff), 0.21);
  scene.add(fill);
  let model, yaw, pitch, initial, controller, locationId;
  let halfHeight, halfDiagonal, prop;
  function render() {
    if (!model) return;
    camera.position.setFromSphericalCoords(5, Math.PI / 2 - pitch, yaw);
    camera.lookAt(0, 0, 0);
    if (planet) {
      const surface = fill.intensity < 1;
      sun.position.set(-3.8, 3.4, surface ? 3.6 : 6).applyQuaternion(camera.quaternion);
      rim.position.set(1.1, 1.5, -4.5).applyQuaternion(camera.quaternion);
    } else if (prop) {
      camera.zoom = Math.min(camera.top, camera.right) / 1.07;
    } else {
      // Fit the full block, even when looking straight down its diagonal.
      const extent = halfHeight * Math.cos(pitch) + halfDiagonal * Math.sin(pitch);
      camera.zoom = Math.min(1, camera.top / (1.08 * extent));
    }
    camera.updateProjectionMatrix();
    renderer.render(scene, camera);
  }
  function resize(width, height) {
    if (!(width && height)) return;
    renderer.setSize(width, height, false);
    const aspect = width / height;
    const halfWidth = planet ? 1.085 : 1.51;
    const minHeight = planet ? 1.085 : 1.18;
    camera.right = Math.max(halfWidth, aspect * minHeight);
    camera.left = -camera.right;
    camera.top = camera.right / aspect;
    camera.bottom = -camera.top;
    render();
  }
  function reset() {
    if (!initial) return;
    [yaw, pitch] = initial;
    render();
  }
  function rotate(x, y) {
    if (!model) return;
    yaw -= x;
    pitch = Math.min(1.48, Math.max(planet || prop ? -1.48 : 0.05, pitch + y));
    render();
  }
  async function show(key) {
    controller?.abort();
    const request = (controller = new AbortController());
    const next = await getModel(key, request.signal);
    if (request.signal.aborted) {
      dispose(next);
      return;
    }
    if (model) {
      scene.remove(model);
      dispose(model);
    }
    model = next;
    if (planet) {
      const inside = key === "cutaway";
      initial = inside ? [0.76, 0.49] : [2.63, 0.13];
      fill.intensity = inside ? 1.25 : 0.19;

      sun.intensity = inside ? 2.65 : 4.3;
      // A thin lit limb gives the textured globe depth against the sky.
      if (!inside)
        model.traverse((obj) => {
          if (!obj.isMesh) return;
          obj.material.onBeforeCompile = (shader) => {
            shader.fragmentShader = shader.fragmentShader.replace(
              "#include <opaque_fragment>",
              `
            float edge = pow(1.0 - abs(dot(normal, normalize(vViewPosition))), 3.2);
            outgoingLight += vec3(.07, .48, .68) * edge * (.65 + .35 * normal.y);
            #include <opaque_fragment>`,
            );
          };
        });
    } else {
      batch(model);
      const bounds = new Box3().setFromObject(model);
      const size = bounds.getSize(new Vector3());
      const center = bounds.getCenter(new Vector3());
      prop = key.startsWith("prop-");
      const scale = prop ? 1 / propRadius(model, center) : 2 / Math.max(size.x, size.z, size.y * 1.25);
      halfHeight = size.y * scale * 0.5;
      halfDiagonal = Math.hypot(size.x, size.z) * scale * 0.5;
      model.position.copy(center).multiplyScalar(-scale);
      model.scale.setScalar(scale);
      model.traverse((o) => {
        if (o.isMesh) o.castShadow = o.receiveShadow = true;
      });
      renderer.shadowMap.needsUpdate = true;
      initial = prop ? [0.66, 0.28] : [0.72, 0.52];
    }
    scene.add(model);
    // Keep the same angle when comparing both views of a landscape.
    const nextId = prop ? key : key.split("-")[0];
    if (locationId === nextId) render();
    else reset();
    locationId = nextId;
  }
  return { show, resize, rotate, reset };
}
