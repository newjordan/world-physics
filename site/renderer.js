import {
  AmbientLight,
  Color,
  DirectionalLight,
  HemisphereLight,
  OrthographicCamera,
  Scene,
  WebGLRenderer,
} from "three";
import { GLTFLoader } from "three/addons/loaders/GLTFLoader.js";

function dispose(root) {
  const resources = new Set();
  root.traverse((item) => {
    if (!item.isMesh) return;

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

export function viewer(canvas) {
  const renderer = new WebGLRenderer({ canvas, antialias: true, alpha: true });
  const scene = new Scene();
  const camera = new OrthographicCamera(-1, 1, 1, -1, 0.01, 20);
  const sun = new DirectionalLight(0xfff1d9, 4.3);
  sun.position.set(-3.2, 4.5, 2.7);
  scene.add(sun, new HemisphereLight(0xe4f6ff, 0x818c99, 0.15));
  const rim = new DirectionalLight(0x74deff, 3.3);
  scene.add(rim);
  const fill = new AmbientLight(new Color(0xcee5ff), 0.21);
  scene.add(fill);
  let model, yaw, pitch, initial, controller;

  function render() {
    if (!model) return;
    camera.position.setFromSphericalCoords(5, Math.PI / 2 - pitch, yaw);
    camera.lookAt(0, 0, 0);
    const surface = fill.intensity < 1;
    sun.position.set(-3.8, 3.4, surface ? 3.6 : 6).applyQuaternion(camera.quaternion);
    rim.position.set(1.1, 1.5, -4.5).applyQuaternion(camera.quaternion);
    camera.updateProjectionMatrix();
    renderer.render(scene, camera);
  }
  function resize(width, height) {
    if (!(width && height)) return;
    renderer.setSize(width, height, false);
    const aspect = width / height;
    camera.right = 1.085 * Math.max(1, aspect);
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
    pitch = Math.min(1.48, Math.max(-1.48, pitch + y));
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
    scene.add(model);
    reset();
  }
  function locate([x, y, z]) {
    yaw = Math.atan2(x, z);
    pitch = Math.asin(y);
    render();
  }
  return { show, resize, rotate, reset, locate };
}
