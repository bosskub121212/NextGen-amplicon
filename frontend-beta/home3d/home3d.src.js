// NextGen-Amplicon Home (desktop program) — the pipelines on a DNA double helix in real 3D (Three.js): glass tubes,
// glowing rungs, sparkles, depth of field and bloom. Built into ../home3d.js by build.sh (three.js inside, no network).
// index.html loads it for the Home page only; without WebGL the console keeps its 2D Home.
//   window.NGHome3D.supported()            → can this PC draw it
//   window.NGHome3D.start(opts) → {update(running, unlocked), destroy()}
//   opts: stage, svg, items [{key,label,short,grp}], groups, running {key:{name,pct,more}}, unlocked {key:1},
//         skin ("original" | "indigo" | "nebula" | "orbit"), calm (no motion), onHover(key), onClick(key)
import * as THREE from "three";
import { RoomEnvironment } from "three/examples/jsm/environments/RoomEnvironment.js";
import { EffectComposer } from "three/examples/jsm/postprocessing/EffectComposer.js";
import { RenderPass } from "three/examples/jsm/postprocessing/RenderPass.js";
import { BokehPass } from "three/examples/jsm/postprocessing/BokehPass.js";
import { UnrealBloomPass } from "three/examples/jsm/postprocessing/UnrealBloomPass.js";
import { OutputPass } from "three/examples/jsm/postprocessing/OutputPass.js";

const THEMES = {
  original: { bg: "#020a26", tube: "#2f6dff", hi: "#a9dcff", glow: "#ff5fb8", bok: ["#2a6cff", "#ff6fc4"], light: false,
              grp: ["#5fb4ff", "#ffc04d", "#ff6fae", "#b49bff", "#5ee08a", "#ff9a5c"] },
  indigo:   { bg: "#07061e", tube: "#6366f1", hi: "#c7d2fe", glow: "#22d3ee", bok: ["#6366f1", "#22d3ee"], light: false,
              grp: ["#a5b4fc", "#fbbf24", "#f472b6", "#22d3ee", "#4ade80", "#fb923c"] },
  /* Nebula: a dusk lilac rather than near-white — the white sky was hard on the eyes */
  nebula:   { bg: "#b7a9d9", tube: "#6d28d9", hi: "#f3e8ff", glow: "#db2777", bok: ["#8b5cf6", "#ec4899"], light: true,
              grp: ["#6d28d9", "#c2410c", "#be185d", "#1d4ed8", "#047857", "#b45309"] },
  orbit:    { bg: "#0a0403", tube: "#f06e28", hi: "#ffdeb4", glow: "#ff466e", bok: ["#ff7832", "#ff5078"], light: false,
              grp: ["#ff9a5c", "#ffd27a", "#ff4f6d", "#c084fc", "#7ee08a", "#5fb4ff"] },
};

/* a real graphics card only: software WebGL (Remote Desktop, no driver) would peg the CPU — the 2D Home is used there.
   Asked once per page. The test context is not "lost" on purpose: where the browser shares contexts internally that
   took the real one down with it; it is simply dropped. */
let SUPPORTED = null;
function supported() {
  if (SUPPORTED !== null) return SUPPORTED;
  try {
    const c = document.createElement("canvas"), o = { failIfMajorPerformanceCaveat: true };
    const gl = window.WebGLRenderingContext && (c.getContext("webgl2", o) || c.getContext("webgl", o));
    SUPPORTED = !!gl;
  } catch (e) { SUPPORTED = false; }
  return SUPPORTED;
}

function startDNA(opts) {
  const { stage, svg, items, groups, onHover, onClick } = opts;
  let running = opts.running || {}, unlocked = opts.unlocked || {};
  let theme = THEMES[opts.skin] || THEMES.original;
  const calm = !!opts.calm;                           // Less motion: a still picture, drawn only when something changes
  const speed = calm ? { rot: 0, travel: 0 } : { rot: 0.42, travel: 0.11 };   // medium
  let alive = true, raf = 0, dirty = true;

  // ── renderer / scene / camera ──
  const renderer = new THREE.WebGLRenderer({ antialias: true, powerPreference: "high-performance", failIfMajorPerformanceCaveat: true });
  renderer.domElement.className = "h3d-canvas";
  renderer.setPixelRatio(Math.min(2, window.devicePixelRatio || 1));
  renderer.toneMapping = THREE.ACESFilmicToneMapping;
  renderer.toneMappingExposure = 1.05;
  renderer.domElement.style.cssText = "position:absolute;inset:0;width:100%;height:100%";
  stage.insertBefore(renderer.domElement, stage.firstChild);
  const scene = new THREE.Scene();
  const pmrem = new THREE.PMREMGenerator(renderer);
  scene.environment = pmrem.fromScene(new RoomEnvironment(), 0.04).texture;
  const camera = new THREE.PerspectiveCamera(30, 1, 0.1, 200);

  let FOCUS0 = 9;
  // camera: close to the helix, looking along it at a steep angle, tilted — near end big at the lower right,
  // the far end going away to the upper left (as in the reference video)
  const CAM = Object.assign({ pos: new THREE.Vector3(3.4, -1.2, 5.0), look: new THREE.Vector3(-0.6, 0.25, 0), roll: 0.75, fov: 40 }, opts.cam || {});
  function placeCamera() {
    camera.fov = CAM.fov; camera.updateProjectionMatrix();
    camera.position.copy(CAM.pos);
    camera.lookAt(CAM.look);
    camera.rotateZ(CAM.roll);
    FOCUS0 = CAM.pos.distanceTo(CAM.look);
  }
  placeCamera();

  // ── the helix (along X), in a group that turns about its own axis ──
  const R = 1.0, P = 4.3, L = 14, TUBE = 0.17;
  const helix = new THREE.Group();
  helix.rotation.z = 0;              // axis = X
  scene.add(helix);
  const ang = (t, side) => (t / P) * Math.PI * 2 + side;
  const pt = (t, side) => new THREE.Vector3(t, R * Math.cos(ang(t, side)), R * Math.sin(ang(t, side)));

  class HelixCurve extends THREE.Curve {
    constructor(side) { super(); this.side = side; }
    getPoint(u, target = new THREE.Vector3()) { const t = -L + 2 * L * u; return target.copy(pt(t, this.side)); }
  }

  // glass as in the video: deep body, bright edges (fresnel), a sharp highlight, see-through middle
  function fresnelGlass(alphaMid) {
    return new THREE.ShaderMaterial({
      uniforms: { deep: { value: new THREE.Color() }, rim: { value: new THREE.Color() }, light: { value: 0 }, mid: { value: alphaMid } },
      vertexShader: `varying vec3 vN; varying vec3 vV; varying vec3 vW;
        void main(){ vec4 w = modelMatrix * vec4(position,1.0); vW = w.xyz; vN = normalize(mat3(modelMatrix) * normal);
          vV = normalize(cameraPosition - w.xyz); gl_Position = projectionMatrix * viewMatrix * w; }`,
      fragmentShader: `uniform vec3 deep; uniform vec3 rim; uniform float light; uniform float mid; varying vec3 vN; varying vec3 vV; varying vec3 vW;
        void main(){ vec3 n = normalize(vN); if(!gl_FrontFacing) n = -n; float f = pow(1.0 - abs(dot(n, vV)), 2.4);
          vec3 L = normalize(vec3(-0.35, 0.8, 0.55)); vec3 H = normalize(L + vV);
          float spec = pow(max(dot(n, H), 0.0), 90.0) * 1.6 + pow(max(dot(n, H), 0.0), 12.0) * 0.18;
          vec3 c = mix(deep, rim, f) + spec * vec3(1.0);
          float a = clamp(mix(mid, 0.98, f) + spec, 0.0, 1.0);
          gl_FragColor = vec4(c, a); }`,
      transparent: true, side: THREE.DoubleSide, depthWrite: false,
    });
  }
  const mats = {
    glass: fresnelGlass(0.28),
    core: new THREE.MeshBasicMaterial({ transparent: true, opacity: 0.35, blending: THREE.AdditiveBlending, depthWrite: false }),
    ring: new THREE.MeshBasicMaterial({ transparent: true, opacity: 0.22, blending: THREE.AdditiveBlending, depthWrite: false }),
    rodGlass: fresnelGlass(0.22),
    rodCore: new THREE.MeshBasicMaterial({ transparent: true, opacity: 1, blending: THREE.AdditiveBlending, depthWrite: false, toneMapped: false }),
  };
  [0, Math.PI].forEach((side) => {
    const curve = new HelixCurve(side);
    helix.add(new THREE.Mesh(new THREE.TubeGeometry(curve, 900, TUBE, 20, false), mats.glass));
    helix.add(new THREE.Mesh(new THREE.TubeGeometry(curve, 600, TUBE * 0.38, 8, false), mats.core));
  });
  // segments of the backbone: thin rings along both tubes
  const ringGeo = new THREE.TorusGeometry(TUBE * 1.01, TUBE * 0.035, 6, 24);
  const nRing = Math.floor((2 * L) / 0.2) * 2;
  const rings = new THREE.InstancedMesh(ringGeo, mats.ring, nRing);
  const m4 = new THREE.Matrix4(), q = new THREE.Quaternion(), zAxis = new THREE.Vector3(0, 0, 1);
  let ri = 0;
  [0, Math.PI].forEach((side) => {
    for (let t = -L; t < L && ri < nRing; t += 0.2) {
      const a = pt(t, side), b = pt(t + 0.01, side), dir = b.sub(a).normalize();
      q.setFromUnitVectors(zAxis, dir);
      m4.compose(a, q, new THREE.Vector3(1, 1, 1));
      rings.setMatrixAt(ri++, m4);
    }
  });
  rings.count = ri;
  helix.add(rings);
  // rungs: glass rods with a glowing core, knobs where they meet the tubes
  const rodGeo = new THREE.CylinderGeometry(0.072, 0.072, 1, 16, 1, true);
  const rodCoreGeo = new THREE.CylinderGeometry(0.011, 0.011, 1, 8, 1, true);
  const knobGeo = new THREE.SphereGeometry(0.085, 16, 12);
  const nRod = Math.floor((2 * L) / (P / 10));
  const rods = new THREE.InstancedMesh(rodGeo, mats.rodGlass, nRod);
  const rodCores = new THREE.InstancedMesh(rodCoreGeo, mats.rodCore, nRod);
  const knobs = new THREE.InstancedMesh(knobGeo, mats.rodGlass, nRod * 2);
  const yAxis = new THREE.Vector3(0, 1, 0);
  let k = 0;
  const rungInfo = [];
  for (let t = -L + 0.1; t < L && k < nRod; t += P / 10, k++) {
    const a = pt(t, 0), b = pt(t, Math.PI), mid = a.clone().add(b).multiplyScalar(0.5);
    const dir = b.clone().sub(a), len = dir.length() - TUBE * 1.4;
    q.setFromUnitVectors(yAxis, dir.normalize());
    m4.compose(mid, q, new THREE.Vector3(1, len, 1));
    rods.setMatrixAt(k, m4); rodCores.setMatrixAt(k, m4);
    m4.compose(a.clone().lerp(b, 0.09), q, new THREE.Vector3(1, 1, 1)); knobs.setMatrixAt(k * 2, m4);
    m4.compose(a.clone().lerp(b, 0.91), q, new THREE.Vector3(1, 1, 1)); knobs.setMatrixAt(k * 2 + 1, m4);
    rungInfo.push([a, b]);
  }
  rods.count = k; rodCores.count = k; knobs.count = k * 2;       /* unused instances would sit at the centre */
  helix.add(rods, rodCores, knobs);

  // sparkles: little pink lights that twinkle along the tubes and rungs
  const NS = 620, sPos = new Float32Array(NS * 3), sPh = new Float32Array(NS);
  for (let i = 0; i < NS; i++) {
    let v;
    if (Math.random() < 0.5) { const r = rungInfo[(Math.random() * rungInfo.length) | 0]; v = r[0].clone().lerp(r[1], 0.15 + Math.random() * 0.7); }
    else { v = pt(-L + Math.random() * 2 * L, Math.random() < 0.5 ? 0 : Math.PI); v.add(new THREE.Vector3().randomDirection().multiplyScalar(TUBE * 0.9)); }
    sPos.set([v.x, v.y, v.z], i * 3); sPh[i] = Math.random() * 100;
  }
  const sGeo = new THREE.BufferGeometry();
  sGeo.setAttribute("position", new THREE.BufferAttribute(sPos, 3));
  sGeo.setAttribute("phase", new THREE.BufferAttribute(sPh, 1));
  const sMat = new THREE.ShaderMaterial({
    uniforms: { time: { value: 0 }, color: { value: new THREE.Color() }, scale: { value: 1 } },
    vertexShader: `attribute float phase; uniform float time; uniform float scale; varying float vA;
      void main(){ vec4 mv = modelViewMatrix * vec4(position,1.0); vA = max(0.0, sin(time*(1.3+fract(phase)*2.5)+phase));
        gl_PointSize = scale * (2.5 + 7.0*vA) * (9.0 / -mv.z); gl_Position = projectionMatrix * mv; }`,
    fragmentShader: `uniform vec3 color; varying float vA;
      void main(){ float d = length(gl_PointCoord-0.5); float a = smoothstep(0.5,0.0,d); gl_FragColor = vec4(mix(color, vec3(1.0), smoothstep(0.18,0.0,d)), a*vA); }`,
    transparent: true, depthWrite: false, blending: THREE.AdditiveBlending,
  });
  helix.add(new THREE.Points(sGeo, sMat));

  // bokeh: soft discs far behind and a few close to the lens
  const NB = 34, bPos = new Float32Array(NB * 3), bCol = new Float32Array(NB * 3), bSz = new Float32Array(NB);
  for (let i = 0; i < NB; i++) {
    const near = i < 10;
    bPos.set(near ? [2 + Math.random() * 3, -3 + Math.random() * 2.5, 3 + Math.random() * 2]
                  : [-14 + Math.random() * 24, -7 + Math.random() * 14, -9 - Math.random() * 10], i * 3);
    bSz[i] = near ? 110 + Math.random() * 120 : 30 + Math.random() * 110;      /* on-screen size in px at 900 px high */
  }
  const bGeo = new THREE.BufferGeometry();
  bGeo.setAttribute("position", new THREE.BufferAttribute(bPos, 3));
  bGeo.setAttribute("col", new THREE.BufferAttribute(bCol, 3));
  bGeo.setAttribute("sz", new THREE.BufferAttribute(bSz, 1));
  const bMat = new THREE.ShaderMaterial({
    uniforms: { op: { value: 0.35 }, scale: { value: 1 } },
    vertexShader: `attribute vec3 col; attribute float sz; uniform float scale; varying vec3 vC;
      void main(){ vC = col; vec4 mv = modelViewMatrix * vec4(position,1.0); gl_PointSize = sz * scale; gl_Position = projectionMatrix * mv; }`,
    fragmentShader: `uniform float op; varying vec3 vC;
      void main(){ float d = length(gl_PointCoord-0.5); float a = smoothstep(0.5,0.33,d)*0.7 + smoothstep(0.5,0.0,d)*0.3; gl_FragColor = vec4(vC, a*op); }`,
    transparent: true, depthWrite: false, blending: THREE.AdditiveBlending,
  });
  const bokeh = new THREE.Points(bGeo, bMat);
  scene.add(bokeh);

  // ── pipelines: glass orbs riding on the strands ──
  const orbGeo = new THREE.SphereGeometry(0.3, 32, 24), glowGeo = new THREE.SphereGeometry(0.16, 16, 12);
  const SV = "http://www.w3.org/2000/svg";
  const mk = (tag, a, p) => { const e = document.createElementNS(SV, tag); for (const kk in a) e.setAttribute(kk, a[kk]); if (p) p.appendChild(e); return e; };
  let hovKey = null;
  const nodes = items.map((it, i) => {
    const mat = fresnelGlass(0.5); mat.depthWrite = true;
    const orb = new THREE.Mesh(orbGeo, mat);
    const glow = new THREE.Mesh(glowGeo, new THREE.MeshBasicMaterial({ transparent: true, opacity: 0.9, blending: THREE.AdditiveBlending, depthWrite: false }));
    orb.add(glow);
    helix.add(orb);
    const g = mk("g", { "data-h3d": it.key, class: "h3d-n" }, svg);
    const hit = mk("circle", { class: "h3d-hit", r: 28 }, g);
    const sh = mk("text", { class: "h3d-t h3d-sh", "text-anchor": "middle", y: 6, "font-size": 16 }, g); sh.textContent = it.short;
    const lb = mk("text", { class: "h3d-t", "text-anchor": "middle", y: 52, "font-size": 13.5 }, g); lb.textContent = it.label;
    const pc = mk("text", { class: "h3d-t h3d-pct", "text-anchor": "middle", y: 70, "font-size": 12.5 }, g);
    g.addEventListener("mouseenter", () => { hovKey = it.key; dirty = true; stage.classList.add("hovering"); onHover(it.key); });
    g.addEventListener("mouseleave", () => { hovKey = null; dirty = true; stage.classList.remove("hovering"); });
    g.addEventListener("click", () => onClick(it.key));
    return { it, orb, glow, mat, g, hit, sh, lb, pc, u: i / items.length, side: i % 2 ? Math.PI : 0, gi: Math.max(0, groups.indexOf(it.grp)) };
  });

  // ── post-processing: depth of field, then bloom ──
  const composer = new EffectComposer(renderer);
  composer.addPass(new RenderPass(scene, camera));
  const bokehPass = new BokehPass(scene, camera, { focus: FOCUS0, aperture: 0.009, maxblur: 0.016 });
  composer.addPass(bokehPass);
  const bloom = new UnrealBloomPass(new THREE.Vector2(256, 256), 0.55, 0.45, 0.72);
  composer.addPass(bloom);
  composer.addPass(new OutputPass());

  // ── theme colours ──
  function applyTheme(t) {
    scene.background = new THREE.Color(t.bg);
    scene.fog = new THREE.Fog(t.bg, 14, 30);
    mats.glass.uniforms.deep.value.set(t.tube).multiplyScalar(t.light ? 0.9 : 0.62);
    mats.glass.uniforms.rim.value.set(t.tube).lerp(new THREE.Color(t.hi), t.light ? 0.6 : 0.45).multiplyScalar(t.light ? 1 : 1.15);
    mats.core.color.set(t.tube).lerp(new THREE.Color(t.hi), 0.5); mats.core.opacity = t.light ? 0.15 : 0.2;
    mats.ring.color.set(t.hi);
    mats.rodGlass.uniforms.deep.value.set(t.tube).multiplyScalar(t.light ? 1 : 0.85);   /* lighter: no dark bars end-on */
    mats.rodGlass.uniforms.rim.value.set(t.tube).lerp(new THREE.Color(t.hi), 0.6).multiplyScalar(t.light ? 1 : 1.2);
    mats.rodCore.color.set(t.glow).multiplyScalar(t.light ? 0.9 : 0.85);
    sMat.uniforms.color.value.set(t.glow);
    const ca = new THREE.Color(t.bok[0]), cb = new THREE.Color(t.bok[1]);
    for (let i = 0; i < NB; i++) { const c = Math.random() < 0.85 ? ca : cb; bCol.set([c.r, c.g, c.b], i * 3); }
    bGeo.attributes.col.needsUpdate = true;
    bMat.uniforms.op.value = t.light ? 0.1 : 0.13;
    bMat.blending = t.light ? THREE.NormalBlending : THREE.AdditiveBlending;
    bloom.strength = t.light ? 0.22 : 0.6;
    renderer.toneMappingExposure = t.light ? 0.92 : 1.05;
    nodes.forEach((n) => { const c = new THREE.Color(t.grp[n.gi]);
      n.mat.uniforms.deep.value.copy(c).multiplyScalar(t.light ? 0.85 : 0.6); n.mat.uniforms.rim.value.copy(c).lerp(new THREE.Color(1, 1, 1), 0.25);
      n.glow.material.color.copy(c); });
  }
  applyTheme(theme);

  // running jobs (label + % under the orb) and pipelines outside the licence (dimmed)
  function setState(r, u) {
    running = r || {}; unlocked = u || {}; dirty = true;
    nodes.forEach((n) => {
      const j = running[n.it.key];
      n.pc.textContent = j ? "● " + String(j.name).slice(0, 18) + " · " + j.pct + "%" + (j.more ? " +" + j.more : "") : "";
      n.locked = !unlocked[n.it.key];
      n.g.classList.toggle("locked", n.locked);
    });
  }
  setState(running, unlocked);

  // ── size ──
  let W = 1, H = 1;
  function resize() {
    const b = stage.getBoundingClientRect();
    W = Math.max(1, b.width); H = Math.max(1, b.height);
    renderer.setSize(W, H, false); composer.setSize(W, H);
    camera.aspect = W / H; camera.updateProjectionMatrix();
    dirty = true;
    sMat.uniforms.scale.value = H / 900 * renderer.getPixelRatio();
    bMat.uniforms.scale.value = H / 900 * renderer.getPixelRatio();
    svg.setAttribute("viewBox", "0 0 " + W + " " + H);
  }
  resize();
  let rt = 0;
  const ro = new ResizeObserver(() => { clearTimeout(rt); rt = setTimeout(() => { if (alive) resize(); }, 120); });
  ro.observe(stage);

  // ── animation ──
  let slow = 1, rot = 0, travel = 0, focus = FOCUS0, last = performance.now(), fpsT = 0, fpsN = 0, lite = 0;
  const tmp = new THREE.Vector3(), camPos = new THREE.Vector3();
  /* the GPU was reset (sleep / resume, driver update): back to the 2D Home */
  /* (not when this copy is being closed: destroy() itself releases the context, which fires the same event) */
  renderer.domElement.addEventListener("webglcontextlost", (e) => {
    e.preventDefault();
    if (!alive) return;
    destroy();
    if (opts.onLost) opts.onLost();
  });
  let tPrev = performance.now(), lastTarget = FOCUS0;
  function frame(now) {
    if (document.hidden) { last = now; tPrev = now; raf = requestAnimationFrame(frame); return; }   // minimised: nothing drawn
    const realDt = (now - tPrev) / 1000; tPrev = now;
    const dt = Math.min(0.05, (now - last) / 1000); last = now;
    slow += ((hovKey ? 0.08 : 1) - slow) * Math.min(1, dt * 3.5);
    // Less motion: nothing at all while nothing changed (no hover, no resize, no new %, focus settled)
    if (calm && !dirty && Math.abs(lastTarget - focus) < 0.002) { raf = requestAnimationFrame(frame); return; }
    rot += dt * speed.rot * slow; travel += dt * speed.travel * slow;
    helix.rotation.x = rot;
    if (!calm) sMat.uniforms.time.value = now / 1000;
    // pipelines travel along the strand; the one pointed at comes into focus
    let target = FOCUS0;
    camera.getWorldPosition(camPos);
    nodes.forEach((n) => {
      const span = 2 * L - 3, t = -L + 1.5 + (((n.u + travel / span * 4) % 1) * span);
      n.orb.position.copy(pt(t, n.side));
      const hov = n.it.key === hovKey;
      const run = !!running[n.it.key];
      n.orb.scale.setScalar((hov ? 1.35 : 1) * (run && !calm ? 1 + 0.08 * Math.sin(now / 350) : 1));
      n.glow.material.opacity = hov ? 1 : hovKey ? 0.25 : n.locked ? 0.2 : run ? 1 : 0.75;
      n.orb.getWorldPosition(tmp);
      const dist = tmp.distanceTo(camPos);
      if (hov) target = dist;
      // label / hit area on screen
      const sp = tmp.clone().project(camera), x = (sp.x + 1) / 2 * W, y = (1 - sp.y) / 2 * H;
      const rad = 0.3 * (hov ? 1.35 : 1) / dist / Math.tan(camera.fov * Math.PI / 360) * H / 2;
      const behind = sp.z > 1;
      n.g.setAttribute("transform", "translate(" + x.toFixed(1) + " " + y.toFixed(1) + ")");
      n.hit.setAttribute("r", Math.max(16, rad + 4).toFixed(1));
      n.sh.setAttribute("font-size", Math.max(10, Math.min(26, rad * 0.62)).toFixed(1));
      n.sh.setAttribute("y", (Math.max(10, Math.min(26, rad * 0.62)) * 0.36).toFixed(1));
      const inFocus = Math.abs(dist - focus) < 2.2;
      n.sh.style.opacity = behind ? 0 : hovKey && !hov ? 0.25 : n.locked ? 0.35 : inFocus ? 1 : 0.35;
      const show = !behind && (hov || (!hovKey && (inFocus || run)));
      n.lb.style.opacity = show ? 1 : 0; n.lb.setAttribute("y", (rad + 20).toFixed(1));
      if (n.pc) { n.pc.style.opacity = n.lb.style.opacity; n.pc.setAttribute("y", (rad + 38).toFixed(1)); }
      n.g.style.pointerEvents = behind ? "none" : "";
    });
    lastTarget = target;
    const df = (target - focus) * Math.min(1, dt * 3);
    focus += df;
    bokehPass.uniforms.focus.value = focus;
    // Less motion: draw only when something changed (pointing, a resize, a run's %), and while the focus moves
    if (calm && !dirty && Math.abs(df) < 0.002 && Math.abs(slow - (hovKey ? 0.08 : 1)) < 0.01) { raf = requestAnimationFrame(frame); return; }
    dirty = false;
    // a PC that cannot keep up drops the lens blur first, then the resolution (real time between frames: a
    // moment of throttling, e.g. a pipeline loading the CPU, is averaged over 3 s and a gap > 0.5 s is ignored)
    if (!calm && realDt < 0.5) { fpsT += realDt; fpsN++; }
    if (fpsT > 3) {
      const fps = fpsN / fpsT;
      if (fps < 28 && lite === 0) { bokehPass.enabled = false; lite = 1; }
      else if (fps < 24 && lite === 1) { renderer.setPixelRatio(1); resize(); lite = 2; }
      fpsT = 0; fpsN = 0;
    }
    composer.render();
    if (alive) raf = requestAnimationFrame(frame);
  }
  raf = requestAnimationFrame(frame);

  function destroy() {
    if (!alive) return;
    alive = false;
    cancelAnimationFrame(raf);
    try { ro.disconnect(); } catch (e) {}
    stage.classList.remove("hovering");
    renderer.domElement.remove();                    // the page first; GPU clean-up may fail after a lost context
    while (svg.firstChild) svg.removeChild(svg.firstChild);
    try { scene.traverse((o) => { if (o.geometry) o.geometry.dispose(); if (o.material) [].concat(o.material).forEach((m) => m.dispose()); }); } catch (e) {}
    try { composer.dispose && composer.dispose(); } catch (e) {}
    try { pmrem.dispose(); } catch (e) {}
    try { renderer.dispose(); } catch (e) {}
    try { renderer.forceContextLoss(); } catch (e) {}
  }
  return { update: setState, destroy, isLite: () => lite };
}

window.NGHome3D = { supported, start: startDNA, themes: THEMES };
