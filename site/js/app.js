// app.js — orchestrates the hemoflow interactive corpus viewer.
import { loadFamily, interpolate, deriveField } from "./interpolator.js";
import { makeMapper, computeStreamlines, RBCParticles } from "./rbc_streamlines.js";

const $ = id => document.getElementById(id);
const DATA = "data/";
let INDEX = null;
let FAM = null;            // current family decoded object
let STATE = {
  family: "G2", variant: "V4", field: "phi",
  geo: {}, Re: 10, phi_in: 0.3, h_um: 110,
  rbcCount: 250, showLines: true, showRBC: true, phiWeight: true, expandY: true,
  fixedScale: true, probeX: null,
};
let interp = null;         // current interpolated result
let particles = null;
let streamlines = [];
let bgCanvas = null;       // hi-res field texture; alpha = anti-aliased channel coverage (also used as clip mask)
let layerCanvas = null;    // scratch layer for streamlines + glyphs, clipped to the channel
let activeRange = [0, 1];
let activeInfo = { unit: "", label: "", scaleKind: "auto" };
let raf = null;
let D = 1;                 // device pixel ratio
const TEX_SCALE = 3;       // texture pixels per CFD cell

const FIELD_INFO = {
  speed: { label: "Velocity |u*|", unit: "× U (inlet mean speed)" },
  phi: { label: "RBC volume fraction φ", unit: "dimensionless" },
  p: { label: "Pressure p*", unit: "dimensionless" },
  shear: { label: "Shear rate γ̇*", unit: "× U/h1" },
  vort: { label: "Vorticity ω*", unit: "× U/h1" },
};
const VARIANT_DESC = {
  V4: "Two-phase Euler–Euler (FEniCSx): plasma + RBC volume fraction φ, with migration away from the walls (cell-free layer).",
  V2: "Bird–Carreau shear-thinning viscosity, single phase (OpenFOAM). No φ field.",
  V1: "Newtonian blood, constant viscosity, single phase (OpenFOAM). No φ field.",
  "V4-V1": "Pointwise difference V4 − V1 on the same channel shape (what the two-phase model changes). No φ field.",
};
const QOI_TIPS = {
  "Δp*": "Inlet-to-outlet pressure drop, dimensionless", "x_r/h1": "Recirculation (separation) length behind a step, in h1; – if none",
  "CFL/h": "Cell-free-layer thickness relative to the local channel width", "f_window": "Fraction of the wall region in the CFL window (highlighted if > 0.05)",
  "max φ": "Maximum RBC volume fraction in the run", "min φ": "Minimum RBC volume fraction in the run",
  "max τw*": "Maximum wall shear stress, dimensionless", "max slip": "Maximum RBC–plasma slip velocity, × U",
  "Re": "Inlet Reynolds number", "φ_in": "Inlet RBC volume fraction", "h1 (µm)": "Inlet channel width of this run",
  "τw,in (Pa)": "Nominal inlet wall shear stress of this run, from the CFD run metadata",
};

// ---------- colour maps (perceptual, readable on light and dark) ----------
function lerp(a, b, t) { return a + (b - a) * t; }
function mix(c1, c2, t) { return [lerp(c1[0], c2[0], t), lerp(c1[1], c2[1], t), lerp(c1[2], c2[2], t)]; }
const VIRIDIS = [[68, 1, 84], [59, 82, 139], [33, 145, 140], [94, 201, 98], [253, 231, 37]];
const DIV = [[33, 102, 172], [146, 197, 222], [247, 247, 247], [244, 165, 130], [178, 24, 43]];
function cmap(t, mode = "seq") {
  t = Math.max(0, Math.min(1, t));
  const stops = mode === "div" ? DIV : VIRIDIS;
  const x = t * (stops.length - 1);
  const i = Math.min(stops.length - 2, Math.floor(x));
  return mix(stops[i], stops[i + 1], x - i);
}
const LUTS = {};
function lut(mode) {
  if (!LUTS[mode]) {
    const a = new Uint8ClampedArray(256 * 3);
    for (let k = 0; k < 256; k++) { const c = cmap(k / 255, mode); a[3 * k] = c[0]; a[3 * k + 1] = c[1]; a[3 * k + 2] = c[2]; }
    LUTS[mode] = a;
  }
  return LUTS[mode];
}
const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();

// ---------- index + controls ----------
async function boot() {
  const resp = await fetch(DATA + "index.json?v=4");
  INDEX = await resp.json();
  $("status-pill").textContent = `${INDEX.n_runs_total} CFD runs · ${(INDEX.total_bundle_bytes / 1e6).toFixed(1)} MB data`;
  const fs = $("family-select");
  const leg = $("family-legend");
  for (const fam of Object.keys(INDEX.families)) {
    const m = INDEX.families[fam];
    const o = document.createElement("option");
    o.value = fam; o.textContent = `${fam} — ${m.name} (${m.topology})`; o.title = m.description;
    fs.appendChild(o);
    const tr = document.createElement("tr");
    tr.innerHTML = `<td>${fam}</td><td><b>${m.name}</b> <span class="muted">(${m.topology}, ${m.n_runs} runs)</span><br><span class="muted">${m.description}</span></td>`;
    leg.appendChild(tr);
  }
  fs.value = STATE.family;
  $("variant-select").value = STATE.variant;
  $("field-select").value = STATE.field;
  $("rbc-count").value = STATE.rbcCount; $("rbc-count-val").textContent = STATE.rbcCount;

  fs.onchange = async () => { STATE.family = fs.value; STATE.probeX = null; buildSliders(false); await loadAndSnapDefault(); };
  $("variant-select").onchange = e => { STATE.variant = e.target.value; syncFieldOptions(); refresh(); };
  $("field-select").onchange = e => { STATE.field = e.target.value; rebuildFieldTexture(); renderFrame(); };
  $("fixed-scale").onchange = e => { STATE.fixedScale = e.target.checked; rebuildFieldTexture(); renderFrame(); };
  $("rbc-count").oninput = e => { STATE.rbcCount = +e.target.value; $("rbc-count-val").textContent = e.target.value; resetParticles(); };
  $("show-streamlines").onchange = e => { STATE.showLines = e.target.checked; renderFrame(); };
  $("show-rbcs").onchange = e => { STATE.showRBC = e.target.checked; renderFrame(); };
  $("phi-weight").onchange = e => { STATE.phiWeight = e.target.checked; resetParticles(); };
  $("expand-y").onchange = e => { STATE.expandY = e.target.checked; renderFrame(); };
  $("snap-btn").onclick = snapToNearest;
  $("exact-run-select").onchange = e => { if (e.target.value) applyExactRun(e.target.value); };
  $("copy-btn").onclick = copySnippet;

  syncFieldOptions();
  buildSliders(false);
  await loadAndSnapDefault();

  const cv = $("main-canvas");
  cv.addEventListener("pointermove", onProbe);
  cv.addEventListener("pointerdown", onProbe);
  cv.addEventListener("pointerleave", () => { /* keep last probe so touch users still see the profile */ });
  new ResizeObserver(() => { sizeCanvases(); if (interp) { drawColorbar(); renderFrame(); drawCharts(); } }).observe($("main-canvas").parentElement);
  window.matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => { rebuildFieldTexture(); renderFrame(); drawCharts(); });
  animate();
}

function familyMeta() { return INDEX.families[STATE.family]; }

/** phi exists only in V4; disable the option elsewhere so a blank field is never shown. */
function syncFieldOptions() {
  const phiOk = STATE.variant === "V4";
  const opt = [...$("field-select").options].find(o => o.value === "phi");
  opt.disabled = !phiOk;
  if (!phiOk && STATE.field === "phi") { STATE.field = "speed"; }
  $("field-select").value = STATE.field;
  $("variant-desc").textContent = VARIANT_DESC[STATE.variant] || "";
  $("phi-weight").disabled = !phiOk;
}

const FLOW_LABELS = { Re: "Re · inlet Reynolds number", phi_in: "φ_in · inlet RBC volume fraction (hematocrit)" };

function buildSliders(preserveState = false) {
  const meta = familyMeta();
  $("family-desc").textContent = `${meta.name}. ${meta.description}`;
  $("family-topo").textContent = `topology ${meta.topology} · ${meta.n_runs} CFD runs · ${meta.variants.join("/")}`;
  const gs = $("geo-sliders"); gs.innerHTML = "";
  if (!preserveState) STATE.geo = {};
  for (const p of meta.params) {
    const v = (preserveState && STATE.geo[p.name] != null) ? STATE.geo[p.name] : p.default;
    STATE.geo[p.name] = v;
    gs.appendChild(sliderRow(p.label || p.name, p.min, p.max, p.step || (p.max - p.min) / 100, v, val => {
      STATE.geo[p.name] = p.int ? Math.round(val) : val; refresh();
    }, p.int));
  }
  const fs = $("flow-sliders"); fs.innerHTML = "";
  for (const p of INDEX.flow_params) {
    if (p.name === "h_um") continue; // h1 is a property of the nearest CFD run, not a free input (shown in the metrics)
    const key = p.name;
    const v = STATE[key] != null ? STATE[key] : p.default;
    STATE[key] = v;
    fs.appendChild(sliderRow(FLOW_LABELS[key] || p.label, p.min, p.max, p.step || 0.1, v, val => {
      STATE[key] = val; refresh();
    }));
  }
}

function sliderRow(label, min, max, step, val, oninput, isInt = false) {
  const div = document.createElement("div");
  div.className = "slider-row";
  const lab = document.createElement("label");
  lab.innerHTML = `<span>${label}</span><span class="val">${isInt ? Math.round(val) : (+val).toFixed(3)}</span>`;
  const inp = document.createElement("input");
  inp.type = "range"; inp.min = min; inp.max = max; inp.step = step; inp.value = val;
  inp.title = `range ${min} – ${max} (span of the simulated runs)`;
  inp.oninput = () => { const v = +inp.value; lab.querySelector(".val").textContent = isInt ? Math.round(v) : v.toFixed(3); oninput(v); };
  div.appendChild(lab); div.appendChild(inp);
  return div;
}

// ---------- refresh: load family, snap default run, interpolate, render ----------
async function loadAndSnapDefault() {
  FAM = await loadFamily(STATE.family, DATA);
  doInterpolate();
  // On initial load / family switch, snap to the closest exact run so the first view is an unblended CFD field
  if (interp?.nearest) {
    const r = interp.nearest;
    STATE.geo = { ...r.geometry_params };
    if (r.Re != null) STATE.Re = r.Re;
    if (r.phi_in != null) STATE.phi_in = r.phi_in;
    buildSliders(true);
  }
  await refresh();
}

async function refresh() {
  FAM = await loadFamily(STATE.family, DATA);
  doInterpolate();
  if (interp?.nearest?.h_um != null) STATE.h_um = interp.nearest.h_um;
  populateExactRuns();
  updateNearest();
  updateSnippet();
  updateQoI();
  sizeCanvases();
  rebuildFieldTexture();
  resetParticles();
  if (interp) {
    if (STATE.probeX == null || STATE.probeX < interp.x0 || STATE.probeX > interp.x1) {
      STATE.probeX = interp.x0 + 0.5 * (interp.x1 - interp.x0);
    }
  }
  renderFrame();
  drawCharts();
}

function targetParams() {
  return { geometry_params: { ...STATE.geo }, Re: STATE.Re, phi_in: STATE.phi_in };
}

function doInterpolate() {
  const t = targetParams();
  $("view-note").textContent = "";
  if (STATE.variant === "V4-V1") {
    const a = interpolate(FAM, "V4", t);
    // use the SAME channel shape for V1 as the V4 run so the two fields live on one grid
    const b = a ? interpolate(FAM, "V1", { ...t, geometry_params: { ...a.nearest.geometry_params } }) : null;
    let same = !!(a && b && a.nx === b.nx && a.ny === b.ny);
    if (same) { let diff = 0; for (let i = 0; i < a.mask.length; i++) if (a.mask[i] !== b.mask[i]) diff++; same = diff < 0.01 * a.mask.length; }
    if (!same) {
      interp = a; interp.deltaFailed = true;
      $("view-note").textContent = "V4 and V1 have no common channel mask here, so the difference is not defined: showing V4. Pick another run.";
    } else {
      const fields = {};
      for (const f of ["ux", "uy", "p"]) fields[f] = new Float32Array(a.fields[f].length);
      for (const f of Object.keys(fields)) for (let i = 0; i < fields[f].length; i++) fields[f][i] = a.fields[f][i] - b.fields[f][i];
      interp = { ...a, fields, exact: null, delta: true };
    }
  } else {
    interp = interpolate(FAM, STATE.variant, t);
  }
  if (interp) {
    const map = makeMapper(interp.nx, interp.ny, interp.x0, interp.x1, interp.y0, interp.y1);
    interp.map = map;
    // streamlines of a difference field are meaningless: use the V4 flow
    streamlines = computeStreamlines(map, interp.fields.ux, interp.fields.uy, interp.mask, { nSeeds: 44, ds: 0.05 });
  }
}

// ---------- canvas sizing ----------
function sizeCanvases() {
  D = Math.min(3, window.devicePixelRatio || 1);
  const cv = $("main-canvas");
  const wCss = Math.max(240, cv.parentElement.clientWidth);
  const hCss = Math.round(wCss * (window.innerWidth <= 700 ? 0.8 : 0.6));
  cv.style.height = hCss + "px";
  const W = Math.round(wCss * D), H = Math.round(hCss * D);
  if (cv.width !== W || cv.height !== H) { cv.width = W; cv.height = H; }
  layerCanvas = layerCanvas || document.createElement("canvas");
  if (layerCanvas.width !== W || layerCanvas.height !== H) { layerCanvas.width = W; layerCanvas.height = H; }
  for (const id of ["chart-u", "chart-phi"]) {
    const c = $(id), w = Math.round(c.clientWidth * D || 440), h = Math.round(200 * D);
    c.style.height = "200px";
    if (c.width !== w || c.height !== h) { c.width = w; c.height = h; }
  }
}

// ---------- geometry + rendering ----------
function viewTransform() {
  const cv = $("main-canvas");
  const W = cv.width, H = cv.height;
  const dx = Math.max(1e-6, interp.x1 - interp.x0), dy = Math.max(1e-6, interp.y1 - interp.y0);
  const pad = 14 * D;
  const sx = (W - 2 * pad) / dx;
  const syIso = (H - 2 * pad) / dy;
  let sX = Math.min(sx, syIso);
  let sY = sX;
  if (STATE.expandY && dx / dy > 2.8) { sX = sx; sY = Math.min(syIso, sX * 3.2); }
  const ox = (W - dx * sX) / 2, oy = (H - dy * sY) / 2;
  return { W, H, sX, sY, ox, oy, dx, dy };
}

function fieldArray() {
  return deriveField(STATE.field, interp.fields, interp.nx, interp.ny, interp.x0, interp.x1, interp.y0, interp.y1, interp.mask);
}

function percentile(sorted, q) { return sorted[Math.min(sorted.length - 1, Math.max(0, Math.round(q * (sorted.length - 1))))]; }

function robustRange(arr, mask) {
  const v = [];
  for (let i = 0; i < arr.length; i++) if (mask[i] && isFinite(arr[i])) v.push(arr[i]);
  if (!v.length) return [0, 1];
  v.sort((a, b) => a - b);
  return [percentile(v, 0.01), percentile(v, 0.99)];
}

const FIXED_CACHE = new Map();
/** One range per (family, variant, field) from ALL runs of that variant: robust 1-99 percentile extremes. */
function fixedRange(field) {
  const key = `${STATE.family}|${STATE.variant}|${field}`;
  if (FIXED_CACHE.has(key)) return FIXED_CACHE.get(key);
  let lo = Infinity, hi = -Infinity;
  for (const r of FAM.runs) {
    if (r.variant !== STATE.variant) continue;
    if (field === "phi" && !r.fields.phi) continue;
    const arr = deriveField(field, r.fields, r.nx, r.ny, r.x[0], r.x[r.nx - 1], r.y[0], r.y[r.ny - 1], r.mask);
    const [a, b] = robustRange(arr, r.mask);
    lo = Math.min(lo, a); hi = Math.max(hi, b);
  }
  if (!isFinite(lo)) { lo = 0; hi = 1; }
  const res = [lo, hi];
  FIXED_CACHE.set(key, res);
  return res;
}

function chooseRange(arr) {
  const diverging = STATE.field === "vort" || !!interp.delta;
  let lo, hi, kind;
  if (STATE.fixedScale && !interp.delta && STATE.field !== "phi") { [lo, hi] = fixedRange(STATE.field); kind = "fixed"; }
  else { [lo, hi] = robustRange(arr, interp.mask); kind = "auto"; }
  if (STATE.field === "speed" && !interp.delta) lo = 0;
  if (diverging) { const m = Math.max(Math.abs(lo), Math.abs(hi), 1e-9); lo = -m; hi = m; }
  if (hi - lo < 1e-9) hi = lo + 1e-6;
  return { lo, hi, kind, diverging };
}

function rebuildFieldTexture() {
  if (!interp) return;
  const arr = fieldArray();
  const { lo, hi, kind, diverging } = chooseRange(arr);
  activeRange = [lo, hi];
  const info = FIELD_INFO[STATE.field];
  activeInfo = { label: (interp.delta ? "Δ " : "") + info.label, unit: info.unit, kind, diverging };
  const mode = diverging ? "div" : "seq";
  const L = lut(mode);
  const nx = interp.nx, ny = interp.ny, mask = interp.mask;
  const S = TEX_SCALE;
  const TW = (nx - 1) * S + 1, TH = (ny - 1) * S + 1;
  const off = document.createElement("canvas");
  off.width = TW; off.height = TH;
  const octx = off.getContext("2d");
  const img = octx.createImageData(TW, TH);
  const inv = 1 / (hi - lo);
  // Mask-aware bilinear upsampling: colour from fluid-only neighbours (no dark fringes, no bleed into solid),
  // alpha from the smoothed mask coverage (anti-aliased, not jagged, walls).
  for (let v = 0; v < TH; v++) {
    const fj = (TH - 1 - v) / S;
    const j0 = Math.min(ny - 2, Math.floor(fj)), ty = fj - j0;
    for (let u = 0; u < TW; u++) {
      const fi = u / S;
      const i0 = Math.min(nx - 2, Math.floor(fi)), tx = fi - i0;
      const k00 = j0 * nx + i0, k10 = k00 + 1, k01 = k00 + nx, k11 = k01 + 1;
      const w00 = (1 - tx) * (1 - ty), w10 = tx * (1 - ty), w01 = (1 - tx) * ty, w11 = tx * ty;
      const m00 = mask[k00] ? w00 : 0, m10 = mask[k10] ? w10 : 0, m01 = mask[k01] ? w01 : 0, m11 = mask[k11] ? w11 : 0;
      const cov = m00 + m10 + m01 + m11;
      if (cov < 0.3) continue;
      const val = (arr[k00] * m00 + arr[k10] * m10 + arr[k01] * m01 + arr[k11] * m11) / cov;
      let t = (val - lo) * inv; t = t < 0 ? 0 : t > 1 ? 1 : t;
      const li = ((t * 255 + 0.5) | 0) * 3;
      const p = (v * TW + u) * 4;
      img.data[p] = L[li]; img.data[p + 1] = L[li + 1]; img.data[p + 2] = L[li + 2];
      const a = (cov - 0.5) * 4 + 0.5;
      img.data[p + 3] = a <= 0 ? 0 : a >= 1 ? 255 : (a * 255) | 0;
    }
  }
  octx.putImageData(img, 0, 0);
  bgCanvas = off;
  drawColorbar();
}

function fmtTick(v) {
  const a = Math.abs(v);
  if (a === 0) return "0";
  if (a >= 1000 || a < 0.01) return v.toExponential(1);
  if (a >= 100) return v.toFixed(0);
  if (a >= 10) return v.toFixed(1);
  return v.toFixed(a >= 1 ? 2 : 3);
}

function drawColorbar() {
  const cb = $("colorbar"), box = $("cbar-ticks");
  const horiz = window.innerWidth <= 700;
  const [lo, hi] = activeRange;
  const mode = activeInfo.diverging ? "div" : "seq";
  const W = Math.max(2, Math.round(cb.clientWidth * D)), H = Math.max(2, Math.round(cb.clientHeight * D));
  cb.width = W; cb.height = H;
  const c = cb.getContext("2d");
  const n = horiz ? W : H;
  for (let k = 0; k < n; k++) {
    const t = horiz ? k / (n - 1) : 1 - k / (n - 1);
    const [r, g, b] = cmap(t, mode);
    c.fillStyle = `rgb(${r | 0},${g | 0},${b | 0})`;
    if (horiz) c.fillRect(k, 0, 1, H); else c.fillRect(0, k, W, 1);
  }
  box.innerHTML = "";
  const nt = 5;
  for (let k = 0; k < nt; k++) {
    const t = k / (nt - 1);
    const sp = document.createElement("span");
    sp.textContent = fmtTick(lo + t * (hi - lo));
    if (horiz) { sp.style.left = (t * 100) + "%"; if (k === 0) sp.style.transform = "none"; if (k === nt - 1) sp.style.transform = "translateX(-100%)"; }
    else sp.style.top = ((1 - t) * 100) + "%";
    box.appendChild(sp);
  }
  $("cbar-title").innerHTML = `${activeInfo.label}<br><span class="muted" style="font-weight:400">${activeInfo.unit}</span>`;
  $("scale-note").textContent = (interp?.delta ? "Difference maps always use an automatic symmetric scale. "
    : activeInfo.kind === "fixed" ? "Colours span the 1–99 % range over all runs of this family and model; a single run may use only part of it. Untick to stretch the scale to this view. "
    : "Scale stretched to the 1–99 % range of this view, so colours change when you move a slider. ") + "Values outside the bar are clipped." + (STATE.field === "phi" ? " RBC fraction φ always uses the range of this view so the cell-free layer stays visible." : "");
}

function niceLen(maxLen) { const p = Math.pow(10, Math.floor(Math.log10(maxLen))); for (const m of [5, 2, 1]) if (m * p <= maxLen) return m * p; return p; }

function renderFrame() {
  if (!interp || !bgCanvas) return;
  const cv = $("main-canvas");
  const ctx = cv.getContext("2d");
  ctx.clearRect(0, 0, cv.width, cv.height);
  const v = viewTransform();
  const rw = v.dx * v.sX, rh = v.dy * v.sY;
  ctx.imageSmoothingEnabled = true; ctx.imageSmoothingQuality = "high";
  ctx.drawImage(bgCanvas, v.ox, v.oy, rw, rh);

  // streamlines + glyphs on a scratch layer, clipped to the channel so nothing crosses a wall
  const lc = layerCanvas, lx = lc.getContext("2d");
  lx.globalCompositeOperation = "source-over";
  lx.clearRect(0, 0, lc.width, lc.height);
  const X = x => v.ox + (x - interp.x0) * v.sX, Y = y => v.oy + (interp.y1 - y) * v.sY;
  if (STATE.showLines) {
    lx.strokeStyle = css("--stream") || "rgba(255,255,255,.4)";
    lx.lineWidth = 0.9 * D; lx.lineJoin = "round";
    for (const ln of streamlines) {
      lx.beginPath();
      for (let k = 0; k < ln.length; k++) { const px = X(ln[k][0]), py = Y(ln[k][1]); if (k === 0) lx.moveTo(px, py); else lx.lineTo(px, py); }
      lx.stroke();
    }
  }
  if (STATE.showRBC && particles) {
    lx.save(); lx.scale(D, D);
    particles.draw(lx, (x, y) => [X(x) / D, Y(y) / D], v.sY / D);
    lx.restore();
  }
  lx.globalCompositeOperation = "destination-in";
  lx.drawImage(bgCanvas, v.ox, v.oy, rw, rh);
  lx.globalCompositeOperation = "source-over";
  ctx.drawImage(lc, 0, 0);

  // probe line
  const ink = css("--ink") || "#fff";
  if (STATE.probeX != null) {
    const px = X(STATE.probeX);
    ctx.strokeStyle = css("--gold") || "#fbbf24"; ctx.lineWidth = 1.4 * D;
    ctx.setLineDash([5 * D, 4 * D]);
    ctx.beginPath(); ctx.moveTo(px, v.oy); ctx.lineTo(px, v.oy + rh); ctx.stroke();
    ctx.setLineDash([]);
  }
  // scale bar in micrometres (1 h1 = h_um)
  const h1 = interp.nearest?.h_um;
  if (h1) {
    const lenH = niceLen(Math.max(0.5, v.dx * 0.25)); // in h1 units
    const px = lenH * v.sX, bx = 12 * D, by = v.H - 14 * D;
    ctx.strokeStyle = ink; ctx.lineWidth = 2.5 * D; ctx.beginPath(); ctx.moveTo(bx, by); ctx.lineTo(bx + px, by); ctx.stroke();
    ctx.fillStyle = ink; ctx.font = `${11 * D}px ${css("--mono") || "monospace"}`; ctx.textBaseline = "bottom";
    ctx.fillText(`${lenH} h1 = ${(lenH * h1).toFixed(0)} µm`, bx, by - 5 * D);
  }
  // flow direction
  ctx.fillStyle = css("--muted") || "#999"; ctx.font = `${11 * D}px sans-serif`; ctx.textBaseline = "top"; ctx.textAlign = "right";
  ctx.fillText("flow →  (inlet left)", v.W - 10 * D, 8 * D); ctx.textAlign = "left";

  const stretch = v.sY > v.sX * 1.05 ? ` · vertical stretch ×${(v.sY / v.sX).toFixed(1)} (untick "Stretch thin channels" for true aspect)` : "";
  $("probe-label").textContent = (STATE.probeX != null ? `profile cut at x* = ${STATE.probeX.toFixed(2)}` : "hover or touch the channel to move the profile cut");
  $("view-note").textContent = ($("view-note").textContent.startsWith("V4 and V1") ? $("view-note").textContent : stretch.replace(/^ · /, ""));
  const nb = interp.nBlend || 1;
  $("view-title").textContent = `${STATE.family} ${familyMeta().name} · ${STATE.variant === "V4-V1" ? "V4 − V1" : STATE.variant} · ${activeInfo.label}` +
    (interp.exact ? " · exact CFD run" : nb > 1 ? ` · blended from ${nb} CFD runs` : " · nearest CFD run");
}

function resetParticles() {
  if (!interp) return;
  particles = new RBCParticles(STATE.rbcCount);
  const shear = deriveField("shear", interp.fields, interp.nx, interp.ny, interp.x0, interp.x1, interp.y0, interp.y1, interp.mask);
  particles.setShear(shear);
  particles.reset(interp.map, interp.fields.ux, interp.fields.uy, interp.fields.phi, interp.mask,
    { phiWeight: STATE.phiWeight && STATE.variant === "V4" });
}

function animate() {
  if (particles && !document.hidden) { particles.step(0.016, 1.0); renderFrame(); }
  raf = requestAnimationFrame(animate);
}

// ---------- cross-section probe ----------
function onProbe(e) {
  if (!interp) return;
  const cv = $("main-canvas");
  const r = cv.getBoundingClientRect();
  const px = (e.clientX - r.left) * (cv.width / r.width);
  const v = viewTransform();
  const x = interp.x0 + (px - v.ox) / v.sX;
  if (x >= interp.x0 && x <= interp.x1) STATE.probeX = x;
  drawCharts();
}

function drawCharts() {
  if (!interp || STATE.probeX == null) return;
  const fi = interp.map.ix(STATE.probeX);
  const i = Math.max(0, Math.min(interp.nx - 1, Math.round(fi)));
  plotChart($("chart-u"), interp, i, "ux", css("--accent") || "#2dd4bf", "u*");
  if (interp.fields.phi && !interp.delta) plotChart($("chart-phi"), interp, i, "phi", css("--warn") || "#fb7185", "φ");
  else {
    const cv = $("chart-phi"), ctx = cv.getContext("2d");
    ctx.fillStyle = css("--plot"); ctx.fillRect(0, 0, cv.width, cv.height);
    ctx.fillStyle = css("--muted"); ctx.font = `${12 * D}px sans-serif`; ctx.textAlign = "center";
    ctx.fillText("φ is solved only by V4 (two-phase). Select V4 to see it.", cv.width / 2, cv.height / 2);
    ctx.textAlign = "left";
  }
}

function plotChart(cv, io, i, field, color, label) {
  const ctx = cv.getContext("2d");
  const W = cv.width, H = cv.height;
  ctx.fillStyle = css("--plot"); ctx.fillRect(0, 0, W, H);
  const ny = io.ny, nx = io.nx;
  const vals = [];
  let jMin = ny, jMax = -1, lo = Infinity, hi = -Infinity;
  for (let j = 0; j < ny; j++) {
    const ok = io.mask[j * nx + i];
    const val = ok ? io.fields[field][j * nx + i] : NaN;
    vals.push(val);
    if (isFinite(val)) { jMin = Math.min(jMin, j); jMax = Math.max(jMax, j); lo = Math.min(lo, val); hi = Math.max(hi, val); }
  }
  const mono = css("--mono") || "monospace";
  const L = 46 * D, R = 10 * D, T = 8 * D, B = 30 * D;
  if (!isFinite(lo) || jMax < jMin) {
    ctx.fillStyle = css("--muted"); ctx.font = `${12 * D}px sans-serif`;
    ctx.fillText("no fluid at this x*", L, H / 2); return;
  }
  if (field === "phi" || (field === "ux" && lo > 0 && !io.delta)) lo = Math.min(lo, 0);
  if (field === "ux" && !io.delta) lo = Math.min(lo, 0);
  if (hi - lo < 1e-6) { lo -= 0.05; hi += 0.05; }
  const pad = 0.04 * (hi - lo); hi += pad; if (lo !== 0) lo -= pad;
  const yOf = j => H - B - ((j - jMin) / Math.max(1, jMax - jMin)) * (H - B - T);
  const xOf = val => L + (val - lo) / (hi - lo) * (W - L - R);
  // grid + axes
  ctx.strokeStyle = css("--line"); ctx.lineWidth = D; ctx.fillStyle = css("--muted"); ctx.font = `${10.5 * D}px ${mono}`;
  for (let k = 0; k <= 4; k++) {
    const val = lo + k / 4 * (hi - lo), x = xOf(val);
    ctx.beginPath(); ctx.moveTo(x, T); ctx.lineTo(x, H - B); ctx.stroke();
    ctx.textAlign = k === 0 ? "left" : k === 4 ? "right" : "center"; ctx.textBaseline = "top";
    ctx.fillText(fmtTick(val), x, H - B + 4 * D);
  }
  ctx.textAlign = "right"; ctx.textBaseline = "middle";
  ctx.fillText(io.map.gy(jMax).toFixed(2), L - 5 * D, yOf(jMax));
  ctx.fillText(io.map.gy(jMin).toFixed(2), L - 5 * D, yOf(jMin));
  ctx.save(); ctx.translate(11 * D, (T + H - B) / 2); ctx.rotate(-Math.PI / 2); ctx.textAlign = "center"; ctx.textBaseline = "top";
  ctx.fillText("y* across channel", 0, 0); ctx.restore();
  ctx.textAlign = "center"; ctx.textBaseline = "bottom";
  ctx.fillText(`${label}${field === "ux" ? " (× U)" : ""} at x* = ${io.map.gx(i).toFixed(2)}`, (L + W - R) / 2, H - 2 * D);
  ctx.textAlign = "left";
  // inlet phi reference
  if (field === "phi" && io.nearest?.phi_in != null) {
    const x = xOf(io.nearest.phi_in);
    ctx.setLineDash([4 * D, 3 * D]); ctx.strokeStyle = css("--muted");
    ctx.beginPath(); ctx.moveTo(x, T); ctx.lineTo(x, H - B); ctx.stroke(); ctx.setLineDash([]);
    ctx.fillStyle = css("--muted"); ctx.textAlign = "left"; ctx.textBaseline = "top"; ctx.fillText("φ_in", Math.min(x + 3 * D, W - 36 * D), T);
  }
  // profile (broken where the cut leaves the channel, e.g. between branches)
  ctx.strokeStyle = color; ctx.lineWidth = 2 * D; ctx.beginPath();
  let started = false;
  for (let j = jMin; j <= jMax; j++) {
    if (!isFinite(vals[j])) { started = false; continue; }
    const x = xOf(vals[j]), y = yOf(j);
    if (!started) { ctx.moveTo(x, y); started = true; } else ctx.lineTo(x, y);
  }
  ctx.stroke();
}

// ---------- exact runs / snap ----------
function populateExactRuns() {
  const sel = $("exact-run-select");
  sel.innerHTML = "";
  const runs = FAM.runs.filter(r => r.variant === (STATE.variant === "V4-V1" ? "V4" : STATE.variant));
  for (const r of runs) {
    const o = document.createElement("option");
    o.value = r.id;
    o.textContent = `${r.id} · Re=${r.Re?.toFixed(1)} φ=${r.phi_in?.toFixed(3)}`;
    sel.appendChild(o);
  }
  if (interp?.exact) sel.value = interp.exact.id;
  else if (interp?.nearest) sel.value = interp.nearest.id;
}

function updateNearest() {
  if (!interp) return;
  $("nearest-dist").textContent = interp.dist != null ? interp.dist.toFixed(3) : "–";
  const badge = $("exact-badge");
  if (interp.exact) { badge.textContent = `exact CFD run: ${interp.exact.id}`; badge.classList.add("exact"); }
  else {
    badge.textContent = (interp.nBlend > 1 ? `blend of ${interp.nBlend} CFD runs with the same channel shape` : "nearest CFD run (no same-shape neighbours to blend)");
    badge.classList.remove("exact");
  }
}

function snapToNearest() {
  if (!interp || !interp.nearest) return;
  applyExactRun(interp.nearest.id);
}

function applyExactRun(id) {
  const r = FAM.runs.find(x => x.id === id);
  if (!r) return;
  STATE.geo = { ...r.geometry_params };
  if (r.Re != null) STATE.Re = r.Re;
  if (r.phi_in != null) STATE.phi_in = r.phi_in;
  if (r.h_um != null) STATE.h_um = r.h_um;
  buildSliders(true);
  refresh();
}

// ---------- QoI cards ----------
function updateQoI() {
  const box = $("qoi-cards"); box.innerHTML = "";
  if (!interp || !interp.nearest) return;
  const n = interp.nearest, q = n.qoi || {};
  const noPhi = n.variant !== "V4";
  const cards = [
    ["Δp*", q.dp_star], ["x_r/h1", q.xr_over_h1], ["CFL/h", noPhi ? null : q.cfl_over_h_local],
    ["f_window", noPhi ? null : q.f_window], ["max φ", q.max_phi], ["min φ", q.min_phi],
    ["max τw*", q.max_wall_tau_star], ["max slip", q.max_slip],
    ["Re", n.Re], ["φ_in", n.phi_in], ["h1 (µm)", n.h_um], ["τw,in (Pa)", n.tau_w_Pa],
  ];
  for (const [k, v] of cards) {
    const d = document.createElement("div");
    d.className = "qoi" + (k === "f_window" && v != null && v > 0.05 ? " warn" : "");
    d.title = QOI_TIPS[k] || "";
    d.innerHTML = `<div class="k">${k}</div><div class="v">${v == null ? "–" : (+v).toPrecision(4)}</div>`;
    box.appendChild(d);
  }
  const note = document.createElement("div");
  note.className = "muted small"; note.style.gridColumn = "1 / -1";
  note.textContent = `Run ${n.id} (${n.variant}). "–" = not defined for this model or geometry. Values are those of the nearest simulated run, not of the blend.`;
  box.appendChild(note);
}

// ---------- python snippet ----------
function updateSnippet() {
  const geo = Object.entries(STATE.geo).filter(([k]) => !k.startsWith("__"))
    .map(([k, v]) => `"${k}": ${typeof v === "number" ? +v.toFixed(4) : JSON.stringify(v)}`).join(", ");
  const vmap = { V1: "v1_newtonian", V2: "v2_carreau", V4: "v4_wu", "V4-V1": "v4_wu" };
  const preset = vmap[STATE.variant] || "v4_wu";
  const dHat = (8.0 / Math.max(STATE.h_um || 110, 1)).toFixed(4);
  const code = `import hemoflow

cfg = hemoflow.EulerEulerConfig.${preset}(
    re_p=${(+STATE.Re).toFixed(2)},
    d_hat=${dHat},                 # 8 um / h1
    phi_in=${(+STATE.phi_in).toFixed(3)},
)
# geometry ${STATE.family} (${familyMeta().name}), h1 = ${(+STATE.h_um).toFixed(1)} um
params = {${geo}}

# host-safe NumPy closure check:
from hemoflow.physics.closures import viscosity as V
import numpy as np
phi = np.linspace(0.01, 0.6, 50)
print("mu_hat(phi) =", V.${STATE.variant === "V1" ? "newtonian" : STATE.variant === "V2" ? "bird_carreau" : "wu_high_shear"}(phi))

# full FEniCSx solve (requires dolfinx/dolfinx:v0.9.0 container):
# from hemoflow.solver.stationary import EulerEulerSolver
# res = EulerEulerSolver(cfg).solve("${STATE.family}", geometry_params=params)
# res.plot_streamlines_with_rbcs()
`;
  $("python-snippet").textContent = code;
}

function copySnippet() {
  navigator.clipboard.writeText($("python-snippet").textContent);
  $("copy-btn").textContent = "Copied";
  setTimeout(() => $("copy-btn").textContent = "Copy", 1200);
}

boot();
