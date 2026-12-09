// Smoke test of the page's UI script under node with a stub DOM (no browser on the cluster).
// Boots the page with bundles inlined, then selects every sample and drives the controls: colour-by options,
// filter mode, missing-modality, removed-nuclei mode, export formats, presets, sliders, number boxes, toggles,
// positioning radios, downloads and copy. Any exception fails the test. It does not check what is drawn.
// Usage: node tests/ui_smoke.js [bundle.json ...]   (default: tests/out/bundles/*.json)
const fs = require("fs"), vm = require("vm"), path = require("path");
const ROOT = path.join(__dirname, "..");
const html = fs.readFileSync(path.join(ROOT, "splongget_qc/viewer/index.html"), "utf8");
const scripts = [...html.matchAll(/<script(?: id="qc-core")?>([\s\S]*?)<\/script>/g)].map(m => m[1]);
let files = process.argv.slice(2);
if (!files.length) files = fs.readdirSync(path.join(ROOT, "tests/out/bundles")).filter(f => f.endsWith(".json")).map(f => path.join(ROOT, "tests/out/bundles", f));
const bundles = files.map(f => JSON.parse(fs.readFileSync(f)));

// ---- stub DOM
const ctx2d = new Proxy({}, { get: (t, k) => (k in t ? t[k] : () => ({ width: 10 })), set: (t, k, v) => { t[k] = v; return true; } });
const byId = {};
function el(id) {
  const e = {
    id, value: "", checked: false, hidden: false, innerHTML: "", textContent: "", style: {}, dataset: {}, _h: {}, width: 0, height: 0,
    clientWidth: 320, clientHeight: 320, offsetWidth: 200, offsetHeight: 100, options: [],
    classList: { toggle() {}, add() {}, remove() {} },
    setAttribute(k, v) { this["attr_" + k] = v; }, getAttribute(k) { return this["attr_" + k]; },
    addEventListener(t, f) { (this._h[t] = this._h[t] || []).push(f); },
    fire(t, ev) { (this._h[t] || []).forEach(f => f(ev || { target: this, preventDefault() {} })); },
    querySelectorAll(sel) { return sel === "canvas" ? [el(), el()] : sel === "button" ? [] : []; },
    closest() { return el(); }, getContext() { return ctx2d; }, getBoundingClientRect() { return { left: 0, top: 0 }; },
    appendChild() {}, remove() {}, click() {}, select() {},
  };
  return e;
}
const document = {
  documentElement: el("html"), body: el("body"),
  getElementById(id) {
    if (id === "embedded-bundles") return { textContent: JSON.stringify(bundles) };
    return byId[id] || (byId[id] = el(id));
  },
  querySelectorAll(sel) {
    const m = sel.match(/^\[data-preset\]$/);
    if (m) return (byId.rail.innerHTML.match(/data-preset="\d+"/g) || []).map(s => { const b = el(); b.dataset.preset = s.match(/\d+/)[0]; byId["preset" + b.dataset.preset] = b; return b; });
    if (sel === 'input[name="pos"]') return ["any", "pos", "conf", "noamb"].filter(v => byId.rail.innerHTML.includes('value="' + v + '"')).map(v => { const r = byId["pos-" + v] || (byId["pos-" + v] = el("pos-" + v)); r.value = v; return r; });
    return [];
  },
  createElement() { return el(); }, createRange() { return { selectNodeContents() {} }; },
  addEventListener() {}, activeElement: null, fonts: { ready: Promise.resolve() },
};
const raf = [];
const sandbox = {
  document, window: { innerWidth: 1400, innerHeight: 900, devicePixelRatio: 1, matchMedia: () => ({ addEventListener() {} }), getSelection: () => ({ removeAllRanges() {}, addRange() {} }), addEventListener() {} },
  getComputedStyle: () => ({ getPropertyValue: () => "#336699" }), requestAnimationFrame: f => raf.push(f),
  MutationObserver: function () { this.observe = () => {}; }, location: { hash: "", protocol: "file:" }, history: { replaceState() {} },
  navigator: { clipboard: { writeText: () => Promise.resolve() } }, URL: { createObjectURL: () => "blob:x", revokeObjectURL() {} }, Blob,
  setTimeout: (f) => 0, clearTimeout() {}, fetch: () => Promise.reject(new Error("no fetch")), console, atob: s => Buffer.from(s, "base64").toString("binary"),
  Promise, JSON, Math, Number, String, Array, Object, Map, Float32Array, Float64Array, Uint8Array, Infinity, NaN, isFinite, encodeURIComponent, decodeURIComponent,
};
sandbox.window.document = document;
const flush = () => { let n = 0; while (raf.length) { raf.shift()(); if (++n > 50) throw new Error("rAF loop"); } };
vm.createContext(sandbox);
scripts.forEach(s => vm.runInContext(s, sandbox));
flush();

let bad = 0, steps = 0;
const step = (label, f) => { try { f(); flush(); steps++; } catch (e) { bad++; console.log("  FAIL " + label + ": " + (e.stack || e).toString().split("\n").slice(0, 3).join(" | ")); } };
const $ = id => byId[id];
const click = (id, v) => $(id).fire("click", { target: { closest: () => ({ dataset: { v } }) } });
const names = ($("sample").innerHTML.match(/value="([^"]*)"/g) || []).map(x => x.slice(7, -1).replace(/&amp;/g, "&"));
if (names.length !== bundles.length) { bad++; console.log(`FAIL ${names.length} samples in the select for ${bundles.length} bundles`); }
for (const [i, b] of bundles.entries()) {
  const s = names[i];
  console.log(`${s}: schema ${b.schema || 1}`);
  step("select sample", () => { $("sample").value = s; $("sample").fire("change"); });
  const sum = $("summary").innerHTML, rail = $("rail").innerHTML;
  const mods = b.schema ? b.modalities : { rna: true, atac: true };
  if (!sum.includes("Kept nuclei")) { bad++; console.log("  FAIL summary not rendered"); }
  if (!!mods.rna !== rail.includes("RNA (cDNA)") || !!mods.atac !== rail.includes("ATAC (DNA)")) { bad++; console.log("  FAIL rail groups do not match modalities"); }
  if ((mods.rna && mods.atac) !== ($("f-mode")["attr_data-hide"] === "0")) { bad++; console.log("  FAIL mode control visibility"); }
  const colours = ($("colour").innerHTML.match(/value="([^"]+)"/g) || []).map(x => x.slice(7, -1));
  colours.forEach(v => step("colour " + v, () => { $("colour").value = v; $("colour").fire("change"); }));
  ["joint", "rna", "atac"].forEach(v => step("mode " + v, () => click("mode", v)));
  ["drop", "keep"].forEach(v => step("missing " + v, () => click("missing", v)));
  ["hide", "fade"].forEach(v => step("removed " + v, () => click("removedmode", v)));
  ["knobs", "json", "r"].forEach(v => step("export " + v, () => { click("fmt", v); if (!$("knobs").textContent) throw new Error("empty export"); }));
  document.querySelectorAll("[data-preset]").forEach(btn => step("preset " + btn.dataset.preset, () => btn.fire("click")));
  document.querySelectorAll('input[name="pos"]').forEach(r => step("pos " + r.value, () => { r.checked = true; r.fire("change"); }));
  const keys = (rail.match(/id="lo-([^"]+)"/g) || []).map(x => x.slice(7, -1));
  keys.slice(0, 4).forEach(k => step("slider " + k, () => {
    $("lo-" + k).value = 300; $("lo-" + k).fire("input"); $("hi-" + k).value = 800; $("hi-" + k).fire("input");
    $("nlo-" + k).value = "1,000"; $("nlo-" + k).fire("change"); $("nhi-" + k).value = ""; $("nhi-" + k).fire("change");
  }));
  (rail.match(/id="t-([^"]+)"/g) || []).map(x => x.slice(6, -1)).forEach(k => step("toggle " + k, () => { $("t-" + k).checked = true; $("t-" + k).fire("change"); }));
  step("reset", () => $("reset").fire("click"));
  step("download kept", () => $("dl-kept").fire("click"));
  step("download preset", () => $("dl-preset").fire("click"));
  step("copy", () => $("copy").fire("click"));
}
console.log(`${steps} UI steps on ${bundles.length} bundles; ${bad ? bad + " FAILED" : "ALL OK"}`);
process.exit(bad ? 1 : 0);
