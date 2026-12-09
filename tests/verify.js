// Runs the page's own filter core (<script id="qc-core"> in splongget_qc/viewer/index.html) on the synthetic bundles
// from make_fixtures.py and compares per-nucleus verdicts with the numpy ones in tests/out/expected.json.
// Usage: node tests/verify.js [bundle.json ...]   (extra bundles are only decoded and evaluated: a smoke test)
const fs = require("fs"), vm = require("vm"), path = require("path");
const ROOT = path.join(__dirname, "..");
const html = fs.readFileSync(path.join(ROOT, "splongget_qc/viewer/index.html"), "utf8");
const core = html.match(/<script id="qc-core">([\s\S]*?)<\/script>/)[1];
const ctx = { module: { exports: {} }, Buffer, atob: undefined }; vm.createContext(ctx); vm.runInContext(core, ctx);
const QC = ctx.module.exports;
let bad = 0;
const check = (cond, msg) => { console.log((cond ? "  ok   " : "  FAIL ") + msg); if (!cond) bad++; };
const load = f => QC.decode(JSON.parse(fs.readFileSync(f)));
const diff = (ev, exp) => exp.reduce((d, v, i) => d + (ev.kept[i] !== v ? 1 : 0), 0);

const extra = process.argv.slice(2);
if (!extra.length) {
  const E = JSON.parse(fs.readFileSync(path.join(ROOT, "tests/out/expected.json")));
  const B = name => load(path.join(ROOT, "tests/out/bundles", name + ".json"));

  console.log("full (RNA+ATAC, partial overlap, Trekker clusters, flag + doublet toggles, preset)");
  let S = B("full"), st = QC.defaultState(S), ev = QC.evaluate(S, st);
  check(S.both && S.posFilter && S.hasSpatial, "modalities both, positioning filter on");
  check(st.mode === "joint", "default mode joint");
  check(diff(ev, E.full.default.kept) === 0, `defaults: kept ${ev.kept.reduce((a, b) => a + b, 0)}, diff ${diff(ev, E.full.default.kept)}`);
  st.missing = "drop"; ev = QC.evaluate(S, st);
  check(diff(ev, E.full.drop_missing.kept) === 0, `drop missing: diff ${diff(ev, E.full.drop_missing.kept)}`);
  st = QC.applyPreset(S, QC.defaultState(S), "strict"); ev = QC.evaluate(S, st);
  check(st.pos === "noamb" && st.tog.doublet === true, "preset sets positioning + doublet toggle");
  check(diff(ev, E.full.strict.kept) === 0, `preset 'strict': diff ${diff(ev, E.full.strict.kept)}`);
  const pr = QC.toPreset(S, st, "x"); check(pr.thresholds.nCount_RNA[0] === 4000 && pr.pos === "noamb", "toPreset round trip");
  const kt = QC.keptTable(S, st, ev).trim().split("\n");
  check(kt.length === S.n + 1 && kt[0].split("\t").join(",") === "barcode,kept,has_rna,rna_pass,has_atac,atac_pass,pos_pass,failed", "keptTable header/rows (TSV)");
  const kc = QC.keptTable(S, st, ev, ",").trim().split("\n");
  check(kc.length === S.n + 1 && kc[0] === "barcode,kept,has_rna,rna_pass,has_atac,atac_pass,pos_pass,failed" && kc.every(l => l.split(",").length === 8), "keptTable CSV (as downloaded)");
  check(S.toggles.length === 2 && S.toggles.every(t => t.mod === "rna"), "two RNA toggles (flag + doublet)");
  st = QC.defaultState(S); st.tog.my_flag = true; ev = QC.evaluate(S, st);
  check(ev.kept.reduce((a, b) => a + b, 0) < E.full.default.kept.reduce((a, b) => a + b, 0), "flag toggle removes nuclei");
  check(Object.keys(S.bundle.mad).length === S.crit.length, "--mad marks on every metric");

  console.log("rna_only (scanpy names, .h5ad)");
  S = B("rna_only"); st = QC.defaultState(S); ev = QC.evaluate(S, st);
  check(S.mods.rna && !S.mods.atac && !S.hasSpatial && !S.posFilter, "RNA only, no spatial");
  check(st.mode === "rna", "mode forced to rna");
  st.mode = "joint"; st.missing = "drop"; QC.fitState(S, st); ev = QC.evaluate(S, st);
  check(diff(ev, E.rna_only.default.kept) === 0, `kept diff ${diff(ev, E.rna_only.default.kept)} (joint/drop cannot empty a single-modality bundle)`);
  check(S.spec.embeddings.length === 1 && S.spec.qc_panels.length === 2, "one embedding, two RNA QC panels");
  const c1 = QC.counts(S, ev); check(c1.atacHave === 0 && c1.posAll === 0, "no ATAC / spatial counts");

  console.log("atac_only (SnapATAC2 names, CSV)");
  S = B("atac_only"); st = QC.defaultState(S); ev = QC.evaluate(S, st);
  check(!S.mods.rna && S.mods.atac && st.mode === "atac", "ATAC only, mode atac");
  check(diff(ev, E.atac_only.default.kept) === 0, `kept diff ${diff(ev, E.atac_only.default.kept)}`);
  check(S.toggles.length === 0 && S.spec.embeddings.length === 0, "no toggles, no embedding");

  console.log("multiome (one table, column embeddings, x/y without cluster counts, reference flag)");
  S = B("multiome"); st = QC.defaultState(S); ev = QC.evaluate(S, st);
  check(S.both && S.hasSpatial && !S.posFilter, "spatial without positioning filter");
  check(diff(ev, E.multiome.default.kept) === 0, `kept diff ${diff(ev, E.multiome.default.kept)}`);
  st.mode = "rna"; ev = QC.evaluate(S, st);
  check(diff(ev, E.multiome.rna_mode.kept) === 0, `RNA-only filter mode diff ${diff(ev, E.multiome.rna_mode.kept)}`);
  check(S.spec.embeddings.length === 2, "two embeddings");
  const c4 = QC.counts(S, ev); check(c4.posAll === 500, `positioned = finite x/y (${c4.posAll})`);
  const ag = QC.agreement(S, ev, st); check(ag && ag.rna && ag.rna.name === "my QC flag" && ag.atac === null, "reference flag agreement for RNA");
  check(S.toggles.length === 0, "--no-doublet-toggle");
} else {
  for (const f of extra) {
    const S = load(f), st = QC.defaultState(S), ev = QC.evaluate(S, st), c = QC.counts(S, ev), ag = QC.agreement(S, ev, st);
    let line = `${path.basename(f)}: schema ${S.bundle.schema || 1}, ${S.n} nuclei, RNA ${c.rnaFlag}/${c.rnaHave} flagged, ATAC ${c.atacFlag}/${c.atacHave}, kept ${c.kept}, positioned ${c.posAll}`;
    if (ag) for (const m of ["rna", "atac"]) if (ag[m]) { line += `; ${ag[m].name} diff ${ag[m].diff}`; if (ag[m].diff) bad++; }
    console.log(line);
  }
}
console.log(bad ? `${bad} FAILED` : "ALL OK");
process.exit(bad ? 1 : 0);
