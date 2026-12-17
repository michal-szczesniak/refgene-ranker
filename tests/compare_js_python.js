// Runs the browser tool's core (extracted from docs/index.html) on the example data
// and writes its ranking, so that tests/run_tests.sh can compare it with refgene_ranker.py.
const fs = require('fs'), path = require('path');
const root = path.join(__dirname, '..');
const html = fs.readFileSync(path.join(root, 'docs', 'index.html'), 'utf8');
const core = html.slice(html.indexOf('/* CORE-BEGIN'), html.indexOf('/* CORE-END */'));
const mod = { exports: {} };
new Function('module', core)(mod);
const RGR = mod.exports;

const [, , exprPath, valueType, samplesPath, deDir, excludePath, outPath, countsPath] = process.argv;
const read = f => RGR.parseDelimited(fs.readFileSync(f, 'utf8'));
const E = RGR.toMatrix(read(exprPath));
let expr, counts;
if (valueType === 'counts') { expr = RGR.normalizeCounts(E.values, E.nGenes, E.nSamples, null); counts = E.values; }
else {
  expr = E.values; counts = null;
  if (countsPath) {
    const C = RGR.toMatrix(read(countsPath)); const pos = new Map(C.ids.map((g, i) => [g, i]));
    counts = new Float64Array(E.nGenes * E.nSamples);
    for (let i = 0; i < E.nGenes; i++) for (let k = 0; k < E.nSamples; k++)
      counts[i * E.nSamples + k] = C.values[pos.get(E.ids[i]) * C.nSamples + C.samples.indexOf(E.samples[k])];
  }
}
const sheet = read(samplesPath);
const gcol = Math.max(1, sheet.header.map(h => h.toLowerCase()).indexOf('group'));
const use = [], groups = [];
sheet.rows.forEach(r => { use.push(E.samples.indexOf(r[0].trim())); groups.push(r[gcol].trim()); });
const idSet = new Set(E.ids);
const des = fs.readdirSync(deDir).sort().filter(f => !process.env.DE_FILTER || f.includes(process.env.DE_FILTER)).map(f => {
  const table = read(path.join(deDir, f)); const d = RGR.detectDE(table, idSet);
  return { name: f, table, idCol: d.idCol, pCol: d.pCol };
});
const de = RGR.countDE(des, E.ids, 0.05);
const excl = new Set(fs.readFileSync(excludePath, 'utf8').split(/\r?\n/).map(s => s.trim()).filter(s => s && s[0] !== '#'));
const rx = process.env.EXCLUDE_REGEX ? new RegExp(process.env.EXCLUDE_REGEX) : null;
const res = RGR.analyze({ ids: E.ids, names: E.names, expr, counts, nGenes: E.nGenes, nSamples: E.nSamples, use, groups,
  excludeIds: excl, excludeRegex: rx, nDE: de.nDE, nContrasts: de.contrasts.length,
  params: { minExpr: 10, minCount: 10, alpha: 3, beta: 5, pseudo: 1 } });
const cols = RGR.EXPORT_COLUMNS;
fs.writeFileSync(outPath, [cols.join(',')].concat(res.rows.map(r => cols.map(c => r[c]).join(','))).join('\n') + '\n');
console.log(`JS core: ${res.nRetained} genes retained, ${de.contrasts.length} contrasts, top: ${res.rows.slice(0, 5).map(r => r.gene_id).join(' ')}`);
