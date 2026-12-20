/*
 * Renders the static workflow map from the model inside overview.html.
 *
 * The page and this script share one description of the pipeline: the block
 * between the WORKFLOW MODEL markers, which holds the stations, the edges, the
 * MultiQC taps and the functions that decide where a line runs. Lifting it
 * rather than copying it is the point. Three hand-maintained diagrams have
 * drifted from the code in this repository already, each time in a way that
 * still rendered perfectly, and tests/check_overview.py plus a regenerate-and-
 * diff step in CI are what stop a fourth.
 *
 * Every node is drawn active, because the static image answers "what is this
 * pipeline" where the interactive page answers "what will my run do".
 *
 *   node docs/build_map.js          writes workflow_map.svg
 *   node docs/build_map.js --png    also writes workflow_map.png
 *
 * The PNG needs @resvg/resvg-js, which rasterises without a browser.
 */
const fs = require('fs');
const path = require('path');
const vm = require('vm');

const REPO = path.join(__dirname, '..');
const PAGE = path.join(REPO, 'overview.html');
const OUT_SVG = path.join(REPO, 'workflow_map.svg');
const OUT_PNG = path.join(REPO, 'workflow_map.png');

const START = '// ---- WORKFLOW MODEL START ----';
const END = '// ---- WORKFLOW MODEL END ----';

const page = fs.readFileSync(PAGE, 'utf8');
if (!page.includes(START) || !page.includes(END)) {
  console.error('overview.html has no WORKFLOW MODEL markers; nothing to lift.');
  process.exit(1);
}
const model = page.split(START)[1].split(END)[0];

// The model is plain data and pure functions, so a bare sandbox is enough: it
// touches no DOM. If that stops being true this throws, which is the point.
// `const` at the top level of a vm script is block-scoped and never lands on
// the context, so the model is followed by an epilogue that hands the pieces
// over explicitly. Naming them here also means a rename in overview.html fails
// loudly rather than producing an empty map.
const WANTED = ['NODES', 'EDGES', 'MQC_TAPS', 'nmap', 'edgePath', 'roundedTapPath'];
const sandbox = {};
vm.createContext(sandbox);
vm.runInContext(`${model}\n;Object.assign(this, {${WANTED.join(', ')}});`,
                sandbox, { filename: 'overview.html[model]' });
const missing = WANTED.filter(k => sandbox[k] === undefined);
if (missing.length) {
  console.error(`the model no longer defines: ${missing.join(', ')}`);
  process.exit(1);
}
const { NODES, EDGES, MQC_TAPS, nmap, edgePath, roundedTapPath } = sandbox;

// The page resolves colours through CSS custom properties, which mean nothing
// in a standalone file. These are the light-theme values from overview.html.
const LIGHT = {
  '--star': '#c2255c', '--hisat2': '#1c7ed6', '--kallisto': '#7048e8',
  '--salmon': '#f08c00', '--counts': '#0b7285', '--qc': '#0ca678',
  '--splice': '#9c36b5', '--accent': '#2563eb'
};
const resolve = c => c.replace(/var\((--[a-z0-9]+)\)/i, (_, v) => LIGHT[v] || '#64748b');

// Stamped into the image, so a map that has fallen behind the code says so
// rather than looking current.
const VERSION = (fs.readFileSync(path.join(REPO, 'nextflow.config'), 'utf8')
  .match(/^\s*version\s*=\s*'([^']+)'/m) || [])[1];
if (!VERSION) throw new Error('could not read manifest.version from nextflow.config');

// The model's own coordinate space, which the title sits above and the legend
// below. Everything from the model is drawn inside a group translated by
// TITLE_H, so node positions never have to be touched here.
const DIAGRAM = { w: 1276, h: 688 };
const TITLE_H = 52, LEGEND_H = 74;
const VB = { w: DIAGRAM.w, h: TITLE_H + DIAGRAM.h + LEGEND_H };
const BUS_Y = 58;
const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');

const out = [];
out.push(`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${VB.w} ${VB.h}" width="${VB.w}" height="${VB.h}" font-family="'Segoe UI',Helvetica,Arial,sans-serif">`);
out.push(`<title>rnaseq-flow workflow map, version ${esc(VERSION)}</title>`);
out.push(`<rect width="${VB.w}" height="${VB.h}" fill="#ffffff"/>`);

out.push(`<text x="20" y="26" font-size="17" font-weight="700" fill="#1f4e79">rnaseq-flow workflow map</text>`);
out.push(`<text x="${VB.w - 20}" y="26" text-anchor="end" font-size="12" font-weight="600" fill="#64748b">v${esc(VERSION)}</text>`);
out.push(`<text x="20" y="43" font-size="11.5" fill="#64748b">Every station and every route. Which of them run depends on the aligner, the flags and --stop_at: open overview.html to trace one configuration.</text>`);

out.push(`<g transform="translate(0,${TITLE_H})">`);

// Level washes, the --stop_at bands. Boundaries follow the laser positions the
// page uses for the stop-depth cutoff.
const BANDS = [
  { x: 14, w: 226, label: 'L1 \u00b7 preQC' },
  { x: 240, w: 401, label: 'L2 \u00b7 postQC / align' },
  { x: 641, w: 285, label: 'L3 \u00b7 DE & usage' },
  { x: 926, w: 215, label: 'L4 \u00b7 GSEA / structural' },
  { x: 1141, w: 121, label: 'Outputs' }
];
BANDS.forEach((b, i) => {
  out.push(`<rect x="${b.x}" y="14" width="${b.w}" height="${DIAGRAM.h - 28}" rx="10" fill="${i % 2 ? '#f1f5f9' : '#f8fafc'}"/>`);
  out.push(`<text x="${b.x + b.w / 2}" y="36" text-anchor="middle" font-size="12" font-weight="700" fill="#64748b">${esc(b.label)}</text>`);
});

// MultiQC collector rail, then its taps.
const railStart = 26;
out.push(`<path d="M ${railStart} ${BUS_Y} L 1191 ${BUS_Y}" fill="none" stroke="${LIGHT['--qc']}" stroke-width="2.4" stroke-dasharray="7 5" stroke-linecap="round"/>`);
// Right-aligned, past the last tap: the left end of the rail sits under the
// L1 band heading.
out.push(`<text x="1185" y="${BUS_Y - 8}" text-anchor="end" font-size="9.5" font-weight="700" fill="${LIGHT['--qc']}">QC LOGS TO MULTIQC</text>`);
MQC_TAPS.forEach(t => {
  out.push(`<path d="${roundedTapPath(t.x0, t.y0, t.laneX, BUS_Y)}" fill="none" stroke="${resolve(t.col)}" stroke-width="1.3" stroke-dasharray="3 3" opacity="0.75"/>`);
});

// Edges. Every one is drawn: this is the whole pipeline, not one route.
EDGES.forEach(([a, b, col]) => {
  out.push(`<path d="${edgePath(a, b)}" fill="none" stroke="${resolve(col)}" stroke-width="2.6" stroke-linecap="round" stroke-linejoin="round"/>`);
});

// Stations.
NODES.forEach(n => {
  const h = n.h || 34, x = n.x - n.w / 2, y = n.y - h / 2;
  const col = resolve(n.color);
  out.push(`<rect x="${x}" y="${y}" width="${n.w}" height="${h}" rx="8" fill="#ffffff" stroke="${col}" stroke-width="2"/>`);
  out.push(`<text x="${n.x}" y="${n.y + 4}" text-anchor="middle" font-size="11.5" font-weight="600" fill="#0f172a">${esc(n.label)}</text>`);
});

out.push('</g>');

// Legend. The route colours carry meaning and the interactive page keeps its
// key in the left panel, which does not travel with an exported image.
const LY = TITLE_H + DIAGRAM.h + 6;
const KEY = [
  [LIGHT['--star'], 'STAR route', 'solid'], [LIGHT['--hisat2'], 'HISAT2 route', 'solid'],
  [LIGHT['--kallisto'], 'kallisto route', 'solid'], [LIGHT['--salmon'], 'Salmon route', 'solid'],
  [LIGHT['--qc'], 'QC and duplication', 'solid'], [LIGHT['--splice'], 'Splicing and usage', 'solid'],
  [LIGHT['--counts'], 'Count-matrix entry', 'solid'], [LIGHT['--qc'], 'QC log to MultiQC', 'dashed']
];
KEY.forEach(([col, label, style], i) => {
  const x = 20 + (i % 4) * 310, y = LY + 18 + Math.floor(i / 4) * 22;
  const dash = style === 'dashed' ? ' stroke-dasharray="4 3"' : '';
  out.push(`<line x1="${x}" y1="${y}" x2="${x + 26}" y2="${y}" stroke="${col}" stroke-width="3" stroke-linecap="round"${dash}/>`);
  out.push(`<text x="${x + 34}" y="${y + 4}" font-size="11" fill="#334155">${esc(label)}</text>`);
});
out.push(`<text x="20" y="${LY + 66}" font-size="10.5" fill="#94a3b8">Exactly one aligner runs per execution. Generated from overview.html by docs/build_map.js: edit the model there, not this file.</text>`);

out.push('</svg>');
const svg = out.join('\n');
fs.writeFileSync(OUT_SVG, svg + '\n');
console.log(`wrote ${OUT_SVG} (${NODES.length} stations, ${EDGES.length} edges)`);

if (process.argv.includes('--png')) {
  let Resvg;
  try {
    ({ Resvg } = require('@resvg/resvg-js'));
  } catch (e) {
    console.error('--png needs @resvg/resvg-js: run `npm install` in docs/');
    process.exit(1);
  }
  const png = new Resvg(svg, { fitTo: { mode: 'width', value: VB.w * 2 } }).render().asPng();
  fs.writeFileSync(OUT_PNG, png);
  console.log(`wrote ${OUT_PNG} (${(png.length / 1024).toFixed(0)} KB, 2x)`);
}
