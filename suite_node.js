// Run the page's detector on the data given on standard input. Used by test_suite.py.
const core = require('./suite_core.js');
let text = '';
process.stdin.on('data', d => text += d).on('end', () => {
  const data = JSON.parse(text), out = [];
  for (const c of data.conditions) for (const tr of c.traces) for (const [offset, gain] of c.variants)
    for (const [rule, gate, half] of [['gate-global', -40, null], ['gate-local', -40, 5], ['open-global', null, null], ['open-local', null, 5]])
      for (const key of ['voltage', 'slope']) {
        const run = core.detect(tr.y, offset, gain, gate, half, key);
        const ref = core.detect(tr.y, 0, 1, gate, half, key);
        const moves = core.compare(ref.rows, run.rows, data.match_ms);
        out.push({condition: c.id, seed: tr.seed, offset, gain, rule, key, rows: run.rows,
          counts: ['retained', 'moved', 'replaced', 'lost', 'added'].map(n => moves.filter(m => m[0] === n).length)});
      }
  process.stdout.write(JSON.stringify(out));
});
