// The detector of origins.py and factors.py, rewritten for the page. Time ms, voltage mV.
const DT = .025, PROM = 12, POOL = 3, LIMITS = {voltage: -15, slope: 30};

function derivative(y) {
  const d = new Array(y.length), n = y.length;
  for (let i = 1; i < n - 1; i++) d[i] = (y[i + 1] - y[i - 1]) / (2 * DT);
  d[0] = (y[1] - y[0]) / DT; d[n - 1] = (y[n - 1] - y[n - 2]) / DT;
  return d;
}

function maxima(y) {
  const out = [];
  for (let i = 1; i < y.length - 1; i++) {
    if (!(y[i - 1] < y[i])) continue;
    let j = i;
    while (j < y.length - 1 && y[j + 1] === y[i]) j++;
    if (j < y.length - 1 && y[j + 1] < y[i]) out.push((i + j) >> 1);
    i = j;
  }
  return out;
}

function prominence(y, i, half) {
  let lo = 0, hi = y.length - 1;
  if (half !== null) { const n = Math.round(half / DT); lo = Math.max(0, i - n); hi = Math.min(hi, i + n); }
  let left = y[i], right = y[i];
  for (let j = i; j >= lo && y[j] <= y[i]; j--) left = Math.min(left, y[j]);
  for (let j = i; j <= hi && y[j] <= y[i]; j++) right = Math.min(right, y[j]);
  return y[i] - Math.max(left, right);
}

const inside = i => i / 40 >= 13 && i / 40 < 110;

function candidates(y, peaks, gate, half) {
  const out = [];
  let prev = 0;
  for (const i of peaks) {
    if (!inside(i) || (gate !== null && y[i] < gate) || prominence(y, i, half) < PROM) continue;
    const first = Math.max(13, i / 40 - 3);
    const at = Math.ceil(first * 40 - 1e-9);
    out.push([i, Math.max(prev, at)]);
    prev = i;
  }
  return out;
}

function crossing(z, level, start, end) {
  for (let j = start; j < end; j++)
    if (z[j] < level && z[j + 1] >= level) return j * DT + DT * (level - z[j]) / (z[j + 1] - z[j]);
  return null;
}

function onsets(y, dv, chosen, key) {
  const z = key === 'voltage' ? y : dv;
  let last = -Infinity;
  return chosen.map(([i, start]) => {
    const at = crossing(z, LIMITS[key], start, i), row = {sample: i, t: i * DT, onset: at};
    if (at === null) row.state = 'threshold not reached';
    else if (i * DT - last < 1.5 - 1e-9) row.state = 'refractory';
    else { row.state = 'accepted'; last = i * DT; }
    return row;
  });
}

// Chronological one to one matching within tol, as spikes.match.
function match(a, b, tol) {
  const pairs = [], missing = [], extra = [];
  let i = 0, j = 0;
  while (i < a.length && j < b.length) {
    if (b[j] < a[i] - tol) extra.push(b[j++]);
    else if (b[j] > a[i] + tol) missing.push(a[i++]);
    else pairs.push([a[i++], b[j++]]);
  }
  return {pairs, missing: missing.concat(a.slice(i)), extra: extra.concat(b.slice(j))};
}

// Retained, moved, replaced, lost and added, as factors.compare.
function compare(before, after, tol) {
  const acc = rows => new Map(rows.filter(r => r.state === 'accepted').map(r => [r.t, r]));
  const a = acc(before), b = acc(after), m = match([...a.keys()], [...b.keys()], tol);
  let fresh = m.extra;
  const out = m.pairs.map(([p, q]) => [a.get(p).sample === b.get(q).sample ? 'retained' : 'moved', a.get(p), b.get(q)]);
  for (const p of m.missing) {
    const near = fresh.filter(q => Math.abs(q - p) <= 1.5 + 1e-9);
    if (near.length) {
      const q = near.reduce((x, z) => Math.abs(z - p) < Math.abs(x - p) ? z : x);
      fresh = fresh.filter(x => x !== q);
      out.push(['replaced', a.get(p), b.get(q)]);
    } else out.push(['lost', a.get(p), null]);
  }
  return out.concat(fresh.map(q => ['added', null, b.get(q)]));
}

// One trace at one setting. base is the smoothed trace at offset 0 and gain 1.
function detect(base, offset, gain, gate, half, key, fixedFrom) {
  const y = base.map(v => gain * v + offset), dv = derivative(y), peaks = maxima(y);
  const chosen = fixedFrom === undefined ? candidates(y, peaks, gate, half)
    : candidates(fixedFrom, maxima(fixedFrom), gate, half);
  return {y, dv, peaks, rows: onsets(y, dv, chosen, key)};
}

// Why a local maximum is or is not an accepted event.
function reason(run, sample, gate, half) {
  const row = run.rows.find(r => r.sample === sample);
  if (row) return row.state;
  if (gate !== null && run.y[sample] < gate) return 'below gate';
  if (prominence(run.y, sample, half) < PROM) return 'small prominence';
  return 'not a candidate of the fixed list';
}

if (typeof module !== 'undefined') module.exports = {derivative, maxima, prominence, candidates, onsets, match, compare, detect, reason};
