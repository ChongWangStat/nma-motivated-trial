// McKeen, Wang & O'Connor | Frontiers 2046815 | Table 11
// Type one error when the new trial is selected by rules that Method 2 is never told.
// Node.js, no packages. Run from this directory:
//   node selection_rules.cjs          all seven rules (about 3 minutes per rule for the Method 1 column)
//   node selection_rules.cjs quick    all rules without the Method 1 column (under a minute)
//   node selection_rules.cjs lt05     one rule; add "quick" to skip Method 1
// Every rule acts on the existing network only. For each rule we keep 5,000 selected networks
// simulated under the null hypothesis, add a new A-B trial of each size, and record rejections at 5% for
//   Method 2 (1,000 new-trial resamples, existing network held fixed, no rule supplied),
//   the new trial alone (two-sided Wald test), and
//   the unadjusted analysis (new trial added to the network, selection ignored).
// At total n = 100 we also run Method 1 assuming the rule p < .10 in every row (10,000 resamples),
// to show what happens when the assumed rule is not the rule that was used.
// The rows "p < .10" and ".05 < p < .10" reuse the selected networks and seeds of revision.cjs,
// so their counts equal those of the seeded rerun in tables23.csv.
const R = require('./revision.cjs');
const { A, ref, p0, low, hi, sizes } = R;
const z90 = 1.2815515655446004; // two-sided p < .20
const pval = z => 2 * R.Phi(-Math.abs(z));
const rules = [
  { id: 'none', label: 'No selection', keep: () => true },
  { id: 'lt10', label: 'p < .10', table2: 0, keep: z => Math.abs(z) > low },
  { id: 'band', label: '.05 < p < .10', table2: 1, keep: z => Math.abs(z) > low && Math.abs(z) < hi },
  { id: 'lt05', label: 'p < .05', keep: z => Math.abs(z) > hi },
  { id: 'lt20', label: 'p < .20', keep: z => Math.abs(z) > z90 },
  { id: 'oneside', label: 'One-sided p < .05 favoring A', keep: z => z < -low },
  { id: 'prob', label: 'Probability min(1, .05/p)', keep: z => R.rand() < Math.min(1, 0.05 / pval(z)) },
];

// Selected networks under the null hypothesis.
function selectNetworks(rule, k, N = 5000) {
  if (rule.table2 !== undefined) return R.outer(0, rule.table2, N);
  R.reset(7046815 + k);
  const risk = ref.risk.slice(); risk[A] = risk[R.B] = p0; R.prep(risk);
  const sets = []; let attempt = 0;
  while (sets.length < N) {
    attempt++; R.sample();
    const z = R.fast(R.idx, R.L, R.V, R.out);
    if (rule.keep(z)) sets.push(R.current());
  }
  return { sets, attempt };
}

// New trial, Method 2, new trial alone and unadjusted analysis for one trial size.
function analyse(rule, k, j, sets) {
  if (rule.table2 !== undefined) {
    const s = R.study(0, rule.table2, j, sets); // [Method 2, alone, unadjusted, sequential]
    return { res: s.res.slice(0, 3), inputs: s.inputs };
  }
  R.reset(8156815 + 100 * k + j);
  const m = sizes[j] / 2, trial = R.news(m, p0), nullarm = R.news(m, p0), res = [0, 0, 0], inputs = [];
  for (const data of sets) {
    const old = R.fit(data), a = trial.draw(), b = trial.draw();
    const y = trial.l[a] - trial.l[b], v = trial.v[a] + trial.v[b];
    const risk = R.fit(data, [y, v]).risk, p = R.pool(risk, m); risk[A] = risk[R.B] = p;
    const t = Math.abs(R.update(old.y, old.v, y, v));
    inputs.push([risk, t]); nullarm.set(p);
    let count = 0;
    for (let it = 0; it < 1000; it++) {
      const i = nullarm.draw(), q = nullarm.draw();
      if (Math.abs(R.update(old.y, old.v, nullarm.l[i] - nullarm.l[q], nullarm.v[i] + nullarm.v[q])) >= t - 1e-12) count++;
    }
    res[0] += count < 50; res[1] += Math.abs(y / Math.sqrt(v)) > hi; res[2] += t > hi;
  }
  return { res, inputs };
}

// Method 1 assuming the rule p < .10, whatever rule selected the networks.
function method1AssumingLt10(rule, k, j, inputs) {
  let rej = 0;
  for (let start = 0; start < inputs.length; start += 100) {
    const end = Math.min(start + 100, inputs.length);
    if (rule.table2 === 0) { rej += R.inner(0, 0, j, inputs, start, end).rej; continue; }
    R.reset(9146815 + 100 * k + j + 1000 * start);
    const m = sizes[j] / 2, nw = R.news(m, p0);
    for (let i = start; i < end; i++) {
      const [risk, t] = inputs[i]; R.prep(risk); nw.set(risk[A]);
      let keep = 0, count = 0;
      for (let b = 0; b < 10000; b++) {
        R.sample();
        if (Math.abs(R.fast(R.idx, R.L, R.V, R.out)) <= low) continue;
        keep++;
        const x = nw.draw(), y = nw.draw();
        if (Math.abs(R.update(R.out[0], R.out[1], nw.l[x] - nw.l[y], nw.v[x] + nw.v[y])) >= t - 1e-12) count++;
      }
      if (!keep) throw Error('empty');
      rej += count * 20 < keep;
    }
  }
  return rej;
}

const args = process.argv.slice(2), quick = args.includes('quick'), only = args.find(a => a !== 'quick');
if (only && !rules.some(r => r.id === only)) throw Error('unknown rule: ' + only);
rules.forEach((rule, k) => {
  if (only && rule.id !== only) return;
  const { sets, attempt } = selectNetworks(rule, k);
  const row = { rule: rule.id, label: rule.label, selected: sets.length, simulated: attempt, bySize: [] };
  for (let j = 0; j < sizes.length; j++) {
    const { res, inputs } = analyse(rule, k, j, sets);
    const entry = { n: sizes[j], method2: res[0], alone: res[1], unadjusted: res[2] };
    if (j === 2 && !quick) entry.method1_assuming_lt10 = method1AssumingLt10(rule, k, j, inputs);
    row.bySize.push(entry);
  }
  console.log(JSON.stringify(row));
});
