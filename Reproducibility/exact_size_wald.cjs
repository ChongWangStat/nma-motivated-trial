// Exact size and power of the two-sided Wald test of the log odds ratio for a new two-arm trial
// analysed alone (manuscript Section 3.2). Zero and full counts are replaced by 0.5 and the
// arm size minus 0.5, as in revision.cjs. Run: node exact_size_wald.cjs
// p0 is the subject-weighted pooled risk printed by `node revision.cjs test`.
const p0 = 0.48165821409264625, z975 = 1.959963984540054;
function lgamma(x) {
  const c = [76.18009172947146, -86.50532032941677, 24.01409824083091,
             -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
  let y = x, t = x + 5.5; t -= (x + 0.5) * Math.log(t);
  let s = 1.000000000190015; for (let j = 0; j < 6; j++) s += c[j] / ++y;
  return -t + Math.log(2.5066282746310005 * s / x);
}
const dbinom = (k, n, p) => Math.exp(lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)
                                     + k * Math.log(p) + (n - k) * Math.log(1 - p));
function rejectionProbability(m, pA, pB) {
  let s = 0;
  for (let a = 0; a <= m; a++) for (let b = 0; b <= m; b++) {
    const ra = a === 0 ? 0.5 : a === m ? m - 0.5 : a, rb = b === 0 ? 0.5 : b === m ? m - 0.5 : b;
    const y = Math.log(ra / (m - ra)) - Math.log(rb / (m - rb));
    const v = m / (ra * (m - ra)) + m / (rb * (m - rb));
    if (Math.abs(y / Math.sqrt(v)) > z975) s += dbinom(a, m, pA) * dbinom(b, m, pB);
  }
  return s;
}
console.log("total_n,exact_size_percent,exact_power_percent");
for (const n of [30, 50, 100, 150, 200])
  console.log([n, (100 * rejectionProbability(n / 2, p0, p0)).toFixed(2),
                  (100 * rejectionProbability(n / 2, 0.35, 0.55)).toFixed(2)].join(","));
