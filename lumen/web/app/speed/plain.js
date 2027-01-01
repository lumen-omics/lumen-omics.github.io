// The five benchmark kernels in plain JavaScript over typed arrays. Row pointers are
// Int32Array, the natural choice in JavaScript. Random numbers come from the same splitmix64
// generator, computed in 32-bit halves, so the outputs can be compared one by one.
export function autocorrelation(n, genes, ip, ix, w, s0, x, moran, geary, kurt) {
  for (let g = 0; g < genes; g++) {
    const v = x.subarray(g * n, (g + 1) * n);
    let mean = 0, m2 = 0, m4 = 0, num = 0, gap = 0;
    for (let i = 0; i < n; i++) mean += v[i];
    mean /= n;
    for (let i = 0; i < n; i++) { const z = v[i] - mean, q = z * z; m2 += q; m4 += q * q; }
    for (let i = 0; i < n; i++) {
      const a = v[i], end = ip[i + 1];
      let lag = 0;
      for (let e = ip[i]; e < end; e++) {
        const u = v[ix[e]], p = w[e];
        lag += p * (u - mean);
        gap += p * (a - u) * (a - u);
      }
      num += (a - mean) * lag;
    }
    if (m2 > 0 && s0 > 0) {
      moran[g] = n / s0 * num / m2;
      geary[g] = (n - 1) * gap / (2 * s0 * m2);
      kurt[g] = n * m4 / (m2 * m2);
    } else { moran[g] = 0; geary[g] = 1; kurt[g] = 0; }
  }
}

export function localStatistics(n, ip, ix, w, x, gstar, local) {
  let mean = 0, m2 = 0;
  for (let i = 0; i < n; i++) mean += x[i];
  mean /= n;
  for (let i = 0; i < n; i++) { const z = x[i] - mean; m2 += z * z; }
  m2 /= n;
  const sd = Math.sqrt(m2);
  for (let i = 0; i < n; i++) {
    const zi = x[i] - mean, end = ip[i + 1];
    let lag = 0, sw = 1, sq = 1;
    for (let e = ip[i]; e < end; e++) {
      const v = w[e];
      lag += v * (x[ix[e]] - mean);
      sw += v; sq += v * v;
    }
    const den = sd * Math.sqrt((n * sq - sw * sw) / (n - 1));
    gstar[i] = den > 0 ? (lag + zi) / den : 0;
    local[i] = m2 > 0 ? zi * lag / m2 : 0;
  }
}

// High half of a 32 by 32 bit product.
function mulhi(a, b) {
  const a0 = a & 0xffff, a1 = a >>> 16, b0 = b & 0xffff, b1 = b >>> 16;
  const t = a1 * b0 + (a0 * b0 >>> 16), u = a0 * b1 + (t % 65536 | 0);
  return a1 * b1 + Math.floor(t / 65536) + Math.floor(u / 65536) | 0;
}
let H = 0, L = 0; // result of the last mix
function mix(h, l) {
  let t = l + 0x7F4A7C15;
  h = h + 0x9E3779B9 + (t > 0xffffffff ? 1 : 0) | 0; l = t | 0;
  let a = h ^ h >>> 30, b = l ^ (l >>> 30 | h << 2);
  h = mulhi(b, 0x1CE4E5B9) + Math.imul(a, 0x1CE4E5B9) + Math.imul(b, 0xBF58476D) | 0; l = Math.imul(b, 0x1CE4E5B9);
  a = h ^ h >>> 27; b = l ^ (l >>> 27 | h << 5);
  h = mulhi(b, 0x133111EB) + Math.imul(a, 0x133111EB) + Math.imul(b, 0x94D049BB) | 0; l = Math.imul(b, 0x133111EB);
  H = h ^ h >>> 31; L = (l ^ (l >>> 31 | h << 1)) >>> 0;
}

export function edgeNull(perms, n, ip, ix, lab, m, observed, perm, cur, sum, sq, ge, quick) {
  const mm = m * m;
  for (let p = 0; p < perms; p++) {
    perm.set(lab);
    if (quick) { // the usual JavaScript generator, 32-bit xorshift
      let s = p * 2654435761 + 88172645 | 0;
      for (let i = n - 1; i > 0; i--) {
        s ^= s << 13; s ^= s >>> 17; s ^= s << 5;
        const j = (s >>> 0) % (i + 1), t = perm[i]; perm[i] = perm[j]; perm[j] = t;
      }
    } else {
      mix(0, 0);
      const t0 = L + p;
      mix(H + (t0 > 0xffffffff ? 1 : 0) | 0, t0 >>> 0);
      let h = H, l = L;
      for (let i = n - 1; i > 0; i--) {
        const c = l + 0x7F4A7C15;
        h = h + 0x9E3779B9 + (c > 0xffffffff ? 1 : 0) | 0; l = c >>> 0;
        mix(h, l);
        const j = (H >>> 1) % (i + 1), t = perm[i]; perm[i] = perm[j]; perm[j] = t;
      }
    }
    cur.fill(0);
    for (let i = 0; i < n; i++) {
      const a = perm[i] * m, end = ip[i + 1];
      for (let e = ip[i]; e < end; e++) cur[a + perm[ix[e]]]++;
    }
    for (let i = 0; i < mm; i++) { const v = cur[i]; sum[i] += v; sq[i] += v * v; if (v >= observed[i]) ge[i]++; }
  }
}

const f = Math.fround;
export function project(n, x, y, a, b, state, left, top, scale, w, h, hits, idx, sa, sb) {
  left = f(left); top = f(top); scale = f(scale);
  let total = 0;
  for (let i = 0; i < n; i++) {
    const flag = state[i];
    if (flag > 0) {
      const px = f(f(x[i] - left) * scale), py = f(f(y[i] - top) * scale);
      if (px >= 0 && py >= 0 && px < w && py < h) {
        const k = (py | 0) * w + (px | 0);
        if (hits[k] === 0 || flag === 2) idx[k] = i;
        hits[k]++;
        sa[k] += a[i]; sb[k] += b[i];
        total++;
      }
    }
  }
  return total;
}

export function polygon(n, x, y, m, vx, vy, selected) {
  let x0 = vx[0], x1 = x0, y0 = vy[0], y1 = y0, total = 0;
  for (let j = 1; j < m; j++) {
    if (vx[j] < x0) x0 = vx[j];
    if (vx[j] > x1) x1 = vx[j];
    if (vy[j] < y0) y0 = vy[j];
    if (vy[j] > y1) y1 = vy[j];
  }
  for (let i = 0; i < n; i++) {
    const px = x[i], py = y[i];
    let flag = 0;
    if (px >= x0 && px <= x1 && py >= y0 && py <= y1)
      for (let j = 0, k = m - 1; j < m; k = j++) {
        const u = vy[j], v = vy[k];
        if (u > py !== v > py && px < f(vx[j] + f(f(f(py - u) * f(vx[k] - vx[j])) / f(v - u)))) flag = 1 - flag;
      }
    selected[i] = flag;
    total += flag;
  }
  return total;
}

export function average(n, a, state, level) {
  let sum = 0, count = 0;
  for (let i = 0; i < n; i++) if (state[i] >= level) { sum += a[i]; count++; }
  return count ? sum / count : 0;
}
