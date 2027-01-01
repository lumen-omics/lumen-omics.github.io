// The five benchmark kernels of engine/*.blood, written by hand in C.
#include <stdint.h>
#define sqrt __builtin_sqrt
typedef int64_t i64; typedef int32_t i32; typedef uint64_t u64; typedef float f32; typedef double f64;
#define API __attribute__((visibility("default")))

API void autocorrelation(i64 glo, i64 ghi, i64 n, const i64 *ip, const i32 *ix, const f32 *w, f64 s0,
                         const f32 *x, f64 *moran, f64 *geary, f64 *kurt) {
    for (i64 g = glo; g < ghi; g++) {
        const f32 *v = x + g * n;
        f64 mean = 0, m2 = 0, m4 = 0, num = 0, gap = 0;
        for (i64 i = 0; i < n; i++) mean += v[i];
        mean /= n;
        for (i64 i = 0; i < n; i++) { f64 z = v[i] - mean, q = z * z; m2 += q; m4 += q * q; }
        for (i64 i = 0; i < n; i++) {
            f64 a = v[i], lag = 0;
            for (i64 e = ip[i]; e < ip[i + 1]; e++) {
                f64 u = v[ix[e]], p = w[e];
                lag += p * (u - mean);
                gap += p * (a - u) * (a - u);
            }
            num += (a - mean) * lag;
        }
        if (m2 > 0 && s0 > 0) {
            moran[g] = (f64)n / s0 * num / m2;
            geary[g] = (f64)(n - 1) * gap / (2 * s0 * m2);
            kurt[g] = (f64)n * m4 / (m2 * m2);
        } else { moran[g] = 0; geary[g] = 1; kurt[g] = 0; }
    }
}

API void local_statistics(i64 lo, i64 hi, i64 n, const i64 *ip, const i32 *ix, const f32 *w, const f32 *x,
                          f64 *gstar, f64 *local) {
    f64 nn = n, mean = 0, m2 = 0;
    for (i64 i = 0; i < n; i++) mean += x[i];
    mean /= nn;
    for (i64 i = 0; i < n; i++) { f64 z = x[i] - mean; m2 += z * z; }
    m2 /= nn;
    f64 sd = sqrt(m2);
    for (i64 i = lo; i < hi; i++) {
        f64 zi = x[i] - mean, lag = 0, sw = 1, sq = 1;
        for (i64 e = ip[i]; e < ip[i + 1]; e++) {
            f64 v = w[e];
            lag += v * (x[ix[e]] - mean);
            sw += v; sq += v * v;
        }
        f64 den = sd * sqrt((nn * sq - sw * sw) / (nn - 1));
        gstar[i] = den > 0 ? (lag + zi) / den : 0;
        local[i] = m2 > 0 ? zi * lag / m2 : 0;
    }
}

static inline u64 mixer(u64 s) {
    u64 z = s + 0x9E3779B97F4A7C15ull;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

API void edge_null(i64 plo, i64 phi, i64 seed, i64 n, const i64 *ip, const i32 *ix, const i32 *lab, i64 m,
                   const i64 *observed, i32 *perm, i64 *cur, f64 *sum, f64 *sq, i64 *ge) {
    i64 mm = m * m;
    for (i64 p = plo; p < phi; p++) {
        for (i64 i = 0; i < n; i++) perm[i] = lab[i];
        u64 s = mixer(mixer((u64)seed) + (u64)p);
        for (i64 i = n - 1; i > 0; i--) {
            s += 0x9E3779B97F4A7C15ull;
            i64 j = (i64)(mixer(s) >> 33) % (i + 1);
            i32 t = perm[i]; perm[i] = perm[j]; perm[j] = t;
        }
        for (i64 i = 0; i < mm; i++) cur[i] = 0;
        for (i64 i = 0; i < n; i++) {
            i64 a = perm[i] * m;
            for (i64 e = ip[i]; e < ip[i + 1]; e++) cur[a + perm[ix[e]]]++;
        }
        for (i64 i = 0; i < mm; i++) {
            f64 v = cur[i];
            sum[i] += v; sq[i] += v * v; ge[i] += cur[i] >= observed[i];
        }
    }
}

API i32 project(i32 n, const f32 *x, const f32 *y, const f32 *a, const f32 *b, const i32 *state,
                f32 left, f32 top, f32 scale, i32 w, i32 h, i32 *hits, i32 *idx, f32 *sa, f32 *sb) {
    i32 total = 0;
    for (i32 i = 0; i < n; i++) {
        i32 flag = state[i];
        if (flag > 0) {
            f32 px = (x[i] - left) * scale, py = (y[i] - top) * scale;
            if (px >= 0 && py >= 0 && px < (f32)w && py < (f32)h) {
                i32 k = (i32)py * w + (i32)px;
                if (hits[k] == 0 || flag == 2) idx[k] = i;
                hits[k]++;
                sa[k] += a[i]; sb[k] += b[i];
                total++;
            }
        }
    }
    return total;
}

API i32 polygon(i32 n, const f32 *x, const f32 *y, i32 m, const f32 *vx, const f32 *vy, i32 *selected) {
    f32 x0 = vx[0], x1 = x0, y0 = vy[0], y1 = y0;
    for (i32 j = 1; j < m; j++) {
        if (vx[j] < x0) x0 = vx[j];
        if (vx[j] > x1) x1 = vx[j];
        if (vy[j] < y0) y0 = vy[j];
        if (vy[j] > y1) y1 = vy[j];
    }
    i32 total = 0;
    for (i32 i = 0; i < n; i++) {
        f32 px = x[i], py = y[i];
        i32 flag = 0;
        if (px >= x0 && px <= x1 && py >= y0 && py <= y1)
            for (i32 j = 0, k = m - 1; j < m; k = j++) {
                f32 u = vy[j], v = vy[k];
                if ((u > py) != (v > py) && px < vx[j] + (py - u) * (vx[k] - vx[j]) / (v - u)) flag = 1 - flag;
            }
        selected[i] = flag;
        total += flag;
    }
    return total;
}

API f64 average(i32 n, const f32 *a, const i32 *state, i32 level) {
    f64 sum = 0; i32 count = 0;
    for (i32 i = 0; i < n; i++) if (state[i] >= level) { sum += a[i]; count++; }
    return count ? sum / count : 0;
}
