"""Time the same kernels from Blood, C and Numba, in one process, with outputs compared first.

    python native.py DATA OUT.csv [dataset ...]
"""
import csv, ctypes, hashlib, json, math, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numba as nb, numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from lumen.kernels import LIBRARY, TABLE, _SCALAR

REPEATS, MIN_MS, THREADS = 12, 20, 4


def library(path):
    lib, kernels = ctypes.CDLL(str(path)), {}
    for k in ("autocorrelation", "local_statistics", "edge_null", "project", "polygon", "average"):
        fn = getattr(lib, k)
        fn.argtypes = [_SCALAR.get(t, ctypes.c_void_p) for _, t in TABLE[k]["args"]]
        fn.restype = _SCALAR.get(TABLE[k]["result"])
        kernels[k] = lambda *a, fn=fn: fn(*[v.ctypes.data if isinstance(v, np.ndarray) else v for v in a])
    return kernels


jit = nb.njit(nogil=True, error_model="numpy")


@jit
def autocorrelation(glo, ghi, n, ip, ix, w, s0, x, moran, geary, kurt):
    for g in range(glo, ghi):
        v = x[g * n:(g + 1) * n]
        mean = m2 = m4 = num = gap = 0.0
        for i in range(n):
            mean += np.float64(v[i])
        mean /= n
        for i in range(n):
            z = np.float64(v[i]) - mean
            q = z * z
            m2 += q
            m4 += q * q
        for i in range(n):
            a = np.float64(v[i])
            lag = 0.0
            for e in range(ip[i], ip[i + 1]):
                u, p = np.float64(v[ix[e]]), np.float64(w[e])
                lag += p * (u - mean)
                gap += p * (a - u) * (a - u)
            num += (a - mean) * lag
        if m2 > 0 and s0 > 0:
            moran[g] = n / s0 * num / m2
            geary[g] = (n - 1) * gap / (2 * s0 * m2)
            kurt[g] = n * m4 / (m2 * m2)
        else:
            moran[g], geary[g], kurt[g] = 0, 1, 0


@jit
def local_statistics(lo, hi, n, ip, ix, w, x, gstar, local):
    mean = m2 = 0.0
    for i in range(n):
        mean += np.float64(x[i])
    mean /= n
    for i in range(n):
        z = np.float64(x[i]) - mean
        m2 += z * z
    m2 /= n
    sd = math.sqrt(m2)
    for i in range(lo, hi):
        zi, lag, sw, sq = np.float64(x[i]) - mean, 0.0, 1.0, 1.0
        for e in range(ip[i], ip[i + 1]):
            v = np.float64(w[e])
            lag += v * (np.float64(x[ix[e]]) - mean)
            sw += v
            sq += v * v
        den = sd * math.sqrt((n * sq - sw * sw) / (n - 1.0))
        gstar[i] = (lag + zi) / den if den > 0 else 0.0
        local[i] = zi * lag / m2 if m2 > 0 else 0.0


@jit
def mixer(s):
    z = s + np.uint64(0x9E3779B97F4A7C15)
    z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return z ^ (z >> np.uint64(31))


@jit
def edge_null(plo, phi, seed, n, ip, ix, lab, m, observed, perm, cur, total, sq, ge):
    for p in range(plo, phi):
        for i in range(n):
            perm[i] = lab[i]
        s = mixer(mixer(np.uint64(seed)) + np.uint64(p))
        for i in range(n - 1, 0, -1):
            s += np.uint64(0x9E3779B97F4A7C15)
            j = np.int64(mixer(s) >> np.uint64(33)) % np.int64(i + 1)
            perm[i], perm[j] = perm[j], perm[i]
        for i in range(m * m):
            cur[i] = 0
        for i in range(n):
            a = perm[i] * m
            for e in range(ip[i], ip[i + 1]):
                cur[a + perm[ix[e]]] += 1
        for i in range(m * m):
            v = np.float64(cur[i])
            total[i] += v
            sq[i] += v * v
            ge[i] += cur[i] >= observed[i]


f4 = np.float32


@jit
def _project(n, x, y, a, b, state, left, top, scale, w, h, hits, idx, sa, sb):
    total, fw, fh = 0, f4(w), f4(h)
    for i in range(n):
        flag = state[i]
        if flag > 0:
            px, py = (x[i] - left) * scale, (y[i] - top) * scale
            if px >= 0 and py >= 0 and px < fw and py < fh:
                k = np.int32(py) * w + np.int32(px)
                if hits[k] == 0 or flag == 2:
                    idx[k] = i
                hits[k] += 1
                sa[k] += a[i]
                sb[k] += b[i]
                total += 1
    return total


def project(n, x, y, a, b, state, left, top, scale, *rest):
    return _project(n, x, y, a, b, state, f4(left), f4(top), f4(scale), *rest)


@jit
def polygon(n, x, y, m, vx, vy, selected):
    x0, x1, y0, y1 = vx.min(), vx.max(), vy.min(), vy.max()
    total = 0
    for i in range(n):
        px, py, flag = x[i], y[i], 0
        if px >= x0 and px <= x1 and py >= y0 and py <= y1:
            k = m - 1
            for j in range(m):
                u, v = vy[j], vy[k]
                if (u > py) != (v > py) and px < vx[j] + (py - u) * (vx[k] - vx[j]) / (v - u):
                    flag = 1 - flag
                k = j
        selected[i] = flag
        total += flag
    return total


@jit
def average(n, a, state, level):
    total, count = 0.0, 0
    for i in range(n):
        if state[i] >= level:
            total += np.float64(a[i])
            count += 1
    return total / count if count else 0.0


NUMBA = dict(autocorrelation=autocorrelation, local_statistics=local_statistics, edge_null=edge_null,
             project=project, polygon=polygon, average=average)


class Data:
    def __init__(self, folder):
        self.__dict__.update(json.loads((folder / "meta.json").read_text()))
        for k, t in dict(x="f4", y="f4", ix="i4", lab="i4", observed="i8", ip="i8", w="f4", vx="f4", vy="f4").items():
            setattr(self, k if k != "w" else "weight", np.fromfile(folder / f"{k}.bin", t))
        self.g, self.x1 = self.genes, np.fromfile(folder / "genes.bin", "f4")
        self.cols = [self.x1[i * self.n:(i + 1) * self.n] for i in range(self.g)]
        self.state = np.ones(self.n, "i4")
        self.sel = np.empty(self.n, "i4")
        self.local = np.empty((2, self.n))
        self.bins = [np.zeros(self.w * self.h, t) for t in ("i4", "i4", "f4", "f4")]
        self.perms = {3986: 100, 73655: 20, 10**6: 4, 10**7: 4}.get(self.n, 4)


def tasks(d, threads):
    """name -> (function of a kernel set, work items). Every task returns the arrays to compare."""
    pool = ThreadPoolExecutor(threads) if threads > 1 else None

    def spread(f, count):
        if pool is None:
            return [f(0, count)]
        cut = np.linspace(0, count, min(threads, count) + 1).astype(int).tolist()
        return list(pool.map(f, cut[:-1], cut[1:]))

    def moran(k):
        out = np.empty((3, d.g))
        spread(lambda a, b: k["autocorrelation"](a, b, d.n, d.ip, d.ix, d.weight, float(d.n), d.x1, *out), d.g)
        return out

    def hotspots(k):
        spread(lambda a, b: k["local_statistics"](a, b, d.n, d.ip, d.ix, d.weight, d.cols[0], *d.local), d.n)
        return d.local

    def enrichment(k):
        m = d.labels ** 2

        def part(a, b):
            o = np.empty(d.n, "i4"), np.empty(m, "i8"), np.zeros(m), np.zeros(m), np.zeros(m, "i8")
            k["edge_null"](a, b, 0, d.n, d.ip, d.ix, d.lab, d.labels, d.observed, *o)
            return np.stack([o[2], o[3], o[4].astype(float)])

        return sum(spread(part, d.perms))

    def projection(k):
        for b in d.bins:
            b.fill(0)
        k["project"](d.n, d.x, d.y, d.cols[0], d.cols[1], d.state, d.left, d.top, d.scale, d.w, d.h, *d.bins)
        return np.stack([b.astype(float) for b in d.bins]) if checking else None

    def lasso(k):
        total = k["polygon"](d.n, d.x, d.y, len(d.vx), d.vx, d.vy, d.sel)
        return np.array([total, *[k["average"](d.n, c, d.sel, 1) for c in d.cols]])

    one = dict(projection=projection, lasso=lasso) if threads == 1 else {}
    return dict(moran=moran, hotspots=hotspots, enrichment=enrichment, **one)


data, out, names = Path(sys.argv[1]), sys.argv[2], sys.argv[3:]
checking = True
v3 = HERE / "build"
engines = {"Blood": library(LIBRARY), "C": library(v3 / "c.so"),
           "Blood, x86-64-v3": library(v3 / "blood-v3.so"), "C, x86-64-v3": library(v3 / "c-v3.so"), "Numba": NUMBA}
rows, agree, compile_ms = [], [], []
for name in names:
    d = Data(data / name)
    for threads in (1, THREADS):
        for task, run in tasks(d, threads).items():
            checking, base = True, None
            loops = 1
            for e, k in engines.items():
                t = time.perf_counter()
                got = np.array(run(k), copy=True)
                first = (time.perf_counter() - t) * 1e3
                if base is None:
                    base = got
                elif threads == 1:
                    scale = np.maximum(np.abs(base), 1)
                    agree.append([name, task, e, float(np.abs(got - base).max()), float((np.abs(got - base) / scale).max())])
                t = time.perf_counter()
                run(k)
                again = (time.perf_counter() - t) * 1e3
                if e == "Numba" and name == names[0] and threads == 1:
                    compile_ms.append([task, first - again])
            loops = max(1, math.ceil(MIN_MS / again))
            checking = False
            order = list(engines)
            for r in range(REPEATS):
                for e in order[r % len(order):] + order[:r % len(order)]:
                    k = engines[e]
                    t = time.perf_counter()
                    for _ in range(loops):
                        run(k)
                    rows.append([name, d.n, task, e, threads, r, loops, (time.perf_counter() - t) * 1e3 / loops])
            med = {e: np.median([q[-1] for q in rows if q[0] == name and q[2] == task and q[3] == e and q[4] == threads]) for e in engines}
            print(name, threads, task, {e: round(float(v), 3) for e, v in med.items()}, flush=True)
with open(out, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow("dataset points task engine threads repeat loops ms".split())
    w.writerows(rows)
Path(out).with_suffix(".json").write_text(json.dumps(dict(agreement=agree, numba_compile_ms=compile_ms), indent=1))
print("largest relative difference", max(a[-1] for a in agree)); print("compile", compile_ms)
