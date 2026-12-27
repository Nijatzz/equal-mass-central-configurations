"""gpu.py n cells outprefix [chunks] [sample]: search every cell on the GPU, chunk by chunk (resumable). FCOPT = java options, e.g. "-Dk=8".
Writes prefix.cells, prefix.K.counts (nodes, hash, handovers per cell) and prefix.K.hand per chunk. sample > 0: only that many random cells, one chunk."""
import hashlib, subprocess, sys, time, os, numpy as np, cupy as cp
n, want, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; chunks = int(sys.argv[4]) if len(sys.argv) > 4 else 1; sample = int(sys.argv[5]) if len(sys.argv) > 5 else 0
opts = os.environ.get('FCOPT', '').split(); BATCH = int(os.environ.get('BATCH', 1 << 19)); CAP = int(os.environ.get('CAP', 3 * 10**7)); KERNEL = os.environ.get('KERNEL', '.'); quiet = os.environ.get('QUIET'); L = np.int64
java = lambda *a: subprocess.run(['java', f'-Dn={n}', *opts, '-cp', f'{KERNEL}/cls', 'FC', *map(str, a)], check=True, capture_output=True, text=True).stdout
NC = 2 * n; NB = int(os.environ.get('NB', 1)); BLOCKS = int(os.environ.get('BLOCKS', 1024)); HC = int(os.environ.get("HC", 1 << 18)); OC = 2 * BATCH
if not os.path.exists(out + '.cells'): print(java('cells', want, out + '.cells').strip(), flush=True)
X = np.fromfile(out + '.cells', np.float32).reshape(-1, 2 * NC + 1)
pick = np.sort(np.random.default_rng(1).choice(len(X), sample, replace=False)) if sample else None
if sample: X = X[pick]
pairs = [(i, j) for i in range(1, n) for j in range(i)]; tr = [(r, s) for r in range(NC) for s in range(r + 1)]
tab = lambda name, v: f"static __constant__ const unsigned char {name}[{len(v)}] = {{{','.join(map(str, v))}}};\n"
src = f'#define NB {NB}\n' + open(f'{KERNEL}/fast.cu').read().replace('//DEFS', java('defs')).replace('//TABLES', tab('PI_', [p[0] for p in pairs]) + tab('PJ_', [p[1] for p in pairs]) + tab('TR_', [p[0] for p in tr]) + tab('TS_', [p[1] for p in tr])).replace('//CORE', open(f'{KERNEL}/core.inc').read())
if not sample:                          # a run is only resumed with the same kernel, cells and number of chunks
    tag = f'{hashlib.sha256(src.encode() + X.tobytes()).hexdigest()} {chunks}'
    if os.path.exists(out + '.kernel') and open(out + '.kernel').read() != tag: raise SystemExit(f'{out}: this run was started with another kernel, other cells or another number of chunks')
    open(out + '.kernel', 'w').write(tag)
mod = cp.RawModule(code=src, options=('--fmad=false', '--prec-div=true', '--prec-sqrt=true', '--ftz=false', '-std=c++17', f"--maxrregcount={os.environ.get('REGS', 96)}")); kA, kB, kC = (mod.get_function(k) for k in ('kA', 'kB', 'kC'))
from cupy_backends.cuda.api import driver; driver.funcSetAttribute(kB.kernel.ptr, 9, 100)                 # prefer 100 KB of shared memory per SM
S = cp.zeros((2 * NC, CAP), cp.float32); C = cp.zeros(CAP, cp.int32); q = cp.zeros((2 * NC + 1, BATCH), cp.float32); qc = cp.zeros(BATCH, cp.int32); O = cp.zeros((2 * NC, OC), cp.float32); oc = cp.zeros(OC, cp.int32); H = cp.zeros((2 * NC, HC), cp.float32); hc = cp.zeros(HC, cp.int32); cnt = cp.zeros(4, cp.uint32)
cp.cuda.Device().synchronize(); T0 = last = time.time(); TA = TB = 0
def search(X, tag):
    global last, TA, TB
    m = len(X); S[:, :m] = cp.asarray(X[:, :2 * NC].T.copy()); C[:m] = cp.arange(m, dtype=cp.int32); M = cp.asarray(X[:, 2 * NC].astype(np.int32)); cn, ch, ck = (cp.zeros(m, cp.uint64) for _ in range(3)); cnt[:] = 0; top = peak = m; A = B = 0; t0 = time.time(); nh = 0
    while top:
        k = min(BATCH, top); base = top - k; cnt[0] = cnt[1] = cnt[3] = 0
        kA(((k + 255) // 256,), (256,), (S, C, L(CAP), L(base), np.int32(k), M, q, qc, L(BATCH), cnt, cn, ch)); nb = int(cnt[0]); A += k; B += nb
        if nb: kB((min(BLOCKS, (nb + NB - 1) // NB),), (32 * NB,), (q, qc, L(BATCH), M, O, oc, L(OC), H, hc, np.int32(HC), cnt, cn, ch, ck, np.int32(nb)))
        c = cnt.get(); no, nh = int(c[1]), int(c[2])
        if nh > HC: raise SystemExit('handover buffer too small')
        if base + no > CAP: raise SystemExit('stack too small')
        if no: kC(((no + 255) // 256,), (256,), (O, oc, L(OC), S, C, L(CAP), L(base), np.int32(no)))
        top = base + no; peak = max(peak, top)
        if not quiet and time.time() - last > 60: last = time.time(); print(f'  [{last-T0:6.0f}s] {tag}: nodes {A:.4g}, stage B {B:.4g}, stack {top}, handover {nh}; {A/(last-t0):.3g} nodes/s', flush=True)
    TA += A; TB += B; cp.cuda.Device().synchronize()
    return np.stack([a.get() for a in (cn, ch, ck)], axis=1), np.concatenate([H[:, :nh].get().T, M[hc[:nh]].get().astype(np.float32)[:, None]], axis=1).astype(np.float32), A, B, peak, time.time() - t0
if sample:
    c, h, A, B, peak, dt = search(X, 'sample'); s = c[:, 0].astype(float); np.savetxt(out + '.sample', np.column_stack([pick, c[:, 0]]), fmt='%d'); print(f'n={n} {" ".join(opts)}: {sample} cells, nodes {A:.4g}, stage B {B:.4g}, {dt:.1f}s = {A/max(dt, 1e-9):.3g} nodes/s; largest cell {s.max():.3g}, handover {len(h)}', flush=True)
    old = [f'{out}.{k}.counts' for k in range(chunks)]; have = {k: np.loadtxt(f, dtype=np.uint64, ndmin=2) for k, f in enumerate(old) if os.path.exists(f)}; hit = [(i, p) for i, p in enumerate(pick) if p % chunks in have]
    if hit: print(f'compared with the finished run: {len(hit)} cells, {sum(int(c[i, 0]) for i, _ in hit)} nodes, {sum((c[i] != have[p % chunks][p // chunks]).any() for i, p in hit)} different', flush=True)
    raise SystemExit
for k in range(chunks):
    f = f'{out}.{k}'
    if os.path.exists(f + '.counts'): continue
    c, h, A, B, peak, dt = search(X[k::chunks], f'chunk {k+1}/{chunks}'); h.tofile(f + '.hand'); np.savetxt(f + '.tmp', c, fmt='%d'); os.replace(f + '.tmp', f + '.counts')
    print(f'[{time.time()-T0:6.0f}s] chunk {k+1}/{chunks}: nodes {A}, stage B {B}, handover {len(h)}, peak stack {peak}, {dt:.1f}s = {A/max(dt, 1e-9):.3g} nodes/s', flush=True)
res = [np.loadtxt(f'{out}.{k}.counts', dtype=np.uint64, ndmin=2) for k in range(chunks)]; tot = np.zeros((len(X), 3), np.uint64)
for k in range(chunks): tot[k::chunks] = res[k]
np.savetxt(out + '.counts', tot, fmt='%d'); print(f'DONE n={n} cells={len(X)} nodes={int(tot[:, 0].sum())} handover={int(tot[:, 2].sum())} largest cell={int(tot[:, 0].max())} {time.time()-T0:.0f}s', flush=True)
