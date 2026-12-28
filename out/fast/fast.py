"""The search of Cci.java (class Tree2) on the graphics card.
python fast.py run n depth ledger [skip=other.ledger,...]   all pieces that neither the ledger nor the "skip" ledgers contain.  Stop at any time (Ctrl-C or kill): finished pieces are in the ledger, the same command goes on
python fast.py some n depth id,id,...|count|=LEDGER          these pieces (or "count" random ones, or those of a ledger) without the end of the search: prints  id boxes discarded-by-first-stage discarded-by-test small
Options: slots=65536 (boxes on the card at the same time), stack=1048576 (a power of 2), seconds=, threads=2 (CPU threads for the small boxes), only=ledger ("run": only the pieces that occur in this ledger), set=name:value/... (settings of the search, only for "some"), chk=1 ("some": also a checksum over all test values S and all boxes)."""
import os, subprocess, sys, threading, time, zlib, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
import hashlib, warnings; warnings.filterwarnings("ignore"); import cupy as cp; from cupy.cuda import compiler, driver
opt = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a and not a.startswith("=")); arg = [a for a in sys.argv[1:] if "=" not in a or a.startswith("=")]
JAVA = ["java", "-XX:+UseSerialGC", "--add-modules", "jdk.incubator.vector,jdk.management", "-Xbootclasspath/a:" + os.environ.get("CLS", "cls")]

def read_pieces(f):
    """header line, constants, table of all pieces, written by Cci dump/serve"""
    b = open(f, "rb").read(); i = b.index(b"\n"); j = b.index(b"\n", i + 1); head = b[:i].decode(); n = int(head.split()[1][2:])
    return head, dict(s.split("=") for s in b[i + 1:j].decode().split()), np.frombuffer(b[j + 1:], np.dtype([("start", "<i4"), ("first", "<i4"), ("same", "<i4"), ("lo", "<f4", 2 * n), ("hi", "<f4", 2 * n)]))
def pieces(n, depth):
    f = f"pieces/n{n}_{depth}.bin"; os.makedirs("pieces", exist_ok=True)
    if not os.path.exists(f): subprocess.run([*JAVA, "Cci", "dump", str(n), f"depth={depth}", f"file={f}.tmp"], check=True, stderr=subprocess.DEVNULL, creationflags=0x40); os.replace(f + ".tmp", f)
    return read_pieces(f)

class Card:
    COUNT = ["sp", "nfree", "nact", "nnext", "nload", "base", "nfeed", "fed", "nsplit", "nhand", "err", "wave"]
    def __init__(self, n, head, info, slots, stack, hands=1 << 18, npieces=1):
        self.n, self.Q, self.CAP, self.HC = n, slots, stack, hands; NP = n * (n - 1) // 2; s = dict(x.split("=") for x in head.split()[1:]); F = lambda x: float(np.float32(x)).hex() + "f"
        M = np.int32(int(info["M"])).view(np.float32); rm = np.float32(np.sqrt(np.float64(M))); i3 = np.float32(1) / (M * rm)
        for x in opt.get('set', '').split('/'):
            if x: s.update([x.split(':')])      # settings of the search below the pieces, for tuning
        d = dict(NB=n, MM=F(M), MRM=F(rm), MI3=F(i3), KAPPA=F(s["kappa"]), REG=F(s["reg"]), CAP=F(s["cap"]), FLAT=F(s["flat2"]), VOL=F(s["vol"]), SCO=F(s["sco2"]), POW=F(s["pow2"]), REL=F(s["rel"]), CUT=F(s["cut"]), SMALL=F(s["small"]), STOP=F(s["stop"]), CAND=s["cand"], DAMP=F(s["damp"]), STOPG=F(s["stopg"]), STOPR=F(s["stopr"]), FIRST=s["first"], MAXIT=s["maxit"], **({"CHK": 1} if "chk" in opt else {}))
        pr = [(i, j) for i in range(1, n) for j in range(i)]; tab = lambda k, v: f"__constant__ const unsigned char {k}[{len(v)}] = {{{','.join(map(str, v))}}};\n"
        src = open(opt.get("src", "fast.cu")).read().replace("//DEFS", "".join(f"#define {k} {v}\n" for k, v in d.items()) + tab("PI_", [p[0] for p in pr]) + tab("PJ_", [p[1] for p in pr])).replace("//ARITH", open("arith.inc").read())
        self.cand = d['CAND']; self.src = src; t0 = time.time()
        f = f"build/{hashlib.sha256(src.encode()).hexdigest()[:24]}.cubin"; os.makedirs("build", exist_ok=True)
        if not os.path.exists(f):                                # not through cp.RawModule(code=...): it appends -ftz=true, which rounds tiny numbers to zero
            code = compiler.compile_using_nvrtc(src, ("-std=c++17", "--fmad=false", "--prec-div=true", "--prec-sqrt=true", "--ftz=false"), filename="fast.cu")[0]; open(f + ".tmp", "wb").write(code); os.replace(f + ".tmp", f)
        self.mod = cp.cuda.function.Module(); self.mod.load_file(f); k = self.k = {x: self.mod.get_function(x) for x in ["kFeed", "kRoot", "kPlan", "kNew", "kList", "kSolve", "kPack", "kPick", "kHalves"] + [f"kEval_{i}" for i in range(4)]}
        driver.funcSetAttribute(k["kSolve"].ptr, 9, 100)        # 100 KB of shared memory per unit
        self.compiled = time.time() - t0
        Q, C, H, T = slots, stack, hands, npieces; f4, f2 = 16, 8
        sizes = dict(box=Q * n * f4, nar=Q * n * f4, X=2 * Q * (n + NP) * f2, r0=Q * n * f4, o1=Q * NP * 32, o2=Q * NP * 32, meta=Q * 32, kind=Q * NP, fre=Q * 4, el=4 * Q * NP * 4, stat=Q * 4, split=Q * 4, pick=Q * 4, sBox=C * n * f4, sLam=C * (n + NP) * f2, sMeta=C * 8, pBox=T * n * f4, pFirst=T * 4, pSame=T * 4, pN=T * 4, pA=T * 4, pB=T * 4, pH=T * 4, pOpen=T * 4, hBox=H * n * f4, hPiece=H * 4, tot=512, pChk=T * 4)
        self.m = {x: cp.zeros((b + 15) // 16 * 4, cp.uint32) for x, b in sizes.items()}; self.bytes = sum(sizes.values())
        self.glob("g", np.array([a.data.ptr for a in self.m.values()], np.uint64)); self.cnt = cp.zeros(64, cp.int32); self.acts = [cp.zeros(Q, cp.int32), cp.zeros(Q, cp.int32)]
    def glob(self, name, a):
        cp.ndarray(a.shape, a.dtype, cp.cuda.MemoryPointer(cp.cuda.UnownedMemory(self.mod.get_global_var(name), a.nbytes, self), 0))[...] = cp.asarray(a)
    def start(self, P, low=None, feed=8192):
        T, n = len(P), self.n; b = np.stack([P["lo"][:, 0::2], P["hi"][:, 0::2], P["lo"][:, 1::2], P["hi"][:, 1::2]], axis=2).astype(np.float32); put = lambda k, a: self.m[k][:a.size].__setitem__(slice(None), cp.asarray(np.ascontiguousarray(a).ravel().view(np.uint32)))
        put("pBox", b); put("pFirst", P["first"].astype(np.int32)); put("pSame", P["same"].astype(np.int32)); self.m["pOpen"][:T] = 1; self.T = T
        c = np.zeros(64, np.int32); c[1] = self.Q; c[0] = c[16] = 1 << 30; self.cnt[...] = cp.asarray(c); self.m["fre"][:self.Q] = cp.arange(self.Q, dtype=cp.uint32); self.glob("LIM", np.array([self.Q, self.CAP, self.HC, T, low or self.Q, feed, 0, 0], np.int32)); self.par = 0
    def wave(self):
        c, k = self.cnt, self.k; a, b = self.acts[self.par], self.acts[1 - self.par]; self.par ^= 1; B = int(opt.get("blocks", 28 * 8)); one = lambda f, *x: k[f]((1,), (1,), (c, *x)); go = lambda f, blocks, size, *x: k[f]((blocks,), (size,), (c, *x))
        one("kFeed"); go("kRoot", 28 * 4, 64); one("kPlan"); go("kNew", 28 * int(opt.get("nb", 4)), 128, a)
        go("kList", 28 * 4, 128, a)
        for i in range(4): go(f"kEval_{i}", B, 64)
        k["kSolve"]((28 * int(opt.get("sb", 7)),), (32,), (c, a)); go("kPack", 28 * 4, 128, b); go("kPick", 28 * int(opt.get("cb", 4)), 8 * int(self.cand)); go("kHalves", 28 * int(opt.get("hb", 2)), 128)
    def state(self): c = self.cnt.get()[:17]; c[0] -= c[16]; return dict(zip(self.COUNT, c.tolist()))      # sp = boxes on the stack
    def get(self, k, count, dtype=np.uint32): return self.m[k][:count].get().view(dtype)

def run(n, depth, file):
    t0 = time.time(); say = lambda *a: print(time.strftime("%H:%M:%S"), *a, flush=True); os.makedirs("pieces", exist_ok=True); dump = f"pieces/run{os.getpid()}.bin"
    J = subprocess.Popen([*JAVA, "Cci", "serve", str(n), f"depth={depth}", f"file={dump}", f"threads={opt.get('threads', 2)}"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, creationflags=0x40)      # idle priority
    say(J.stdout.readline().decode().strip()); head, info, P = read_pieces(dump); os.remove(dump); crc = lambda p: f"{zlib.crc32(int(p['start']).to_bytes(4, 'big') + p['lo'].astype('>f4').tobytes() + p['hi'].astype('>f4').tobytes()):08x}"
    done = np.zeros(len(P), bool)
    for name in [file] + [x for x in opt.get("skip", "").split(",") if x]:
        if name == file and not os.path.exists(file): open(file, "wb").write((head + "\n").encode())
        b = open(name, "rb").read(); end = b.rindex(b"\n") + 1; L = b[:end].decode().splitlines()      # a last line without its end was cut off by a crash
        if name == file:
            if L[0] != head: raise SystemExit("the ledger belongs to another program or other settings")
            if end < len(b): os.truncate(file, end)
        for s in L[1:]:
            s = s.split(" ", 3); i = int(s[1]); assert s[0] == "P" and s[2] == crc(P[i]) and not (done[i] and name == file), f"{name}: piece {i}"; done[i] = True
        say(f"{name}: {len(L) - 1} pieces")
    if "only" in opt: skip = np.ones(len(P), bool); skip[[int(s.split()[1]) for s in open(opt["only"]).read().split("\n")[1:] if s.endswith(" .")]] = False; done |= skip
    ids = np.random.default_rng(1).permutation(np.flatnonzero(~done)); T = len(ids); say(f"{T} of {len(P)} pieces to do")
    if T == 0: J.stdin.close(); return
    out = open(file, "ab"); wrote = [0]
    def lines():
        for s in J.stdout: out.write(s); out.flush(); wrote[0] += 1
    W = threading.Thread(target=lines); W.start(); K = Card(n, head, info, int(opt.get("slots", 65536)), int(opt.get("stack", 1 << 20)), npieces=T); K.start(P[ids]); say(f"card ready, {K.bytes / 2**30:.2f} GB, GPU source {hashlib.sha256(K.src.encode()).hexdigest()[:16]}"); t1 = tick = time.time()
    small, sent, boxes, w, seconds = {}, cp.zeros(T, bool), 0, 0, float(opt.get("seconds", 1e18)); m = {k: K.m[k][:T] for k in ("pOpen", "pN", "pA", "pB", "pH")}
    try:
        while True:
            for _ in range(16): K.wave()                          # about 0.07 s, in some 200 launches of at most 3 ms
            e = cp.cuda.get_current_stream().record()
            while not e.done: time.sleep(0.001)                  # a plain wait would keep a processor core busy
            s = K.state(); w += 16; last = s["fed"] == T and s["sp"] == 0 and s["nnext"] == 0
            if s["err"]: raise SystemExit(f"buffer {s['err']} too small: {s}")
            if w % 64 and not last: continue
            if s["nhand"]:
                h = s["nhand"]; B = K.get("hBox", h * n * 4, np.float32).reshape(h, n, 4)[:, :, [0, 2, 1, 3]].reshape(h, n, 2, 2).transpose(0, 2, 1, 3).reshape(h, 4 * n); K.cnt[9] = 0      # body: x low, x high, y low, y high -> all lows, all highs
                for p, x in zip(K.get("hPiece", h).tolist(), B): small.setdefault(p, []).append(x.astype("<f4").tobytes())
            new = cp.flatnonzero((m["pOpen"][:s["fed"]] == 0) & ~sent[:s["fed"]]); sent[new] = True; q = new.get(); c = [m[k][new].get().astype(np.int64) for k in ("pN", "pA", "pB", "pH")]
            for p, N, A, B, H in zip(q.tolist(), *(x.tolist() for x in c)):
                x = small.pop(p, []); assert N == 2 * (A + B + H) - 1 and len(x) == H, f"piece {ids[p]}: {N} boxes, {A} + {B} + {H} ends, {len(x)} small boxes"      # every box has two halves or an end
                J.stdin.write(np.array([ids[p], N, A, B, H], "<i4").tobytes() + b"".join(x)); boxes += N
            if last: assert bool(sent.all()) and not small; break
            if time.time() - tick > 60: tick = time.time(); say(f"{wrote[0]} of {T} pieces, {boxes / 1e6:.0f}M boxes in finished pieces, stack {s['sp']}, {tick - t1:.0f} s")
            if time.time() - t1 > seconds: say(f"stopped; {int(m['pN'][:s['fed']].sum()) / 1e6:.0f}M boxes computed"); break
    finally: J.stdin.close(); W.join(); out.close()
    if J.wait() or last and wrote[0] != T: raise SystemExit(f"the Java part failed, {T - wrote[0]} lines are missing; the same command computes them again")
    say(f"{wrote[0]} pieces, {boxes} boxes; {time.time() - t1:.1f} s for the search, {time.time() - t0:.1f} s altogether; processor time of this Python program {time.process_time():.0f} s")

if __name__ == "__main__":
    mode, n, depth = arg[0], int(arg[1]), int(arg[2]); 
    if mode == "run": run(n, depth, arg[3])
    elif mode == "some":
        head, info, P = pieces(n, depth)
        w = arg[3]; ids = np.array([int(s.split()[1]) for s in open(w[1:]).read().split("\n")[1:] if s.endswith(" .")]) if w[0] == "=" else np.array([int(x) for x in w.split(",")]) if "," in w else np.random.default_rng(1).choice(len(P), min(int(w), len(P)), replace=False)
        K = Card(n, head, info, int(opt.get("slots", 65536)), int(opt.get("stack", 1 << 20)), npieces=len(ids)); print(f"compiled in {K.compiled:.0f} s, {K.bytes / 2**30:.2f} GB; registers " + ", ".join(f"{k[1:]} {driver.funcGetAttribute(4, f.ptr)} (local {driver.funcGetAttribute(3, f.ptr)}, shared {driver.funcGetAttribute(1, f.ptr)}, code)" for k, f in K.k.items()), file=sys.stderr, flush=True)
        K.start(P[ids]); t0 = time.time(); w = 0
        while True:
            for _ in range(int(opt.get("waves", 4))): K.wave(); w += 1
            s = K.state()
            if s["err"]: raise SystemExit(f"buffer {s['err']} too small: {s}")
            if s["fed"] == K.T and s["sp"] == 0 and s["nnext"] == 0: break
            if w % 400 == 0: print(w, f"{time.time() - t0:.1f}s", s, file=sys.stderr, flush=True)
            if time.time() - t0 > float(opt.get("seconds", 1e9)): break
        dt = time.time() - t0; c = np.stack([K.get(k, K.T) for k in ("pN", "pA", "pB", "pH")], axis=1).astype(np.int64)
        chk = K.get("pChk", K.T, np.int32) if "chk" in opt else None
        for j, (i, x) in enumerate(zip(ids, c)): print(i, *x, *([] if chk is None else [chk[j]]))
        ev, sp = K.m['tot'].get().view(np.uint64)[:2]; print(f"{opt.get('set', '')}: {c[:, 0].sum()} boxes, {int(ev)} evaluations, {int(sp)} halvings, small {c[:, 3].sum()}", file=sys.stderr)
        print(f"{len(ids)} pieces, {c[:, 0].sum()} boxes in {dt:.2f} s = {c[:, 0].sum() / dt:.0f} per second, {w} waves, stack at most {int(K.cnt[36])}", file=sys.stderr)
