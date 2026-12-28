"""Are the fast forms of 1/x, sqrt(x), 1/(rounded sqrt(x)) and a/b in arith.inc correctly rounded, i.e. the same bits as in Java?  1/x and roots: all 2^23 mantissas for every exponent; a/b: 10^10 pseudo-random pairs.
Compiled with the options of fast.py.  Prints the exponents where something is wrong; exit code 1 if one of them is between -60 and 60"""
import os, sys; os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import warnings; warnings.filterwarnings("ignore"); import cupy as cp, numpy as np; from cupy.cuda import compiler
src = open("arith.inc").read() + r'''
extern "C" __global__ void t(int what, int ex, unsigned seed, unsigned* bad){
  unsigned id=blockIdx.x*blockDim.x+threadIdx.x; float x=__int_as_float((id&0x7fffff)|((127u+ex)<<23)), a, b;
  if(what==0){a=inv(x);b=1.0f/x;} else if(what==1){a=sqr(x);b=__fsqrt_rn(x);} else if(what==2){a=irt(x);b=1.0f/__fsqrt_rn(x);}
  else { unsigned h=id*2654435761u^seed; h^=h>>15; h*=0x85ebca6bu; h^=h>>13; h*=0xc2b2ae35u; h^=h>>16; unsigned k=(id^seed)*0x9E3779B1u; k^=k>>16; k*=0x7feb352du; k^=k>>15; k*=0x846ca68bu; k^=k>>16;
    float y=__int_as_float((h&0x7fffff)|((97u+((h>>23)&63))<<23)); x=__int_as_float((k&0x7fffff)|((97u+((k>>23)&63))<<23)); a=quo(x,y); b=x/y; }
  if(__float_as_int(a)!=__float_as_int(b)) atomicAdd(bad,1u); }
'''
f = "build/arith.cubin"; os.makedirs("build", exist_ok=True); open(f, "wb").write(compiler.compile_using_nvrtc(src, ("-std=c++17", "--fmad=false", "--prec-div=true", "--prec-sqrt=true", "--ftz=false"), filename="arith.cu")[0])
m = cp.cuda.function.Module(); m.load_file(f); t = m.get_function("t"); fail = False
for what, name in enumerate(["1/x", "sqrt(x)", "1/sqrt(x)", "a/b"]):
    bad = {}; E = range(-126, 128) if what < 3 else range(1200)
    for e in E:
        b = cp.zeros(1, cp.uint32); t(((1 << 23) // 256,), (256,), (np.int32(what), np.int32(e), np.uint32(e * 7919 + 1 if what == 3 else 0), b)); k = int(b[0])
        if k: bad[e] = k
    fail |= any(-60 <= e <= 60 or what == 3 for e in bad); print(f"{name}: {len(E) << 23} cases, wrong {sum(bad.values())}" + (f", exponents {sorted(bad)}" if bad else ""))
print("FAIL" if fail else "PASS"); sys.exit(fail)
