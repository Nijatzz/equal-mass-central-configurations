# build the Java reference: core.inc into shell.java, compiled together with verify/CC.java into $1 (default cls)
cd "$(dirname "$0")" && out=${1:-cls} && mkdir -p "$out" && python - "$out" <<'PY'
import sys
c = open('core.inc').read().replace('FN ', 'static ').replace('IARR ', 'int[] ').replace('ARR ', 'float[] ')
open(sys.argv[1] + '/FC.java', 'w').write(open('shell.java').read().replace('//CORE', c))
PY
javac -d "$out" ../../verify/CC.java "$out/FC.java"
