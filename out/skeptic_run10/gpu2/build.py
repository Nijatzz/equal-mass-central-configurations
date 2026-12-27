"""Build the audited kernel (unchanged text of core.inc + shell.java) into cls/, together with my own test classes (default package)."""
import subprocess, sys
from pathlib import Path
H = Path(__file__).resolve().parent; R = H.parents[2]; K = R / 'src' / 'gpu2'
core = (K / 'core.inc').read_text().replace('FN ', 'static ').replace('IARR ', 'int[] ').replace('ARR ', 'float[] ').replace('UNROLL ', '')
(H / 'cls').mkdir(exist_ok=True); (H / 'cls' / 'FC.java').write_text((K / 'shell.java').read_text().replace('//CORE', core))
subprocess.run(['javac', '-d', str(H / 'cls'), str(R / 'verify' / 'CC.java'), str(H / 'cls' / 'FC.java'), *map(str, sorted(H.glob('*.java')))], check=True); print('built')
