"""python cmp_ledgers.py A B: compares two ledgers of the same program piece by piece (whole lines); exit code 1 if a common piece differs"""
import sys
a, b = ({s.split()[1]: s for s in open(f).read().split("\n")[1:] if s.endswith(" .")} for f in sys.argv[1:3]); c = a.keys() & b.keys(); d = [i for i in c if a[i] != b[i]]
print(f"{len(a)} and {len(b)} pieces, {len(c)} in both, {sum(int(a[i].split()[3]) for i in c)} boxes, with solutions {sum('|' in a[i] for i in c)}, different: {len(d)}", *[(a[i], b[i]) for i in d[:3]]); sys.exit(bool(d) or not c)
