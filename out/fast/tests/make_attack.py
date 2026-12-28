"""tests/Attack.java = ../independent/tests/Attack.java, run on the new tree (Tree2: boxes that do not depend on each other)"""
import os
os.chdir(os.path.dirname(os.path.abspath(__file__))); s = open("../../independent/tests/Attack.java", encoding="utf-8").read().replace("\r\n", "\n")
for a, b in [("Cci.Tree T = new Cci.Tree();", "Cci.Tree T = new Cci.Tree2();"), ("if (!K.arc[p] && K.cnt[p] == 12) for", "if ((K.mask[4 * p] >> l & 1) == 1) for")]: assert s.count(a) == 1, a; s = s.replace(a, b)
open("Attack.java", "w", encoding="utf-8", newline="\n").write(s)
