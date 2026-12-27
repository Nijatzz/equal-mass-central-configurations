"""Start a program with IDLE priority: python low.py [-log FILE] program args...   (exit code is passed on)
Java gets a single-threaded garbage collector and at most 4 processors, so that its helper threads do not add to the load."""
import subprocess, sys
a = sys.argv[1:]
out = None
if a[0] == "-log":
    out = open(a[1], "a", buffering=1); a = a[2:]
if a[0] == "java":
    a[1:1] = ["-XX:+UseSerialGC", "-XX:ActiveProcessorCount=4"]
sys.exit(subprocess.run(a, stdout=out, stderr=subprocess.STDOUT if out else None, creationflags=0x40).returncode)      # 0x40 = IDLE_PRIORITY_CLASS
