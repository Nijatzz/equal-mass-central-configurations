#!/bin/bash
# build and start:  bash run.sh Main args...   (IDLE priority; -Xbootclasspath/a makes the JVM honour @ForceInline in our classes)
# CLS=directory for the class files (default cls; use another one while a long run uses cls), NOBUILD=1 does not compile, SRC=main source (default Cci.java), TESTS=its tests (default: folder tests next to it), JOPT=more JVM options
cd "$(dirname "$0")"; CLS=${CLS:-cls}
[ -n "$NOBUILD" ] || { mkdir -p "$CLS" && javac -nowarn -d "$CLS" --add-modules jdk.incubator.vector --add-exports java.base/jdk.internal.vm.annotation=ALL-UNNAMED ${SRC:-Cci.java} $([ "$1" = Cci ] || ls ${TESTS:-$(dirname "${SRC:-./Cci.java}")/tests}/*.java) 2>&1 | grep -v -i "warning" ; }
exec python low.py java --add-modules jdk.incubator.vector,jdk.management "-Xbootclasspath/a:$CLS" -Djdk.incubator.vector.VECTOR_ACCESS_OOB_CHECK=0 $JOPT "$@" 2> >(grep -v "WARNING: Using incubator")
