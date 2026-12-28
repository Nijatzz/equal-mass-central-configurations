#!/bin/bash
# bash run.sh n seconds [seed]      builds Cci (frozen), its test Attack and Round, then measures (one thread, lowest priority)
cd "$(dirname "$0")"; I=../../independent; F="--add-modules jdk.incubator.vector"
[ -n "$NOBUILD" ] || { mkdir -p cls && javac -nowarn -d cls $F --add-exports java.base/jdk.internal.vm.annotation=ALL-UNNAMED $I/Cci.java $I/tests/Attack.java Round.java 2>&1 | grep -v -i warning; }
exec python $I/low.py java $F -Xbootclasspath/a:cls -XX:+UseSerialGC Round "$@" 2> >(grep -v "WARNING: Using incubator")
