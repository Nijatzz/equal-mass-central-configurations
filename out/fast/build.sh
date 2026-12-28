#!/bin/bash
# make and compile the reference program:  bash build.sh [class directory]
cd "$(dirname "$0")"; rm -f pieces/*.bin; python make_twin.py && mkdir -p ${1:-cls} && javac -nowarn -d ${1:-cls} --add-modules jdk.incubator.vector --add-exports java.base/jdk.internal.vm.annotation=ALL-UNNAMED Cci.java 2>&1 | grep -v -i warning; true
