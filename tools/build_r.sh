#!/bin/sh
# Compiles the Blood code for the R package, for the system it runs on: Linux, a Mac with Apple silicon, or
# Windows (in Git Bash). Needs Blood 0.0.28 and Clang; BLOOD says where Blood is.
# BLOOD_CPU=generic keeps it from using instructions that only this computer's processor has.
# On Windows it makes a DLL, because R's compiler there cannot link what Blood's compiler makes.
cd "$(dirname "$0")/.." || exit 1
case "$(uname -s)" in
    MINGW* | MSYS*) kind=cdylib; file=deseq2_blood.dll; system=Windows ;;
    *) kind=staticlib; file=libdeseq2_blood.a; system=$(uname -sm) ;;
esac
mkdir -p r/tools && echo "$system" > r/tools/system
BLOOD_CPU="${BLOOD_CPU:-generic}" "${BLOOD:-$HOME/.blood/bin/blood}" build deseq2.library --emit $kind --opt 3 \
    -o "r/src/$file"
