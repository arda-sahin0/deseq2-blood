#!/bin/sh
# Compiles the library inside the Python package, for the system it runs on: Linux, a Mac with Apple
# silicon, or Windows (in Git Bash). Needs Blood 0.0.28 and Clang; BLOOD says where Blood is.
# BLOOD_CPU=generic keeps it from using instructions that only this computer's processor has.
cd "$(dirname "$0")/.." || exit 1
case "$(uname -s)" in
    Darwin) file=libdeseq2_blood.dylib ;;
    MINGW* | MSYS*) file=deseq2_blood.dll ;;
    *) file=libdeseq2_blood.so ;;
esac
BLOOD_CPU="${BLOOD_CPU:-generic}" "${BLOOD:-$HOME/.blood/bin/blood}" build deseq2.library --emit cdylib --opt 3 \
    -o "${1:-python/src/deseq2_blood/$file}"
