#!/bin/sh
# Compiles the Blood code for the R package, for the system it runs on: Linux, a Mac with Apple silicon, or
# Windows (in Git Bash). Needs Blood 0.0.28 and Clang; BLOOD says where Blood is.
# On Windows it makes a DLL, because R's compiler there cannot link what Blood's compiler makes.
# On Linux with an Intel or AMD processor the library holds the code twice: for any processor, and faster for those with
# AVX2, in functions whose names end in _v3. call_blood.c picks one. Their answers are identical.
cd "$(dirname "$0")/.." || exit 1
case "$(uname -s)" in
    MINGW* | MSYS*) kind=cdylib; file=deseq2_blood.dll; system=Windows ;;
    *) kind=staticlib; file=libdeseq2_blood.a; system=$(uname -sm) ;;
esac
mkdir -p r/tools && echo "$system" > r/tools/system
make() { BLOOD_CPU=$1 "${BLOOD:-$HOME/.blood/bin/blood}" build deseq2.library --emit $kind --opt 3 -o "$2"; }
if [ "$system" != "Linux x86_64" ]; then
    make generic "r/src/$file"
    exit
fi
work=$(mktemp -d) || exit 1
trap 'rm -r "$work"' EXIT
set -e
make generic "$work/any.a"
make x86-64-v3 "$work/v3.a"
# Each copy becomes one object that shows only the functions R calls, so that the two do not clash.
for copy in any v3; do
    ld -r --force-group-allocation --whole-archive "$work/$copy.a" -o "$work/$copy.o"
    objcopy --keep-global-symbol=deseq2_run --keep-global-symbol=deseq2_vst --keep-global-symbol=blood_last_trap_msg "$work/$copy.o"
done
objcopy --redefine-sym deseq2_run=deseq2_run_v3 --redefine-sym deseq2_vst=deseq2_vst_v3 \
    --redefine-sym blood_last_trap_msg=blood_last_trap_msg_v3 "$work/v3.o"
rm -f "r/src/$file"
ar rcs "r/src/$file" "$work/any.o" "$work/v3.o"
