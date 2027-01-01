"""Calls the compiled Blood library.

The library made for this system is loaded directly. A copy on Windows that has only the Linux library,
as after building it in WSL, runs this same file as a helper inside WSL, which loads it and passes the
numbers back unchanged. It uses only the standard library, so WSL needs nothing but its own python3.
"""
import ctypes
import json
import os
import pathlib
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
NAME = {"win32": "deseq2_blood.dll", "darwin": "libdeseq2_blood.dylib"}.get(sys.platform, "libdeseq2_blood.so")
# The same library for Intel and AMD processors with AVX2: faster, with identical answers.
FAST_NAME = NAME.replace("blood.", "blood_v3.")
COLUMNS = 9
REFUSED = 2


def run(counts, genes, n, texts, shrink, alpha=0.1, minimum=0.0, threads=0, lengths=b""):
    """`counts` is a bytearray of unsigned 64-bit integers; `lengths` is empty or one of as many 64-bit floats; `texts` holds the sample table, design
    and comparison (see library.blood). Returns (status, message, info, table, factors); the last two are bytes of
    64-bit floats."""
    return _call("deseq2_run", counts, lengths, genes, n, texts, [["int32", shrink], ["double", alpha], ["double", minimum], ["uint64", threads]],
                 [genes * COLUMNS, n, 6])


def vst(counts, genes, n, texts, most, threads=0, lengths=b""):
    """Like `run`, for the variance stabilizing transformation. In place of the table it returns one value per count."""
    return _call("deseq2_vst", counts, lengths, genes, n, texts, [["uint64", most], ["uint64", threads]], [genes * n, n, 2])


def _call(function, counts, lengths, genes, n, texts, options, sizes):
    """`options` are the numbers that follow the texts, and `sizes` the lengths of the arrays to fill: the results, the
    size factors and the details."""
    request = {"function": function, "genes": genes, "n": n, "texts": texts, "options": options, "sizes": sizes}
    if (HERE / NAME).exists():
        return _load_and_call(counts, lengths, **request)
    if sys.platform == "win32":
        return _call_in_wsl(counts, lengths, request)
    raise RuntimeError(f"this copy of deseq2_blood has no {NAME}, so it cannot run on this system")


def _has_avx2():
    """Whether this processor and system can run FAST_NAME. Any doubt counts as no."""
    try:
        if sys.platform == "win32":
            # AVX2 and BMI2, by their numbers in winnt.h. Every processor with both has the rest.
            return all(ctypes.windll.kernel32.IsProcessorFeaturePresent(feature) for feature in (40, 60))
        for line in pathlib.Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("flags"):
                return {"avx2", "bmi1", "bmi2", "fma", "f16c", "movbe", "abm"} <= set(line.split())
    except (OSError, AttributeError):
        pass
    return False


def _best_name():
    return FAST_NAME if (HERE / FAST_NAME).exists() and _has_avx2() else NAME


def _load_and_call(counts, lengths, function, genes, n, texts, options, sizes):
    library = ctypes.CDLL(str(HERE / _best_name()))
    library.blood_last_trap_msg.restype = ctypes.c_char_p
    library.blood_thread_enter()
    table, factors, info = ((ctypes.c_double * size)() for size in sizes)
    message = (ctypes.c_uint8 * 2000)()
    arguments = [(ctypes.c_uint64 * (genes * n)).from_buffer(counts), ctypes.c_size_t(genes * n)]
    known = len(lengths) // 8
    arguments += [(ctypes.c_double * known).from_buffer_copy(lengths), ctypes.c_size_t(known)]
    for text in texts:
        data = text.encode()
        arguments += [ctypes.c_char_p(data), ctypes.c_size_t(len(data))]
    arguments += [getattr(ctypes, "c_" + kind)(value) for kind, value in options]
    for output in (table, factors, info, message):
        arguments += [output, ctypes.c_size_t(len(output))]
    status = getattr(library, function)(*arguments)
    if status == 0:
        said = (library.blood_last_trap_msg() or b"").decode(errors="replace")
    else:
        said = bytes(message).rstrip(b"\0").decode(errors="replace")
    return status, said, list(info), bytes(table), bytes(factors)


def _call_in_wsl(counts, lengths, request):
    command = ["wsl.exe"]
    if os.environ.get("DESEQ2_BLOOD_WSL"):
        command += ["--distribution", os.environ["DESEQ2_BLOOD_WSL"]]
    command += ["--cd", str(HERE), "--exec", "python3", "-I", "_library.py"]
    try:
        done = subprocess.run(
            command, input=json.dumps(request).encode() + b"\n" + counts + lengths, capture_output=True,
            env={**os.environ, "WSL_UTF8": "1"}, creationflags=subprocess.CREATE_NO_WINDOW,
        )
    except FileNotFoundError:
        raise RuntimeError("on Windows, deseq2_blood needs WSL (Windows Subsystem for Linux)") from None
    head, _, body = done.stdout.partition(b"\n")
    table, factors = (size * 8 for size in request["sizes"][:2])
    if done.returncode != 0 or len(body) != table + factors:
        said = (done.stderr or done.stdout).decode(errors="replace").strip()
        raise RuntimeError(
            "the helper in WSL failed. It needs a Linux distribution with python3 "
            f"(set DESEQ2_BLOOD_WSL to its name if it is not the default one): {said}"
        )
    status, message, info = json.loads(head)
    return status, message, info, body[:table], body[table:]


def _serve():
    request = json.loads(sys.stdin.buffer.readline())
    data = bytearray(sys.stdin.buffer.read())
    size = request["genes"] * request["n"] * 8
    status, message, info, table, factors = _load_and_call(data[:size], data[size:], **request)
    sys.stdout.buffer.write(json.dumps([status, message, info]).encode() + b"\n" + table + factors)


if __name__ == "__main__":
    _serve()
