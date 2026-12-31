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
COLUMNS = 9
REFUSED = 2


def run(counts, genes, n, texts, shrink, alpha=0.1, minimum=0.0, threads=0, lengths=b""):
    """`counts` is a bytearray of unsigned 64-bit integers; `lengths` is empty or one of as many 64-bit floats; `texts` holds the sample table, design
    and comparison (see library.blood). Returns (status, message, info, table, factors); the last two are bytes of
    64-bit floats."""
    if (HERE / NAME).exists():
        return _load_and_run(counts, genes, n, texts, shrink, alpha, minimum, threads, lengths)
    if sys.platform == "win32":
        return _run_in_wsl(counts, genes, n, texts, shrink, alpha, minimum, threads, lengths)
    raise RuntimeError(f"this copy of deseq2_blood has no {NAME}, so it cannot run on this system")


def _load_and_run(counts, genes, n, texts, shrink, alpha, minimum, threads, lengths):
    library = ctypes.CDLL(str(HERE / NAME))
    library.blood_last_trap_msg.restype = ctypes.c_char_p
    library.blood_thread_enter()
    table = (ctypes.c_double * (genes * COLUMNS))()
    factors = (ctypes.c_double * n)()
    info = (ctypes.c_double * 4)()
    message = (ctypes.c_uint8 * 2000)()
    arguments = [(ctypes.c_uint64 * (genes * n)).from_buffer(counts), ctypes.c_size_t(genes * n)]
    known = len(lengths) // 8
    arguments += [(ctypes.c_double * known).from_buffer_copy(lengths), ctypes.c_size_t(known)]
    for text in texts:
        data = text.encode()
        arguments += [ctypes.c_char_p(data), ctypes.c_size_t(len(data))]
    arguments += [ctypes.c_int32(shrink), ctypes.c_double(alpha), ctypes.c_double(minimum), ctypes.c_uint64(threads)]
    for output in (table, factors, info, message):
        arguments += [output, ctypes.c_size_t(len(output))]
    status = library.deseq2_run(*arguments)
    if status == 0:
        said = (library.blood_last_trap_msg() or b"").decode(errors="replace")
    else:
        said = bytes(message).rstrip(b"\0").decode(errors="replace")
    return status, said, list(info), bytes(table), bytes(factors)


def _run_in_wsl(counts, genes, n, texts, shrink, alpha, minimum, threads, lengths):
    command = ["wsl.exe"]
    if os.environ.get("DESEQ2_BLOOD_WSL"):
        command += ["--distribution", os.environ["DESEQ2_BLOOD_WSL"]]
    command += ["--cd", str(HERE), "--exec", "python3", "-I", "_library.py"]
    request = json.dumps({"genes": genes, "n": n, "texts": texts, "shrink": shrink, "alpha": alpha, "minimum": minimum, "threads": threads}).encode() + b"\n"
    try:
        done = subprocess.run(
            command, input=request + counts + lengths, capture_output=True,
            env={**os.environ, "WSL_UTF8": "1"}, creationflags=subprocess.CREATE_NO_WINDOW,
        )
    except FileNotFoundError:
        raise RuntimeError("on Windows, deseq2_blood needs WSL (Windows Subsystem for Linux)") from None
    head, _, body = done.stdout.partition(b"\n")
    table = genes * COLUMNS * 8
    if done.returncode != 0 or len(body) != table + n * 8:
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
    counts, lengths = data[:size], data[size:]
    status, message, info, table, factors = _load_and_run(
        counts, request["genes"], request["n"], request["texts"], request["shrink"],
        request["alpha"], request["minimum"], request["threads"], lengths
    )
    sys.stdout.buffer.write(json.dumps([status, message, info]).encode() + b"\n" + table + factors)


if __name__ == "__main__":
    _serve()
