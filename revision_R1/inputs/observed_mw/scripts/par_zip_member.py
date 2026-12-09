"""Extract selected members from a remote ZIP using parallel HTTP range requests.
Usage: python -I par_zip_member.py <url> <out_dir> <prefix> <member> [<member> ...]
Members are matched by basename. Uses curl subprocesses (16 parallel, 1 MB chunks).
"""
import concurrent.futures as cf
import os
import struct
import subprocess
import sys
import zlib

url, out_dir, prefix = sys.argv[1], sys.argv[2], sys.argv[3]
wanted = set(sys.argv[4:])
CHUNK = 1 << 20


def fetch(start, end, tries=6):
    for _ in range(tries):
        r = subprocess.run(["curl", "-s", "-f", "-m", "600", "-r", f"{start}-{end}", url],
                           capture_output=True)
        if r.returncode == 0 and len(r.stdout) == end - start + 1:
            return r.stdout
    raise RuntimeError(f"range {start}-{end} failed")


def head_size():
    r = subprocess.run(["curl", "-sI", "-m", "120", url], capture_output=True, text=True)
    for line in r.stdout.splitlines():
        if line.lower().startswith("content-length:"):
            return int(line.split(":")[1])
    raise RuntimeError("no size")


def par_fetch(start, length):
    ranges = [(s, min(s + CHUNK, start + length) - 1) for s in range(start, start + length, CHUNK)]
    with cf.ThreadPoolExecutor(16) as ex:
        parts = list(ex.map(lambda r: fetch(*r), ranges))
    return b"".join(parts)


size = head_size()
tail = fetch(size - 65536 - 22, size - 1)
i = tail.rfind(b"PK\x05\x06")
eocd = tail[i:]
cd_size, cd_off = struct.unpack("<II", eocd[12:20])
z64 = False
if cd_off == 0xFFFFFFFF:
    j = tail.rfind(b"PK\x06\x06")
    cd_size, cd_off = struct.unpack("<QQ", tail[j + 40:j + 56])
    z64 = True
cd = par_fetch(cd_off, cd_size)
p = 0
entries = []
while p < len(cd) and cd[p:p + 4] == b"PK\x01\x02":
    (method,) = struct.unpack("<H", cd[p + 10:p + 12])
    csize, usize = struct.unpack("<II", cd[p + 20:p + 28])
    nlen, xlen, clen = struct.unpack("<HHH", cd[p + 28:p + 34])
    (hoff,) = struct.unpack("<I", cd[p + 42:p + 46])
    name = cd[p + 46:p + 46 + nlen].decode("utf8", "replace")
    extra = cd[p + 46 + nlen:p + 46 + nlen + xlen]
    if 0xFFFFFFFF in (csize, usize, hoff):
        q = 0
        while q < len(extra):
            hid, hl = struct.unpack("<HH", extra[q:q + 4])
            if hid == 1:
                vals = extra[q + 4:q + 4 + hl]
                k = 0
                if usize == 0xFFFFFFFF:
                    (usize,) = struct.unpack("<Q", vals[k:k + 8]); k += 8
                if csize == 0xFFFFFFFF:
                    (csize,) = struct.unpack("<Q", vals[k:k + 8]); k += 8
                if hoff == 0xFFFFFFFF:
                    (hoff,) = struct.unpack("<Q", vals[k:k + 8]); k += 8
            q += 4 + hl
    entries.append((name, method, csize, usize, hoff))
    p += 46 + nlen + xlen + clen

os.makedirs(out_dir, exist_ok=True)
for name, method, csize, usize, hoff in entries:
    if os.path.basename(name) not in wanted:
        continue
    lh = fetch(hoff, hoff + 29)
    nlen, xlen = struct.unpack("<HH", lh[26:30])
    data = par_fetch(hoff + 30 + nlen + xlen, csize)
    if method == 8:
        data = zlib.decompress(data, -15)
    out = os.path.join(out_dir, f"{prefix}_{os.path.basename(name)}")
    with open(out, "wb") as fo:
        fo.write(data)
    print("wrote", out, len(data), "expected", usize, flush=True)
