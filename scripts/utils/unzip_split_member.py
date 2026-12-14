"""Stream-extract one member from a split zip whose parts are given in order (works when `zip -s 0` fails).
usage: unzip_split_member.py <name_substring> <out> part1 part2 ...  (prints CRC of the extracted data)"""
import sys, zlib, struct, binascii
want, out, parts = sys.argv[1], sys.argv[2], sys.argv[3:]
def chunks():
    for p in parts:
        with open(p, 'rb') as f:
            while True:
                b = f.read(1 << 24)
                if not b: break
                yield b
g = chunks(); buf = bytearray()
def need(n):
    global buf
    while len(buf) < n:
        try: buf += next(g)
        except StopIteration: return False
    return True
need(4)
if buf[:4] == b'PK\x07\x08': del buf[:4]
while need(30) and buf[:4] == b'PK\x03\x04':
    sig, ver, flag, meth, t, d, crc, cs, us, nl, xl = struct.unpack('<IHHHHHIIIHH', bytes(buf[:30]))
    need(30 + nl + xl); name = bytes(buf[30:30 + nl]).decode('utf-8', 'replace'); del buf[:30 + nl + xl]
    hit = want in name; o = open(out, 'wb') if hit else None; c = 0; n = 0
    if meth == 8:
        z = zlib.decompressobj(-15)
        while True:
            if not buf: need(1)
            data = z.decompress(bytes(buf)); buf = bytearray(z.unused_data)
            if hit: o.write(data); c = binascii.crc32(data, c); n += len(data)
            if z.eof: break
            if not need(1): raise SystemExit('truncated')
    else:
        need(cs)
        if hit: o.write(bytes(buf[:cs])); c = binascii.crc32(bytes(buf[:cs])); n = cs
        del buf[:cs]
    if flag & 8:  # data descriptor
        need(16)
        if buf[:4] == b'PK\x07\x08': del buf[:16]
        else: del buf[:12]
    print(name, 'extracted' if hit else 'skipped', n if hit else '', hex(c) if hit else '', file=sys.stderr)
    if hit: o.close(); break
