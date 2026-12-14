"""print name, crc32 and size of every entry in the central directory found in the last part of a split zip"""
import sys, struct
b = open(sys.argv[1], 'rb').read()
i = b.find(b'PK\x01\x02')
while i >= 0:
    crc, cs, us = struct.unpack('<III', b[i+16:i+28]); nl, xl, cl = struct.unpack('<HHH', b[i+28:i+34])
    name = b[i+46:i+46+nl].decode('utf-8', 'replace')
    if us == 0xFFFFFFFF:  # zip64 extra
        ex = b[i+46+nl:i+46+nl+xl]
        if ex[:2] == b'\x01\x00': us = struct.unpack('<Q', ex[4:12])[0]
    print(name, hex(crc), us)
    i = b.find(b'PK\x01\x02', i + 46 + nl + xl + cl)
