"""Recover readable BGZF blocks into a new file and document every skipped interval."""
import argparse
import gzip
import json
import mmap
from pathlib import Path
import struct
import zlib

MAGIC = bytes.fromhex("1f8b0804")


def read_block(data, offset):
    if data[offset:offset+4] != MAGIC or data[offset+12:offset+16] != b"BC\x02\x00":
        raise ValueError("Invalid BGZF header")
    after = offset + struct.unpack_from("<H", data, offset+16)[0] + 1
    return after, zlib.decompress(data[offset:after], wbits=31)


def recover(source, output, manifest):
    gaps, carry, offset, last_line = [], b"", 0, None
    needs_first_line = False
    with source.open("rb") as inp, mmap.mmap(inp.fileno(), 0, access=mmap.ACCESS_READ) as data:
        with gzip.open(output, "wb", compresslevel=1) as out:
            while offset < len(data):
                try:
                    after, payload = read_block(data, offset)
                except (ValueError, struct.error, zlib.error) as error:
                    following = data.find(MAGIC, offset+1)
                    while following != -1:
                        try:
                            read_block(data, following)
                            break
                        except (ValueError, struct.error, zlib.error):
                            following = data.find(MAGIC, following+1)
                    gaps.append(dict(bad_byte_start=offset,
                                     next_valid_block=following if following != -1 else len(data),
                                     last_complete_row=last_line.decode(), error=str(error)))
                    if following == -1:
                        carry = b""
                        break
                    offset, carry, needs_first_line = following, b"", True
                    continue
                offset = after
                if needs_first_line:
                    # The first line of a resumed member could begin in the damaged member.
                    _, sep, payload = payload.partition(b"\n")
                    if not sep:
                        continue
                    needs_first_line = False
                buff = carry+payload
                content, sep, carry = buff.rpartition(b"\n")
                if sep:
                    if gaps and "next_complete_row" not in gaps[-1]:
                        gaps[-1]["next_complete_row"] = content.split(b"\n", 1)[0].decode()
                    out.write(content+b"\n")
                    last_line = content.rsplit(b"\n", 1)[-1]
                else:
                    carry = buff
            if carry:
                raise ValueError("Recovered stream unexpectedly ended in a partial row")
    manifest.write_text(json.dumps(gaps, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for path in ("source", "output", "manifest"):
        parser.add_argument(path, type=Path)
    recover(**vars(parser.parse_args()))
