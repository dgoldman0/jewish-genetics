"""Bounded retrieval of contiguous, CRC-checked BGZF blocks from coordinate-sorted ENA BAMs."""
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import struct
import sys
import time
from urllib.request import Request, urlopen

from fetch import WORK, OUT, IDS, Path, read, save, check, sha

CHUNK = 8 << 20
PROBE = 256 << 10
MAGIC = b"\x1f\x8b\x08\x04"
START, STOP = 38692692, 98273305  # outermost marker positions in 64.05–100.05 cM, 1-based
WINDOWS = {
    "": (64.05, 100.05, START, STOP, (40500000, 76000000, 82900000, 96000000)),
    "before": (16.05, 40.05, 6959090, 19728716, (7200000, 10500000, 14000000, 18800000)),
    "after": (112.05, 136.05, 110204007, 126878536, (111000000, 115000000, 118000000, 125000000)),
}


def prefix(area):
    check(area in WINDOWS, "Unknown chromosome 9 interval")
    return area+"_" if area else ""


BAM = struct.Struct("<iiiIIiiii")


def request(row, offset, length, directory):
    source = row["url"]
    part = directory/f"{offset}-{length}.data"
    if part.exists():
        check(part.stat().st_size == length, part)
        return part
    end = offset+length-1
    expected = f"bytes {offset}-{end}/{row['size_bytes']}"
    for retry in range(6):
        try:
            req = Request(source, headers={"Accept-Encoding":"identity","Range":f"bytes={offset}-{end}"})
            with urlopen(req, timeout=45) as resp:
                check(resp.status == 206 and resp.headers["Content-Range"] == expected, expected)
                data = resp.read(length+1)
            if len(data) != length:
                raise OSError("Truncated request")
            temp = part.with_suffix(".pending")
            temp.write_bytes(data)
            temp.replace(part)
            return part
        except OSError as e:
            if retry == 5:
                raise
            print("Range retry", row["person"], offset, retry, str(e), flush=True)
            time.sleep(1+retry)


def blocks(data, start):
    while start+18 <= len(data):
        check(data.startswith(MAGIC, start) and data[start+12:start+16] == b"BC\x02\x00", "BGZF format")
        size = struct.unpack_from("<H", data, start+16)[0]+1
        if start+size > len(data):
            break
        yield start, size, gzip.decompress(data[start:start+size])
        start += size


def header(raw):
    check(raw[:4] == b"BAM\x01", "BAM header")
    p = 8+struct.unpack_from("<i", raw, 4)[0]
    check(b"SO:coordinate" in raw[8:p], "Coordinate sort")
    n, = struct.unpack_from("<i", raw, p)
    p += 4
    refs = []
    for _ in range(n):
        size, = struct.unpack_from("<i", raw, p)
        name = raw[p+4:p+3+size].decode()
        length, = struct.unpack_from("<i", raw, p+4+size)
        refs.append((name, length))
        p += 8+size
    check([r[0] for r in refs[:22]] == list(map(str, range(1,23))) and
          refs[0][1] == 249250621 and refs[8][1] == 141213431, "GRCh37")
    return raw[:p], refs


def locate_record(data, refs):
    # A BGZF block can start inside a BAM record. Require 10 consecutive complete,
    # sorted records with valid lengths, chromosome bounds and terminated read names.
    for start in range(min(65536, len(data)-36)):
        if not 36 <= struct.unpack_from("<i", data, start)[0] <= 65535:
            continue
        p, coordinates = start, []
        for i in range(10):
            if p+36 > len(data):
                break
            size, c, pos, mq, flags, n, _, _, _ = BAM.unpack_from(data, p)
            length, cigar = mq & 255, flags & 65535
            if not (0 <= c < len(refs) and 0 <= pos < refs[c][1] and 1 <= n <= 10000 and
                    2 <= length <= 255 and 32+length+4*cigar+n+(n+1)//2 <= size and
                    p+4+size <= len(data) and data[p+35+length] == 0):
                break
            coordinates.append((c, pos))
            p += size+4
        if len(coordinates) == 10 and coordinates == sorted(coordinates):
            return start, *coordinates[0]
    raise ValueError("No validated record boundary")


def probes(row, directory, area):
    size = int(row["size_bytes"])
    header_file = request(row, 0, PROBE, directory)
    meta, refs = header(b"".join(b for _,_,b in blocks(header_file.read_bytes(), 0)))
    ahead = sum(v for _, v in refs[:8])
    length = sum(v for _, v in refs[:22])
    def bound(bp, left):
        goal = ahead+bp-1
        lower, upper = (0,0), (size-PROBE, length)
        found = None
        for iteration in range(22):
            fraction = (goal-lower[1])/max(1, upper[1]-lower[1])
            if iteration >= 4:
                fraction = min(.90, max(.10, fraction))
            offset = int(lower[0]+fraction*(upper[0]-lower[0]))
            payload = request(row, offset, PROBE, directory).read_bytes()
            begin = payload.index(MAGIC)
            raw = b"".join(b for _, _, b in blocks(payload, begin))
            skip, c, pos = locate_record(raw, refs)
            current = sum(v for _,v in refs[:c])+pos
            if current < goal:
                lower = offset, current
            else:
                upper = offset, current
            if c == 8 and ((left and current < goal-2000) or (not left and current > goal+2000)):
                found = offset+begin, skip, pos+1
                if abs(current-goal) < 2500000:
                    break
            if upper[0]-lower[0] < PROBE and found:
                break
        check(found, ("Unbounded region", row["person"], bp))
        return found
    start, stop = WINDOWS[area][2:4]
    with ThreadPoolExecutor(2) as pool:
        a, b = list(pool.map(lambda x: bound(*x), [(start, True), (stop, False)]))
    check(a[0] < b[0] and b[0]-a[0] < 700_000_000, "Regional transfer bound")
    return dict(person=row["person"], run=row["run"], header_sha256=hashlib.sha256(meta).hexdigest(),
                start=a[0], skip=a[1], first_bp=a[2], stop=b[0], trailing=b[1], boundary_bp=b[2],
                length=b[0]-a[0]+PROBE)


def collect(row, info, directory, area):
    import pysam
    size = int(info["length"])
    offset = int(info["start"])
    print(row["person"], size, "regional bytes", flush=True)
    parts = [(offset+j, min(size-j, CHUNK)) for j in range(0,size,CHUNK)]
    with ThreadPoolExecutor(6) as pool:
        files = list(pool.map(lambda x: request(row, *x, directory), parts))
    raw_head = request(row, 0, PROBE, directory).read_bytes()
    head, refs = header(b"".join(b for _,_,b in blocks(raw_head, 0)))
    check(hashlib.sha256(head).hexdigest() == info["header_sha256"], "Header changed")
    raw = b"".join(f.read_bytes() for f in files)
    check(len(raw) == size, "Regional bytes")
    end = int(info["stop"])-offset
    end_data = b"".join(b for _, _, b in blocks(raw, end))
    ends = locate_record(end_data, refs)
    check(ends == (int(info["trailing"]), 8, int(info["boundary_bp"])-1), "Ending record")
    check(locate_record(b"".join(b for _, _, b in blocks(raw[:PROBE], 0)), refs) ==
          (int(info["skip"]), 8, int(info["first_bp"])-1), "Starting record")
    target = WORK/(prefix(area)+row["person"]+".region.bam")
    n_blocks, used = 0, 0
    with pysam.BGZFile(str(target), "wb") as f:
        f.write(head)
        for start, width, block in blocks(raw, 0):
            if start == end:
                check(used == end, "Block continuity")
                break
            check(start == used and start < end, "Unexpected block")
            f.write(block[int(info["skip"]):] if not start else block)
            n_blocks += 1
            used += width
        check(used == end, "End not reached")
        f.write(end_data[:ends[0]])
    with pysam.AlignmentFile(str(target),"rb") as f:
        check(next(f).reference_start+1 == int(info["first_bp"]), "First alignment")
    # The indexer reads every record and checks coordinate order.
    pysam.index(str(target))
    with pysam.AlignmentFile(str(target),"rb") as f:
        check(f.check_index() and f.mapped > 0 and f.nreferences == len(refs), "Index")
        count = f.mapped
    return dict(person=row["person"], blocks=n_blocks, records=count, compressed_sha256=hashlib.sha256(raw).hexdigest(),
                bam_sha256=sha(target), index_sha256=sha(str(target)+".bai"),
                checked_bytes=sum(path.stat().st_size for path in directory.glob("*.data")))


if __name__ == "__main__":
    area = sys.argv[2] if len(sys.argv)>2 else ""
    tag = prefix(area)
    rows = [r for r in read(OUT/"archive.tsv") if r["person"] in IDS[2:]]
    dirs = [WORK/(tag+r["person"]) for r in rows]
    for d in dirs:
        d.mkdir(exist_ok=True)
    if sys.argv[1] == "bounds":
        with ThreadPoolExecutor(2) as pool:
            bounds = list(pool.map(probes, rows, dirs, [area]*len(rows)))
        save(OUT/(tag+"ranges.tsv"), bounds)
        print(bounds)
    else:
        person = sys.argv[1]
        i = [r["person"] for r in rows].index(person)
        info = read(OUT/(tag+"ranges.tsv"))[i]
        check(info["person"] == person and info["run"] == rows[i]["run"], "Sample binding")
        result = collect(rows[i], info, dirs[i], area)
        save(OUT/(tag+person+"_region.tsv"), [result])
        print(result)
