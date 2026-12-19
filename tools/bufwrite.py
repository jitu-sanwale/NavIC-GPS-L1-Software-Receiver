"""Write stdin to a file through a large RAM buffer, so that short write stalls of the output device do not
back-pressure the producer (hackrf_transfer -r -). Logs the buffer fill every 10 s to stderr.

usage: hackrf_transfer ... -r - | python3 tools/bufwrite.py <out file> [buffer MB]
"""
import queue, sys, threading, time

out, cap_mb = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 3000
CH = 1 << 20                                   # 1 MiB chunks
q = queue.Queue(maxsize=cap_mb)
stats = {"in": 0, "out": 0, "peak": 0, "full": 0}


def writer():
    with open(out, "wb", buffering=0) as f:
        while True:
            b = q.get()
            if b is None:
                return
            f.write(b)
            stats["out"] += len(b)


w = threading.Thread(target=writer)
w.start()
src = sys.stdin.buffer
t0 = last = time.time()
while True:
    b = src.read1(CH) if hasattr(src, "read1") else src.read(CH)
    if not b:
        break
    if q.full():
        stats["full"] += 1                     # buffer exhausted: the producer will be held up
    q.put(b)
    stats["in"] += len(b)
    stats["peak"] = max(stats["peak"], q.qsize())
    now = time.time()
    if now - last >= 10:
        last = now
        sys.stderr.write(f"t {now - t0:6.0f} s  in {stats['in'] / 1e9:6.2f} GB  out {stats['out'] / 1e9:6.2f} GB  "
                         f"buffer {q.qsize():5d} MiB (peak {stats['peak']} MiB)  full events {stats['full']}\n")
        sys.stderr.flush()
q.put(None)
w.join()
sys.stderr.write(f"done: {stats['in']} bytes in, {stats['out']} written, peak buffer {stats['peak']} MiB, "
                 f"full events {stats['full']}, {time.time() - t0:.0f} s\n")
