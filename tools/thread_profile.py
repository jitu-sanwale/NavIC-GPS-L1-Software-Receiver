"""Per-thread CPU load of a running command, from /proc/<pid>/task/<tid>/stat sampled every second.
Short-lived threads (e.g. std::async searches) are caught while alive; their exit is also visible as
the difference between the process total and the sum over threads seen.

usage: python3 tools/thread_profile.py <command> [args...]
"""
import os, subprocess, sys, time
from collections import defaultdict

TCK = os.sysconf("SC_CLK_TCK")
p = subprocess.Popen(sys.argv[1:], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
last = {}                                   # tid -> (name, cpu ticks)
t0 = time.time()
total = 0


def read(path):
    s = open(path).read()
    name = s[s.index("(") + 1:s.rindex(")")]
    f = s[s.rindex(")") + 2:].split()
    return name, int(f[11]) + int(f[12])


while p.poll() is None:
    try:
        for tid in os.listdir(f"/proc/{p.pid}/task"):
            try:
                last[tid] = read(f"/proc/{p.pid}/task/{tid}/stat")
            except (FileNotFoundError, ProcessLookupError, ValueError):
                pass
        total = read(f"/proc/{p.pid}/stat")[1]
    except (FileNotFoundError, ProcessLookupError):
        break
    time.sleep(1.0)
wall = time.time() - t0
seen = sum(c for _, c in last.values())
print(f"wall {wall:.0f} s, process CPU {total / TCK:.0f} s = {100 * total / TCK / wall:.1f} % of one core")
rows = sorted(last.items(), key=lambda kv: -kv[1][1])
short = [kv for kv in rows if kv[1][1] / TCK < 0.15 * wall and kv[0] != str(p.pid)]
for tid, (name, c) in rows:
    if c / TCK / wall > 0.005:
        print(f"  tid {tid:>7} {name:16s} {100 * c / TCK / wall:6.1f} %")
by_name = defaultdict(lambda: [0, 0])
for tid, (name, c) in rows:
    by_name[name][0] += c; by_name[name][1] += 1
print("by thread name:", {k: f"{100 * v[0] / TCK / wall:.1f} % ({v[1]} threads)" for k, v in by_name.items()})
print(f"threads seen: {len(rows)}; CPU not attributed to a sampled thread: {100 * (total - seen) / TCK / wall:.1f} %")
