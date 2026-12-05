"""Measure CPU cores used by processes other than this one (from /proc, 1 s window)."""
import os
import time

TCK = os.sysconf("SC_CLK_TCK")


def _snap(exclude):
    tot = 0
    for p in os.listdir("/proc"):
        if not p.isdigit() or int(p) in exclude:
            continue
        try:
            f = open(f"/proc/{p}/stat").read().rsplit(")", 1)[1].split()
            tot += int(f[11]) + int(f[12])
        except Exception:
            pass
    return tot


def other_cpu(window=1.0):
    ex = {os.getpid(), os.getppid()}
    a = _snap(ex)
    t = time.time()
    time.sleep(window)
    b = _snap(ex)
    return round((b - a) / TCK / (time.time() - t), 2)


def wait_quiet(limit=0.3, max_wait=900):
    t0 = time.time()
    c = other_cpu()
    while c > limit and time.time() - t0 < max_wait:
        time.sleep(5)
        c = other_cpu()
    return c, round(time.time() - t0, 1)


if __name__ == "__main__":
    print(other_cpu())
