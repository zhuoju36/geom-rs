#!/usr/bin/env python3
"""把 perf.data 里未符号化的地址映射回函数名（perf 无 libelf 的环境用）。

此脚本只做符号化：读 MMAP2 记录 + readelf LOAD 段，把运行时 IP 换成
ELF vaddr，再用 nm 查符号；不修改 perf.data。

用法: perf-symbolize.py <perf.data> <binary>
输出: 自顶向下的 self 采样排行（叶子帧）与 inclusive 排行（整条调用链）。
"""
import bisect
import collections
import re
import subprocess
import sys

mmap_re = re.compile(
    r'PERF_RECORD_MMAP2 .*?: \[0x([0-9a-f]+)\(0x[0-9a-f]+\) @ (0x[0-9a-f]+) <[0-9a-f]+>\]: \S+ (/\S+)$'
)
mmaps = []  # (start, file_off, path)
cache = {}
_load_segments = {}


def run_checked(args, *, required=False):
    proc = subprocess.run(args, capture_output=True, text=True)
    if proc.returncode != 0:
        detail = proc.stderr.strip() or f"exit code {proc.returncode}"
        message = f"命令失败 ({' '.join(args)}): {detail}"
        if required:
            raise RuntimeError(message)
        print(f"[warn] {message}", file=sys.stderr)
        return None
    return proc.stdout


def load_symbols(path):
    # nm -nS: addr size type name ; 用动态符号兜底
    syms = []
    for args in (['nm', '-nCS', '--defined-only', path], ['nm', '-nDS', '--defined-only', path]):
        out = run_checked(args)
        if out is None:
            continue
        for line in out.splitlines():
            parts = line.split(' ', 3)
            if len(parts) < 3:
                continue
            try:
                addr = int(parts[0], 16)
            except ValueError:
                continue
            name = parts[-1]
            size = 0
            if len(parts) == 4:
                try:
                    size = int(parts[1], 16)
                except ValueError:
                    size = 0
            syms.append((addr, size, name))
        if syms:
            break
    syms.sort()
    return syms


def symbolize(path):
    if path not in cache:
        cache[path] = load_symbols(path)
    return cache[path]


def lookup(path, vaddr):
    syms = symbolize(path)
    if not syms:
        return f"0x{vaddr:x}"
    addrs = [s[0] for s in syms]
    i = bisect.bisect_right(addrs, vaddr) - 1
    if i < 0:
        return f"0x{vaddr:x}"
    addr, _size, name = syms[i]
    return f"{name}+0x{vaddr-addr:x}"


def load_segments(path):
    if path in _load_segments:
        return _load_segments[path]
    segs = []
    out = run_checked(['readelf', '-lW', path])
    if out is not None:
        for line in out.splitlines():
            t = line.split()
            if len(t) >= 6 and t[0] == 'LOAD':
                try:
                    off = int(t[1], 16)
                    vaddr = int(t[2], 16)
                except ValueError:
                    continue
                segs.append((off, vaddr))
    _load_segments[path] = segs
    return segs


def to_vaddr(ip, path):
    for start, off, mpath in mmaps:
        if mpath == path:
            foff = ip - start + off
            best = None
            for seg_off, seg_vaddr in load_segments(path):
                # 需要段大小；用与下一个段的位置比较会失真，这里用“文件偏移最大且 <= foff”的规则
                if foff >= seg_off and (best is None or seg_off >= best[0]):
                    best = (seg_off, seg_vaddr)
            if best is None:
                return ip
            return foff - best[0] + best[1]
    return ip


def main():
    if len(sys.argv) < 3:
        print("用法: perf-symbolize.py <perf.data> <binary>", file=sys.stderr)
        sys.exit(2)

    data = sys.argv[1]
    _binpath = sys.argv[2]

    try:
        script = run_checked(['perf', 'script', '-i', data, '--show-mmap-events'], required=True)
    except RuntimeError as exc:
        print(f"错误: {exc}", file=sys.stderr)
        sys.exit(1)

    mmaps.clear()
    for line in script.splitlines():
        m = mmap_re.search(line)
        if m:
            mmaps.append((int(m.group(1), 16), int(m.group(2), 16), m.group(3)))

    samples = []  # list of list of (ip, dso)
    cur = None
    frame_re = re.compile(r'^\s+([0-9a-f]+) \[unknown\] \(([^)]*)\)$')
    for line in script.splitlines():
        if line.startswith('PERF_RECORD_') or ' cycles:u:' in line or ' PERF_RECORD' in line:
            if ' cycles:u:' in line:
                if cur:
                    samples.append(cur)
                cur = []
            continue
        m = frame_re.match(line)
        if m and cur is not None:
            ip = int(m.group(1), 16)
            dso = m.group(2)
            cur.append((ip, dso))
    if cur:
        samples.append(cur)

    self_counts = collections.Counter()
    incl_counts = collections.Counter()
    n = 0
    for frames in samples:
        if not frames:
            continue
        n += 1
        # 叶子帧 = 第一帧（perf script 顺序：leaf -> root）
        ip, dso = frames[0]
        if dso.startswith('/'):
            self_counts[lookup(dso, to_vaddr(ip, dso))] += 1
        else:
            self_counts[f"{dso}:0x{ip:x}"] += 1
        seen = set()
        for ip, dso in frames:
            key = (dso, ip)
            if key in seen:
                continue
            seen.add(key)
            if dso.startswith('/'):
                incl_counts[lookup(dso, to_vaddr(ip, dso))] += 1
            else:
                incl_counts[f"{dso}:0x{ip:x}"] += 1

    print(f"samples={n} file={data}")
    by_func = collections.Counter()
    for name, c in self_counts.items():
        by_func[name.split('+0x')[0]] += c
    print("== SELF 按函数聚合 top 25 ==")
    for name, c in by_func.most_common(25):
        print(f"{100*c/max(n,1):6.2f}%  {c:5d}  {name}")
    print("== SELF (叶子帧) top 20 ==")
    for name, c in self_counts.most_common(20):
        print(f"{100*c/max(n,1):6.2f}%  {c:5d}  {name}")
    print("== INCLUSIVE (任一帧) top 25 ==")
    for name, c in incl_counts.most_common(70):
        print(f"{100*c/max(n,1):6.2f}%  {c:5d}  {name}")


if __name__ == "__main__":
    main()
