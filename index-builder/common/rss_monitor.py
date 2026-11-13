#!/usr/bin/env python3
# =============================================================================
#                            The MIT License
#
#    RosaSeed (RosaSeed: Fast and Accurate Short Read Alignment Using a Configurable Seeding Strategy),
#    Copyright (C) 2026  University of Alberta, Gandhi Shyama.
#    Authors: Shyama Gandhi, Bruce F. Cockburn
#
#    Permission is hereby granted, free of charge, to any person obtaining
#    a copy of this software and associated documentation files (the
#    "Software"), to deal in the Software without restriction, including
#    without limitation the rights to use, copy, modify, merge, publish,
#    distribute, sublicense, and/or sell copies of the Software, and to
#    permit persons to whom the Software is furnished to do so, subject to
#    the following conditions:
#
#    The above copyright notice and this permission notice shall be
#    included in all copies or substantial portions of the Software.
#
#    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
#    EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
#    MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
#    NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS
#    BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
#    ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
#    CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
#    SOFTWARE.
#
#    Contacts: Shyama Gandhi <smgandhi@ualberta.ca>
# =============================================================================
# usage: rss_monitor.py <watch_pid> <peak_file> [interval_sec]
import sys, os, time

def get_all_pids():
    pids = []
    try:
        for e in os.listdir('/proc'):
            if e.isdigit(): pids.append(int(e))
    except Exception: pass
    return pids

def get_ppid(pid):
    try:
        with open(f'/proc/{pid}/status') as f:
            for line in f:
                if line.startswith('PPid:'):
                    return int(line.split()[1])
    except Exception: pass
    return -1

def get_rss_kb(pid):
    try:
        with open(f'/proc/{pid}/status') as f:
            for line in f:
                if line.startswith('VmRSS:'):
                    return int(line.split()[1])
    except Exception: pass
    return 0

def get_tree_rss(root_pid):
    all_pids = get_all_pids()
    parent = {}
    for p in all_pids:
        pp = get_ppid(p)
        if pp >= 0:
            parent[p] = pp
    tree = set()
    def collect(pid):
        tree.add(pid)
        for p, pp in parent.items():
            if pp == pid and p not in tree:
                collect(p)
    collect(root_pid)
    return sum(get_rss_kb(p) for p in tree)

def main():
    if len(sys.argv) < 3:
        sys.exit(1)
    watch_pid = int(sys.argv[1])
    peak_file = sys.argv[2]
    interval  = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    label_file = peak_file + ".label"
    peak_kb = 0
    peak_label = "unknown"

    while os.path.exists(f'/proc/{watch_pid}'):
        rss_kb = get_tree_rss(watch_pid)
        try:
            with open(label_file) as f: lbl = f.read().strip()
        except Exception: lbl = peak_label

        if rss_kb > peak_kb:
            peak_kb   = rss_kb
            peak_label = lbl
            try:
                with open(peak_file, 'w') as f:
                    f.write(f'{peak_kb}\t{peak_label}\n')
            except Exception: pass

        time.sleep(interval)

if __name__ == '__main__':
    main()
