# Item 3a/3b: absolute coordinates (pt, origin top left) of the path points of an SVG written by
# pdftocairo, inside a box; prints one line per path: stroke/fill colour, and the points.
#   python3 -I svg_segments.py <svg> <x0> <x1> <y0> <y1>
import re, sys
svg, x0, x1, y0, y1 = sys.argv[1], *map(float, sys.argv[2:6])
txt = open(svg, encoding="utf-8").read()
for m in re.finditer(r'<path ([^>]*)/>', txt):
    a = m.group(1)
    d = re.search(r' d="([^"]*)"', a)
    if not d: continue
    t = re.search(r'transform="matrix\(([^)]*)\)"', a)
    M = [float(v) for v in t.group(1).split(",")] if t else [1, 0, 0, 1, 0, 0]
    nums = re.findall(r'[-0-9.e]+', re.sub(r'[MLCZ]', ' ', d.group(1)))
    pts = [(float(nums[i]), float(nums[i + 1])) for i in range(0, len(nums) - 1, 2)]
    P = [(M[0] * x + M[2] * y + M[4], M[1] * x + M[3] * y + M[5]) for x, y in pts]
    if not P or not all(x0 <= X <= x1 and y0 <= Y <= y1 for X, Y in P): continue
    col = re.search(r'(stroke|fill)="(rgb\([^)]*\))"', a)
    kind = "C" if "C" in d.group(1) else "L"
    print(kind, col.group(1) + "=" + col.group(2) if col else "-", " ".join("%.3f,%.3f" % p for p in P))
