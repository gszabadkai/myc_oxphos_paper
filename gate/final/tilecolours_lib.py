# Item 3a: for a heatmap restyled in the composite, each tile of the panel paired with the composite's
# tile at the same place (the located placement; bounding boxes within TOL pt), and the two fills
# compared as signed intensities: + for green-dominant fills, - otherwise, magnitude 1 - lightness.
# Prints the number of tiles paired, the Spearman correlation of the two intensities, and the tiles
# whose sign differs where either is clearly coloured (|intensity| > 0.15).
#   python3 -I tilecolours.py <panel.svg> <composite.svg> <scale> <dx> <dy> [<scale> <dx> <dy> ...]
import re, sys
def tiles(svg):
    txt = re.sub(r'<defs>.*?</defs>', '', open(svg, encoding="utf-8").read(), flags=re.S)
    out = []
    for m in re.finditer(r'<path ([^>]*)/>', txt):
        a = m.group(1); f = re.search(r'fill="rgb\(([0-9.]+)%, ?([0-9.]+)%, ?([0-9.]+)%\)"', a); d = re.search(r' d="([^"]*)"', a)
        if not f or not d: continue
        t = re.search(r'transform="matrix\(([^)]*)\)"', a)
        M = [float(v) for v in t.group(1).split(",")] if t else [1, 0, 0, 1, 0, 0]
        nums = re.findall(r'-?[0-9.]+(?:e-?[0-9]+)?', re.sub(r'[MLCZ]', ' ', d.group(1)))
        pts = [(float(nums[i]), float(nums[i + 1])) for i in range(0, len(nums) - 1, 2)]
        P = [(M[0] * x + M[2] * y + M[4], M[1] * x + M[3] * y + M[5]) for x, y in pts]
        xs = [p[0] for p in P]; ys = [p[1] for p in P]; w = max(xs) - min(xs); h = max(ys) - min(ys)
        if 3 <= w <= 60 and 3 <= h <= 60: out.append(((min(xs), min(ys), max(xs), max(ys)), tuple(float(v) / 100 for v in f.groups())))
    return out
def signed(c):
    r, g, b = c; L = (r + g + b) / 3
    return (1 if g > max(r, b) + 0.02 else -1) * (1 - L)
def rank(v):
    o = sorted(range(len(v)), key=lambda i: v[i]); r = [0] * len(v)
    for k, i in enumerate(o): r[i] = k
    return r
def spearman(a, b):
    ra, rb = rank(a), rank(b); n = len(a); ma = sum(ra) / n; mb = sum(rb) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb)); den = (sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb)) ** 0.5
    return num / den if den else float("nan")
