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
pan, comp = sys.argv[1], sys.argv[2]
args = [float(v) for v in sys.argv[3:]]
TOL = 0.5
places = [args[i:i + 3] for i in range(0, len(args) - len(args) % 3, 3)]   # one or more (scale, dx, dy): a panel moved in parts
T = tiles(pan); C = tiles(comp)
P = [((places[0][0] * a + places[0][1], places[0][0] * b + places[0][2], places[0][0] * c + places[0][1], places[0][0] * d + places[0][2]), col) for (a, b, c, d), col in T]
pairs = []
for (a, b, c, d), col in T:
    hit = None
    for s, dx, dy in places:
        bb = (s * a + dx, s * b + dy, s * c + dx, s * d + dy)
        for cb, ccol in C:
            if all(abs(cb[k] - bb[k]) <= TOL for k in range(4)): hit = (signed(col), signed(ccol), bb); break
        if hit: break
    if hit: pairs.append(hit)
a = [p[0] for p in pairs]; b = [p[1] for p in pairs]
bad = [p for p in pairs if (abs(p[0]) > 0.15 or abs(p[1]) > 0.15) and (p[0] > 0) != (p[1] > 0)]
print("tiles in the panel %d, paired %d; Spearman of the signed intensities %.4f; sign differs where coloured: %d" % (len(P), len(pairs), spearman(a, b) if len(pairs) > 2 else float("nan"), len(bad)))
for p in bad[:10]: print("  %.2f vs %.2f at %.1f,%.1f" % (p[0], p[1], p[2][0], p[2][1]))
