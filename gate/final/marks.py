# Item 3a: how many of a panel's drawn marks (SVG paths: lines, markers, bars, tiles) appear unchanged
# in shape and place in the composite, once the panel is placed at the located offset and scale.
# A mark matches when a composite path's bounding box equals the placed mark's within TOL pt on all
# four sides (colour not compared: the composites were restyled). Prints matched / total and lists
# up to 15 unmatched marks.   python3 -I marks.py <panel.svg> <composite.svg> <scale> <dx> <dy> [tol]
import re, sys
def paths(svg):
    txt = open(svg, encoding="utf-8").read()
    txt = re.sub(r'<defs>.*?</defs>', '', txt, flags=re.S)   # glyph outlines and clip definitions are not marks
    out = []
    for m in re.finditer(r'<path ([^>]*)/>', txt):
        a = m.group(1); d = re.search(r' d="([^"]*)"', a)
        if not d: continue
        t = re.search(r'transform="matrix\(([^)]*)\)"', a)
        M = [float(v) for v in t.group(1).split(",")] if t else [1, 0, 0, 1, 0, 0]
        for sub in re.split(r'(?=M)', d.group(1)):          # a compound path: one mark per subpath
            nums = re.findall(r'-?[0-9.]+(?:e-?[0-9]+)?', re.sub(r'[MLCZ]', ' ', sub))
            if len(nums) < 4: continue
            pts = [(float(nums[i]), float(nums[i + 1])) for i in range(0, len(nums) - 1, 2)]
            P = [(M[0] * x + M[2] * y + M[4], M[1] * x + M[3] * y + M[5]) for x, y in pts]
            xs = [p[0] for p in P]; ys = [p[1] for p in P]
            if max(xs) - min(xs) < 1e-6 and max(ys) - min(ys) < 1e-6: continue   # a closing point, not a mark
            out.append((min(xs), min(ys), max(xs), max(ys)))
    return out
pan, comp, s, dx, dy = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
TOL = float(sys.argv[6]) if len(sys.argv) > 6 else 0.3
P0 = paths(pan); C0 = paths(comp)
# placement from the graphics, part by part (a composite may move the parts of a panel separately):
# every pair of a remaining panel path at least 5 pt long and a composite path near its text-based place,
# with a length within 5%, votes for (scale, dx, dy); the mode places a part; its marks are matched and
# set aside, and the rest vote again, up to three parts.
grid = {}
for i, c in enumerate(C0):
    grid.setdefault((round(c[0]), round(c[1])), []).append(i)
def found(p):
    small = p[2] - p[0] < 4 and p[3] - p[1] < 4          # a marker: matched by its centre, any size up to 6 pt
    cx, cy = (p[0] + p[2]) / 2, (p[1] + p[3]) / 2
    for gx in range(round(p[0]) - 3, round(p[0]) + 4):
        for gy in range(round(p[1]) - 3, round(p[1]) + 4):
            for i in grid.get((gx, gy), []):
                c = C0[i]
                if small:
                    if c[2] - c[0] < 6 and c[3] - c[1] < 6 and abs((c[0] + c[2]) / 2 - cx) <= TOL and abs((c[1] + c[3]) / 2 - cy) <= TOL: return True
                elif all(abs(c[k] - p[k]) <= TOL for k in range(4)): return True
    return False
Wp = max(p[2] for p in P0) - min(p[0] for p in P0); Hp = max(p[3] for p in P0) - min(p[1] for p in P0)
rest = [p for p in P0 if not (p[2] - p[0] > 0.95 * Wp and p[3] - p[1] > 0.95 * Hp)]
total = len(rest); matched = 0; parts = []
for part in range(3):
    votes = {}
    for a, b, c, d in rest:
        w, h = c - a, d - b
        if max(w, h) < 5: continue
        for A, B, Cc, D in C0:
            if abs(A - (s * a + dx)) > 40 or abs(B - (s * b + dy)) > 40: continue
            W_, H_ = Cc - A, D - B
            if w >= h:
                if W_ <= 0 or not (0.95 < W_ / (s * w) < 1.05): continue
                sc = W_ / w
            else:
                if H_ <= 0 or not (0.95 < H_ / (s * h) < 1.05): continue
                sc = H_ / h
            key = (round(sc, 3), round(A - sc * a, 1), round(B - sc * b, 1))
            votes[key] = votes.get(key, 0) + 1
    if not votes: break
    (ps, pdx, pdy), nv = max(votes.items(), key=lambda kv: kv[1])
    if nv < 3: break
    placed = [(ps * a + pdx, ps * b + pdy, ps * c + pdx, ps * d + pdy) for a, b, c, d in rest]
    hit = [found(q) for q in placed]
    n = sum(hit)
    if n < 3: break
    parts.append((ps, pdx, pdy, nv, n)); matched += n
    rest = [p for p, h in zip(rest, hit) if not h]
for ps, pdx, pdy, nv, n in parts:
    print("part: scale %.3f dx %.1f dy %.1f (%d votes): %d marks" % (ps, pdx, pdy, nv, n))
print("matched %d of %d marks (tolerance %.2f pt) in %d part(s)" % (matched, total, TOL, len(parts)))
ps, pdx, pdy = (parts[0][0], parts[0][1], parts[0][2]) if parts else (s, dx, dy)
miss = [(ps * a + pdx, ps * b + pdy, ps * c + pdx, ps * d + pdy) for a, b, c, d in rest]
for p in miss[:15]: print("  unmatched %.2f,%.2f - %.2f,%.2f" % p)
