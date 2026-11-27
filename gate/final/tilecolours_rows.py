# Item 3a, ED6c: tiles paired row by row through the row labels. For each label of the panel (a gene or
# "Signature"), the composite's same word near its placed position gives that row's vertical offset;
# the row's tiles are paired at that offset (horizontal placement as located). Fills compared as in
# tilecolours.py.   python3 -I tilecolours_rows.py <panel.pdf> <panel.svg> <composite.pdf> <composite.svg> <scale> <dx> <dy>
import re, sys, subprocess, os
sys.path.insert(0, os.path.dirname(os.path.abspath(sys.argv[0])))
from importlib import util
spec = util.spec_from_file_location("tc", os.path.join(os.path.dirname(os.path.abspath(sys.argv[0])), "tilecolours_lib.py")); tc = util.module_from_spec(spec); spec.loader.exec_module(tc)
ppdf, psvg, cpdf, csvg, s, dx, dy = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5]), float(sys.argv[6]), float(sys.argv[7])
def words(pdf):
    out = subprocess.run(["pdftotext", "-bbox", pdf, "-"], capture_output=True, text=True).stdout
    return [(m.group(5), float(m.group(1)), float(m.group(2)), float(m.group(3)), float(m.group(4))) for m in
            re.finditer(r'<word xMin="([0-9.]+)" yMin="([0-9.]+)" xMax="([0-9.]+)" yMax="([0-9.]+)">([^<]*)</word>', out)]
LAB = ["BAX", "BAK1", "BOK", "BID", "BBC3", "BCL2L11", "BAD", "PMAIP1", "BMF", "BIK", "MCL1", "BCL2L2", "BCL2A1", "BCL2", "BCL2L1", "Signature"]
pw = [w for w in words(ppdf) if w[0] in LAB]; cw = [w for w in words(cpdf) if w[0] in LAB]
T = tc.tiles(psvg); C = tc.tiles(csvg)
pairs = []; rows = 0
for lab, x0, y0, x1, y1 in pw:
    yc_p = (y0 + y1) / 2
    cand = [w for w in cw if w[0] == lab and abs(w[1] - (s * x0 + dx)) < 3 and abs((w[2] + w[4]) / 2 - (s * yc_p + dy)) < 60]
    if not cand: print("  no composite label for", lab); continue
    c = min(cand, key=lambda w: abs((w[2] + w[4]) / 2 - (s * yc_p + dy)))
    ddy = (c[2] + c[4]) / 2 - s * yc_p              # this row's offset
    row = [(bb, col) for bb, col in T if bb[1] <= yc_p <= bb[3]]
    rows += 1
    for (a, b, cc, d), col in row:
        bb = (s * a + dx, s * b + ddy, s * cc + dx, s * d + ddy)
        hit = [ccol for cb, ccol in C if all(abs(cb[k] - bb[k]) <= 0.6 for k in range(4))]
        if hit: pairs.append((tc.signed(col), tc.signed(hit[0]), lab))
a = [p[0] for p in pairs]; b = [p[1] for p in pairs]
bad = [p for p in pairs if (abs(p[0]) > 0.15 or abs(p[1]) > 0.15) and (p[0] > 0) != (p[1] > 0)]
print("rows %d; tiles paired %d of %d; Spearman of the signed intensities %.4f; sign differs where coloured: %d" % (rows, len(pairs), len(T), tc.spearman(a, b), len(bad)))
for p in bad[:8]: print("  %s: %.2f vs %.2f" % (p[2], p[0], p[1]))
