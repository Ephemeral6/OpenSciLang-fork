"""Read Fig. 5 vector paths from the published PDF (page 5, index 4).
Usage: python -I extract_fig5.py isprs-annals-IV-2-W5-601-2019.pdf
Needs PyMuPDF. Prints red-filled star bounding boxes and the red line endpoints
in PDF points; check_bohai.py hardcodes these numbers."""
import sys
import pymupdf

page = pymupdf.open(sys.argv[1])[4]
for d in page.get_drawings():
    c, f = d.get("color"), d.get("fill")
    if f and f[0] > 0.5 and f[1] < 0.5:
        r = d["rect"]
        print("star", round(r.x0, 3), round(r.y0, 3), round(r.x1, 3), round(r.y1, 3))
    elif c and c[0] > 0.5 and c[1] < 0.5 and f is None:
        pts = [p for it in d["items"] if it[0] == "l" for p in it[1:]]
        xs = sorted(pts, key=lambda p: p.x)
        print("line", round(xs[0].x, 3), round(xs[0].y, 3), round(xs[-1].x, 3), round(xs[-1].y, 3))
    elif c == (0.0, 0.0, 0.0) and d["rect"].width < 0.01 and d["rect"].height > 90:
        print("vgrid", round(d["rect"].x0, 3), round(d["rect"].y0, 3), round(d["rect"].y1, 3))
