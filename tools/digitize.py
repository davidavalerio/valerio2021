"""Read the plotted points and lines off the thesis figures (reference/thesis-figures).

Axis calibration comes from the tick marks found in each image; markers are found
as connected blobs of their color, lines by their color along each pixel column.
Results go to reference/digitized.json. Accuracy is about one marker radius in
the worst case; the script prints the calibration so it can be checked.
"""
import json
import pathlib

import numpy as np
from PIL import Image
from scipy import ndimage

ROOT = pathlib.Path(__file__).resolve().parent.parent
FIG = ROOT / "reference" / "thesis-figures"


def load(n):
    return np.asarray(Image.open(FIG / f"thesis-fig{n}.jpg").convert("RGB")).astype(int)


def frame(im):
    dark = im.sum(2) < 200
    H, W = dark.shape
    cols = [x for x in range(W) if dark[:, x].sum() > 0.45 * H]
    rows = [y for y in range(H) if dark[y, :].sum() > 0.45 * W]
    left = min(c for c in cols if c < W / 2)
    right = max(c for c in cols if c > W / 2)
    top = min(r for r in rows if r < H / 2)
    bottom = max(r for r in rows if r > H / 2)
    return left, right, top, bottom


def ticks(im, fr, axis):
    """Pixel centers of tick marks just outside the left or bottom frame line."""
    left, right, top, bottom = fr
    dark = im.sum(2) < 200
    if axis == "y":
        band = dark[top - 5:bottom + 5, left - 14:left - 5].sum(1)
        idx = np.where(band >= 5)[0] + top - 5
    else:
        band = dark[bottom + 5:bottom + 14, left - 5:right + 5].sum(0)
        idx = np.where(band >= 5)[0] + left - 5
    groups = np.split(idx, np.where(np.diff(idx) > 2)[0] + 1)
    return [float(g.mean()) for g in groups if len(g)]


def calib(pix, vals):
    a, b = np.polyfit(pix, vals, 1)
    resid = np.max(np.abs(np.polyval([a, b], pix) - np.array(vals)))
    return (lambda p: a * p + b), resid


def blobs(im, fr, rgb, tol=40, min_area=150):
    left, right, top, bottom = fr
    d = np.abs(im - np.array(rgb)).max(2) < tol
    d[:top + 4] = d[bottom - 4:] = False
    d[:, :left + 4] = d[:, right - 4:] = False
    lab, n = ndimage.label(d)
    out = []
    for i in range(1, n + 1):
        ys, xs = np.where(lab == i)
        if len(xs) >= min_area:
            out.append((float(xs.mean()), float(ys.mean()), len(xs)))
    return out


def main():
    res = {}
    # Figure 9: x ticks 0.510..0.520 by 0.002, y ticks -0.350..-0.525 by -0.025
    im = load(9)
    fr = frame(im)
    xt, yt = ticks(im, fr, "x"), ticks(im, fr, "y")
    fx, rx = calib(xt, list(np.linspace(0.510, 0.520, len(xt))))
    fy, ry = calib(yt, list(np.linspace(-0.350, -0.525, len(yt))))
    print("fig9 frame", fr, "x ticks", len(xt), "resid", rx, "y ticks", len(yt), "resid", ry)
    pts = []
    # markers: any saturated, non-grey blob of marker size
    sat = (im.max(2) - im.min(2)) > 60
    sat[:fr[2] + 4] = sat[fr[3] - 4:] = False
    sat[:, :fr[0] + 4] = sat[:, fr[1] - 4:] = False
    lab, n = ndimage.label(ndimage.binary_opening(sat, iterations=4))
    for i in range(1, n + 1):
        ys, xs = np.where(lab == i)
        h, w = np.ptp(ys) + 1, np.ptp(xs) + 1
        if 600 < len(xs) < 3000 and 0.7 < h / w < 1.4:
            col = im[ys, xs].mean(0)
            frame_ = "RU" if col[2] > col[0] else "HU"
            # bounding-box center: matplotlib places both the circle and the
            # triangle so that their bounding box is centered on the data point
            cx, cy = (xs.min() + xs.max()) / 2, (ys.min() + ys.max()) / 2
            if cx < fr[0] + 0.15 * (fr[1] - fr[0]) and cy < fr[2] + 0.15 * (fr[3] - fr[2]):
                continue  # legend markers
            pts.append({"frame": frame_, "theta": round(float(fx(cx)), 5),
                        "D17": round(float(fy(cy)), 4), "area": int(len(xs))})
    for f in ("RU", "HU"):
        sel = sorted([p for p in pts if p["frame"] == f], key=lambda p: -p["theta"])
        res.setdefault("fig9", {})[f] = sel
        print(f, [(p["theta"], p["D17"]) for p in sel])
    # Line figures: value of each straight model line at the ends of its x range.
    specs = {
        6: dict(x=(0.0, 1.0), y=(-0.25, -0.60), lines={"RU": "blue", "HU": "red"}, at=[0.0, 1.0]),
        8: dict(x=(0.0, 1.0), y=(-0.25, -0.60), lines={"RU": "blue", "HU": "red"}, at=[0.0, 1.0]),
        7: dict(x=(0.47, 0.55), y=(-0.1, -0.9), lines={"all": "green"},
                at=[0.496, 0.497, 0.509, 0.514, 0.516, 0.520, 0.525, 0.526], scan="rows"),
    }
    for n, sp in specs.items():
        im = load(n)
        fr = frame(im)
        xt, yt = ticks(im, fr, "x"), ticks(im, fr, "y")
        fx, rx = calib(xt, list(np.linspace(*sp["x"], len(xt))))
        fy, ry = calib(yt, list(np.linspace(*sp["y"], len(yt))))
        print(f"fig{n} x ticks {len(xt)} resid {rx:.1e}, y ticks {len(yt)} resid {ry:.1e}")
        r, g, b = im[..., 0], im[..., 1], im[..., 2]
        masks = {"blue": (b > r + 60) & (b > 110), "red": (r > b + 80) & (r > 120) & (g < 90),
                 "green": (g > r + 50) & (g > b + 30)}
        out = {}
        for name, color in sp["lines"].items():
            m = masks[color].copy()
            m[:fr[2] + 3] = m[fr[3] - 3:] = False
            m[:, :fr[0] + 3] = m[:, fr[1] - 3:] = False
            dashed = np.where(m.sum(1) > 0.2 * (fr[1] - fr[0]))[0]
            for yrow in dashed:
                m[max(yrow - 8, 0):yrow + 9] = False
            xs, ys = [], []
            if sp.get("scan") == "rows":  # steep line: one x per pixel row
                for y in range(fr[2] + 3, fr[3] - 3):
                    cols = np.where(m[y, :])[0]
                    if 3 <= len(cols) <= 20 and np.ptp(cols) < 24:
                        ys.append(y)
                        xs.append(cols.mean())
            else:
                for x in range(fr[0] + 3, fr[1] - 3):
                    rows = np.where(m[:, x])[0]
                    if 3 <= len(rows) <= 14 and np.ptp(rows) < 16:
                        xs.append(x)
                        ys.append(rows.mean())
            xs, ys = np.array(xs, float), np.array(ys, float)
            keep = np.ones(len(xs), bool)
            for _ in range(5):  # drop label text sharing the line color
                a, c = np.polyfit(xs[keep], ys[keep], 1)
                keep = np.abs(np.polyval([a, c], xs) - ys) < 3
            vx, vy = fx(xs[keep]), fy(ys[keep])
            slope, icpt = np.polyfit(vx, vy, 1)
            out[name] = {"slope": round(float(slope), 4),
                         "at": {str(x0): round(float(slope * x0 + icpt), 4) for x0 in sp["at"]},
                         "columns_used": int(keep.sum())}
            print(f"  {name}", out[name])
        res[f"fig{n}"] = out
    (ROOT / "reference" / "digitized.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
