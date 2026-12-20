#!/usr/bin/env python3
"""Standard-library SVG line chart from a two-column CSV (x,y header).

Usage:
  python3 scripts/plot.py --input results/table.csv \
      --output figures/chart.svg --title "..." --x-label gamma --y-label bias

Exits non-zero while the input table does not exist; never plots
placeholder data as if it were measured. Axes carry numeric tick
labels (5 ticks per axis).
"""
import argparse
import csv
import os
import sys


def svg_line_chart(points, title, x_label, y_label, width=820, height=500, y_min=None, y_max=None, annotations=()):
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    x0, x1 = min(xs), max(xs)
    y0, y1 = min(ys), max(ys)
    pad = (y1 - y0) * 0.12 or 1.0
    y0, y1 = y0 - pad, y1 + pad
    if y_min is not None:
        y0 = y_min if y_min <= min(ys) else y0
    if y_max is not None:
        y1 = y_max if y_max >= max(ys) else y1
    left, right, top, bottom = 82, 34, 58, 68
    pw, ph = width - left - right, height - top - bottom

    def px(x):
        return left + (x - x0) / (x1 - x0) * pw if x1 > x0 else left + pw / 2

    def py(y):
        return top + (y1 - y) / (y1 - y0) * ph

    polyline = " ".join(f"{px(x):.1f},{py(y):.1f}" for x, y in points)
    ticks = []
    for i in range(5):
        xv = x0 + (x1 - x0) * i / 4
        yv = y0 + (y1 - y0) * i / 4
        ticks.append(f'<line x1="{px(xv):.1f}" y1="{top+ph}" x2="{px(xv):.1f}" '
                     f'y2="{top+ph+5}" stroke="black"/>'
                     f'<text x="{px(xv):.1f}" y="{top+ph+18}" text-anchor="middle">'
                     f'{xv:.4g}</text>')
        ticks.append(f'<line x1="{left}" y1="{py(yv):.1f}" x2="{left+pw}" y2="{py(yv):.1f}" stroke="#dddddd"/>')
        ticks.append(f'<line x1="{left-5}" y1="{py(yv):.1f}" x2="{left}" '
                     f'y2="{py(yv):.1f}" stroke="black"/>'
                     f'<text x="{left-8}" y="{py(yv)+4:.1f}" text-anchor="end">'
                     f'{yv:.4g}</text>')
    return "\n".join([
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
        f'height="{height}" font-family="sans-serif" font-size="13">',
        f'<rect width="{width}" height="{height}" fill="white"/>',
        f'<text x="{width/2}" y="24" text-anchor="middle" '
        f'font-size="16" font-weight="bold">{title}</text>',
        f'<line x1="{left}" y1="{top+ph}" x2="{left+pw}" y2="{top+ph}" stroke="black"/>',
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top+ph}" stroke="black"/>',
        *ticks,
        f'<polyline fill="none" stroke="#2456a6" stroke-width="3" stroke-linejoin="round" points="{polyline}"/>',
        *[f'<circle cx="{px(x):.1f}" cy="{py(y):.1f}" r="4" fill="white" stroke="#2456a6" stroke-width="2"/>' for x,y in points],
        *[f'<line x1="{px(x):.1f}" y1="{py(y):.1f}" x2="{px(x)+dx:.1f}" y2="{py(y)+dy:.1f}" stroke="#555555"/><text x="{px(x)+dx:.1f}" y="{py(y)+dy-6:.1f}" text-anchor="middle" font-weight="bold">{label}</text>' for x,y,label,dx,dy in annotations],
        f'<text x="{left+pw/2}" y="{height-12}" text-anchor="middle">{x_label}</text>',
        f'<text x="18" y="{top+ph/2}" text-anchor="middle" '
        f'transform="rotate(-90 18 {top+ph/2})">{y_label}</text>',
        "</svg>",
        "",
    ])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--title", default="chart")
    ap.add_argument("--x-label", default="x")
    ap.add_argument("--y-label", default="y")
    ap.add_argument("--x-column", default="x")
    ap.add_argument("--y-column", default="y")
    args = ap.parse_args(argv)
    if not os.path.exists(args.input):
        print(f"input table not found: {args.input}",
              file=sys.stderr)
        return 2
    with open(args.input, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    points = [(float(r[args.x_column]), float(r[args.y_column]))
              for r in rows if r.get(args.y_column) not in (None, "")]
    if len(points) < 2:
        print("need at least two numeric points", file=sys.stderr)
        return 2
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as fh:
        fh.write(svg_line_chart(points, args.title, args.x_label, args.y_label))
    print(f"wrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
