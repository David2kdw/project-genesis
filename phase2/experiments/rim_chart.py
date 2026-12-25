"""Render the two radial profiles from the finite (R=512) calculations."""
import argparse
import csv
from pathlib import Path
from xml.sax.saxutils import escape

from .rim import OUT

GREEN = "#00655C"
RUST = "#B64B28"
STONE = "#526273"
INK = "#182F35"
RULE = "#C6CFCC"
FONT = "'Noto Sans CJK SC','Source Han Sans SC','PingFang SC','Microsoft YaHei',sans-serif"


def profile(path):
    rows = {(rule, j): [0, 0, 0.] for j in range(40) for rule in ["all", "bounded"]}
    with path.open() as handle:
        for row in csv.DictReader(handle):
            if row["radius"] != "512":
                continue
            values = rows[row["rule"], int(row["band"])]
            values[0] += int(row["n"])
            values[1] += int(row["early"])
            values[2] += float(row["p8"])*int(row["n"])
    return {key: (e/n, s/n) for key, (n, e, s) in rows.items()}


def draw(path):
    data = profile(path)
    content = [f"""<svg xmlns="http://www.w3.org/2000/svg" width="640" height="606"
 viewBox="0 0 640 606" role="img" aria-labelledby="rim-title rim-desc">
<title id="rim-title">先试者停下，又在远处开始</title>
<desc id="rim-desc">按到光源的距离分成四十段。当报告可读一百二十八光年，
先试的比例在第一批以外又有三个高峰。每个峰后，做对的机会又升高。
不限距离时，只有最初一小批肯试，后来者的成功率在四成多。</desc>
<rect width="640" height="606" fill="white"/>
<g font-family="{FONT}">"""]
    put = content.append

    def line(x, y, xx, yy, color=RULE, width=1, dash=""):
        tag = f' stroke-dasharray="{dash}"' if dash else ""
        put(f'<path d="M{x} {y}L{xx} {yy}" fill="none" stroke="{color}"'
            f' stroke-width="{width}"{tag}/>')

    def label(x, y, s, color=INK, size=18, anchor="start", weight=400):
        put(f'<text x="{x}" y="{y}" font-weight="{weight}" text-anchor="{anchor}"'
            f' font-size="{size}" fill="{color}">{escape(s)}</text>')

    x0, dx, a, b = 64, 13.6, 230, 531
    right = x0+40*dx
    label(14, 28, "先试的比例", RUST, 21, weight=700)
    label(right, 28, "报告能传 128 光年", STONE, anchor="end")
    label(14, 276, "做对的机会", INK, 21, weight=700)
    line(248, 269, 278, 269, GREEN, 3.5)
    label(288, 276, "128 光年", GREEN)
    line(421, 269, 455, 269, STONE, 3, "7 5")
    label(465, 276, "不限距离", STONE)
    for y0, scale, marks in [(a, 266, (60, 40, 20, 0)), (b, 215, (100, 75, 50, 25, 0))]:
        for v in marks:
            y = round(y0-v*scale/100, 2)
            line(x0, y, right, y, RULE if v else STONE, 1.1)
            label(x0-9, y+6, f"{v}%", STONE, 17, "end")
        for j in (10, 20, 30):
            x = x0+j*dx
            line(x, y0-marks[0]*scale/100, x, y0, "#8E9E99", 1.2, "4 4")
    for j in range(40):
        e, p = data["bounded", j]
        height = 266*e
        put(f'<rect x="{x0+dx*j+1:.2f}" y="{a-height:.2f}" width="{dx-2:.2f}"'
            f' height="{height:.2f}" fill="{RUST}"><title>{12.8*j:g} 至 {12.8*(j+1):g} 光年'
            f'　先试 {100*e:.2f}%　做对 {100*p:.2f}%</title></rect>')
    for j in (11, 22, 33):
        v = data["bounded", j][0]
        label(x0+dx*(j+.5), a-266*v-12, f"{100*v:.1f}%", RUST, 17, "middle", 700)
    for rule, color, width, dashed in (("all", STONE, 3, ' stroke-dasharray="7 5"'),
                                        ("bounded", GREEN, 3.5, "")):
        pts = " ".join(f'{x0+dx*(j+.5):.2f},{b-215*data[rule, j][1]:.2f}'
                       for j in range(40))
        put(f'<polyline points="{pts}" fill="none" stroke="{color}"'
            f' stroke-linejoin="round" stroke-width="{width}"{dashed}/>')
    for j in range(5):
        label(x0+j*10*dx, 558, str(128*j), INK, 18, "middle")
    label((x0+right)/2, 594, "离光源的距离（光年）", STONE, 18, "middle")
    put("</g>\n</svg>\n")
    return "\n".join(content)


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--out", type=Path, default=OUT, help="folder containing rings.csv")
    folder = arg.parse_args().out
    (folder/"rim.svg").write_text(draw(folder/"rings.csv"))
