"""图 1 黑白正投影示意图。Python + ReportLab，使用 Windows 宋体与 Times New Roman。
在 plots 目录运行 python make_model.py，也可指定输出路径 python make_model.py model.pdf。
"""
from math import hypot, sqrt
from pathlib import Path
import sys
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


def draw(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    for family, name in [('Song', 'simsun.ttc'), ('Roman', 'times.ttf'), ('It', 'timesi.ttf')]:
        pdfmetrics.registerFont(TTFont(family, str(Path('C:/Windows/Fonts')/name), subfontIndex=0))
    c = Canvas(str(path), pagesize=(470, 166), invariant=1, initialFontName='Roman')
    c.setTitle('图 1  双圆线圈与两种取样区域')
    c.setLineCap(0)
    c.setLineJoin(1)

    def line(x, y, u, v, width=.5, gray=0, dash=()):
        c.setStrokeGray(gray)
        c.setLineWidth(width)
        c.setDash(dash)
        c.line(x, y, u, v)

    def text(x, y, s, family='It', size=11):
        c.setFillGray(0)
        c.setFont(family, size)
        c.drawCentredString(x, y, s)

    def two_l(x, y):
        text(x-3.0, y, '2', 'Roman')
        text(x+2.9, y, 'L')

    def head(x, y, dx, dy, length=5.2, halfwidth=1.13):
        h = hypot(dx, dy)
        a, b = dx/h, dy/h
        px, py = x-length*a, y-length*b
        tip = c.beginPath()
        tip.moveTo(x, y)
        tip.lineTo(px-halfwidth*b, py+halfwidth*a)
        tip.lineTo(px+halfwidth*b, py-halfwidth*a)
        tip.close()
        c.setFillGray(0)
        c.drawPath(tip, stroke=0, fill=1)

    def dimension(x, y, u, v):
        line(x, y, u, v)
        head(x, y, x-u, y-v)
        head(u, v, u-x, v-y)

    def coil(z, y, a, b):
        # 细点画线过环心。远侧为虚线，近侧为实线。
        line(z, y-b-3, z, y+b+3, .4, .34, (6, 1.8, 1, 1.8))
        c.setLineWidth(.88)
        c.setStrokeGray(.10)
        c.setDash((3.25, 2.15))
        c.arc(z-a, y-b, z+a, y+b, 90, 180)
        c.setLineWidth(1.26)
        c.setStrokeGray(0)
        c.setDash(())
        c.arc(z-a, y-b, z+a, y+b, -90, 180)
        # 两环电流方向一致，箭头沿近侧曲线向下。
        h = 12.0
        x_tip = z+a*sqrt(1-((h-4)/b)**2)
        x_base = z+a*sqrt(1-((h+4)/b)**2)
        head(x_tip, y+h-4, x_tip-x_base, -8, 8, 2.42)
        text(x_tip+6.5, y+h-3.1, 'I', size=10.8)

    def origin(x, y):
        c.setStrokeGray(1)
        c.setLineWidth(.8)
        c.setFillGray(0)
        c.circle(x, y, 1.82, fill=1, stroke=1)

    def rod(x, y, length):
        c.setFillGray(.16)
        c.rect(x-length, y-2.15, 2*length, 4.3, stroke=0, fill=1)
        for u in (x-length, x+length):
            line(u, y+4, u, y+22, .45)
        dimension(x-length, y+18.5, x+length, y+18.5)
        two_l(x, y+22)
        origin(x, y)
        text(x, y-14, 'O', size=10.5)

    def disk(x, y, length, ratio):
        # 只给取样面加 45° 剖面线，不用颜色编码。
        a = length*ratio
        c.saveState()
        face = c.beginPath()
        face.ellipse(x-a, y-length, 2*a, 2*length)
        c.setFillGray(1)
        c.drawPath(face, stroke=0, fill=1)
        c.clipPath(face, stroke=0)
        for i in range(-40, 41, 4):
            line(x-a, y+i-a, x+a, y+i+a, .48, .17)
        line(x-a, y, x+a, y, .46, .1, (2.2, 1.4))
        c.restoreState()
        c.setStrokeGray(0)
        c.setDash(())
        c.setLineWidth(.96)
        c.ellipse(x-a, y-length, x+a, y+length, stroke=1, fill=0)
        for v in (y-length, y+length):
            line(x+2, v, x+22.5, v, .45)
        dimension(x+19.5, y-length, x+19.5, y+length)
        two_l(x+28.5, y+4.5)
        origin(x, y)
        text(x-15.5, y-11, 'O', size=10.5)

    # 位置单位为 pt。两个分图共用几何参数。L 为棒半长或圆片半径。
    y, half_gap, a, b, length = 84., 57., 15.8, 51., 26.
    for index, x in enumerate((116., 354.)):
        title = ('轴向细棒', '中面薄圆片')[index]
        width = pdfmetrics.stringWidth(title, 'Song', 10)
        text(x-width/2-3, 151, ('(a)', '(b)')[index], 'Roman', 10.3)
        text(x+8, 151.1, title, 'Song', 10)
        left, right = x-half_gap, x+half_gap
        line(x-98, y, x+98, y, .57, .05, (9, 2.15, 1.3, 2.15))
        head(x+99, y, 1, 0, 6.7, 1.62)
        text(x+105, y-2.7, 'z')
        for z in (left, right):
            coil(z, y, a, b)
            line(z, y-b-4, z, 7, .45)
        line(left-32, y+b, left-2, y+b, .45)
        line(left-33, y, left-25, y, .57, .05)
        dimension(left-29, y, left-29, y+b)
        text(left-36, y+b/2-3.5, 'R')
        dimension(left, 10, right, 10)
        text(x, 13.5, 'd')
        if index == 0:
            rod(x, y, length)
        else:
            disk(x, y, length, a/b)
    c.save()


if __name__ == '__main__':
    root = Path(__file__).resolve().parent
    dest = root.parent/'figures' if root.name == 'plots' else root
    draw(Path(sys.argv[1]) if len(sys.argv) > 1 else dest/'model.pdf')
