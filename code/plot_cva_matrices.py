"""Draw management applications and exposure factors across the eight CVAs."""

import argparse
import csv
import math
import os
from dataclasses import dataclass, replace
from itertools import combinations
from pathlib import Path

import numpy as np
import pdfplumber
import pypdfium2 as pdfium
from PIL import Image
from pypdf import PdfReader
from reportlab.lib.colors import HexColor
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data' / 'matrices'
FIG = ROOT / 'figures'
RES = ROOT / 'results'
FONT = 'MatrixArial'
PT = 7
INK, FULL, EMPTY, GRID, FRAME = '#171717', '#333333', '#FFFFFF', '#BABABA', '#545454'


@dataclass(frozen=True)
class Spec:
    id: str
    stem: str
    csv: str
    counts: tuple
    rows: int
    title: str


SPECS = (
    Spec('Figure1', 'Figure1_cva_management_applications', 'Figure1_potential_applications.csv',
         (8, 8, 7, 6, 5, 4, 2, 1), 14,
         'Potential uses of climate vulnerability assessments in fisheries management.'),
    Spec('FigureS1', 'Extended_Data_Figure_3_cva_exposure_factors', 'FigureS1_exposure_factors.csv',
         (14, 12, 12, 12, 9, 8, 8, 7), 28,
         'Exposure factors used in U.S. marine climate vulnerability assessments.'),
)
FIGURE1_V2 = replace(SPECS[0], id='Figure1_v2', rows=13)


def width(s, f=FONT, size=PT):
    return pdfmetrics.stringWidth(s, f, size)


def write_csv(path, rows):
    with path.open('w', newline='', encoding='utf-8') as out:
        w = csv.DictWriter(out, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def matrices(s):
    if s == FIGURE1_V2:
        axis, regions, labels, cells = matrices(SPECS[0])
        keep = labels.index('Guide management actions')
        drop = labels.index('Inform management decisions')
        cells[keep] |= cells[drop]
        labels.pop(drop)
        cells = np.delete(cells, drop, axis=0)
        order = np.argsort(cells.sum(1), kind='stable')
        assert cells.shape == (s.rows, len(regions)) and tuple(cells.sum(0)) == s.counts
        return axis, regions, [labels[i] for i in order], cells[order]
    with (DATA / s.csv).open(newline='', encoding='utf-8') as inp:
        (axis, *regions), *rows = csv.reader(inp)
    labels = [r[0] for r in rows]
    cells = np.array([r[1:] for r in rows], dtype=int)
    assert cells.shape == (s.rows, 8) and len(set(regions)) == 8 and len(set(labels)) == s.rows
    assert np.isin(cells, [0, 1]).all() and tuple(cells.sum(0)) == s.counts
    assert (np.diff(cells.sum(1)) >= 0).all()
    return axis, regions, labels, cells


def read_tiles(pixels, spec, rect, ref_size):
    # Four interior patches plus the centre guard against one-pixel sampling errors.
    im = Image.new('RGBA', pixels.size, 'white')
    im.alpha_composite(pixels.convert('RGBA'))
    grey = np.asarray(im.convert('L'))
    w, h = ref_size
    l, t, r, b = rect
    data = np.zeros((spec.rows, 8), dtype=int)
    for j, i in np.ndindex(data.shape):
        states = set()
        for dx, dy in ((.5,.5), (.3,.3), (.7,.3), (.3,.7), (.7,.7)):
            x = round((l + (i+dx)*(r-l)/8) * im.width/w)
            y = round((t + (j+dy)*(b-t)/spec.rows) * im.height/h)
            patch = grey[y-1:y+2, x-1:x+2]
            if patch.max() < 100:
                states.add(1)
            elif patch.min() > 220:
                states.add(0)
            else:
                raise ValueError(f'Ambiguous {spec.id} cell at row {j+1}, column {i+1}')
        assert len(states) == 1
        data[j,i] = states.pop()
    return data


def wrap_label(s, limit):
    if width(s) <= limit:
        return [s]
    preferred = {'Identify habitats or life stages requiring protection':
                 ('Identify habitats or life stages', 'requiring protection')}
    if s in preferred and max(map(width, preferred[s])) <= limit:
        return list(preferred[s])
    words = s.split()
    choices = [(' '.join(words[:i]), ' '.join(words[i:])) for i in range(1,len(words))]
    valid = [pair for pair in choices if max(map(width, pair)) <= limit]
    if not valid:
        raise ValueError('Two-line label does not fit: '+s)
    return list(min(valid, key=lambda p: abs(width(p[0])-width(p[1]))))


@dataclass
class Label:
    text: str
    x: float
    y: float
    angle: float = 0
    align: str = 'center'

    def offsets(self):
        lo, hi = pdfmetrics.getAscentDescent(FONT, PT)[::-1]
        w = width(self.text)
        return {'left':0, 'center':-w/2, 'right':-w}[self.align], -(hi+lo)/2, (hi-lo)/2

    def polygon(self):
        left, _, h = self.offsets()
        r = math.radians(self.angle)
        return np.array([(self.x+x*math.cos(r)-y*math.sin(r), self.y+x*math.sin(r)+y*math.cos(r))
                         for x,y in ((left,-h),(left+width(self.text),-h),(left+width(self.text),h),(left,h))])

    def draw(self, c):
        c.saveState()
        c.translate(self.x, self.y)
        c.rotate(self.angle)
        c.setFillColor(HexColor(INK))
        c.setFont(FONT, PT)
        left, baseline, _ = self.offsets()
        c.drawString(left, baseline, self.text)
        c.restoreState()


def apart(a, b, gap=.15*mm):
    for poly in (a,b):
        for dx,dy in np.diff(poly[:3],axis=0):
            norm = np.array([-dy,dx])/math.hypot(dx,dy)
            aa, bb = a @ norm, b @ norm
            if max(bb.min()-aa.max(), aa.min()-bb.max()) >= gap:
                return True
    return False


def layout(s, data, wmm):
    axis, regions, names, cells = data
    limit = (43 if s.id == 'FigureS1' else 51)*mm
    rows = [wrap_label(name, limit) for name in names]
    asc, desc = pdfmetrics.getAscentDescent(FONT,PT)
    font_h = asc-desc
    w = wmm*mm
    right = w - 2.1*mm
    left = 2.1*mm + font_h + 1.3*mm + max(width(line) for row in rows for line in row) + 1.9*mm
    pitch = 2.72*mm
    rh = max(3.15*mm, font_h + (max(map(len, rows))-1)*pitch + .70*mm)
    top, cw = len(rows)*rh, (right-left)/len(regions)
    labels = [Label(axis, 2.1*mm+font_h/2, top/2, 90)]
    for j, row in enumerate(rows):
        for k, line in enumerate(row):
            labels.append(Label(line,left-1.9*mm,top-(j+.5)*rh+((len(row)-1)/2-k)*pitch,align='right'))
    xticks = [Label(r, left+(i+.5)*cw, -2.15*mm, 45, 'right') for i,r in enumerate(regions)]
    labels += xticks
    lowest = min(a.polygon()[:,1].min() for a in xticks)
    centre = (left+right)/2
    labels.append(Label('Region',centre,lowest-1.2*mm-font_h/2))
    bottom = min(l.polygon()[:,1].min() for l in labels)
    offset = -bottom+2.1*mm
    h = math.ceil((top+offset+2.1*mm)/mm*10)/10*mm
    panel = np.array([(left,0),(right,0),(right,top),(left,top)])
    all_shapes = [(l.text,l.polygon()) for l in labels] + [('matrix',panel)]
    for (name,a),(other,b) in combinations(all_shapes,2):
        assert apart(a,b), f'{s.id}/{wmm}: {name} overlaps {other}'
    for name,p in all_shapes:
        assert p[:,0].min()>1.5*mm and p[:,0].max()<w-1.5*mm
        assert p[:,1].min()+offset>1.5*mm and p[:,1].max()+offset<h-1.5*mm
    assert h/mm <= 170
    return dict(w=w,h=h,offset=offset,left=left,right=right,top=top,cw=cw,rh=rh,
                labels=labels,cells=cells)


def paint(c, g):
    left,right,top,cw,rh = (g[k] for k in ('left','right','top','cw','rh'))
    c.saveState()
    c.translate(0,g['offset'])
    c.setFillColor(HexColor(EMPTY))
    c.rect(left,0,right-left,top,fill=1,stroke=0)
    c.setFillColor(HexColor(FULL))
    for j,i in zip(*np.nonzero(g['cells'])):
        c.rect(left+i*cw,top-(j+1)*rh,cw,rh,fill=1,stroke=0)
    c.setStrokeColor(HexColor(GRID))
    c.setLineWidth(.30)
    for i in range(1,g['cells'].shape[1]):
        c.line(left+i*cw,0,left+i*cw,top)
    for j in range(1,g['cells'].shape[0]):
        c.line(left,j*rh,right,j*rh)
    c.setStrokeColor(HexColor(FRAME))
    c.setLineWidth(.45)
    c.rect(left,0,right-left,top,fill=0)
    for j in range(g['cells'].shape[0]):
        y=top-(j+.5)*rh
        c.line(left-.7*mm,y,left,y)
    for i in range(g['cells'].shape[1]):
        x=left+(i+.5)*cw
        c.line(x,-.7*mm,x,0)
    for label in g['labels']:
        label.draw(c)
    c.restoreState()


def vector(s, g, filename):
    dims = (g['w'],g['h'])
    c = Canvas(str(filename), pagesize=dims, pageCompression=1, invariant=1, initialFontName=FONT)
    c.setTitle(s.title)
    paint(c,g)
    c.showPage()
    c.save()
    with pdfplumber.open(filename) as p:
        assert len(p.pages)==1 and not p.pages[0].images
        chars = p.pages[0].chars
        assert all('Arial' in char['fontname'] for char in chars)
        # Only the background, occupied cells and outer frame are rectangles.
        assert len(p.pages[0].rects)==g['cells'].sum()+2
        assert len(chars) == sum(len(lbl.text) for lbl in g['labels'])
        assert max(abs(char['size']-PT) for char in chars if char['upright'] and
                   abs(char['matrix'][1]) < .0001) < .01
    fonts = PdfReader(filename).pages[0]['/Resources']['/Font'].get_object().values()
    assert all('/FontFile2' in f.get_object()['/FontDescriptor'].get_object() for f in fonts)


def render(pdf, dpi):
    with pdfium.PdfDocument(str(pdf)) as file:
        page = file[0]
        try:
            bmp = page.render(scale=dpi/72)
            try:
                return bmp.to_pil().convert('RGB')
            finally:
                bmp.close()
        finally:
            page.close()


def export_matrix(s, g, pdf):
    vector(s,g,pdf)
    im = render(pdf,600)
    rect=(g['left'],g['h']-g['offset']-g['top'],g['right'],g['h']-g['offset'])
    assert np.array_equal(read_tiles(im,s,rect,(g['w'],g['h'])),g['cells'])
    ink=im.convert('L').point(lambda n: 255 if n<180 else 0).getbbox()
    margins=np.array([ink[0],ink[1],im.width-ink[2],im.height-ink[3]])*25.4/600
    assert min(margins)>=1.5 and max(margins)<=3.0, margins
    tiff,png=pdf.with_suffix('.tiff'),pdf.with_suffix('.png')
    im.save(tiff,compression='tiff_lzw',dpi=(600,600))
    im.save(png,dpi=(600,600),optimize=True)
    with Image.open(tiff) as t, Image.open(png) as p:
        assert t.mode==p.mode=='RGB' and t.tag_v2[259]==5
        assert t.tag_v2[296]==2 and tuple(float(t.tag_v2[x]) for x in (282,283))==(600,600)
        assert all(abs(v-600)<.01 for v in p.info['dpi'])
        assert np.array_equal(np.asarray(t),np.asarray(p)) and np.array_equal(np.asarray(t),np.asarray(im))
    return dict(figure=s.id, file=pdf.name, width_mm=round(g['w']/mm,2),height_mm=round(g['h']/mm,2),
                typeface='Arial (embedded TrueType)', label_pt=PT, vector_images=0,
                row_height_mm=round(g['rh']/mm,2), in_plot_legend=False,
                regions=8,items=s.rows,dark_cells=int(g['cells'].sum()),cell_mismatches=0,label_overlaps=0,
                left_mm=round(margins[0],2),top_mm=round(margins[1],2),
                right_mm=round(margins[2],2),bottom_mm=round(margins[3],2),
                raster_master=f'{im.width} x {im.height}, RGB, 600 dpi, TIFF/LZW and PNG')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--figure1-v2-only', action='store_true')
    v2_only = parser.parse_args().figure1_v2_only
    fonts = next((p for p in (Path(os.environ.get('CVA_ARIAL_DIR', '.')),
                              Path('/System/Library/Fonts/Supplemental'),
                              Path('/usr/share/fonts/truetype/msttcorefonts'),
                              Path(os.environ.get('WINDIR', 'C:/Windows'))/'Fonts')
                  if p.is_dir() and any(t.name.lower() == 'arial.ttf' for t in p.iterdir())), None)
    if fonts is None:
        raise SystemExit('Set CVA_ARIAL_DIR to a directory containing the licensed Arial fonts.')
    names = {p.name.lower(): p for p in fonts.iterdir()}
    pdfmetrics.registerFont(TTFont(FONT,str(names['arial.ttf'])))
    for folder in (FIG, RES/'plot_data'):
        folder.mkdir(parents=True,exist_ok=True)
    layout_rows, tiles = [], []
    for s in ((FIGURE1_V2,) if v2_only else (*SPECS, FIGURE1_V2)):
        data = matrices(s)
        _, regions, labels, cells = data
        records = [dict(figure=s.id, item=labels[j], region=regions[i], included=int(cells[j, i]))
                   for j, i in np.ndindex(cells.shape)]
        if s == FIGURE1_V2:
            write_csv(RES/'plot_data'/'Figure1_v2_matrix_cells.csv', records)
        else:
            tiles.extend(records)
        if s != SPECS[0]:  # The 14 original uses are retained only in the source matrix.
            g = layout(s, data, 120)
            layout_rows.append(export_matrix(s, g, FIG/(s.stem+'.pdf')))
    if not v2_only:
        write_csv(RES/'plot_data'/'matrix_cells.csv',tiles)
    for row in layout_rows:
        print(row['file'],row['width_mm'],row['height_mm'],row['raster_master'])
    print(f'{sum(r["items"]*r["regions"] for r in layout_rows)} matrix cells verified.')


if __name__=='__main__':
    main()
