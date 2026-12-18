"""Optional replay for public aggregate inputs. The two files must already be local."""
import csv
import hashlib
import io
from pathlib import Path
import subprocess
import sys
import tempfile

import xlrd
from PIL import Image

root = Path(__file__).resolve().parent
ons_sha = '1c3c4abc3dd37a141289b83ace07c15772c49d9d62d3cdf03bf9ae7e1cb6f2ad'
article_sha = '1aea01b346b51f619672390ad96937647fc7bab61e897351f6533c08e66a0826'
jpeg_sha = 'fb35c199da9179c8fc3c321e9af974618b31ac8196d370cf6bc3ce73350d9cd4'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(header, rows):
    f = io.StringIO()
    writer = csv.writer(f, delimiter='\t', lineterminator='\n')
    writer.writerow(header)
    writer.writerows(rows)
    return f.getvalue()


def census(path):
    assert digest(path) == ons_sha
    sheet = xlrd.open_workbook(str(path), on_demand=True).sheet_by_name('MYE2 - Males')
    labels = sheet.row_values(4)[4:]
    assert labels == list(range(90)) + ['90+']
    row = sheet.row_values(8)
    assert row[:2] == ['E92000001', 'ENGLAND']
    counts = list(map(int, row[4:]))
    assert sum(counts) == row[3] == 27827831
    return table(['attained_age', 'men'], zip(list(range(90))+['90+'], counts))


def crossing(image, x):
    # Center +/- 3 columns restricted to the interior. Image space y=0 starts at the top.
    cols = range(max(807, round(x)-3), min(1306, round(x)+4))
    anchor = (101., 194., 165.)
    v = [255-c for c in anchor]
    norm = sum(c*c for c in v)
    cuts = []
    for col in cols:
        depth = []
        for y in range(50, 216):
            dot = sum((255-colour)*u for colour, u in zip(image.getpixel((col, y)), v))
            depth.append(max(0, min(1, dot/norm)))
        for j, value in enumerate(depth):
            band = depth[j:j+5]
            if value >= .5 and sum(z >= .5 for z in band) >= .8*len(band):
                prev = depth[j-1] if j else 0.
                cuts.append(50+j+.5-(value-.5)/(value-prev))
                break
        else:
            cuts.append(216.)
    return sum(cuts)/len(cuts)


def plot(path):
    assert digest(path) == article_sha
    with tempfile.TemporaryDirectory(dir=root) as folder:
        base = Path(folder) / 'figure'
        subprocess.run(['pdfimages','-f','5','-l','5','-j',str(path),str(base)], check=True)
        jpeg = Path(str(base)+'-000.jpg')
        assert digest(jpeg) == jpeg_sha
        im = Image.open(jpeg).convert('RGB')
    assert im.size == (1333, 749)
    rows = []
    for index in range(19):
        x = 806.1 + (1306.65-806.1)*index/18
        y = crossing(im,x)
        z = (216.1-y)/(216.1-55.6)
        # Baseline and plateau are visually flat in the first two and last four bins.
        f = 0. if index<2 else 1. if index>=15 else round(z,3)
        rows.append([5*index, f'{x:.3f}', f'{y:.3f}', f'{f:.3f}'])
    return table(['age_from','x_px','top_px','cdf_approx'], rows)


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('Usage: python3 extract.py england.xls zanovello.pdf')
    for name, content in [('england.tsv', census(Path(sys.argv[1]))),
                          ('onset.tsv', plot(Path(sys.argv[2])))]:
        path = root/name
        if path.exists():
            assert path.read_text() == content, f'Different extraction for {name}'
        else:
            path.write_text(content)
        print(name, digest(path))
