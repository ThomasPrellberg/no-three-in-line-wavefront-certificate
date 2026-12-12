"""Build the PDF supplement after comparing both runs at every depth."""
from hashlib import sha256
from pathlib import Path
import sys
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'target'))
import check


def build():
    if not __debug__:
        raise RuntimeError('Python assertions must be enabled')
    cells = check.exact_data(ROOT / 'baseline')
    roots = [(i * check.SIDE, j * check.SIDE, check.SIDE) for i, j in cells]
    counts = check.check_archive(roots)
    macros = []
    for name, value in zip(('boxes', 'leaves', 'deepest'), counts):
        digits = format(value, ',').replace(',', r'\,')
        macros.append(r'\newcommand{\%s}{%s}' % (name, digits))
    (ROOT / 'manuscript/counts.tex').write_text('\n'.join(macros) + '\n', encoding='ascii')

    paths = ['baseline/h.in', 'baseline/t.in', 'baseline/lines.py',
             'target/angular.cpp', 'target/check.py', 'target/README.md',
             'target/98a-15640-03a28c005c596dc5.zip', 'target/quarters.zip',
             'third-party/agolkjaoi-LICENSE.txt']
    files = {name: (ROOT / name).read_bytes() for name in paths}
    files['README.txt'] = (
        'Thomas Prellberg, A no-three-in-line bound of 1.56400215n-o(n), 12 December 2026\n\n'
        'From this directory run: python3 target/check.py --archive\n'
        'This compares my 3,208 quarter-cells with the 802 whole cells\n'
        'checked by Will Kirschenman (@willk30). His ZIP is included unchanged.\n'
        'See target/README.md to reproduce either calculation.\n'
    ).encode('ascii')
    files['SHA256SUMS'] = ''.join(sha256(data).hexdigest() + '  ' + name + '\n'
                                  for name, data in sorted(files.items())).encode('ascii')
    with ZipFile(ROOT / 'check.zip', 'w') as archive:
        for name, data in sorted(files.items()):
            info = ZipInfo(name, date_time=(2026, 12, 12, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            archive.writestr(info, data, compress_type=ZIP_DEFLATED)
    print('check.zip SHA-256', sha256((ROOT / 'check.zip').read_bytes()).hexdigest())


if __name__ == '__main__':
    build()
