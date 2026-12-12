"""Check the bound 1.56400215 using the frozen 40 by 40 data."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
from itertools import zip_longest
import json
import os
from pathlib import Path
import runpy
import shlex
import subprocess
import tempfile
import time
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
SIDE = 65536
GOAL = Fraction('1.56400215')
K = Fraction(327347, 100000)
ARCHIVE_SHA256 = 'b17d56310b1886c9267dc10b07ec4fd6c5ec34dea0c2db786117576f55127139'
QUARTERS_SHA256 = '9bf33062fd123a444ff23b5d3d6151d0c9fad5d9a08307d2876693cbd03f9c35'
INPUTS = {
    'h.in': 'ab4cb6874e6927d74b2eacaf9d4de473fbfc25386b242f26f710cb60f94b0ec5',
    't.in': '004c26edbf39ab8d4bfcc063c04a6f90ffcafb555085b24e48285ca9e8ec2df2',
    'lines.py': 'afe8c46d9df187bb974e97f57d8a999548e61e94988edcd423c468b00dea3e86',
    'angular.cpp': 'a7dcfdcdb57a48fd5c0bda43effdea5c778d625c64b08cc196c205619b0e356d',
}
# The original run ID included the historical goal 391/250. The angular
# calculation depends only on K and the inputs, so its records still apply.
RUN_ID = sha256(json.dumps(['391/250', str(K), INPUTS], sort_keys=True).encode()).hexdigest()
RUN_DIR = 'K327347-' + RUN_ID[:16]

def exact_data(baseline):
    for name, digest in INPUTS.items():
        path = (ROOT if name == 'angular.cpp' else baseline) / name
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError('unexpected input: ' + str(path))
    # The baseline exact-rational line code opens h.in and t.in by basename.
    previous = os.getcwd()
    try:
        os.chdir(baseline)
        data = runpy.run_path('lines.py')
    finally:
        os.chdir(previous)
    mass, load = data['M'], data['A']
    assert data['hi']**2 * load**2 < 12 * K  # The angular constraint binds.
    assert GOAL * load < 2 * mass
    assert 3 * K * GOAL**2 < data['lo']**2 * mass**2
    cells = [(i, j) for i in range(40) for j in range(i, 40) if data['H'][i][j]]
    assert len(cells) == 802
    return cells

def check_summary(tile, line):
    words = line.split()
    x, y, d, area, missed = map(int, words[:5])
    assert (x, y, d) == tile and area == d*d and missed == 0
    # words[5] is the rounded diagnostic peak; it plays no part in acceptance.
    calls, covered = 1, 0
    counts = []
    for entry in words[6:]:
        tested, passed = map(int, entry.split('/'))
        assert tested == calls > 0 and 0 <= passed <= tested and d >= 2
        counts.append((tested, passed))
        covered += d*d*passed
        calls = 4 * (tested - passed)
        d //= 2
    assert covered == area and calls == 0
    return counts

def children(tile):
    x, y, d = tile
    w = d // 2
    return [(x+i*w, y+j*w, w) for i in range(2) for j in range(2)]

def parents(tile, inclusive=False):
    x, y, d = tile
    if inclusive:
        yield tile
    while d < SIDE:
        d *= 2
        yield (x//d*d, y//d*d, d)

def records(folder, cells):
    direct, branches = set(), set()
    positive = set(cells)
    for path in sorted(folder.glob('*.json')):
        obj = json.loads(path.read_text())
        tile = tuple(obj['tile'])
        x, y, d = tile
        assert all(type(q) is int for q in tile)
        assert 2 <= d <= SIDE and d & (d-1) == 0 and x%d == y%d == 0
        assert (x//SIDE, y//SIDE) in positive
        assert obj['run_id'] == RUN_ID and path.name == filename(tile)
        check_summary(tile, obj['stdout'])
        direct.add(tile)
        branches.update(parents(tile))
    return direct, branches

def covered(tile, direct, branches):
    if tile in direct:
        return True
    return tile in branches and all(covered(c, direct, branches) for c in children(tile))

def filename(tile):
    return '%d-%d-%d.json' % tile

def root_decisions(roots, output):
    # Single-box mode, with the same N and donor depth as recurse at side 65536.
    lines = output.splitlines()
    assert len(lines) == len(roots)
    decisions = {}
    for tile, line in zip(roots, lines):
        fields = line.split()
        assert len(fields) == 9 and tuple(map(int, fields[:5])) == tile + (128, 1)
        assert fields[-1] in ('0', '1')
        decisions[tile] = int(fields[-1])
    return decisions

def quarter_counts(roots, fresh_roots=None):
    data = (ROOT / 'quarters.zip').read_bytes()
    assert sha256(data).hexdigest() == QUARTERS_SHA256, 'unexpected quarter archive SHA-256'
    with ZipFile(BytesIO(data)) as archive:
        decisions = root_decisions(roots, archive.read('roots.txt').decode('ascii'))
        if fresh_roots is not None:
            assert decisions == root_decisions(roots, fresh_roots), 'root results differ'
        lines = archive.read('quarters.jsonl').splitlines()
    assert len(lines) == 4 * len(roots)
    records = iter(lines)
    whole = {}
    for tile in roots:
        parts = []
        for child in children(tile):
            obj = json.loads(next(records))
            assert obj['run_id'] == RUN_ID and obj['tile'] == list(child)
            assert all(type(q) is int for q in obj['tile'])
            parts.append(check_summary(child, obj['stdout']))
        # All four quarters must pass even where a whole-cell run stops at depth 0.
        whole[tile] = [(1, decisions[tile])]
        if not decisions[tile]:
            for level in zip_longest(*parts, fillvalue=(0, 0)):
                whole[tile].append(tuple(map(sum, zip(*level))))
    return whole

def check_archive(roots, fresh_roots=None):
    whole = quarter_counts(roots, fresh_roots)
    data = (ROOT / '98a-15640-03a28c005c596dc5.zip').read_bytes()
    assert sha256(data).hexdigest() == ARCHIVE_SHA256, 'unexpected archive SHA-256'
    names = ['records/' + RUN_DIR + '/' + filename(tile) for tile in roots]
    tested = accepted = depth = 0
    lines = []
    with ZipFile(BytesIO(data)) as archive:
        # Exactly one record per whole positive cell, in the upper triangle.
        assert sorted(n for n in archive.namelist() if n.startswith('records/')) == sorted(names)
        for tile, name in zip(roots, names):
            obj = json.loads(archive.read(name))
            assert obj['run_id'] == RUN_ID and obj['tile'] == list(tile)
            assert all(type(q) is int for q in obj['tile'])
            counts = check_summary(tile, obj['stdout'])
            assert counts == whole[tile], 'different counts at %r' % (tile,)
            tested += sum(t for t, p in counts)
            accepted += sum(p for t, p in counts)
            depth = max(depth, len(counts) - 1)
            lines.append('%d %d %d ' % tile + ' '.join('%d/%d' % c for c in counts) + '\n')
        assert ''.join(lines).encode('ascii') == archive.read('counts.txt')
    assert (tested, accepted, depth) == (342858098, 257143774, 14)
    return tested, accepted, depth

def report_archive(roots, fresh_roots=None):
    tested, accepted, depth = check_archive(roots, fresh_roots)
    print('ARCHIVE PASS. Will Kirschenman (@willk30), 802 whole cells. Thomas Prellberg, 3,208 quarters.')
    print('Counts agree at every depth for all 802 cells after regrouping. Zero unresolved area.')
    print(f'{tested:,} boxes tested, {accepted:,} accepted leaves, maximum depth {depth}.')
    print('Exact inequalities checked for 1.56400215.')
    if fresh_roots is None:
        print('Checked saved records only. No new angular computation.')
    else:
        print('Recomputed all 802 initial box decisions. Descendants checked from saved records.')

def run_tile(tile, exe, baseline, folder):
    started = time.monotonic()
    with tempfile.TemporaryFile(mode='w+') as errors:
        result = subprocess.run([str(exe), *map(str, tile)], cwd=baseline,
                                stdout=subprocess.PIPE, stderr=errors, text=True)
        errors.seek(0)
        message = errors.readline()
    if message or result.returncode:
        raise RuntimeError('tile %r failed (exit %d): %s' % (tile, result.returncode, message.strip()))
    check_summary(tile, result.stdout)
    obj = dict(run_id=RUN_ID, tile=tile, stdout=result.stdout.strip(),
               elapsed_seconds=round(time.monotonic()-started, 3))
    with tempfile.NamedTemporaryFile(mode='w', dir=folder, suffix='.tmp', delete=False) as tmp:
        json.dump(obj, tmp, sort_keys=True)
        tmp.write('\n')
    os.replace(tmp.name, folder / filename(tile))
    return obj

def main():
    if not __debug__:
        raise RuntimeError('Python assertions must be enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument('--archive', action='store_true', help='compare both saved runs and check exact inequalities')
    action.add_argument('--roots', action='store_true', help='also recompute the 802 initial box decisions')
    for mode in ('smoke','report','run'):
        action.add_argument('--'+mode, action='store_true')
    parser.add_argument('--baseline', type=Path, default=ROOT.parent / 'baseline')
    parser.add_argument('--out', type=Path, default=ROOT / 'runs')
    parser.add_argument('--cell', metavar='I,J', help='run on a single original cell, zero-based')
    parser.add_argument('--split-depth', type=int, choices=range(7), default=0, metavar='0..6')
    parser.add_argument('--shard', type=int, default=0)
    parser.add_argument('--count', type=int, default=1)
    parser.add_argument('--jobs', type=int, default=1)
    args = parser.parse_args()
    if not (0 <= args.shard < args.count and args.jobs > 0):
        parser.error('need 0 <= shard < count and jobs > 0')
    baseline = args.baseline.resolve()
    cells = exact_data(baseline)
    roots = [(i*SIDE,j*SIDE,SIDE) for i,j in cells]
    if args.archive:
        report_archive(roots)
        return 0
    folder = args.out.resolve() / RUN_DIR
    if args.run or args.report:
        folder.mkdir(parents=True, exist_ok=True)
        direct, branches = records(folder, cells)
    if args.report:
        total = sum(covered(p, direct, branches) for p in roots)
        print('%d/802 positive cells covered for K=3.27347 (%d records).' % (total,len(direct)))
        print('RECORDS PASS. Coefficient strictly exceeds 1.56400215.' if total == 802 else 'INCOMPLETE')
        return 0 if total == 802 else 2
    if args.run and args.cell:
        try:
            point = tuple(map(int, args.cell.split(',')))
        except ValueError:
            parser.error('expected --cell I,J')
        if point not in cells:
            parser.error('cell must have positive mass and 0 <= I <= J < 40')
        roots = [(point[0]*SIDE,point[1]*SIDE,SIDE)]
    if args.smoke:
        roots = [(0,7*SIDE,SIDE)]
    with tempfile.TemporaryDirectory() as build:
        exe = Path(build) / 'angular'
        compiler = shlex.split(os.environ.get('CXX', 'c++'))
        subprocess.run([*compiler,'-O3','-std=c++17',str(ROOT/'angular.cpp'),'-o',str(exe)], check=True)
        if args.roots:
            queries = ''.join('%d %d %d 128 1\n' % tile for tile in roots)
            result = subprocess.run([str(exe)], cwd=baseline, input=queries,
                                    capture_output=True, text=True, check=True)
            assert not result.stderr
            report_archive(roots, result.stdout)
            return 0
        if args.smoke:
            # Never produce a proof record from the smoke test.
            with tempfile.TemporaryDirectory() as smoke:
                run_tile(roots[0], exe, baseline, Path(smoke))
            print('SMOKE PASS. Line/mass arithmetic and one full positive cell checked.')
            return 0
        w = SIDE >> args.split_depth
        k = 1 << args.split_depth
        def pending():
            index = 0
            for x,y,_ in roots:
                for i in range(k):
                    for j in range(k):
                        tile = (x+i*w,y+j*w,w)
                        assigned = index % args.count == args.shard
                        index += 1
                        if assigned and not any(p in direct for p in parents(tile)) and not covered(tile,direct,branches):
                            yield tile
        # Submit a bounded number of jobs even for very fine split requests.
        from concurrent.futures import wait, FIRST_COMPLETED
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            active = set()
            for tile in pending():
                active.add(pool.submit(run_tile, tile, exe, baseline, folder))
                if len(active) >= args.jobs:
                    done, active = wait(active, return_when=FIRST_COMPLETED)
                    for item in done:
                        result = item.result()
                        print(result['tile'], result['elapsed_seconds'], flush=True)
            for item in active:
                result = item.result()
                print(result['tile'], result['elapsed_seconds'], flush=True)
    print('Shard complete. Use --report for global coverage.')
    return 0

if __name__ == '__main__':
    raise SystemExit(main())
