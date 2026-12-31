"""Run independent positive-witness searches for a short progression relation."""
import argparse
import csv
import hashlib
import math
import os
import resource
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from verify import check_collision, field

# Every choice is first checked for irreducibility by the direct verifier.
TAILS = {79: 29, 83: 149, 89: 105, 97: 65, 101: 195,
         103: 189, 107: 175, 109: 53, 113: 45, 127: 3}


def choices(n, t):
    """List supported primitive relations ordered by the skew degree bound."""
    for length in range(4, 17):
        gap = min(length*t % n, -length*t % n)
        if (1 <= gap <= min(6, length) and math.gcd(length, gap) == 1
                and (gap <= 2 or length <= 12)):
            yield max(3*gap, length+2*gap)-2, length, gap


def differences(n, count):
    """Skip the orbit under squaring, inversion and translation by one."""
    power = field(n, TAILS[n])
    seen = set()
    result = []
    for value in range(2, 2**31, 2):
        if value in seen:
            continue
        result.append(value)
        if len(result) == count:
            return result
        for start in (value, power(value, 2**n-2), power(value ^ 1, 2**n-2)):
            x = start
            for _ in range(n):
                seen.update((x, x ^ 1))
                x = power(x, 2)
            assert x == start
    raise ValueError("Ran out of small differences")


def compile_solver(n, bits, output):
    src = HERE / 'solver.cpp'
    args = [os.environ.get('CXX', 'g++'), '-std=c++20', '-O3',
            '-Wall', '-Wextra', '-march=native', f'-DDEG={n}',
            f'-DTAIL={TAILS[n]}', f'-DPACKED_BITS={bits}']
    tag = hashlib.sha256(src.read_bytes()+repr(args).encode()).hexdigest()[:16]
    exe = output / f'solver-{n}-{bits}-{tag}'
    if not exe.exists():
        temp = exe.with_suffix(f'.{os.getpid()}')
        subprocess.run([*args, src, '-o', temp], check=True,
                       env=dict(os.environ, TMPDIR=str(output)))
        temp.replace(exe)
    subprocess.run([exe, '--selftest'], check=True, stdout=sys.stderr)
    return exe


def limit_worker(mib):
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    if mib:
        soft, hard = resource.getrlimit(resource.RLIMIT_AS)
        limit = mib << 20
        if soft != resource.RLIM_INFINITY:
            limit = min(soft, limit)
        resource.setrlimit(resource.RLIMIT_AS, (limit, hard))


def trial(task):
    exe, out, n, t, ell, s, z, cap, shifts, schedule, mode, timeout = task
    command = [str(exe), *map(str, (ell, s, z, cap, shifts))]
    name = f'{n}-{t}-{ell}-{s}-{z}-{cap}-{shifts}'
    env = dict(os.environ)
    for key in ('SKEW_LEARN', 'SKEW_REPLAY'):
        env.pop(key, None)
    if mode:
        env['SKEW_'+mode] = str(schedule)
    log = out / (name+'.log')
    with log.open('w') as stream:
        try:
            run = subprocess.run(command, env=env, text=True,
                                 stdout=subprocess.PIPE, stderr=stream,
                                 timeout=timeout)
            if run.returncode == 2 and mode == 'REPLAY':
                stream.write("\nRetrying without the saved pivot schedule.\n")
                stream.flush()
                env.pop('SKEW_REPLAY')
                run = subprocess.run(command, env=env, text=True,
                                     stdout=subprocess.PIPE, stderr=stream,
                                     timeout=timeout)
        except subprocess.TimeoutExpired:
            return z, 'timeout', ''
    if run.returncode == 1 and not run.stdout:
        return z, 'miss', ''
    if run.returncode != 0:
        return z, f'error({run.returncode})', ''
    row, = csv.reader(run.stdout.splitlines())
    a, b, tail, x, y = row
    assert tuple(map(int, (a, b, tail))) == (n, t, TAILS[n])
    assert check_collision(n, t, TAILS[n], x, y) == z
    (out / (name+'.csv')).write_text(run.stdout)
    return z, 'verified', run.stdout


def batch(args, relations, masks, out):
    found = errors = 0
    for degree, ell, s in relations:
        bits = 4 if s <= 2 else 5
        exe = compile_solver(args.n, bits, out)
        print(f'ell={ell} s={s} degree<={degree} cap={args.cap}', file=sys.stderr)
        schedule = out / f'order-{ell}-{s}-{args.cap}-{int(args.shifts)}.txt'
        tasks = [(exe, out, args.n, args.t, ell, s, z, args.cap,
                  int(args.shifts), schedule, '', args.timeout) for z in masks]
        with ProcessPoolExecutor(args.workers, initializer=limit_worker,
                                 initargs=(args.mib,)) as pool:
            while tasks:
                teaching = args.learn and len(tasks) == len(masks)
                width = 1 if teaching else args.workers
                group, tasks = tasks[:width], tasks[width:]
                if teaching:
                    group = [t[:-2]+('LEARN', t[-1]) for t in group]
                if args.replay:
                    group = [t[:-3]+(args.replay, 'REPLAY', t[-1]) for t in group]
                for z, status, result in pool.map(trial, group):
                    print(f'z={z} {status}', file=sys.stderr, flush=True)
                    if status == 'verified':
                        found += 1
                        print(result, end='', flush=True)
                    elif status != 'miss':
                        errors += 1
                if teaching and status in ('miss', 'verified'):
                    tasks = [t[:-2]+('REPLAY', t[-1]) for t in tasks]
                if found and not args.all_trials:
                    return 0
        if found:
            return 0
    return 2 if errors else 1


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('n', type=int, choices=sorted(TAILS))
    p.add_argument('t', type=int)
    p.add_argument('--relation', action='append', nargs=2, type=int, metavar=('ELL', 'S'))
    p.add_argument('--cap', type=int, default=10000)
    p.add_argument('--workers', type=int, default=1)
    p.add_argument('--mib', type=int, default=0, help="per-process address limit in MiB")
    p.add_argument('--timeout', type=int, help="wall seconds per trial")
    p.add_argument('--trials', type=int, default=24)
    p.add_argument('--masks', type=int, nargs='+')
    p.add_argument('--all-trials', action='store_true')
    p.add_argument('--shifts', action=argparse.BooleanOptionalAction, default=True)
    group = p.add_mutually_exclusive_group()
    group.add_argument('--learn', action='store_true', help='learn a schedule on the first mask')
    group.add_argument('--replay', type=Path, help='replay a saved schedule')
    p.add_argument('--plan', action='store_true')
    args = p.parse_args()
    if not (0 < args.t <= args.n//2 and 1 <= args.workers <= 256 and
            0 < args.cap <= 150000 and 1 <= args.trials <= 10000 and args.mib >= 0
            and (args.timeout is None or args.timeout > 0)):
        p.error("invalid search parameters")
    relations = sorted(choices(args.n, args.t))
    available = {r[1:]: r for r in relations}
    if args.relation:
        try:
            relations = [available[tuple(r)] for r in args.relation]
        except KeyError as err:
            p.error(f'unsupported relation {err.args[0]}')
    if not relations:
        p.error('no supported short relation')
    if args.replay and (len(relations) != 1 or not args.replay.is_file()):
        p.error('replay requires a schedule and a single relation')
    field(args.n, TAILS[args.n])
    masks = args.masks or differences(args.n, args.trials)
    if len(set(masks)) != len(masks) or any(x < 2 or x >= 2**31 for x in masks):
        p.error("supply distinct nonbinary masks below 2^31")
    print(f'(degree bound, ell, s) {relations}\nmasks {masks}', file=sys.stderr)
    if args.plan:
        return 0
    out = HERE / 'build'
    out.mkdir(exist_ok=True)
    try:
        return batch(args, relations, masks, out)
    except (OSError, subprocess.CalledProcessError) as err:
        print(str(err), file=sys.stderr)
        return 2


if __name__ == '__main__':
    raise SystemExit(main())
