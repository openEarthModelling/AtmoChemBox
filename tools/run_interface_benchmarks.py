"""Run screening or controlled measurements with a frozen M9.1 performance bundle."""

import argparse
import concurrent.futures
import contextlib
import hashlib
import importlib.util
import json
import os
import re
from pathlib import Path
import signal
import subprocess
import sys
import threading
import time

from interface_scheduler import activity_lock, cancel_on_signal, child_process, job_slot, memory_status

HERE = Path(__file__).resolve().parent
SCREEN = HERE / 'interface_screen.jl'
CASES = ('h2', 'gri', 'ffcm', 'pt', 'geos', 'aramco')
SIDES = ('old', 'new')
STRICT = ('gri', 'ffcm', 'aramco')


def groups(cases):
    small = [c for c in cases if c not in ('geos', 'aramco')]
    if small:
        yield small
    for case in ('geos', 'aramco'):
        if case in cases:
            yield [case]


def write(path, obj):
    with path.open('x') as out:
        json.dump(obj, out, indent=2, ensure_ascii=False, allow_nan=False)


def runner_files():
    return {name: hashlib.sha256((HERE / name).read_bytes()).hexdigest()
            for name in ('run_interface_benchmarks.py', 'interface_scheduler.py', SCREEN.name)}


def stopped(stop):
    code = stop()
    if code:
        raise SystemExit(128 + code)


def screen_side(folder, cases, side, root, host, worker, profile, stop):
    from protect import BASE, GB, JULIA, NEED, env_for

    dest = folder / side
    dest.mkdir()
    command = [str(JULIA), '--startup-file=no', '-t1', '--compiled-modules=existing',
               '--project=' + str(root / side), str(SCREEN), str(worker), str(dest),
               str(root / side), host, *cases, '--backend', 'interfaces']
    env = dict(env_for(root, side), JULIA_NUM_THREADS='1', CMS_SCREEN_PROFILE=str(int(profile)))
    # Use a private scratch directory even if two independent screens use the same depot.
    scratch = dest / 'tmp'
    scratch.mkdir()
    env['TMPDIR'] = str(scratch)
    need = max(NEED[c] for c in cases) + 2 * (len(cases) - 1)
    stopped(stop)
    with job_slot(BASE / 'run.lock', need * GB, timeout=900, stop=stop) as started, \
            (dest / 'console.log').open('x') as log:
        stopped(stop)
        with child_process(command, cwd=dest, env={**os.environ, **env}, stdout=log,
                           stderr=subprocess.STDOUT) as proc:
            started(proc.pid)
            write(dest / 'process.json', dict(pid=proc.pid, command=command, env=env, start=time.time()))
            while proc.poll() is None:
                stopped(stop)
                limit, used = memory_status()
                if limit and used >= limit - min(6 * GB, limit // 8):
                    raise MemoryError(f'{side}: memory reserve reached')
                time.sleep(0.2)
            write(dest / 'exit.json', dict(code=proc.returncode, end=time.time()))
            return proc.returncode


def check_screen(folder, case, root):
    from bounds import interval
    from frozen.report import TARGETS, checkdir, compare_states

    paths = [folder / side / case for side in SIDES]
    old, new = [checkdir(path, case, 1, root / side) for path, side in zip(paths, SIDES)]
    ratio, name, t, *_ = compare_states(old[1], new[1], case)
    radii = []
    for path in paths:
        log = (path / 'run.log').read_text()
        radius, = re.findall(r'^REPEAT hot1 max_ratio=(\S+)', log, re.M)
        radii.append(float(radius))
    low, high, *_ = interval(case, old[1], new[1], *radii)
    added = len(new[2] - old[2])
    ok = max(ratio, high) <= 1 and (not added or case in ('pt', 'geos'))
    # Only the hot samples are comparable when compiled code is shared across cases.
    alerts = [k for k in ('hot_s', 'hot_bytes') if new[0][k][0] > old[0][k][0] * (1 + TARGETS[k])]
    return dict(status='SCREEN_OK' if ok else 'CHECK', ratio=ratio, field=name, time_s=t,
                hot_ratio_bounds=[low, high], single_sample_alerts=alerts,
                added=added, removed=len(old[2] - new[2]),
                hot_s=[entry[0]['hot_s'][0] for entry in (old, new)],
                hot_bytes=[entry[0]['hot_bytes'][0] for entry in (old, new)])


def screen_pair(folder, batch, root, host, worker, profile, stop):
    # A worker startup or memory guard failure must also stop its sibling.
    failed = threading.Event()

    def cancelled():
        return stop() or (signal.SIGTERM if failed.is_set() else 0)

    jobs = 1 if batch == ['aramco'] else 2
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        tasks = [pool.submit(screen_side, folder, batch, side, root, host, worker, profile, cancelled)
                 for side in SIDES]
        try:
            for task in concurrent.futures.as_completed(tasks):
                task.result()
            return [task.result() for task in tasks]
        finally:
            failed.set()


def screen(folder, cases, strict, profile):
    import candidate_host
    import sources
    from strict_run import STRICT as strict_input, strict_worker

    root = candidate_host.ROOT
    info = candidate_host.verify(root, git=True)
    candidate_host.current(info)
    worker = (strict_input if strict else sources.F) / 'worker.jl'
    if strict and worker.read_text() != strict_worker():
        raise ValueError('Strict worker does not match the registered tolerances')
    folder.mkdir()
    meta = dict(mode='diagnose' if profile else 'screen', formal=False, rounds=1,
                cases=cases, strict=strict, worker=sources.pair.sha(worker), runner=runner_files(),
                inputs=sources.pair.sha(candidate_host.INPUTS), versions={s: info[s]['head'] for s in (*SIDES, 'host')})
    write(folder / 'screen.json', meta)
    results = {}
    with cancel_on_signal() as stop:
        for batch in groups(cases):
            stopped(stop)
            d = folder / '-'.join(batch)
            d.mkdir()
            print('Screening', *batch, 'in', d, flush=True)
            codes = screen_pair(d, batch, root, info['host_root'], worker, profile, stop)
            for case in batch:
                try:
                    results[case] = check_screen(d, case, root)
                except (OSError, ValueError, KeyError, IndexError) as exc:
                    results[case] = dict(status='CHECK', error=str(exc))
                print(case, results[case], flush=True)
            if any(codes):
                results[d.name + '/exit'] = dict(status='CHECK', codes=codes)
        stopped(stop)
    if candidate_host.verify(root) != info or sources.pair.sha(worker) != meta['worker'] or runner_files() != meta['runner']:
        raise ValueError('Inputs changed during the screen')
    write(folder / 'results.json', results)
    write(folder / 'hashes.json', sources.files(folder))
    return all(r['status'] == 'SCREEN_OK' for r in results.values())


def verdict(folder):
    from bounds import pairs
    from inspect_run import inspect

    result = inspect(folder)
    hot = list(pairs(folder)) if result['valid'] else []
    if result['valid'] and (len(hot) != result['metrics']['hot_s']['old'][0] or
                            any(row['status'] != 'PASS' for row in hot)):
        result['status'] = 'HOT_UNCONFIRMED'
    result['hot_bounds'] = hot
    print(folder.name, result['status'], result['above'], flush=True)
    return result


def configured_schedule(case, strict):
    # Isolate the frozen scheduler's per-batch module settings, including host selection.
    import candidate_host
    import sources
    import strict_run

    spec = importlib.util.spec_from_file_location('m91_schedule', sources.BASE / 'schedule.py')
    sched = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sched)
    for side in SIDES:
        cache = sources.BASE / 'cache' / candidate_host.ROOT.name / side / 'compiled/v1.12/ChemMechSim'
        if not cache.is_dir():
            raise ValueError(f'Missing compiled cache for {side}: {cache}')
    if case == 'geos':
        sched.inputs_path = lambda root: candidate_host.INPUTS
        sched.verify = candidate_host.verify
        sched.current = candidate_host.current
        sched.status = candidate_host.state
        sched.SNAP += candidate_host.SNAP
    if strict:
        prefix = 'strict' if case == 'gri' else 'strict-' + case
        subprocess.run(['sha256sum', '--quiet', '-c', prefix + '-registered.sha256',
                        prefix + '-basis.sha256'], cwd=sources.BASE, check=True)
        sched.F = strict_run.STRICT
        if (sched.F / 'worker.jl').read_text() != strict_run.strict_worker():
            raise ValueError('Unexpected strict worker')
        sched.SNAP += ['strict_run.py', f'strict-{case}.md', prefix + '-basis.sha256']
    return sched


def run_rounds(sched, label, root, case):
    # A round includes cold assembly, so it must be isolated through worker shutdown.
    gate, guarded = sched.gate, sched.guarded
    with contextlib.ExitStack() as lock:
        def enter(*args):
            # Let ordinary jobs run while the frozen gate waits for CPU and memory.
            # If one started between sampling and locking, take a fresh sample.
            while True:
                gate(*args)
                try:
                    lock.enter_context(activity_lock(sched.BASE / 'run.lock', exclusive=True, timeout=0))
                    return
                except TimeoutError:
                    continue

        def measure(*args):
            try:
                return guarded(*args)
            finally:
                lock.close()

        sched.gate, sched.guarded = enter, measure
        try:
            return sched.run(label, root, case)
        finally:
            sched.gate, sched.guarded = gate, guarded


def formal(label, cases, strict):
    from candidate_host import ROOT
    from sources import BASE

    def interrupt(sig, frame):
        raise SystemExit(128 + sig)

    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, interrupt)
    ok = True
    for case in cases:
        folder = BASE / f'{label}-{case}'
        sched = configured_schedule(case, strict)
        sched.current(sched.verify(ROOT, git=True))
        write(BASE / (folder.name + '.launcher.json'), dict(runner=runner_files(), argv=sys.argv, strict=strict))
        failed = run_rounds(sched, label, ROOT, case)
        try:
            result = verdict(folder)
        except (OSError, ValueError) as exc:
            result = dict(status='UNVERIFIED', error=str(exc))
            print(folder.name, result, file=sys.stderr)
        write(BASE / (folder.name + '.verdict.json'), result)
        if failed or result['status'] != 'IN_TARGET':
            ok = False
    return ok


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=['screen', 'diagnose', 'formal', 'replay'])
    parser.add_argument('--performance', type=Path, required=True, help='trusted M9.1 performance bundle')
    parser.add_argument('--cases', nargs='+', choices=CASES)
    parser.add_argument('--label', help='new output name, or existing formal prefix for replay')
    parser.add_argument('--strict', action='store_true', help='use registered strict FBDF inputs')
    parser.add_argument('--plan', action='store_true', help='print the plan without launching workers')
    a = parser.parse_args()
    cases = a.cases or list(STRICT if a.strict else CASES)
    label = a.label or time.strftime(a.mode + '-%Y%m%dT%H%M%S')
    if not re.fullmatch(r'[a-zA-Z0-9][a-zA-Z0-9_.-]*', label):
        parser.error('use a single output name')
    if len(set(cases)) != len(cases):
        parser.error('duplicate case')
    if a.strict and (set(cases) - set(STRICT) or a.mode == 'replay'):
        parser.error('strict is only for gri, ffcm and aramco runs')
    if a.mode == 'diagnose' and len(cases) != 1:
        parser.error('select exactly one mechanism for diagnosis')
    if a.mode == 'replay' and not a.label:
        parser.error('replay requires the original label')
    base = a.performance.resolve()
    if not (base / 'frozen/worker.jl').is_file():
        parser.error('missing frozen performance inputs')
    sys.path.insert(0, str(base))
    is_screen = a.mode in ('screen', 'diagnose')
    if a.plan:
        print(json.dumps(dict(mode=a.mode, label=label, strict=a.strict, rounds=1 if is_screen else 5,
                              groups=list(groups(cases)) if is_screen else [[c] for c in cases])))
        return 0
    if a.mode == 'replay':
        results = [verdict(base / f'{label}-{case}') for case in cases]
        return int(any(r['status'] != 'IN_TARGET' for r in results))
    outputs = [base / label] if is_screen else [base / f'{label}-{c}' for c in cases]
    for path in outputs:
        if path.exists() or (not is_screen and any(Path(str(path) + ext).exists() for ext in
                               ('.tsv', '.log', '.launcher.json', '.verdict.json'))):
            parser.error(f'output already exists: {path}')
    if is_screen:
        ok = screen(base / label, cases, a.strict, a.mode == 'diagnose')
    else:
        ok = formal(label, cases, a.strict)
    return int(not ok)


if __name__ == '__main__':
    sys.exit(main())
