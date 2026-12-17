#!/usr/bin/env python
"""reproduce.py -- re-run the release in a fresh work folder and compare every output with the shipped one.

Steps (all from the shipped files; nothing is downloaded):
  0  tools/check_pins.py: every shipped lab file against its pin, the path-patch table, MANIFEST.sha256
  1  copy uni/, cert/, figures/, tools/, data/, README.md and paper.md into ./work (deleted first)
  2  UNIF0 scorer: uni/unif0/verdict_unif0.py on the shipped results            -> verdict_unif0.json
  3  weight-2 constants: uni/cc/cc_run.py --full, --full --plant, --controls      -> cc_results.json, cc_results_PLANT.json,
     then verdict_cc.py                                                              cc_controls.json, verdict_cc.json
  4  all-weight constants: uni/cc_allk/cc_allk_run.py --full, --controls        -> allk_results.json, allk_controls.json,
     then verdict_allk.py                                                            allk_controls_PLANT.json, verdict_allk.json
  5  UNIF0 spot run (the full UNIF0 run takes about an hour and is not repeated): the instrument
     uni/build2/certify_pull.py on the five sealed plant points, once honestly (each result must equal the entry for the
     same point in the shipped results_unif0.json) and once with the sealed planted error (must equal the shipped
     results_unif0_plant.json: same points, same status, same error text)
  6  tools/fill_balls.py --check and figures/make_figures.py (the SVGs must be byte-identical)
JSON outputs are compared by canonical content (tools/canon.py: sorted keys, run-time keys such as "seconds" removed; the
control runs' "timing" blocks, which hold only run times, are removed too).
In step 5 the timing keys (time_*, timing_point_s, build_s, wall_s), the absolute instrument path and Python tracebacks are
left out of the comparison, and the instrument hash is the hash of the shipped (path-patched) certify_pull.py, which is
checked against tools/path_patch.json. Every subprocess runs with the current Python.

Run from anywhere:  python tools/reproduce.py      (a few minutes; Python 3.11 + python-flint 0.9 + gmpy2 + matplotlib)
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = os.path.join(ROOT, 'work')
sys.path.insert(0, os.path.join(ROOT, 'tools'))
import canon  # noqa: E402

PY = sys.executable
FAIL = []


def say(ok, msg):
    print(('MATCH    ' if ok else 'MISMATCH ') + msg, flush=True)
    if not ok:
        FAIL.append(msg)


def run(args, cwd):
    print('  $ (in %s) python %s' % (os.path.relpath(cwd, ROOT).replace('\\', '/'), ' '.join(args)), flush=True)
    r = subprocess.run([PY] + args, cwd=cwd, capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-2000:], r.stderr[-4000:])
        FAIL.append('exit %d: python %s' % (r.returncode, ' '.join(args)))
    return r


def no_timing(x):
    """The control runs also record their run time in a "timing" block (seconds per cell, estimates); drop it."""
    if isinstance(x, dict):
        return {k: no_timing(v) for k, v in x.items() if k != 'timing'}
    if isinstance(x, list):
        return [no_timing(v) for v in x]
    return x


def same_json(rel):
    a, b = (json.dumps(no_timing(json.load(open(os.path.join(base, rel), encoding='utf-8')))) for base in (WORK, ROOT))
    ok = canon.canon_json(a) == canon.canon_json(b)
    say(ok, '%s (canonical JSON)' % rel)


def strip(x):
    if isinstance(x, dict):
        return {k: strip(v) for k, v in x.items()
                if not (k.startswith('time') or k in ('timing_point_s', 'build_s', 'wall_s', 'traceback'))}
    if isinstance(x, list):
        return [strip(v) for v in x]
    return x


def main():
    sys.stdout.reconfigure(encoding='utf-8')
    r = subprocess.run([PY, os.path.join(ROOT, 'tools', 'check_pins.py')], capture_output=True, text=True)
    last = r.stdout.strip().splitlines()[-1] if r.stdout.strip() else ''
    say(r.returncode == 0 and 'ALL MATCH' in last, 'step 0 check_pins: ' + last)
    if os.path.exists(WORK):
        shutil.rmtree(WORK)
    os.makedirs(WORK)
    for d in ('uni', 'cert', 'figures', 'tools', 'data'):
        shutil.copytree(os.path.join(ROOT, d), os.path.join(WORK, d), ignore=shutil.ignore_patterns('__pycache__'))
    for f in ('README.md', 'paper.md'):
        shutil.copyfile(os.path.join(ROOT, f), os.path.join(WORK, f))
    U, C, K = (os.path.join(WORK, 'uni', x) for x in ('unif0', 'cc', 'cc_allk'))
    # step 2
    run(['verdict_unif0.py'], U)
    same_json('uni/unif0/verdict_unif0.json')
    # step 3
    for args in (['cc_run.py', '--full'], ['cc_run.py', '--full', '--plant'], ['cc_run.py', '--controls'],
                 ['verdict_cc.py', 'cc_results.json']):
        run(args, C)
    for f in ('cc_results.json', 'cc_results_PLANT.json', 'cc_controls.json', 'verdict_cc.json'):
        same_json('uni/cc/' + f)
    # step 4
    for args in (['cc_allk_run.py', '--full'], ['cc_allk_run.py', '--controls'], ['verdict_allk.py', 'allk_results.json']):
        run(args, K)
    for f in ('allk_results.json', 'allk_controls.json', 'allk_controls_PLANT.json', 'verdict_allk.json'):
        same_json('uni/cc_allk/' + f)
    # step 5
    pp = json.load(open(os.path.join(ROOT, 'tools', 'path_patch.json'), encoding='utf-8'))
    inst_sha = pp['files']['uni/build2/certify_pull.py']['patched_sha256']
    run(['../build2/certify_pull.py', '--points', 'points_unif0_plant.json', '--out', 'spot_honest.json', '--allow_sealed'], U)
    run(['../build2/certify_pull.py', '--points', 'points_unif0_plant.json', '--out', 'spot_plant.json', '--allow_sealed',
         '--plant_error', 'drop_dirichlet_terms'], U)
    main_res = json.load(open(os.path.join(ROOT, 'uni', 'unif0', 'results_unif0.json'), encoding='utf-8'))['results']
    by = {(r['item']['mode'], r['item']['eta'], r['item']['x'], r['item']['tau']): r for r in main_res if r['item']['mode'] == 'pull'}
    sh = json.load(open(os.path.join(U, 'spot_honest.json'), encoding='utf-8'))
    say(sh['instrument_sha256'] == inst_sha and hashlib.sha256(open(os.path.join(U, '..', 'build2', 'certify_pull.py'), 'rb')
        .read()).hexdigest() == inst_sha, 'step 5 instrument hash = shipped certify_pull.py (path-patched; tools/path_patch.json)')
    for r in sh['results']:
        it = r['item']
        ref = by[(it['mode'], it['eta'], it['x'], it['tau'])]
        ok = r['status'] == 'ok' and strip(r) == strip(ref)
        say(ok, 'step 5 honest spot point x = %s, tau = %s equals the shipped results_unif0.json entry' % (it['x'], it['tau']))
    sp = json.load(open(os.path.join(U, 'spot_plant.json'), encoding='utf-8'))
    ref = json.load(open(os.path.join(ROOT, 'uni', 'unif0', 'results_unif0_plant.json'), encoding='utf-8'))
    ok = (sp['plant_error'] == ref['plant_error'] == 'drop_dirichlet_terms' and sp['prec_bits'] == ref['prec_bits']
          and strip(sp['results']) == strip(ref['results']))
    say(ok, 'step 5 planted-error spot run equals the shipped results_unif0_plant.json (%d points, none certified)' % len(sp['results']))
    # step 6
    r = run(['tools/fill_balls.py', '--check'], WORK)
    say(r.returncode == 0, 'step 6 fill_balls --check: ' + (r.stdout.strip().splitlines() or [''])[-1])
    run(['figures/make_figures.py'], WORK)
    for f in sorted(os.listdir(os.path.join(ROOT, 'figures'))):
        if f.endswith('.svg'):
            a = open(os.path.join(WORK, 'figures', f), 'rb').read()
            b = open(os.path.join(ROOT, 'figures', f), 'rb').read()
            say(a == b, 'figures/%s (byte-identical)' % f)
    print('ALL CHECKS PASS' if not FAIL else '%d CHECK(S) FAILED' % len(FAIL))
    return 0 if not FAIL else 1


if __name__ == '__main__':
    sys.exit(main())
