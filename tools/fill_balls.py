#!/usr/bin/env python
"""fill_balls.py -- every number printed in the README and paper tables is written here from the shipped result files.

Sources (all shipped): uni/cc_allk/allk_results.json (the six certified cases and the level-1 control), uni/cc/verdict_cc.json
(the weight-2 error constants), uni/unif0/verdict_unif0.json (the evidence bar for the curve 11a) and
uni/seatB_allk/part3_delta.json (the independent seat's true pull for Delta).

A stored ball "[mid +/- rad]" is read as the exact interval [mid - rad, mid + rad] (Python Decimal, 100 digits). Each printed
number is checked against that interval with the direction it is used in:
  * a printed BOUND (an upper bound for c, e_G, e_D, e_R, e_L) must be >= the upper endpoint;
  * a printed LOWER value (a margin, a minimum excess, a pull) must be <= the lower endpoint;
  * a printed TRUNCATION "0.481635173..." must satisfy: the whole ball lies in [printed, printed + one unit in the last digit).
The script asserts all of this, then writes the tables between the markers
  <!-- fill_balls:BEGIN name --> ... <!-- fill_balls:END name -->
in README.md and paper.md, and writes data/headline.json (every printed number with its source and its check).

Usage (from anywhere):
    python tools/fill_balls.py           write the tables and data/headline.json
    python tools/fill_balls.py --check   exit 0 only if the files already hold exactly what would be written
"""
import json
import os
import re
import sys
from decimal import Decimal, getcontext, ROUND_FLOOR, ROUND_CEILING

getcontext().prec = 100
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BALL = re.compile(r'^\[\s*([-+0-9.e]+)\s*\+/-\s*([0-9.e+-]+)\s*\]$')
CASES = [("2,11", 2, 11), ("4,5", 4, 5), ("6,3", 6, 3), ("8,2", 8, 2), ("10,2", 10, 2), ("12,1", 12, 1)]
CHECKS = []


def load(rel):
    return json.load(open(os.path.join(ROOT, rel), encoding='utf-8'))


def ball(s):
    m = BALL.match(s.strip())
    if not m:
        raise ValueError('not a ball: %r' % s)
    mid, rad = Decimal(m.group(1)), Decimal(m.group(2))
    return mid - rad, mid + rad


def bound(printed, b, what, src):
    lo, hi = b
    assert Decimal(printed) >= hi, (what, printed, hi)
    CHECKS.append(dict(what=what, printed=printed, kind='upper bound', ball_upper=str(hi)[:40], source=src))
    return printed


def lower(printed, b, what, src):
    lo, hi = b
    assert Decimal(printed) <= lo, (what, printed, lo)
    CHECKS.append(dict(what=what, printed=printed, kind='lower bound', ball_lower=str(lo)[:40], source=src))
    return printed


def trunc(b, digits, what, src):
    """Truncation to `digits` decimals, printed with '...'; the whole ball must share it."""
    lo, hi = b
    q = Decimal(1).scaleb(-digits)
    t = lo.quantize(q, rounding=ROUND_FLOOR)
    assert t <= lo and hi < t + q, (what, t, lo, hi)
    s = str(t)
    CHECKS.append(dict(what=what, printed=s + '...', kind='truncation (ball inside [t, t + 1e-%d))' % digits, source=src))
    return s + '...'


def down(x, sig):
    """Round a positive Decimal down to `sig` significant digits, as a short string."""
    e = x.adjusted()
    q = Decimal(1).scaleb(e - sig + 1)
    v = x.quantize(q, rounding=ROUND_FLOOR)
    return '%se-%d' % (str((v / Decimal(1).scaleb(e)).normalize()), -e) if e < -3 else str(v)


def up(x, sig):
    e = x.adjusted()
    q = Decimal(1).scaleb(e - sig + 1)
    v = x.quantize(q, rounding=ROUND_CEILING)
    return '%se-%d' % (str((v / Decimal(1).scaleb(e)).normalize()), -e) if e < -3 else str(v)


def build():
    CHECKS.clear()
    A = load('uni/cc_allk/allk_results.json')
    V = load('uni/cc/verdict_cc.json')
    U = load('uni/unif0/verdict_unif0.json')
    S = load('uni/seatB_allk/part3_delta.json')
    srcA, srcV, srcU, srcS = ('uni/cc_allk/allk_results.json', 'uni/cc/verdict_cc.json', 'uni/unif0/verdict_unif0.json',
                              'uni/seatB_allk/part3_delta.json')
    assert load('uni/cc_allk/verdict_allk.json')['overall'] == 'HOLDS' and V['overall'] == 'HOLDS' and U['overall'] == 'HOLDS'
    h = {}
    rows = []
    margins = []
    for key, k, N in CASES:
        c = A['cases'][key]
        cb = ball(c['c'])
        T = c['T_k']
        bound(T, cb, 'c(%d, %d) below its sealed threshold' % (k, N), srcA + ' cases.%s.T_k' % key)
        cert = trunc(cb, 9, 'c(%d, %d) certified value' % (k, N), srcA + ' cases.%s.c' % key)
        P = trunc(ball(c['P']), 7, 'P(%d, %d)' % (k, N), srcA + ' cases.%s.P' % key)
        m = Decimal(T) - cb[1]
        margins.append((m, k))
        rows.append(dict(k=k, N=N, bound=T, cert=cert, P=P, margin=lower(down(m, 2), (m, m), 'margin T - c(%d, %d)' % (k, N), srcA)))
    h['cases'] = rows
    call = ball(A['c_all'])
    assert A['argmax_case'] == '12,1'
    h['c_all_bound'] = bound('0.4921', call, 'uniform bound over all cases', srcA + ' c_all')
    h['delta_bound'] = bound('0.49201', call, 'Delta (12, 1)', srcA + ' c_all')
    h['ec_bound'] = bound('0.4817', ball(A['cases']['2,11']['c']), 'elliptic curves (2, 11)', srcA)
    mmin = min(margins)
    h['margin_min'] = lower(down(mmin[0], 2), (mmin[0], mmin[0]), 'smallest margin (k = %d)' % mmin[1], srcA)
    h['margin_min_k'] = mmin[1]
    h['e_G'] = bound('0.0034368', ball(V['e_G']), 'e_G', srcV)
    h['e_D'] = bound('0.0032346', ball(V['e_D']), 'e_D', srcV)
    h['e_R_w2'] = bound('1.37e-28', ball(V['e_R']), 'e_R at weight 2', srcV)
    eR = max((ball(A['cases'][key]['e_R']) for key, _, _ in CASES), key=lambda b: b[1])
    h['e_R_all'] = bound('1.74e-23', eR, 'e_R, all six cases', srcA)
    eL = max((ball(A['cases'][key]['e_L']) for key, _, _ in CASES), key=lambda b: b[1])
    h['e_L'] = bound('0.0066713', eL, 'e_L = e_G + e_D + e_R, all six cases', srcA)
    h['P_min'] = lower('0.80139', ball(A['cases']['12,1']['P']), 'smallest pull P (Delta)', srcA)
    h['unif0_min_d1'] = lower('0.0019464', ball(U['P2']['d1']), 'UNIF0: minimum of true pull minus P, curve 11a', srcU + ' P2.d1')
    h['unif0_n'] = U['P1']['n']
    assert h['unif0_n'] == 4005 and U['P2']['argmin'] == {'mode': 'pull', 'eta': 17, 'x': '0', 'tau': '0'}
    h['unif0_seq_min'] = lower('-0.00258', ball(U['P5']['min_d1_lower']), 'UNIF0: random sequences, minimum', srcU + ' P5')
    dl = S['400_256']['pts']
    h['delta_excess'] = {x: lower(str(ball(dl[x]['excess_twoL_minus_P'])[0].quantize(Decimal('0.000001'), rounding=ROUND_FLOOR)),
                                  ball(dl[x]['excess_twoL_minus_P']),
                                  'Delta: true pull minus P at x = %s' % x, srcS + ' 400_256.pts.%s' % x) for x in ('0', '1', '3', '10')}
    assert all(dl[x]['passes'] is True for x in dl)
    # level-1 control (not a proof step): c(k, 1) for k = 12..58 decreases
    d8 = A['D']['details']['D.8']['c']
    ks = sorted(int(k) for k in d8)
    assert all(ball(d8[str(b)])[1] <= ball(d8[str(a)])[0] for a, b in zip(ks, ks[1:]))
    h['level1_control'] = {'k_range': [ks[0], ks[-1]], 'c_k14': trunc(ball(d8['14']), 7, 'c(14, 1) control', srcA + ' D.8'),
                           'c_k_last': trunc(ball(d8[str(ks[-1])]), 7, 'c(%d, 1) control' % ks[-1], srcA + ' D.8')}
    h['checks'] = list(CHECKS)
    return h


def tables(h):
    t = {}
    lines = ['| weight k | smallest level N | bound for every level of weight k | certified value of c(k, N) | pull P = log Q + psi(9 + (k-1)/2) |',
             '|---|---|---|---|---|']
    for r in h['cases']:
        kk = '>= 12' if r['k'] == 12 else str(r['k'])
        lines.append('| %s | %d | %s | %s | %s |' % (kk, r['N'], r['bound'], r['cert'], r['P']))
    t['weights'] = '\n'.join(lines)
    t['constants'] = '\n'.join([
        '| constant | role | certified bound |',
        '|---|---|---|',
        '| e_G | the Gamma factor alone, sup over heat time | %s |' % h['e_G'],
        '| e_D | the unknown coefficients (only the divisor bound is used) | %s |' % h['e_D'],
        '| e_R | the far-left remainder, worst of the six cases | %s |' % h['e_R_all'],
        '| e_L = e_G + e_D + e_R | total error budget (the proof allows 0.01) | %s |' % h['e_L'],
        '| smallest pull P (Delta) | must be positive | %s |' % h['P_min'],
        '| smallest margin below a printed bound (k = %d) | from rounding to five decimals only | %s |' % (h['margin_min_k'], h['margin_min'])])
    de = h['delta_excess']
    t['evidence'] = '\n'.join([
        '| check (evidence, not a proof step) | what was compared | result |',
        '|---|---|---|',
        '| curve 11a, %d sealed points at height 17 | true pull minus P, heat time 0 to 1/2, x from 0 to 400 | every point certified; minimum %s, at heat time 0 and x = 0 |' % (h['unif0_n'], h['unif0_min_d1']),
        '| 600 random coefficient sequences (only the divisor bound) | the same difference | minimum %s, above the sealed floor -0.02 |' % h['unif0_seq_min'],
        "| Delta (independent seat, Ramanujan's tau(n)) | the same difference at x = 0, 1, 3, 10 | %s, %s, %s, %s (all positive) |" % (de['0'], de['1'], de['3'], de['10']),
        '| level 1, k = %d to %d (control) | c(k, 1) computed as for the six cases | decreasing at every step, from %s (k = 14) to %s (k = %d) |' % (
            h['level1_control']['k_range'][0], h['level1_control']['k_range'][1], h['level1_control']['c_k14'], h['level1_control']['c_k_last'],
            h['level1_control']['k_range'][1])])
    return t


def fill(text, name, body):
    pat = re.compile(r'(<!-- fill_balls:BEGIN %s -->\n)(?:.*?\n)??(<!-- fill_balls:END %s -->)' % (name, name), re.S)
    if not pat.search(text):
        return text, False
    return pat.sub(lambda m: m.group(1) + body + '\n\n' + m.group(2), text), True


def main(argv):
    check = '--check' in argv
    h = build()
    t = tables(h)
    bad = 0
    for f in ('README.md', 'paper.md'):
        p = os.path.join(ROOT, f)
        txt = open(p, encoding='utf-8').read()
        new = txt
        for name, body in t.items():
            new, found = fill(new, name, body)
            assert found or f != 'README.md', 'README.md lacks the marker for table %s' % name
        if new != txt:
            if check:
                bad += 1
                print('fill_balls: %s differs from what the result files give' % f)
            else:
                open(p, 'w', encoding='utf-8', newline='\n').write(new)
                print('fill_balls: wrote tables in %s' % f)
    hj = json.dumps(h, indent=1, sort_keys=True) + '\n'
    hp = os.path.join(ROOT, 'data', 'headline.json')
    if check:
        if not os.path.exists(hp) or open(hp, encoding='utf-8').read() != hj:
            bad += 1
            print('fill_balls: data/headline.json differs')
    else:
        os.makedirs(os.path.dirname(hp), exist_ok=True)
        open(hp, 'w', encoding='utf-8', newline='\n').write(hj)
    print('fill_balls: %d printed numbers checked against their balls; %s' % (len(h['checks']), 'OK' if not bad else '%d file(s) differ' % bad))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
