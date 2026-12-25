"""Constants and test vectors of the PQ Spark prover's discrete Gaussian sampler and rejection steps
(include/pqspark/gauss.h), and a check of their error bounds. Plain Python 3, integers only.

Fixed point: a value is an integer X standing for X / 2^192, held in four 64-bit limbs (the top limb is the
integer part). "Truth" below is computed at 2^-600 and rounded only for comparison.

Run: python3 tools/gen_pqspark_gauss.py        -> checks, then rewrites include/pqspark/gauss_consts.h and
                                                  tests/vectors/gauss.txt
"""
import os, random

F = 192                    # fraction bits of the fixed point
W = 600                    # working precision of the reference computations
ONE, ONEW = 1 << F, 1 << W
NT = 22                    # Taylor degree of exp(-r), r in [0, 2^-6): 2^-138 / 23! < 2^-212
SIGMA0_SQ_DEN = 8          # base sampler: D_{Z>=0} with weight exp(-y^2 / 8), i.e. sigma_0 = 2
LN_M3 = (43, 36)           # ln M of the joint step: (1/1.2^2 + 1/1.2^2 + 1/1^2) / 2 = 43/36
LN_M2 = (25, 72)           # ln M of the z2 step: 1 / (2 * 1.2^2) = 25/72
HERE = os.path.dirname(os.path.abspath(__file__))

def exp_neg_w(num, den):
    """exp(-num/den) * 2^W, floor, for num/den >= 0 (error < 2^-590)."""
    n, rem = divmod(num, den)
    e1 = series(1, 1)
    r = ONEW
    base, k = e1, n
    while k:
        if k & 1: r = r * base >> W
        base = base * base >> W
        k >>= 1
    return r * series(rem, den) >> W

def series(num, den):
    """exp(-x) * 2^W for 0 <= x = num/den <= 1, alternating Taylor series at 2^(W+20)."""
    G = W + 20
    term, s, k = 1 << G, 1 << G, 0
    while term:
        k += 1
        term = term * num // (den * k)
        s += -term if k & 1 else term
    return s >> 20

# ---------- constants ----------
INVF, f = [], 1
for n in range(NT + 1):
    f *= max(n, 1); INVF.append(ONE // f)                             # 1/n!, n = 0..NT
EF = [0] + [exp_neg_w(1, 1 << j) >> (W - F) for j in range(1, 7)]     # exp(-2^-j), j = 1..6
E = [exp_neg_w(1 << j, 1) >> (W - F) for j in range(7)]             # exp(-2^j), j = 0..6
wts = [exp_neg_w(z * z, SIGMA0_SQ_DEN) for z in range(64)]
S0 = sum(wts)
CDT = []
for i in range(64):                                                   # 2^192 * Pr[y > i], until it is 0
    v = (sum(wts[i + 1:]) << F) // S0
    if v == 0: break
    CDT.append(v)
assert sum(wts[len(CDT) + 1:]) * ONE < S0                             # mass beyond the table < 2^-192
LNM3 = (LN_M3[0] << F) // LN_M3[1]
LNM2 = (LN_M2[0] << F) // LN_M2[1]

# ---------- bit-exact emulation of include/pqspark/gauss.h ----------
M256 = (1 << 256) - 1
def mul(a, b): return (a * b >> F) & M256
def exp_neg(t):
    big = (t >> F) >= 128
    hi = (t >> (F - 6)) & 63                                          # top six fraction bits
    r = t & ((ONE >> 6) - 1)                                          # the rest, below 2^-6
    acc = INVF[NT]
    for n in range(NT - 1, -1, -1):
        acc = (INVF[n] - mul(r, acc)) & M256
    for j in range(1, 7):
        acc = mul(acc, EF[j] if (hi >> (6 - j)) & 1 else ONE)
    ti = (t >> F) & 127
    for j in range(7):
        acc = mul(acc, E[j] if (ti >> j) & 1 else ONE)
    return 0 if big else acc
def inv_rat(num, den): return min((num << 256) // den, M256)        # floor(2^256 num / den), num/den <= 1
def from_rat(v, inv): return (v * inv >> 64) & M256                  # v * num/den in fixed point
def recip(d):                                                         # 1/d for d in [1, 2], Newton from 3/4
    w = 3 * ONE // 4
    for _ in range(9): w = mul(w, (2 * ONE - mul(d, w)) & M256)
    return w
def accept_prob(lnm, blocks):
    """blocks: (dot, vv, N, Dn) with sigma^2 = N/Dn; returns 2^192 * rho as computed."""
    a, h = 0, 0
    for dot, vv, N, Dn in blocks:
        inv = inv_rat(Dn, N)
        t = from_rat(abs(dot), inv)
        a = (a + (t if dot >= 0 else -t)) & M256
        h = (h + from_rat(vv, inv)) & M256
    if a >> 255: a = (-a) & M256
    e1 = (lnm + a - (h >> 1)) & M256
    if e1 >> 255: e1 = 0
    x, y = exp_neg(e1), exp_neg((2 * a) & M256)
    return 2 * mul(x, recip((ONE + y) & M256)) & M256

# ---------- error checks against the truth ----------
def truth_exp(t): return exp_neg_w(t, ONE) >> (W - F)                 # exp(-t / 2^192) * 2^192, floor
def check_exp(rng, n):
    worst = 0
    pts = [0, 1, ONE - 1, ONE, (128 << F) - 1, 128 << F, (127 << F) + ONE - 1] + [rng.randrange(130 << F) for _ in range(n)]
    pts += [rng.randrange(ONE) for _ in range(n)] + [(rng.randrange(128) << F) | rng.randrange(1 << 20) for _ in range(n)]
    for t in pts:
        worst = max(worst, abs(exp_neg(t) - truth_exp(t)))
    return worst
def truth_rho(lnm, blocks):
    """rho at 2^-W from exact rationals: 2 exp(vv/2 - lnM - |a|) / (1 + exp(-2|a|)), capped where vv/2 > lnM + |a|."""
    from fractions import Fraction as Fr
    a = sum(Fr(dot * Dn, N) for dot, vv, N, Dn in blocks)
    h = sum(Fr(vv * Dn, 2 * N) for dot, vv, N, Dn in blocks)
    e1 = max(Fr(lnm[0], lnm[1]) + abs(a) - h, Fr(0))
    x = exp_neg_w(e1.numerator, e1.denominator)
    y = exp_neg_w((2 * abs(a)).numerator, (2 * abs(a)).denominator)
    return (2 * x << W) // (ONEW + y) >> (W - F)

if __name__ == '__main__':
    rng = random.Random(1)
    we = check_exp(rng, 3000)
    print('exp_neg: largest error %d units of 2^-192 (bound used in the analysis: 2^9 = 512)' % we)
    assert we <= 512
    # rejection probability on random blocks shaped like the joint step (sigma_1^2 = 28224 alpha2, sigma_b^2 = 147456/25,
    # sigma_e^2 = 337 alpha2) and the z2 step (sigma_2^2 = 28224 * 64 * m2)
    vecs, worst, rhos = [], 0, []
    from math import isqrt
    def blk(N, Dn, share):  # a block as the prover sees it: ||v||^2_S = share, z = y + b v with y ~ D_S
        vv = max(1, int(share * N / Dn))
        sd = isqrt(N * vv // Dn)  # sigma ||v||
        return (rng.choice((-1, 1)) * vv + rng.randrange(-3 * sd, 3 * sd + 1), vv, N, Dn)
    for i in range(400):
        a2 = rng.randrange(2000, 45000); m2 = rng.randrange(20, 60)
        N1, Ne, N2 = 28224 * a2, 337 * a2, 28224 * 64 * m2
        if i % 2 == 0:  # joint step: shares of ||v||^2_S <= 2 ln M3 = 2.39
            blocks = [blk(N1, 1, rng.uniform(0, 0.7)), blk(147456, 25, rng.uniform(0, 0.7)), blk(Ne, 1, rng.uniform(0, 1.0))]
            lnm, name = LN_M3, 'M3'
        else:           # z2 step: ||v||^2_S <= 2 ln M2 = 0.69
            blocks = [blk(N2, 1, rng.uniform(0, 0.69))]
            lnm, name = LN_M2, 'M2'
        lnmf = LNM3 if name == 'M3' else LNM2
        got = accept_prob(lnmf, blocks)
        worst = max(worst, abs(got - truth_rho(lnm, blocks)))
        if i < 40: vecs.append((name, blocks, got))
        rhos.append(got / ONE)
    print('rejection probability: largest error %d units of 2^-192 (bound used: 2^10); rho from %.3f to %.3f' % (worst, min(rhos), max(rhos)))
    assert worst <= 1024

    limbs = lambda v: '{' + ', '.join('0x%016xULL' % ((v >> (64 * i)) & (2**64 - 1)) for i in range(4)) + '}'
    with open(os.path.join(HERE, '..', 'include', 'pqspark', 'gauss_consts.h'), 'w') as f:
        f.write('// Generated by tools/gen_pqspark_gauss.py. Fixed point: four 64-bit limbs, least significant first, value / 2^192.\n')
        f.write('#pragma once\n#include <cstdint>\nnamespace pqspark::gauss {\n')
        f.write('inline constexpr int NT = %d, NCDT = %d;\n' % (NT, len(CDT)))
        f.write('// 2^192 * Pr[y > i] for the base sampler D_{Z>=0} with weight exp(-y^2 / 8)\n')
        f.write('inline constexpr uint64_t CDT[NCDT][4] = {\n' + ',\n'.join('    ' + limbs(v) for v in CDT) + '};\n')
        f.write('// 1/n! for n = 0..NT\n')
        f.write('inline constexpr uint64_t INVF[NT + 1][4] = {\n' + ',\n'.join('    ' + limbs(v) for v in INVF) + '};\n')
        f.write('// exp(-2^-j), j = 1..6 (entry 0 unused)\n')
        f.write('inline constexpr uint64_t EXPF[7][4] = {\n' + ',\n'.join('    ' + limbs(v) for v in EF) + '};\n')
        f.write('// exp(-2^j), j = 0..6\n')
        f.write('inline constexpr uint64_t EXP2J[7][4] = {\n' + ',\n'.join('    ' + limbs(v) for v in E) + '};\n')
        f.write('inline constexpr uint64_t LN_M3[4] = %s; // 43/36\n' % limbs(LNM3))
        f.write('inline constexpr uint64_t LN_M2[4] = %s; // 25/72\n' % limbs(LNM2))
        f.write('} // namespace pqspark::gauss\n')
    with open(os.path.join(HERE, '..', 'tests', 'vectors', 'gauss.txt'), 'w') as f:
        f.write('# exp t_hex result_hex   (fixed point / 2^192, written by tools/gen_pqspark_gauss.py)\n')
        for t in [0, ONE, (3 << F) // 7, 128 << F, (127 << F) + ONE - 1] + [rng.randrange(130 << F) for _ in range(30)]:
            f.write('exp %x %x\n' % (t, exp_neg(t)))
        f.write('# rho M3|M2 nblocks (dot vv N Dn)... result_hex\n')
        for name, blocks, got in vecs:
            f.write('rho %s %d %s %x\n' % (name, len(blocks), ' '.join('%d %d %d %d' % b for b in blocks), got))
    print('CDT entries %d, wrote include/pqspark/gauss_consts.h and tests/vectors/gauss.txt' % len(CDT))
