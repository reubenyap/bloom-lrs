"""Statistical distance of the prover's sampler and rejection steps (include/pqspark/gauss.h) from the ideal ones,
for every shape of tools/pqspark_shapes.json. Plain Python 3. The error terms are the bounds proved in the
soundness document (Lemma Z, remark on the sampler) and checked by tools/gen_pqspark_gauss.py:
  base table      sum over its 32 entries of the rounding error of each probability, plus the mass past the table:
                  eps_base <= 2 * 32 * 2^-192 + 2^-192 < 2^-185.9
  exp(-t)         absolute error < 2^-183 (truncations, constants, the cut-off at t >= 128 where exp(-t) < 2^-184.6)
  rejection rho   absolute error < 2^-180
A pass of the sampler accepts with probability Z (computed below). The accepted value is at distance at most
2 (eps_base + eps_exp) / Z from D_{Z,sigma} (rejection sampling with a proposal and an acceptance probability
that are each off by the stated amounts). One attempt of the prover draws n = (m1 + 1 + m2) * 64 + 256 values
and makes two rejection decisions, so its output (accept or restart, and the accepted vectors) is at distance at
most n * delta + 2 * 2^-180 from the ideal attempt."""
import json, math, os

K, D, RP = 3, 64, 256
EPS_BASE, EPS_EXP, EPS_RHO = 2 * 32 * 2.0**-192 + 2.0**-192, 2.0**-183, 2.0**-180
S0 = sum(math.exp(-y * y / 8) for y in range(64))

def k_of(N, Dn):
    k = 1
    while 4 * k * k * Dn < N: k += 1
    return k
def pass_rate(N, Dn):
    s2, k = N / Dn, k_of(N, Dn)
    mass = sum(math.exp(-x * x / (2 * s2)) for x in range(0, int(40 * math.sqrt(s2))))
    return (mass - 0.5) / (k * S0)

rows = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pqspark_shapes.json')))['shapes']
worst_delta, worst_att, worst_z, cache = 0, 0, 1, {}
for r in rows:
    n, m1, m2 = r['n'], r['m1'], r['m2']
    a2 = (m1 - (K + 1) * n) * D + (K + 1) * n
    for N, Dn in ((28224 * a2, 1), (147456, 25), (28224 * m2 * D, 1), (337 * a2, 1)):
        if (N, Dn) not in cache: cache[N, Dn] = pass_rate(N, Dn)
        z = cache[N, Dn]
        worst_z = min(worst_z, z)
        worst_delta = max(worst_delta, 2 * (EPS_BASE + EPS_EXP) / z)
    cnt = (m1 + 1 + m2) * D + RP
    worst_att = max(worst_att, cnt * worst_delta + 2 * EPS_RHO)
print('%d shapes, %d distinct widths; lowest pass rate of the sampler %.4f' % (len(rows), len(cache), worst_z))
print('per coefficient: distance <= 2^%.1f (the privacy proof asks for 2^-150)' % math.log2(worst_delta))
print('per attempt: distance <= 2^%.1f' % math.log2(worst_att))
