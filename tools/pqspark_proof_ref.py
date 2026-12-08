"""Independent reference for the PQ Spark proof byte layout (compressed form): decode, encode, canonical-form
checks and the integer norm bounds that need no matrices. Reads the same table as the C++ (tools/pqspark_shapes.json).
Plain Python 3. Run it: checks the committed vectors and regenerates tests/vectors/noncanonical.txt.

Layout, in order (K = 3 recursion levels, d = 64, L = bit length of q; all bit strings least significant bit first,
each message padded with zero bits to a byte boundary):
  M1        t_A1: n_cm polys, t1bits per coefficient, each <= t1max;  c* rows: 8n polys, L bits, each < q
  M2..M3    w rows of level 1, 2: n polys each
  M4        w rows of level 3: n polys;  y_e rows: 4 polys
  M5        z_e: 256 Rice(ke) values;  g rows: 4 polys
  M6        h: 4 polys without coefficients 0 and 32
  (M7)      t row and its mask: 2 polys   (hashed after the recomputed w1, which is not sent)
  c         c_0..c_31 as 5-bit values c_i + 8 <= 16
  responses z1: m1*64 Rice(k1);  z_b: 64 Rice(kb);  z21: (m2 - n_cm)*64 Rice(k2);  hint: n_cm*64 Rice(kh)
  padding   zero bits up to the shape's fixed length
Rice(k) of v: |v| >> k ones, a zero, the low k bits of |v|, then a sign bit (1 = negative) only if v != 0.
The quotient |v| >> k is at most rice_cap."""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
TABLE = json.load(open(os.path.join(HERE, 'pqspark_shapes.json')))
CAP = TABLE['rice_cap']
ROWS = {(r['n'], r['m']): r for r in TABLE['shapes']}
d, K, NY, NG, RP = 64, 3, 4, 4, 256

class Bad(ValueError): pass

class Reader:
    def __init__(self, b): self.v, self.n, self.pos = int.from_bytes(b, 'little'), 8 * len(b), 0
    def bits(self, k):
        if self.pos + k > self.n: raise Bad('proof too short')
        x = (self.v >> self.pos) & ((1 << k) - 1); self.pos += k; return x
    def fixed(self, count, width, bound, what):
        out = [self.bits(width) for _ in range(count)]
        if any(x >= bound for x in out): raise Bad(what + ' out of range')
        return out
    def rice(self, count, k, what):
        out = []
        for _ in range(count):
            q = 0
            while self.bits(1):
                q += 1
                if q > CAP: raise Bad(what + ' quotient above the cap')
            a = (q << k) | self.bits(k)
            out.append(-a if a and self.bits(1) else a)
        return out
    def align(self):
        if self.bits(-self.pos % 8): raise Bad('non-zero message padding')

class Writer:
    def __init__(self): self.v, self.pos = 0, 0
    def bits(self, x, k): self.v |= x << self.pos; self.pos += k
    def fixed(self, xs, width):
        for x in xs: self.bits(x, width)
    def rice(self, xs, k):
        for x in xs:
            a = abs(x); q = a >> k
            self.bits((1 << q) - 1, q + 1); self.bits(a & ((1 << k) - 1), k)
            if a: self.bits(int(x < 0), 1)
    def align(self): self.pos += -self.pos % 8

def fields(r):
    """(name, kind, count, parameter): the layout of one shape. 'align' ends a message."""
    n, L, q = r['n'], r['L'], r['q']
    f = [('tA1', 'fixed', r['ncm'] * d, (r['t1bits'], r['t1max'] + 1)), ('tc', 'fixed', 8 * n * d, (L, q)), ('align',)]
    for j in range(K - 1): f += [('tw%d' % (j + 1), 'fixed', n * d, (L, q)), ('align',)]
    f += [('tw%d' % K, 'fixed', n * d, (L, q)), ('tye', 'fixed', NY * d, (L, q)), ('align',),
          ('ze', 'rice', RP, r['ke']), ('tg', 'fixed', NG * d, (L, q)), ('align',),
          ('h', 'fixed', NG * (d - 2), (L, q)), ('align',), ('tv', 'fixed', 2 * d, (L, q)), ('align',),
          ('c', 'fixed', d // 2, (5, 17)),
          ('z1', 'rice', r['m1'] * d, r['k1']), ('zb', 'rice', d, r['kb']),
          ('z21', 'rice', (r['m2'] - r['ncm']) * d, r['k2']), ('hint', 'rice', r['ncm'] * d, r['kh'])]
    return f

def decode(r, proof):
    if len(proof) != r['len']: raise Bad('wrong length')
    rd, out = Reader(proof), {}
    for f in fields(r):
        if f[0] == 'align': rd.align()
        elif f[1] == 'fixed': out[f[0]] = rd.fixed(f[2], f[3][0], f[3][1], f[0])
        else: out[f[0]] = rd.rice(f[2], f[3], f[0])
    if rd.v >> rd.pos: raise Bad('non-zero padding')
    for name, bound in (('z1', 'B1sq'), ('zb', 'Bbsq'), ('ze', 'Besq')):
        if sum(x * x for x in out[name]) > r[bound]: raise Bad(name + ' too long')
    if sum(x * x for x in out['z21']) > r['B2sq']: raise Bad('z21 too long')   # the full check adds u, which needs the key
    return out

def encode(r, x, pos_of=None):
    w = Writer()
    for f in fields(r):
        if pos_of is not None and f[0] != 'align': pos_of[f[0]] = w.pos
        if f[0] == 'align': w.align()
        elif f[1] == 'fixed': w.fixed(x[f[0]], f[3][0])
        else: w.rice(x[f[0]], f[3])
    if pos_of is not None: pos_of['end'] = w.pos
    assert (w.pos + 7) // 8 <= r['len']
    return w.v.to_bytes(r['len'], 'little')

def noncanonical(r, proof):
    """Byte strings that differ from a valid proof in one rule each; every one must be rejected by the parser alone."""
    x, pos = decode(r, proof), {}
    assert encode(r, x, pos) == proof
    v = int.from_bytes(proof, 'little')
    setbits = lambda at, k: (v | (((1 << k) - 1) << at)).to_bytes(r['len'], 'little')
    out = {'tA1 above its range': setbits(pos['tA1'], r['t1bits']),
           'Z_q coefficient not below q': setbits(pos['tye'], r['L']),
           'h coefficient not below q': setbits(pos['h'] + 5 * r['L'], r['L']),
           'challenge coefficient above 16': setbits(pos['c'] + 5 * 3, 5),
           'padding bit set': setbits(8 * r['len'] - 1, 1),
           'first padding bit set': setbits(pos['end'], 1)}
    y = dict(x); y['hint'] = x['hint'][:-1] + [(CAP + 1) << r['kh']]
    out['Rice quotient above the cap'] = encode(r, y)
    apad = pos['tg'] + NG * d * r['L']
    if apad % 8: out['message padding bit set'] = setbits(apad, 1)
    for name, b in out.items():
        assert b != proof
        try: decode(r, b)
        except Bad: continue
        raise AssertionError('reference decoder accepted: ' + name)
    return out

if __name__ == '__main__':
    vec = os.path.join(HERE, '..', 'tests', 'vectors')
    lines = []
    for name, shape in (('mint', (0, 1)), ('1-2', (1, 2))):
        r = ROWS[shape]; proof = open(os.path.join(vec, name + '.bin'), 'rb').read()
        x = decode(r, proof)
        assert encode(r, x) == proof, 'decode then encode must give the same bytes'
        hist = {h: x['hint'].count(h) for h in sorted(set(x['hint']))}
        print(f"{name}: {len(proof)} bytes decode and re-encode identically; hint values {hist}")
        for what, b in noncanonical(r, proof).items():
            diff = [i for i in range(len(b)) if b[i] != proof[i]]
            lo, hi = diff[0], diff[-1] + 1
            lines.append(f"{name} {lo} {b[lo:hi].hex()} {what}")
    text = "# vector, byte offset, replacement bytes, rule broken. Generated by tools/pqspark_proof_ref.py.\n" + "\n".join(lines) + "\n"
    path = os.path.join(vec, 'noncanonical.txt')
    if '--write' in sys.argv: open(path, 'w').write(text)
    else: assert open(path).read() == text, 'tests/vectors/noncanonical.txt is stale; run with --write'
    print(f"{len(lines)} non-canonical variants rejected by the reference decoder")
