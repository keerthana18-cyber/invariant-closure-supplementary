"""Exact-degree audit for the compound KdV-Burgers equation
   u_t + a u u_x + b u^2 u_x - nu u_xx + u_xxx = 0, reduced
   U''' - nu U'' + a U U' + b U^2 U' - c U' = 0.
   Over C the scalings w -> w/nu, U -> sigma U normalise nu = 1, b = 6;
   a and c remain unknown. Same procedure as audit612.py (class B, no Stage 1 input)."""
import sympy as sp, sys, os, json, time, multiprocessing as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from search import red, D
z, Y = sp.symbols('z Y')
def normQ(k, m):
    if k == 1 and m == 1: q1 = sp.Symbol('q1'); return q1*z, [q1], q1, []
    if k == 1 and m == 2: q0 = sp.Symbol('q0'); return z**2+q0, [q0], 1, []
    if k == 2 and m == 1: return z, [], 1, []
    if k == 2 and m == 2:
        q2, q0 = sp.symbols('q2 q0'); return q2*z**2+q0, [q2, q0], q2, [q0]
    if k == 2 and m == 3:
        g2, g3 = sp.symbols('g2 g3'); return 4*z**3-g2*z-g3, [g2, g3], 1, []
    if k == 2 and m == 4:
        q2, q1, q0 = sp.symbols('q2 q1 q0')
        return z**4+q2*z**2+q1*z+q0, [q2, q1, q0], 1, [q1, 4*q0-q2**2]
    raise ValueError
c, aa = sp.symbols('c a')
f = lambda U: U[3]-U[2]+aa*U[0]*U[1]+6*U[0]**2*U[1]-c*U[1]
def build(k, m, dA, dB):
    Q, qv, qlead, sqgens = normQ(k, m)
    a = sp.symbols(f'a0:{dA+1}') if dA >= 0 else ()
    b = sp.symbols(f'b0:{dB+1}') if dB >= 0 else ()
    U0 = sum(a[i]*z**i for i in range(len(a))) + (sum(b[i]*z**i for i in range(len(b)))*Y if b else 0)
    Us = [U0]
    for _ in range(3): Us.append(D(Us[-1], Q, k))
    R = red(sp.expand(f(Us)), Q, k)
    eqs = []
    if k == 1: eqs = sp.Poly(R, z).coeffs()
    else:
        for j in range(2): eqs += sp.Poly(sp.Poly(R, Y).coeff_monomial(Y**j), z).coeffs()
    lead = ([a[-1]] if dA >= 0 else []) + ([b[-1]] if b else [])
    unk = list(qv)+list(a)+list(b)+[c, aa]
    return eqs, unk, sp.prod(lead)*qlead, sqgens, Q, a, b
def consistent(eqs, unk, nz):
    s = sp.Symbol('sigma_')
    G = sp.groebner(list(eqs)+[s*nz-1], *unk, s, order='grevlex')
    return list(G.exprs) != [1]
def case(args, out):
    k, m, dA, dB = args; t = time.time()
    eqs, unk, nz, sqgens, Q, a, b = build(k, m, dA, dB)
    if not consistent(eqs, unk, nz):
        out.put(('NO_SOLUTION_CERTIFIED', 'inconsistent', time.time()-t)); return
    if k == 2 and sqgens and not any(consistent(eqs, unk, nz*g) for g in sqgens):
        out.put(('NO_SOLUTION_CERTIFIED', 'square locus only', time.time()-t)); return
    out.put(('CONSISTENT', '', time.time()-t))
def cases():
    L = [(1, 1, dA, -1) for dA in range(1, 5)] + [(1, 2, dA, -1) for dA in range(1, 5)]
    for m in (1, 2):
        L += [(2, m, dA, dB) for dA in range(-1, 5) for dB in range(-1, 4) if not (dB == -1 and dA <= 0)]
    L += [(2, 3, dA, dB) for dA in range(-1, 6) for dB in range(-1, 5) if not (dB == -1 and dA <= 0)]
    L += [(2, 4, dA, dB) for dA in range(-1, 4) for dB in range(-1, 3) if not (dB == -1 and dA <= 0)]
    return L
if __name__ == '__main__':
    TL = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    resf = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'results_ckdvb.jsonl')
    done = set()
    if os.path.exists(resf):
        for l in open(resf): done.add(tuple(json.loads(l)['case']))
    todo = [cs for cs in cases() if tuple(cs) not in done]
    print(len(cases()), 'cases;', len(todo), 'to do', flush=True)
    running = []
    while todo or running:
        while todo and len(running) < 2:
            cs = todo.pop(0); q = mp.Queue(); p = mp.Process(target=case, args=(cs, q)); p.start()
            running.append((cs, p, q, time.time()))
        time.sleep(0.2)
        for r in running[:]:
            cs, p, q, t0 = r
            msg = None
            if not q.empty(): msg = q.get()
            if msg or not p.is_alive() or time.time()-t0 > TL:
                if not msg: p.terminate(); msg = ('UNRESOLVED', 'timeout', time.time()-t0)
                with open(resf, 'a') as fh: fh.write(json.dumps({'case': list(cs), 'status': msg[0], 'note': msg[1], 'time': round(msg[2], 2)})+'\n')
                print(cs, msg[0], round(msg[2], 1), flush=True)
                running.remove(r)
