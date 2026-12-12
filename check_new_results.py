"""Symbolic checks for the results added in the revision.
1. Burgers equation: the canonical residual of U = A + B*Y equals D(G) with
   G = DU - U^2 + cU, and the canonical coefficients of G are as in Theorem 5.6.
2. Burgers Family I example A = z^2, Q = (z^3 - c z)/2.
3. Compound KdV-Burgers equation: the family (9.3) and the kink (9.4)."""
import sympy as sp
z, Y, c, K = sp.symbols('z Y c K')

def red(F, Q):
    P = sp.Poly(sp.expand(F), Y); out = 0
    for (k,), co in P.terms(): out += co*Q**(k//2)*Y**(k % 2)
    return sp.expand(out)

def D2(F, Q):  # derivation for k = 2
    return red(sp.diff(F, z)*Y + sp.diff(F, Y)*sp.diff(Q, z)/2, Q)

# 1. Burgers, generic degrees
a = sp.symbols('a0:4'); b = sp.symbols('b0:3'); q = sp.symbols('q0:5')
A = sum(a[i]*z**i for i in range(4)); B = sum(b[i]*z**i for i in range(3)); Q = sum(q[i]*z**i for i in range(5))
U = A + B*Y
N = red(D2(D2(U, Q), Q) - 2*U*D2(U, Q) + c*D2(U, Q), Q)
G = red(D2(U, Q) - U**2 + c*U, Q)
assert sp.expand(red(D2(G, Q), Q) - N) == 0
P = sp.Poly(G, Y)
assert sp.expand(P.coeff_monomial(Y) - (sp.diff(A, z) - 2*A*B + c*B)) == 0
assert sp.expand(P.coeff_monomial(1) - (sp.diff(B, z)*Q + B*sp.diff(Q, z)/2 - A**2 - B**2*Q + c*A)) == 0
print('1. Burgers reduction verified')

# 2. Burgers Family I example
Q1 = (z**3 - c*z)/2; D1 = lambda F: sp.expand(sp.diff(F, z)*Q1)
U0 = z**2; U1 = D1(U0); U2 = D1(U1)
assert sp.expand(U2 - 2*U0*U1 + c*U1) == 0
print('2. Burgers Family I example verified')

# 3. Compound KdV-Burgers family and kink
a0, a1, q0, aa, nu, bb = sp.symbols('a0 a1 q0 a nu b')
Qr = z**2 + q0; Dr = lambda F: sp.expand(sp.diff(F, z)*Qr)
V = [a0 + a1*z]
for _ in range(3): V.append(Dr(V[-1]))
R = sp.expand(V[3] - nu*V[2] + aa*V[0]*V[1] + bb*V[0]**2*V[1] - c*V[1])
sub = {a1: sp.sqrt(-6/bb)}; sub[a0] = nu/(bb*sub[a1]) - aa/(2*bb); sub[c] = aa*sub[a0] + bb*sub[a0]**2 + 2*q0
assert sp.simplify(R.subs(sub)) == 0
w, lam = sp.symbols('w lambda', real=True); Bp = sp.symbols('B', positive=True)
b_ = -Bp; a1_ = sp.sqrt(-6/b_); a0_ = nu/(b_*a1_) - aa/(2*b_); c_ = aa*a0_ + b_*a0_**2 - 2*lam**2
Uk = a0_ - a1_*lam*sp.tanh(lam*w)
Nk = sp.diff(Uk, w, 3) - nu*sp.diff(Uk, w, 2) + aa*Uk*sp.diff(Uk, w) + b_*Uk**2*sp.diff(Uk, w) - c_*sp.diff(Uk, w)
assert sp.simplify(Nk.rewrite(sp.exp)) == 0
print('3. Compound KdV-Burgers family and kink verified')
