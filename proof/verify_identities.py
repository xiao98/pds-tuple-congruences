"""Finite checks behind the identities of modular functions used in the note (exact integer series).
Each identity is between modular functions on Gamma_0(6) that are holomorphic on the upper half-plane;
by the valence formula it holds as soon as it holds to O(q^(D+1)), D = bound for the number of poles
of the difference. Here everything is checked to O(q^241)."""
from ser import *
def sub(a, b): return [u - v for u, v in zip(a, b)]
def zero(a, upto): return all(c == 0 for c in a[:upto])
# (I1)  f2^3 f3^9 - 8 q f1^3 f6^9 = f1^8 f3 f6^4 / f2      <=>  1 - 8x = (phi(-q)/phi(-q^3))^4      [D = 1]
lhs = sub(eta({2: 3, 3: 9}), [8 * c for c in shift(eta({1: 3, 6: 9}), 1)])
print("I1:", zero(sub(lhs, eta({1: 8, 3: 1, 6: 4, 2: -1})), N + 1))
# (I2)  1 + x = f2^5 f6 / (f1 f3^5)                                                                [D = 1]
print("I2:", zero(sub([1 + x[0]] + x[1:], eta({2: 5, 6: 1, 1: -1, 3: -5})), N + 1))
# (I3)  U(p^n) = P_n(p), n = 1, 2, 3                                                               [D = 6n <= 18]
p = inv([1 - 8 * x[0]] + [-8 * c for c in x[1:]])
P = {1: [0, 10, -36, 27],
     2: [0, -8, 306, -2160, 5508, -5832, 2187],
     3: [0, 1, -360, 10566, -99144, 423549, -944784, 1141614, -708588, 177147]}
pp = [[1] + [0] * N]
for i in range(9): pp.append(mul(pp[-1], p))
for n in (1, 2, 3):
    u = U3(pw(p, n)); L = len(u)
    rhs = [sum(P[n][i] * pp[i][m] for i in range(len(P[n]))) for m in range(L)]
    print(f"I3 n={n}:", u == rhs, f"(checked to q^{L - 1})")
# (I4)  classical 3-dissection  f1 f2 = c (1 - u - 2u^2),  c = f6 f9^4/(f3 f18^2), u = q f3 f18^3/(f6 f9^3)
c = eta({6: 1, 9: 4, 3: -1, 18: -2}); u1 = shift(eta({3: 1, 18: 3, 6: -1, 9: -3}), 1); u2 = mul(u1, u1)
print("I4:", zero(sub(eta({1: 1, 2: 1}), mul(c, sub(sub([1] + [0] * N, u1), [2 * t for t in u2]))), N + 1))
