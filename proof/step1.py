from ser import *
# y = f2^2 f3^4 / (f1^4 f6^2);  y^2 should be a rational function of x
y = eta({2: 2, 3: 4, 1: -4, 6: -2}); y2 = mul(y, y)
print("y^2 =", ratx(y2, 6, 6, 60))
# U_3(F^k) / (f6^2/f3^4)^k  should be rational in x
F = eta({6: 1, 1: -1, 2: -1, 3: -1})
for k in (1, 2, 3, 4):
    Fk = pw(F, k); u = U3(Fk); L = len(u)
    W = eta({6: 2 * k, 3: -4 * k})[:L]
    # divide u by W (as series)
    Winv = inv(eta({6: 2 * k, 3: -4 * k}))[:L]; h = [sum(u[i] * Winv[n - i] for i in range(n + 1)) for n in range(L)]
    print("k =", k, " h_1 =", ratx(h, 4 * k + 2, 2 * k + 2, min(L, 70)))
# U_3(x^n)
for n in (1, 2, 3):
    g = U3(xpow(n, N + 1) + [0] * 0); print("U3(x^%d) =" % n, ratx(g, 8, 8, min(len(g), 70)))
