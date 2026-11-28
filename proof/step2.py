from ser import *
P = sp.symbols('p')
one = [1] + [0] * N
xs = x[:]
p = inv([1 - 8 * xs[0]] + [-8 * c for c in xs[1:]])          # p = 1/(1-8x)
r = inv([1 + xs[0]] + xs[1:])                                 # 1/(1+x)
def topoly(expr): return sp.factor(sp.cancel(expr.subs(X, (P - 1) / (8 * P))))
for n in range(1, 7):
    g = U3(pw(p, n)); R = ratx(g, 3 * n + 2, 3 * n + 2, 75)
    print(f"U3(p^{n}) =", sp.expand(sp.cancel(R.subs(X, (P - 1) / (8 * P)))))
for n in range(1, 4):
    g = U3(pw(xs, n)); R = ratx(g, 3 * n + 2, 3 * n + 2, 75)
    print(f"U3(x^{n}) =", sp.expand(sp.cancel(R.subs(X, (P - 1) / (8 * P)))))
for n in range(1, 4):
    g = U3(pw(r, n)); R = ratx(g, 3 * n + 3, 3 * n + 3, 75)
    print(f"U3((1+x)^-{n}) =", sp.factor(R), "  in p:", topoly(R))
