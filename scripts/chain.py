"""The scalar inequalities of Step 2, checked with 40-digit arithmetic
for every 2 <= k <= d <= 2000. Prints the worst margin of each (>= 0 is OK)."""
from mpmath import mp, mpf, sqrt

mp.dps = 40
worst = {}
for di in range(2, 2001):
    d = mpf(di)
    s = (d - 1) * sqrt(d + 1) / (d * sqrt(d) - 1)
    t = 1 / sqrt(d)
    u = s * sqrt((d + 1) / d)
    a = t + (d - 1) * u
    b = d - a
    delta = 1 - t - b
    checks = {"u >= t": u - t, "(d+1) delta >= 1 - t": (d + 1) * delta - (1 - t),
              "b >= 0": b, "t + b >= 0": t + b}
    for k in range(2, di + 1):
        l = d + 1 - k
        Z = (l - 1) * sqrt((d + 1) / d) + sqrt(k / d)
        lhs = l - Z**2 / l
        closed = (d - k) / d * (sqrt(d + 1) - sqrt(k)) / (sqrt(d + 1) + sqrt(k))
        hmin = (Z / l) * sqrt(k / d)
        for name, val in (("closed form of l - Z^2/l", -abs(lhs - closed)),
                          ("(i) h_min >= t", hmin - t),
                          ("(ii-a) l - Z^2/l >= (1-sqrt(k/d))^2", lhs - (1 - sqrt(k / d))**2),
                          ("(ii-b) (1-sqrt(k/d))^2 >= 1-t-k delta", (1 - sqrt(k / d))**2 - (1 - t - k * delta))):
            checks[name] = min(checks.get(name, val), val)
    for n, val in checks.items():
        if n not in worst or val < worst[n][0]:
            worst[n] = (val, di)
for n, (val, di) in worst.items():
    print(f"{n:42s} worst margin {float(val):+.3e} (d={di})")
