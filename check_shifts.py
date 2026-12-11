"""Numerical checks for "Weighted upper frequent hypercyclicity for shifts with weight
products exp(a n^b)".  Python 3, standard library only.  No step of a proof depends on
this script; it checks some inequalities used in the proofs on finite ranges.

  1. the two-sided bound c_beta M_N e^(N^beta) <= S_N <= C_beta M_N e^(N^beta),
     in logarithmic form, for beta in {0.3, 0.5, 0.8} and N <= 10^5;
  2. the ratio #J_k / M_(H_k), which tends to 1/beta;
  3. the inequality 0 <= (n+j)^b - j^b <= n^b and the tail multiplier bound
     2(a-c)((m+j)^b-j^b) - 2a((m-n+j)^b-j^b) <= 2 a0 d^b - 2 a0 (m-n)^b
     at random parameters.
"""
import math
import random

random.seed(20261211)
failures = 0


def report(name, ok, detail=""):
    global failures
    if not ok:
        failures += 1
    print(("PASS " if ok else "FAIL ") + name + ("  " + detail if detail else ""))


# 1. S_N bounds, in logs
def logaddexp(x, y):
    if x < y:
        x, y = y, x
    return x + math.log1p(math.exp(y - x))


for beta in (0.3, 0.5, 0.8):
    Cb = 1 + 1 / beta
    cb = math.exp(-beta * 2 ** (1 - beta))
    logS = -math.inf
    last_bad_low = 0
    upper_ok = True
    for N in range(1, 100001):
        logS = logaddexp(logS, N ** beta)
        base = N ** beta + (1 - beta) * math.log(N)   # log(M_N e^(N^beta))
        if logS > base + math.log(Cb) + 1e-9:
            upper_ok = False
        if logS < base + math.log(cb) - 1e-9:
            last_bad_low = N
    report("S_N upper bound, beta=%.1f, N<=1e5" % beta, upper_ok)
    first_ok = next(N for N in range(1, 100001) if N - N ** (1 - beta) >= N / 2)
    report("S_N lower bound, beta=%.1f, for every N in [%d, 1e5] with N - M_N >= N/2" % (beta, first_ok),
           last_bad_low < first_ok, "the lower bound fails only for N <= %d" % last_bad_low)


# 2. #J_k / M_(H_k) -> 1/beta
for beta in (0.3, 0.5, 0.8):
    rows = []
    for k in (10, 100, 1000, 10000):
        Nk = math.ceil(k ** (1 / beta))
        Nk1 = math.ceil((k + 1) ** (1 / beta))
        H = Nk1 - 1
        rows.append("k=%d: %.4f" % (k, (Nk1 - Nk) / H ** (1 - beta)))
    print("INFO #J_k/M_Hk, beta=%.1f (limit %.4f): %s" % (beta, 1 / beta, "; ".join(rows)))
    worst = 0.0
    for k in range(100, 20001):
        Nk, Nk1 = math.ceil(k ** (1 / beta)), math.ceil((k + 1) ** (1 / beta))
        M = (Nk1 - 1) ** (1 - beta)
        # #J_k = beta^-1 xi^(1/beta-1) + O(1) and M_(H_k) = (k+1)^(1/beta-1) (1 + o(1))
        mvt = (1 / beta) * k ** (1 / beta - 1), (1 / beta) * (k + 1) ** (1 / beta - 1)
        if not (mvt[0] - 1 <= Nk1 - Nk <= mvt[1] + 1):
            worst = math.inf
        worst = max(worst, abs((Nk1 - Nk) - M / beta) / M)
    report("#J_k within the mean value bounds +-1 for 100<=k<=2e4, beta=%.1f" % beta, worst < math.inf,
           "max |#J_k - M_Hk/beta| / M_Hk = %.4f" % worst)

# 3. subadditivity and the tail multiplier bound
ok_sub = ok_tail = True
for _ in range(200000):
    b = random.uniform(0.01, 1.0)
    n = random.randint(0, 10 ** 6)
    j = random.randint(0, 10 ** 4)
    x = (n + j) ** b - j ** b
    if not (-1e-9 <= x <= n ** b + 1e-9 * max(1, n ** b)):
        ok_sub = False
    a0 = random.uniform(0.01, 1.0)
    a = random.uniform(a0, 1.0)
    c = random.uniform(a, 1.0)
    d = random.randint(0, 50)
    q = d + 1 + random.randint(0, 50)
    jj = random.randint(0, d)
    nn = random.randint(1, 10 ** 5)
    m = nn + q + random.randint(0, 10 ** 5)
    lhs = 2 * (a - c) * ((m + jj) ** b - jj ** b) - 2 * a * ((m - nn + jj) ** b - jj ** b)
    rhs = 2 * a0 * d ** b - 2 * a0 * (m - nn) ** b
    if lhs > rhs + 1e-7 * (1 + abs(rhs)):
        ok_tail = False
report("0 <= (n+j)^b - j^b <= n^b at 2e5 random points", ok_sub)
report("tail multiplier bound at 2e5 random points", ok_tail)

print("All checks passed" if failures == 0 else "%d checks FAILED" % failures)
