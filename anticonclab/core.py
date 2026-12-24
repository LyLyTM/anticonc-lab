"""Anticoncentration cho tong cac bien uniform roi rac: tinh exact.

Mo hinh: S = X_1 + ... + X_l, X_i doc lap, uniform tren {0, ..., N-1}
(doi tam khong anh huong xac suat diem). Dai luong trung tam

    R(N, l) = p_max * N * sqrt(l),   p_max = max_s P(S = s),

va can cua Axenovich-Yuster (arXiv:2612.38687, chi doc abstract) la
R(N, l) <= sqrt(8/pi) ~ 1.5958, hang so toi uu.

Moi phan phoi o day tinh bang so nguyen exact (cua so truot) hoac
Fraction; so thuc chi dung cho ti so/logarit/FFT-so. Thu vien chuan thuan.
"""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
import math

C_BOUND = math.sqrt(8.0 / math.pi)          # hang so cua abstract
C_LOCAL = math.sqrt(6.0 / math.pi)          # gioi han N -> vo cung (Irwin-Hall)
PI_UPPER = Fraction(314159265358980, 10**14)  # pi < 3.14159265358980


# ---------------------------------------------------------------- phan phoi
def convolve_uniform(counts, n):
    """Chap mot lan voi uniform {0..n-1} bang cua so truot, so nguyen exact."""
    out = [0] * (len(counts) + n - 1)
    window = 0
    for i in range(len(out)):
        if i < len(counts):
            window += counts[i]
        if i - n >= 0:
            window -= counts[i - n]
        out[i] = window
    return out


def counts(n, l):
    """So cach dat tong s = 0..l(n-1) cho l bien uniform {0..n-1}."""
    d = [1]
    for _ in range(l):
        d = convolve_uniform(d, n)
    return d


def counts_upto(n, l_max):
    """Danh sach counts(n, l) cho l = 1..l_max, dung lai phan phoi truoc."""
    d = [1]
    out = []
    for _ in range(l_max):
        d = convolve_uniform(d, n)
        out.append(d)
    return out


def p_max(n, l):
    """max_s P(S = s) dang Fraction exact."""
    return Fraction(max(counts(n, l)), n ** l)


def ratio(n, l, p=None):
    """R(n, l) = p_max * n * sqrt(l) (float)."""
    if p is None:
        p = p_max(n, l)
    return float(p) * n * math.sqrt(l)


def ratios_upto(n, l_max):
    """[R(n, 1), ..., R(n, l_max)] tinh tang dan."""
    return [ratio(n, l, Fraction(max(d), n ** l))
            for l, d in enumerate(counts_upto(n, l_max), start=1)]


def bound_certified(n, l):
    """Chung nhan exact p_max^2 <= 8/(pi n^2 l) bang can tren cua pi.

    Bat dang thuc tuong duong pi <= 8/(p_max^2 n^2 l); dung
    pi < PI_UPPER nen chi can PI_UPPER <= ve phai (Fraction exact).
    """
    p = p_max(n, l)
    return PI_UPPER <= Fraction(8, 1) / (p * p * n * n * l)


def coeff_inclusion_exclusion(n, l, s):
    """He so tong s qua bao ham-loai tru: sum_j (-1)^j C(l,j) C(s-jn+l-1, l-1)."""
    total = 0
    for j in range(l + 1):
        t = s - j * n
        if t < 0:
            break
        total += (-1) ** j * math.comb(l, j) * math.comb(t + l - 1, l - 1)
    return total


def argmax_positions(n, l):
    """Cac tong s dat p_max (1 hoac 2 vi tri quanh tam l(n-1)/2)."""
    d = counts(n, l)
    m = max(d)
    return [s for s, c in enumerate(d) if c == m]


def centre_is_integer(n, l):
    """Tam l(n-1)/2 nguyen hay nua nguyen: quyet dinh dao dong chan-le."""
    return (l * (n - 1)) % 2 == 0


# ------------------------------------------------------------------ tiem can
def r_infinity(n):
    """Gioi han l -> vo cung cua R(n, l) theo dinh ly gioi han dia phuong.

    Var(X) = (n^2-1)/12 nen p_max ~ 1/sqrt(2 pi l Var) va
    R -> sqrt(6/pi) * n/sqrt(n^2-1).  n = 2 cho dung sqrt(8/pi).
    """
    return C_LOCAL * n / math.sqrt(n * n - 1)


def excess_kurtosis(n):
    """gamma2 = kappa4/sigma^4 cua uniform {0..n-1} (Fraction exact).

    sigma^2 = (n^2-1)/12, mu4 = (n^2-1)(3n^2-7)/240.
    """
    sig2 = Fraction(n * n - 1, 12)
    mu4 = Fraction((n * n - 1) * (3 * n * n - 7), 240)
    return (mu4 - 3 * sig2 * sig2) / (sig2 * sig2)


def edgeworth_gap(n, l):
    """Du doan l*(R_inf - R(n,l)) tu khai trien Edgeworth + lech tam.

    p_tam ~ phan phoi chuan * (1 + gamma2/(8l) - delta^2/(2 l sigma^2)),
    delta = 0 neu tam nguyen, 1/2 neu tam nua nguyen.
    """
    sig2 = (n * n - 1) / 12.0
    delta = 0.0 if centre_is_integer(n, l) else 0.5
    return r_infinity(n) * (-float(excess_kurtosis(n)) / 8.0
                            + delta * delta / (2.0 * sig2))


def irwin_hall_ratio(l):
    """sqrt(l) * max mat do Irwin-Hall (gioi han n -> vo cung o l co dinh).

    Mat do tong l bien uniform[0,1] dat cuc dai tai tam; tinh exact
    bang bao ham-loai tru tren cac doan giua cac nut nguyen.
    """
    # f(l/2) = 1/(l-1)! sum_j (-1)^j C(l,j) ((l/2 - j)_+)^(l-1)
    total = Fraction(0)
    for j in range(l + 1):
        t = Fraction(l, 2) - j
        if t <= 0:
            break
        total += (-1) ** j * math.comb(l, j) * t ** (l - 1)
    density = total / math.factorial(l - 1)
    return math.sqrt(l) * float(density), density


# ------------------------------------------------------- no long: co khac nhau
def counts_sizes(sizes):
    """Phan phoi tong khi bien i uniform tren {0..sizes[i]-1}."""
    d = [1]
    for n in sizes:
        d = convolve_uniform(d, n)
    return d


def p_max_sizes(sizes):
    total = 1
    for n in sizes:
        total *= n
    return Fraction(max(counts_sizes(sizes)), total)


def heterogeneous_census(n_max=8, l_max=6):
    """Quet moi da tap co {n_i} subset [2..n_max], l <= l_max.

    Tra ve dict ten-can -> (so vi pham, ti so xau nhat, da tap xau nhat)
    cho cac can ung vien tong quat hoa can goc.
    """
    candidates = {
        "sqrt(8/pi)/sqrt(sum n_i^2)":
            lambda sz: C_BOUND / math.sqrt(sum(n * n for n in sz)),
        "sqrt(8/pi)/(mean(n) sqrt(l))":
            lambda sz: C_BOUND / (sum(sz) / len(sz) * math.sqrt(len(sz))),
        "sqrt(6/pi)/sqrt(sum(n_i^2-1))":
            lambda sz: C_LOCAL / math.sqrt(sum(n * n - 1 for n in sz)),
        "sqrt(8/pi)/sqrt(sum(n_i^2-1))":
            lambda sz: C_BOUND / math.sqrt(sum(n * n - 1 for n in sz)),
    }
    result = {name: [0, 0.0, None] for name in candidates}
    total = 0
    for l in range(1, l_max + 1):
        for sz in combinations_with_replacement(range(2, n_max + 1), l):
            total += 1
            p = float(p_max_sizes(sz))
            for name, f in candidates.items():
                r = p / f(sz)
                if r > 1.0 + 1e-12:
                    result[name][0] += 1
                if r > result[name][1]:
                    result[name][1] = r
                    result[name][2] = sz
    return total, {k: tuple(v) for k, v in result.items()}


# ---------------------------------------------------------- no long: tap bat ky
def p_max_set(values, l):
    """p_max cua tong l ban sao doc lap uniform tren tap `values`."""
    d = {0: 1}
    for _ in range(l):
        nd = {}
        for s, c in d.items():
            for v in values:
                nd[s + v] = nd.get(s + v, 0) + c
        d = nd
    return Fraction(max(d.values()), len(values) ** l)


def set_census(n, m, l):
    """Moi tap con co n cua {0..m} chua 0: p_max lon nhat va cac tap dat no."""
    best = Fraction(0)
    ties = []
    for vals in combinations(range(m + 1), n):
        if vals[0] != 0:
            continue
        p = p_max_set(vals, l)
        if p > best:
            best, ties = p, [vals]
        elif p == best:
            ties.append(vals)
    return best, ties


def is_arithmetic_progression(vals):
    if len(vals) < 3:
        return True
    step = vals[1] - vals[0]
    return all(vals[i + 1] - vals[i] == step for i in range(len(vals) - 1))


# ------------------------------------------------------------- he so va phu thuoc
def p_max_weighted(coefs, n):
    """p_max cua sum a_i X_i, X_i uniform {0..n-1} doc lap."""
    d = {0: 1}
    for a in coefs:
        nd = {}
        for s, c in d.items():
            for v in range(n):
                nd[s + a * v] = nd.get(s + a * v, 0) + c
        d = nd
    return Fraction(max(d.values()), n ** len(coefs))


def p_max_common_shock(n, l, q):
    """Hon hop: voi xac suat q moi bien bang nhau (mot lan rut chung),
    con lai doc lap. q dang Fraction; tra p_max exact."""
    d = counts(n, l)
    total = n ** l
    best = Fraction(0)
    for s, c in enumerate(d):
        p = (1 - q) * Fraction(c, total)
        if s % l == 0 and s // l < n:      # tong cua l ban sao bang nhau
            p += q * Fraction(1, n)
        if p > best:
            best = p
    return best


# ------------------------------------------------------------------ Fourier
def fourier_l1_bound(n, l, steps=40000):
    """(1/2pi) int |phi(t)|^l dt, phi(t) = sin(nt/2)/(n sin(t/2)) da can tam.

    Day la can tren Fourier cho p_max; tich phan hinh thang tren luoi deu
    (ham tuan hoan) hoi tu rat nhanh. Tra float.
    """
    total = 0.0
    for i in range(steps):
        t = -math.pi + 2.0 * math.pi * i / steps
        if abs(t) < 1e-12:
            phi = 1.0
        else:
            phi = math.sin(n * t / 2.0) / (n * math.sin(t / 2.0))
        total += abs(phi) ** l
    return total / steps


# --------------------------------------------------------------- entropy / TV
def entropy(n, l):
    """Entropy Shannon (nat) cua tong."""
    total = n ** l
    return -sum((c / total) * math.log(c / total)
                for c in counts(n, l) if c)


def tv_to_normal(n, l):
    """Khoang cach bien thien tong giua phan phoi tong va chuan roi rac hoa
    cung trung binh/phuong sai (mat do chuan tai cac diem nguyen, chuan hoa)."""
    d = counts(n, l)
    total = n ** l
    mean = l * (n - 1) / 2.0
    var = l * (n * n - 1) / 12.0
    gauss = [math.exp(-(s - mean) ** 2 / (2.0 * var)) for s in range(len(d))]
    z = sum(gauss)
    return 0.5 * sum(abs(c / total - g / z) for c, g in zip(d, gauss))
