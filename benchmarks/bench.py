"""10 bang benchmark cho anticonc-lab. Chay: python3 -m benchmarks.bench"""
import math
import random
import time
from fractions import Fraction

from anticonclab.core import (
    C_BOUND, C_LOCAL, argmax_positions, bound_certified, centre_is_integer,
    counts, edgeworth_gap, entropy, excess_kurtosis, fourier_l1_bound,
    heterogeneous_census, irwin_hall_ratio, is_arithmetic_progression,
    p_max, p_max_common_shock, p_max_set, p_max_sizes, p_max_weighted,
    r_infinity, ratio, ratios_upto, set_census, tv_to_normal,
)


def table1_grid():
    print("== 1. R(N,l) = p_max*N*sqrt(l) so can sqrt(8/pi) = %.4f ==" % C_BOUND)
    ls = [1, 2, 3, 4, 5, 10, 20, 50, 100, 200]
    print("N\\l " + " ".join(f"{l:>7}" for l in ls) + "   R_inf")
    for n in [2, 3, 4, 5, 10, 50]:
        rs = ratios_upto(n, 200)
        print(f"{n:<3} " + " ".join(f"{rs[l-1]:7.4f}" for l in ls)
              + f"  {r_infinity(n):.4f}")
    best = (0.0, None)
    certified = 0
    total = 0
    for n in range(2, 31):
        for l, r in enumerate(ratios_upto(n, 200), start=1):
            total += 1
            if r > best[0]:
                best = (r, (n, l))
    for n in range(2, 21):
        for l in range(1, 61):
            certified += bound_certified(n, l)
    print(f"max R tren luoi N=2..30, l=1..200: {best[0]:.6f} tai {best[1]}"
          f" (can {C_BOUND:.6f}); chung nhan exact bang can tren pi:"
          f" {certified}/1140 o N=2..20, l=1..60")


def table2_small_l():
    print("\n== 2. l nho: cong thuc exact va gioi han Irwin-Hall (N -> vo cung) ==")
    for l in range(1, 9):
        row = [ratio(n, l) for n in (2, 3, 4, 5, 10, 100)]
        ih, dens = irwin_hall_ratio(l)
        print(f"l={l}: R(N=2,3,4,5,10,100)="
              + " ".join(f"{r:.4f}" for r in row)
              + f"  IrwinHall sqrt(l)f_max={ih:.4f} (f_max={dens})")
    print("l=1: R=1 moi N; l=2: R=sqrt(2) moi N (tam giac, dinh 1/N)")


def table3_sharpness():
    print("\n== 3. Tinh sac: N=2 (dong xu) tien ve can tu duoi ==")
    for l in [2, 4, 10, 20, 50, 100, 200, 400]:
        r = ratio(2, l)
        print(f"l={l:<4} R={r:.6f}  C-R={C_BOUND-r:.6f}"
              f"  l(C-R)={l*(C_BOUND-r):.4f} (du doan C/4={C_BOUND/4:.4f})")
    print("N>=3: R_inf = sqrt(6/pi)*N/sqrt(N^2-1) < C, khoang cach toi can"
          " it nhat %.4f (N=3)" % (C_BOUND - r_infinity(3)))


def table4_parity_monotonicity():
    print("\n== 4. Don dieu va dao dong chan-le (tam nguyen hay nua nguyen) ==")
    for n in range(2, 21):
        rs = ratios_upto(n, 200)
        odd = [rs[i] for i in range(2, 200, 2)]
        even = [rs[i] for i in range(3, 200, 2)]
        print(f"N={n:<3} tam nguyen khi l*(N-1) chan; day con l le>=3 tang:"
              f" {all(odd[i] <= odd[i+1] + 1e-12 for i in range(len(odd)-1))},"
              f" l chan>=4 tang:"
              f" {all(even[i] <= even[i+1] + 1e-12 for i in range(len(even)-1))},"
              f" toan bo l>=3 tang:"
              f" {all(rs[i] <= rs[i+1] + 1e-12 for i in range(2, 199))}")
    print("N le: tam luon nguyen -> R tang tu l=3; N chan: l le tam nua nguyen"
          " -> R tut xuong moi buoc chan->le, bien do giam dan")


def table5_edgeworth():
    print("\n== 5. Toc do hoi tu: l*(R_inf - R) so du doan Edgeworth ==")
    for n in [2, 3, 4, 5, 10, 50]:
        rs = ratios_upto(n, 400)
        for l in (399, 400):
            print(f"N={n:<3} l={l} l(Rinf-R)={l*(r_infinity(n)-rs[l-1]):.5f}"
                  f" du doan={edgeworth_gap(n, l):.5f}"
                  f" gamma2={float(excess_kurtosis(n)):.4f}"
                  f" tam_nguyen={centre_is_integer(n, l)}")


def table6_heterogeneous():
    print("\n== 6. No long: cac bien co co n_i khac nhau (census da tap) ==")
    total, res = heterogeneous_census(8, 6)
    print(f"{total} da tap, n_i trong 2..8, l<=6")
    for name, (viol, worst, sz) in res.items():
        print(f"  can {name:<34} vi pham {viol}/{total},"
              f" ti so xau nhat {worst:.4f} tai {sz}")


def table7_arbitrary_sets():
    print("\n== 7. No long: uniform tren tap N so nguyen bat ky (census) ==")
    for n, m, l in [(3, 9, 4), (4, 12, 3), (4, 12, 4), (5, 10, 3), (5, 10, 4)]:
        best, ties = set_census(n, m, l)
        consec = p_max(n, l)
        print(f"N={n} tap con cua [0..{m}] l={l}: p_max lon nhat={float(best):.5f}"
              f" = lien tiep {float(consec):.5f}; {len(ties)} tap dat: {ties}"
              f" (toan cap so cong: {all(is_arithmetic_progression(t) for t in ties)})")


def table8_weighted_dependent():
    print("\n== 8. Pha vo gia thiet: he so a_i va phu thuoc ==")
    patterns = [("toan 1 (10 bien)", [1] * 10), ("1..10", list(range(1, 11))),
                ("luy thua 2", [2 ** i for i in range(8)]),
                ("Fibonacci", [1, 1, 2, 3, 5, 8, 13, 21])]
    for name, coefs in patterns:
        for n in (2, 5):
            p = p_max_weighted(coefs, n)
            print(f"  {name:<16} N={n} p_max={float(p):.5f}"
                  f" p*N*sqrt(l)={float(p)*n*math.sqrt(len(coefs)):.4f}")
    rng = random.Random(20261225)
    worst = 0.0
    for _ in range(200):
        coefs = [rng.randint(1, 9) for _ in range(8)]
        worst = max(worst, float(p_max_weighted(coefs, 3)) * 3 * math.sqrt(8))
    print(f"  he so ngau nhien 1..9 (200 mau, N=3, l=8): R xau nhat {worst:.4f}"
          f" so doc lap {ratio(3, 8):.4f}")
    for q in (Fraction(1, 10), Fraction(1, 2)):
        for l in (10, 50):
            p = p_max_common_shock(5, l, q)
            print(f"  soc chung q={q} N=5 l={l}: p_max={float(p):.5f}"
                  f" R={float(p)*5*math.sqrt(l):.4f} (can {C_BOUND:.4f})")


def table9_fourier():
    print("\n== 9. Can Fourier (1/2pi) int |phi|^l so p_max that ==")
    for n in (2, 3, 5, 10):
        for l in (3, 4, 5, 10, 20):
            fb = fourier_l1_bound(n, l)
            p = float(p_max(n, l))
            print(f"  N={n:<3} l={l:<3} bound/p_max={fb/p:.4f}"
                  f" bound*N*sqrt(l)={fb*n*math.sqrt(l):.4f}")


def table10_entropy_tv():
    print("\n== 10. Entropy, ho tro hieu dung va TV toi chuan ==")
    for n, l in [(2, 10), (2, 100), (5, 20), (10, 20), (50, 5), (3, 50)]:
        h = entropy(n, l)
        p = float(p_max(n, l))
        print(f"  N={n:<3} l={l:<4} H={h:.4f} exp(H)*p_max={math.exp(h)*p:.4f}"
              f" (chuan: sqrt(e)={math.sqrt(math.e):.4f})"
              f" TV={tv_to_normal(n, l):.4f}"
              f" argmax={argmax_positions(n, l)}")


def main():
    start = time.time()
    table1_grid()
    table2_small_l()
    table3_sharpness()
    table4_parity_monotonicity()
    table5_edgeworth()
    table6_heterogeneous()
    table7_arbitrary_sets()
    table8_weighted_dependent()
    table9_fourier()
    table10_entropy_tv()
    print(f"\nTong thoi gian: {time.time()-start:.1f} giay")


if __name__ == "__main__":
    main()
