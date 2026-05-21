#!/usr/bin/env python3
"""
Алгоритм 1' — SC-декодер полярного кода.
Использование:
    python3 a1p.py config.toml
    python3 a1p.py config.json
"""

import sys
import json


# ─────────────────────────────────────────────
#  Загрузка конфига
# ─────────────────────────────────────────────

def load_config(path: str) -> dict:
    if path.endswith(".toml"):
        try:
            import tomllib
        except ImportError:
            try:
                import tomli as tomllib
            except ImportError:
                sys.exit("Для .toml нужен Python 3.11+ или: pip install tomli")
        with open(path, "rb") as f:
            return tomllib.load(f)
    else:
        with open(path, "r", encoding="utf-8") as f:
            return json.load(f)


# ─────────────────────────────────────────────
#  Элементарные операции
# ─────────────────────────────────────────────

def f_elem(a: float, b: float) -> float:
    s = (1 if a >= 0 else -1) * (1 if b >= 0 else -1)
    return s * min(abs(a), abs(b))


def g_elem(a: float, b: float, x: int) -> float:
    return b + (1 - 2 * x) * a


def f_vec(s: list) -> list:
    """f(s): первая и вторая половины → половина."""
    half = len(s) // 2
    return [f_elem(s[i], s[half + i]) for i in range(half)]


def g_vec(s: list, x: list) -> list:
    """g(s, x): s длины 2k, x длины k → k элементов."""
    half = len(s) // 2
    return [g_elem(s[i], s[half + i], x[i]) for i in range(half)]


def HD(val: float) -> int:
    return 0 if val >= 0 else 1


# ─────────────────────────────────────────────
#  Матричные операции над GF(2)
# ─────────────────────────────────────────────

def matvec_gf2(M: list, v: list) -> list:
    """Умножение вектора-строки v на матрицу M над GF(2): v · M."""
    n = len(v)
    m = len(M[0])
    result = [0] * m
    for j in range(m):
        s = 0
        for i in range(n):
            s ^= v[i] & M[i][j]
        result[j] = s
    return result


def row_of_Am(m: int, i: int) -> list:
    """Строка i матрицы A^m: g_i[j] = 1 iff (j & i) == j."""
    N = 1 << m
    return [1 if (j & i) == j else 0 for j in range(N)]


def build_Am(m: int) -> list:
    """Построить A^m как список строк."""
    N = 1 << m
    return [row_of_Am(m, i) for i in range(N)]


# ─────────────────────────────────────────────
#  Форматирование вывода
# ─────────────────────────────────────────────

def fmt_float(x):
    s = f"{x:.4f}".rstrip('0').rstrip('.')
    return s if '.' in s else s + '.0'


def fmt_vec_f(v):
    return "[" + ",  ".join(fmt_float(x) for x in v) + "]"


def fmt_vec_i(v):
    return "[" + ", ".join(str(x) for x in v) + "]"


# ─────────────────────────────────────────────
#  Алгоритм 1'
# ─────────────────────────────────────────────

def decode_alg1(m: int, F: list, z_dot: list, verbose: bool = True) -> tuple:
    N = 1 << m
    F_set = set(F)

    # Предвычисляем матрицы A^0, A^1, ..., A^(m-1)
    Am_list = [build_Am(j) for j in range(m)]

    u = [0] * N

    if verbose:
        sep = "═" * 58
        print(f"\n{sep}")
        print("  ИНИЦИАЛИЗАЦИЯ")
        print(f"{sep}")
        print(f"  m = {m},  N = {N}")
        print(f"  Замороженные позиции F = {sorted(F_set)}")
        print(f"  Свободные позиции    I = {[i for i in range(N) if i not in F_set]}")
        print(f"  ż = {fmt_vec_f(z_dot)}")
        print(f"  u = {fmt_vec_i(u)}  (инициализация нулями)")
        print(f"{sep}")

    for i in range(N):
        if verbose:
            thin = "─" * 58
            i_bin = format(i, f'0{m}b')
            print(f"\n{thin}")
            print(f"  i = {i}  ({i_bin}₂)")
            print(f"{thin}")

        if i in F_set:
            if verbose:
                print(f"  i={i} ∈ F (заморожено) → u[{i}] = 0, пропускаем")
            continue

        # ── Сброс L и v для каждого i ─────────────────────────────────
        L = list(z_dot)
        v = list(u)

        if verbose:
            print(f"  Сброс:  L = ż = {fmt_vec_f(L)}")
            print(f"          v = û = {fmt_vec_i(v)}")

        # ── Внутренний цикл j = m-1 ... 0 ─────────────────────────────
        for j in range(m - 1, -1, -1):
            bit_j = (i >> j) & 1   # j-й бит числа i

            if verbose:
                print(f"\n  j={j}: i[{j}] = {bit_j}   "
                      f"|L|={len(L)}, |v|={len(v)}")

            if bit_j == 1:
                # L = g(L, v^α · A^j),  v = v^β
                half = len(v) // 2
                v_alpha = v[:half]
                v_beta  = v[half:]

                Aj = Am_list[j]            # матрица A^j (размер 2^j × 2^j)
                vA = matvec_gf2(Aj, v_alpha)  # v^α · A^j над GF(2)

                if verbose:
                    print(f"  ветка g:")
                    print(f"    v^α = {fmt_vec_i(v_alpha)}")
                    if j > 0:
                        print(f"    A^{j} (строки):")
                        for row in Aj:
                            print(f"          {fmt_vec_i(row)}")
                    else:
                        print(f"    A^0 = [1]")
                    print(f"    v^α · A^{j} = {fmt_vec_i(vA)}")
                    print(f"    L  = {fmt_vec_f(L)}")
                    new_L = g_vec(L, vA)
                    print(f"    g(L, v^α·A^{j}) = {fmt_vec_f(new_L)}")
                    print(f"    v^β = {fmt_vec_i(v_beta)}")
                    L = new_L
                    v = v_beta
                else:
                    L = g_vec(L, vA)
                    v = v_beta

            else:
                # L = f(L),  v = v^α
                half = len(v) // 2
                v_alpha = v[:half]

                if verbose:
                    print(f"  ветка f:")
                    print(f"    L  = {fmt_vec_f(L)}")
                    new_L = f_vec(L)
                    print(f"    f(L) = {fmt_vec_f(new_L)}")
                    print(f"    v^α = {fmt_vec_i(v_alpha)}")
                    L = new_L
                    v = v_alpha
                else:
                    L = f_vec(L)
                    v = v_alpha

        # ── Решение ───────────────────────────────────────────────────
        llr_val = L[0]
        u[i] = HD(llr_val)
        sign_str = "≥ 0" if llr_val >= 0 else "< 0"

        if verbose:
            print(f"\n  L[0] = {fmt_float(llr_val)} ({sign_str})"
                  f"  →  u[{i}] = HD({fmt_float(llr_val)}) = {u[i]}")
            print(f"  û = {fmt_vec_i(u)}")

    # ── Итог ──────────────────────────────────────────────────────────
    info_pos  = sorted(i for i in range(N) if i not in F_set)
    info_bits = [u[ip] for ip in info_pos]

    if verbose:
        sep = "═" * 58
        print(f"\n{sep}")
        print("  РЕЗУЛЬТАТ")
        print(f"{sep}")
        print(f"  û             = {u}")
        print(f"  Инф. позиции  = {info_pos}")
        print(f"  Инф. слово    = {info_bits}")
        print(f"{sep}\n")

    return u, info_bits


# ─────────────────────────────────────────────
#  main
# ─────────────────────────────────────────────

def main():
    if len(sys.argv) != 2:
        print("Использование: python3 a1p.py config.toml")
        print("               python3 a1p.py config.json")
        sys.exit(1)

    cfg   = load_config(sys.argv[1])
    m     = int(cfg["m"])
    F     = list(cfg["F"])
    z_dot = [float(x) for x in cfg["z_dot"]]
    N     = 1 << m

    if len(z_dot) != N:
        sys.exit(f"Ошибка: длина z_dot должна быть {N}, а не {len(z_dot)}")

    decode_alg1(m, F, z_dot, verbose=True)


if __name__ == "__main__":
    main()
