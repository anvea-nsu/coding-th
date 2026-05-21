import sys
import json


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


def sign(val: float) -> float:
    return 1 if val >= 0 else -1


def f_elem(a: float, b: float) -> float:
    return sign(a) * sign(b) * min(abs(a), abs(b))


def g_elem(a: float, b: float, x: int) -> float:
    return b + (1 - 2 * x) * a


def f_vec(s: list) -> list:
    half = len(s) // 2
    return [f_elem(s[i], s[half + i]) for i in range(half)]


def g_vec(s: list, x: list) -> list:
    half = len(s) // 2
    return [g_elem(s[i], s[half + i], x[i]) for i in range(half)]


def HD(val: float) -> int:
    return 0 if val >= 0 else 1


def lsb_pos(i: int, m: int) -> int:
    if i == 0:
        return m
    
    pos = 0
    while (i >> pos) & 1 == 0:
        pos += 1
    return pos


def row_of_Am(m: int, i: int) -> list:
    """
    Строка i матрицы A^m над GF(2).
    g_i[j] = 1 тогда и только тогда, когда j является подмаской i
    (т.е. (j & i) == j).
    """
    N = 1 << m
    return [1 if (j & i) == j else 0 for j in range(N)]


def fmt_float(x):
    if isinstance(x, float):
        # Убираем лишние нули, но оставляем ≥ 1 знак после точки
        s = f"{x:.4f}".rstrip('0').rstrip('.')
        return s if '.' in s else s + '.0'
    return str(x)


def fmt_vec(v, is_float=True):
    if is_float:
        return "[" + ",  ".join(fmt_float(x) for x in v) + "]"
    return "[" + ", ".join(str(x) for x in v) + "]"


def print_LT(LT, m, highlight_row=None):
    """Печатает всю таблицу LT."""
    print("  ┌─── LT ─────────────────────────")
    for r in range(m + 1):
        marker = " ◄" if r == highlight_row else ""
        print(f"  │ LT[{r}] = {fmt_vec(LT[r])}{marker}")
    print("  └────────────────────────────────")


def print_B(B, m, highlight_row=None):
    """Печатает всю таблицу B."""
    print("  ┌─── B ──────────────────────────")
    for r in range(m):
        marker = " ◄" if r == highlight_row else ""
        print(f"  │  B[{r}] = {fmt_vec(B[r], is_float=False)}{marker}")
    print("  └────────────────────────────────")



def 

def decode_alg2(m: int, F: list, LLR: list, verbose: bool = True) -> tuple:
    N = 1 << m
    F_set = set(F)

    # ── Инициализация ──────────────────────────────────────────────────
    # LT[r] имеет 2^r элементов (r = 0..m)
    LT = [[0.0] * (1 << r) for r in range(m + 1)]
    LT[m] = list(LLR)

    # B[r] имеет 2^r элементов (r = 0..m-1)
    B  = [[0]   * (1 << r) for r in range(m)]

    u = [0] * N

    if verbose:
        sep = "═" * 54
        print(f"\n{sep}")
        print("  ИНИЦИАЛИЗАЦИЯ")
        print(f"{sep}")
        print(f"  m = {m},  N = {N}")
        print(f"  Замороженные позиции F = {sorted(F_set)}")
        print(f"  Свободные позиции    I = {[i for i in range(N) if i not in F_set]}")
        print(f"  ż = {fmt_vec(LLR)}")
        print()
        print_LT(LT, m, highlight_row=m)
        print_B(B, m)

    # ── Основной цикл ─────────────────────────────────────────────────
    for i in range(N):
        l = lsb_pos(i, m)

        if verbose:
            thin = "─" * 54
            print(f"\n{thin}")
            i_bin = format(i, f'0{m}b')
            print(f"  i = {i}  ({i_bin}₂)    l(i) = {l}")
            print(f"{thin}")

        # ── Обновление LT ─────────────────────────────────────────────
        if verbose:
            print("  [Обновление LT]")

        if l != m:
            w = list(B[l])
            if verbose:
                print(f"  w = B[{l}] = {fmt_vec(w, is_float=False)}")
            LT[l] = g_vec(LT[l + 1], w)
            if verbose:
                print(f"  LT[{l}] ← g(LT[{l+1}], w) = {fmt_vec(LT[l])}")
        else:
            if verbose:
                print(f"  l = m = {m}: шаг LT[{l}]=g(…) пропускается")

        for j in range(l - 1, -1, -1):
            old = list(LT[j + 1])
            LT[j] = f_vec(LT[j + 1])
            if verbose:
                print(f"  LT[{j}] ← f(LT[{j+1}]) = f({fmt_vec(old)}) = {fmt_vec(LT[j])}")

        if verbose:
            print()
            print_LT(LT, m, highlight_row=0)

        # ── Решение ───────────────────────────────────────────────────
        llr_val = LT[0][0]
        if i in F_set:
            u[i] = 0
            if verbose:
                print(f"  i={i} ∈ F (заморожено)  →  u[{i}] = 0")
        else:
            u[i] = HD(llr_val)
            if verbose:
                sign_str = "≥ 0" if llr_val >= 0 else "< 0"
                print(f"  LT[0][0] = {fmt_float(llr_val)} ({sign_str})"
                      f"  →  u[{i}] = HD({fmt_float(llr_val)}) = {u[i]}")

        # ── Обновление B ──────────────────────────────────────────────
        if verbose:
            print(f"\n  [Обновление B]")

        g_i = row_of_Am(m, i)
        if verbose:
            print(f"  g_{i} = {fmt_vec(g_i, is_float=False)},  u[{i}] = {u[i]}")

        # j < l : перезапись (присваивание, не выходя за границы)
        for j in range(l - 1, -1, -1):
            size = 1 << j
            B[j] = [(u[i] * g_i[k]) % 2 for k in range(size)]
            if verbose:
                print(f"  B[{j}] ← u[{i}]·g_{i}[:{size}]"
                      f" = {fmt_vec(B[j], is_float=False)}  (перезапись)")

        # j >= l : XOR (сложение по mod 2)
        for j in range(l, m):
            size = 1 << j
            old_B = list(B[j])
            B[j] = [(B[j][k] + u[i] * g_i[k]) % 2 for k in range(size)]
            if verbose:
                print(f"  B[{j}] ← B[{j}] ⊕ u[{i}]·g_{i}[:{size}]"
                      f"  {fmt_vec(old_B, is_float=False)} ⊕ "
                      f"{fmt_vec([(u[i]*g_i[k])%2 for k in range(size)], is_float=False)}"
                      f" = {fmt_vec(B[j], is_float=False)}")

        if verbose:
            print()
            print_B(B, m)

    info_pos  = sorted(i for i in range(N) if i not in F_set)
    info_bits = [u[ip] for ip in info_pos]

    if verbose:
        sep = "═" * 54
        print(f"\n{sep}")
        print("  РЕЗУЛЬТАТ")
        print(f"{sep}")
        print(f"  û          = {u}")
        print(f"  Инф. позиции: {info_pos}")
        print(f"  Инф. слово    = {info_bits}")
        print(f"{sep}\n")

    return u, info_bits


def main():
    if len(sys.argv) != 2:
        print("Использование: python3 a2p.py config.json")
        print("               python3 a2p.py config.toml")
        sys.exit(1)

    cfg = load_config(sys.argv[1])

    m = int(cfg["m"])
    F = list(cfg["F"])
    LLR = [float(x) for x in cfg["LLR"]]
    verbose = bool(cfg["v"])

    N = 1 << m

    if len(LLR) != N:
        sys.exit(f"Ошибка: длина LLR должна быть {N}, а не {len(LLR)}")

    decode_alg2(m, F, LLR, verbose)


if __name__ == "__main__":
    main()
