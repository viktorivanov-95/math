import math
import sys
import random
from decimal import Decimal, getcontext, ROUND_HALF_UP

# Вспомогательные функции
def gcd(a, b):
    while b:
        a, b = b, a % b
    return a

def check_pairwise_coprime(bases):
    for i in range(len(bases)):
        for j in range(i + 1, len(bases)):
            if gcd(bases[i], bases[j]) != 1:
                return False, (bases[i], bases[j])
    return True, None

def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True

# Точные методы
# 1.1
def ort_noprecomp(bases, residues):
    n = len(bases)
    P = 1
    for b in bases:
        P *= b
    A = 0
    for i in range(n):
        Pi = P // bases[i]
        beta = Pi % bases[i]
        mi = pow(beta, -1, bases[i])
        A += residues[i] * (mi * Pi)
    return A % P

# 1.2
def ort_noprecomp_horner(bases, residues):
    n = len(bases)
    P = 1
    for b in bases:
        P *= b
    A = 0
    for i in range(n):
        Pi = P // bases[i]
        beta = Pi % bases[i]
        mi = pow(beta, -1, bases[i])
        A = (A + residues[i] * mi * Pi) % P
    return A

# 1.3
def ort_mtf_noprecomp(bases, residues):
    n = len(bases)
    P = 1
    for b in bases:
        P *= b
    A = 0
    for i in range(n):
        Pi = P // bases[i]
        beta = Pi % bases[i]
        mi = pow(beta, bases[i] - 2, bases[i])
        A += residues[i] * (mi * Pi)
    return A % P

# 1.4 / 1.5 precompute
def ort_precomp_precompute(bases):
    n = len(bases)
    P = 1
    for b in bases:
        P *= b
    B = []
    for i in range(n):
        Pi = P // bases[i]
        mi = pow(Pi % bases[i], -1, bases[i])
        B.append(mi * Pi)
    return (P, B)

def ort_precomp_translate(bases, residues, cache):
    P, B = cache
    A = 0
    for i in range(len(bases)):
        A += residues[i] * B[i]
    return A % P

def ort_precomp_horner_translate(bases, residues, cache):
    P, B = cache
    A = 0
    for i in range(len(bases)):
        A = (A + residues[i] * B[i]) % P
    return A

# 2.1
def opss_noprecomp(bases, residues):
    n = len(bases)
    C = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            C[i][j] = pow(bases[i], -1, bases[j])
    opss = [0] * n
    opss[0] = residues[0] % bases[0]
    for i in range(1, n):
        temp = residues[i]
        for j in range(i):
            temp = (temp - opss[j]) * C[j][i] % bases[i]
        opss[i] = temp % bases[i]
    A = 0
    prod_ = 1
    for i in range(n):
        A += opss[i] * prod_
        if i < n - 1:
            prod_ *= bases[i]
    return A

# 2.2 / 2.8 precompute
def opss_precomp_precompute(bases):
    n = len(bases)
    C = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            C[i][j] = pow(bases[i], -1, bases[j])
    return C

def opss_precomp_translate(bases, residues, cache):
    C = cache
    n = len(bases)
    opss = [0] * n
    opss[0] = residues[0] % bases[0]
    for i in range(1, n):
        temp = residues[i]
        for j in range(i):
            temp = (temp - opss[j]) * C[j][i] % bases[i]
        opss[i] = temp % bases[i]
    A = 0
    prod_ = 1
    for i in range(n):
        A += opss[i] * prod_
        if i < n - 1:
            prod_ *= bases[i]
    return A

def opss_incremental_c_precomp_translate(bases, residues, cache):
    C = cache
    n = len(bases)
    opss = [0] * n
    A = 0
    w = 1
    for i in range(n):
        if i == 0:
            d = residues[0] % bases[0]
        else:
            temp = residues[i]
            for j in range(i):
                temp = (temp - opss[j]) * C[j][i] % bases[i]
            d = temp % bases[i]
        opss[i] = d
        A += d * w
        w *= bases[i]
    return A

# 2.3
def opss_direct_inverse_noprecomp(bases, residues):
    n = len(bases)
    opss = [0] * n
    w = 1
    for i in range(n):
        inv_w = pow(w, -1, bases[i]) if w % bases[i] != 0 else 0
        partial = 0
        wj = 1
        for j in range(i):
            partial += opss[j] * wj
            wj *= bases[j]
        opss[i] = ((residues[i] - partial) % bases[i]) * inv_w % bases[i]
        w *= bases[i]
    A = 0
    w = 1
    for i in range(n):
        A += opss[i] * w
        w *= bases[i]
    return A

# 2.4 / 2.9 precompute
def opss_direct_inverse_precompute(bases):
    n = len(bases)
    inv = [0] * n
    w = 1
    for i in range(n):
        inv[i] = pow(w, -1, bases[i]) if w % bases[i] != 0 else 0
        w *= bases[i]
    return inv

def opss_direct_inverse_precomp_translate(bases, residues, cache):
    inv_w = cache
    n = len(bases)
    opss = [0] * n
    w = 1
    for i in range(n):
        partial = 0
        wj = 1
        for j in range(i):
            partial += opss[j] * wj
            wj *= bases[j]
        opss[i] = ((residues[i] - partial) % bases[i]) * inv_w[i] % bases[i]
        w *= bases[i]
    A = 0
    w = 1
    for i in range(n):
        A += opss[i] * w
        w *= bases[i]
    return A

def opss_incremental_inv_w_precomp_translate(bases, residues, cache):
    inv_w = cache
    n = len(bases)
    A = 0
    w = 1
    for i in range(n):
        d = ((residues[i] - A) % bases[i]) * inv_w[i] % bases[i]
        A += d * w
        w *= bases[i]
    return A

# 2.5
def opss_mtf_noprecomp(bases, residues):
    n = len(bases)
    opss = [0] * n
    w = 1
    for i in range(n):
        w_mod = w % bases[i]
        inv_w = pow(w_mod, bases[i] - 2, bases[i]) if w_mod != 0 else 0
        partial = 0
        wj = 1
        for j in range(i):
            partial += opss[j] * wj
            wj *= bases[j]
        opss[i] = ((residues[i] - partial) % bases[i]) * inv_w % bases[i]
        w *= bases[i]
    A = 0
    w = 1
    for i in range(n):
        A += opss[i] * w
        w *= bases[i]
    return A

# 2.6
def opss_incremental_noprecomp(bases, residues):
    n = len(bases)
    C = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            C[i][j] = pow(bases[i], -1, bases[j])
    opss = [0] * n
    A = 0
    w = 1
    for i in range(n):
        if i == 0:
            d = residues[0] % bases[0]
        else:
            temp = residues[i]
            for j in range(i):
                temp = (temp - opss[j]) * C[j][i] % bases[i]
            d = temp % bases[i]
        opss[i] = d
        A += d * w
        w *= bases[i]
    return A

# 2.7
def opss_incremental_direct_inv_noprecomp(bases, residues):
    n = len(bases)
    A = 0
    w = 1
    for i in range(n):
        inv_w = pow(w, -1, bases[i]) if w % bases[i] != 0 else 0
        a_i = ((residues[i] - A) % bases[i]) * inv_w % bases[i]
        A = A + a_i * w
        w *= bases[i]
    return A

# Приближённые методы
#3.1
def rel_decimal_noprecomp(bases, residues, precision=10):
    n = len(bases)
    P = 1
    for b in bases:
        P *= b
    getcontext().prec = max(precision + 50, len(str(P)) + precision + 20)
    getcontext().rounding = ROUND_HALF_UP
    quant = Decimal(1).scaleb(-precision)
    ks = []
    for i in range(n):
        Pi = P // bases[i]
        inv = pow(Pi, -1, bases[i])
        k = (Decimal(inv) / Decimal(bases[i])).quantize(quant, rounding=ROUND_HALF_UP)
        ks.append(k)
    s = Decimal(0)
    for i in range(n):
        term = (Decimal(residues[i]) * ks[i]).quantize(quant, rounding=ROUND_HALF_UP)
        s = (s + term).quantize(quant, rounding=ROUND_HALF_UP)
    frac = (s % Decimal(1)).quantize(quant, rounding=ROUND_HALF_UP)
    return frac * Decimal(P)

#3.2
def rel_decimal_precomp_precompute(bases, precision=10):
    n = len(bases)
    P = 1
    for b in bases:
        P *= b
    getcontext().prec = max(precision + 50, len(str(P)) + precision + 20)
    getcontext().rounding = ROUND_HALF_UP
    quant = Decimal(1).scaleb(-precision)
    ks = []
    for i in range(n):
        Pi = P // bases[i]
        inv = pow(Pi, -1, bases[i])
        k = (Decimal(inv) / Decimal(bases[i])).quantize(quant, rounding=ROUND_HALF_UP)
        ks.append(k)
    return (P, ks, quant, precision)


def rel_decimal_precomp_translate(bases, residues, cache):
    P, ks, quant, precision = cache
    getcontext().prec = max(precision + 50, len(str(P)) + precision + 20)
    s = Decimal(0)
    for i in range(len(bases)):
        term = (Decimal(residues[i]) * ks[i]).quantize(quant, rounding=ROUND_HALF_UP)
        s = (s + term).quantize(quant, rounding=ROUND_HALF_UP)
    frac = (s % Decimal(1)).quantize(quant, rounding=ROUND_HALF_UP)
    return frac * Decimal(P)

#3.3
def rel_mtf_noprecomp(bases, residues, precision=10):
    n = len(bases)
    P = 1
    for b in bases:
        P *= b
    getcontext().prec = max(precision + 50, len(str(P)) + precision + 20)
    getcontext().rounding = ROUND_HALF_UP
    quant = Decimal(1).scaleb(-precision)
    ks = []
    for i in range(n):
        Pi = P // bases[i]
        beta = Pi % bases[i]
        mi = pow(beta, bases[i] - 2, bases[i])
        k = (Decimal(mi) / Decimal(bases[i])).quantize(quant, rounding=ROUND_HALF_UP)
        ks.append(k)
    s = Decimal(0)
    for i in range(n):
        term = (Decimal(residues[i]) * ks[i]).quantize(quant, rounding=ROUND_HALF_UP)
        s = (s + term).quantize(quant, rounding=ROUND_HALF_UP)
    frac = (s % Decimal(1)).quantize(quant, rounding=ROUND_HALF_UP)
    return frac * Decimal(P)

#3.4
def rel_mtf_precomp_precompute(bases, precision=10):
    n = len(bases)
    P = 1
    for b in bases:
        P *= b
    getcontext().prec = max(precision + 50, len(str(P)) + precision + 20)
    getcontext().rounding = ROUND_HALF_UP
    quant = Decimal(1).scaleb(-precision)
    ks = []
    for i in range(n):
        Pi = P // bases[i]
        beta = Pi % bases[i]
        mi = pow(beta, bases[i] - 2, bases[i])
        k = (Decimal(mi) / Decimal(bases[i])).quantize(quant, rounding=ROUND_HALF_UP)
        ks.append(k)
    return (P, ks, quant, precision)


def rel_mtf_precomp_translate(bases, residues, cache):
    P, ks, quant, precision = cache
    getcontext().prec = max(precision + 50, len(str(P)) + precision + 20)
    s = Decimal(0)
    for i in range(len(bases)):
        term = (Decimal(residues[i]) * ks[i]).quantize(quant, rounding=ROUND_HALF_UP)
        s = (s + term).quantize(quant, rounding=ROUND_HALF_UP)
    frac = (s % Decimal(1)).quantize(quant, rounding=ROUND_HALF_UP)
    return frac * Decimal(P)

#3.5
def rel_fixed_point_noprecomp(bases, residues, precision=10):
    n = len(bases)
    P = 1
    for b in bases:
        P *= b
    s_bits = max(64, int(math.ceil(precision * math.log2(10))) + 8)
    scale = 1 << s_bits
    Ks = []
    for i in range(n):
        Pi = P // bases[i]
        inv = pow(Pi, -1, bases[i])
        Ks.append((inv * scale + bases[i] // 2) // bases[i])
    S = 0
    for i in range(n):
        S += residues[i] * Ks[i]
    return (((S & (scale - 1)) * P) + (scale // 2)) >> s_bits

#3.6
def rel_fixed_point_precomp_precompute(bases, precision=10):
    n = len(bases)
    P = 1
    for b in bases:
        P *= b
    s_bits = max(64, int(math.ceil(precision * math.log2(10))) + 8)
    scale = 1 << s_bits
    Ks = []
    for i in range(n):
        Pi = P // bases[i]
        inv = pow(Pi, -1, bases[i])
        Ks.append((inv * scale + bases[i] // 2) // bases[i])
    return (P, Ks, scale, s_bits)


def rel_fixed_point_precomp_translate(bases, residues, cache):
    P, Ks, scale, s_bits = cache
    S = 0
    for i in range(len(bases)):
        S += residues[i] * Ks[i]
    return (((S & (scale - 1)) * P) + (scale // 2)) >> s_bits


# Основная программа
def main():
    print("  Проверка корректности всех методов перевода из СОК в десятичную")

    n = int(input("Количество модулей: "))
    bases = []
    for i in range(n):
        b = int(input(f"  Модуль p_{i + 1}: "))
        bases.append(b)

    ok, pair = check_pairwise_coprime(bases)
    if not ok:
        print(f"Ошибка: модули {pair[0]} и {pair[1]} не взаимно просты.")
        return

    all_prime = all(is_prime(b) for b in bases)
    print(f"\nМодули попарно взаимно просты: да")
    print(f"Все модули простые: {'да' if all_prime else 'нет'}")

    P = 1
    for b in bases:
        P *= b
    print(f"Произведение P = {P} ({len(str(P))} цифр)\n")

    # --- Выбор режима проверки ---
    print("Режим проверки:")
    print("  1 — случайные наборы остатков (генерируются автоматически)")
    print("  2 — все числа из модулярной системы (A = 0, 1, ..., P-1)")
    mode = input("Выберите режим (1/2 или 'все'): ").strip().lower()

    if mode in ("2", "все", "all"):
        if P > 100000:
            print(f"Внимание: P = {P}, перебор всех чисел может занять много времени.")
            confirm = input("Продолжить? (да/нет): ").strip().lower()
            if confirm not in ("да", "yes", "y", "д"):
                print("Отмена.")
                return
        checks = []
        for A in range(P):
            checks.append([A % b for b in bases])
        print(f"Будет проверено {len(checks)} наборов (все числа от 0 до {P - 1}).\n")
    else:
        n_sets = int(input("Сколько наборов остатков проверить? "))
        if n_sets <= 0:
            print("Ошибка: количество наборов должно быть положительным.")
            return
        checks = []
        for _ in range(n_sets):
            A = random.randrange(P)
            checks.append([A % b for b in bases])
        print(f"Сгенерировано {n_sets} случайных наборов остатков.\n")

    precision = int(input("Точность для приближённых методов (знаков после запятой): "))
    if precision < 1:
        precision = 1

    # Собираем точные методы
    exact_methods = [
        ("1.1 ort_noprecomp", lambda b, r: ort_noprecomp(b, r)),
        ("1.2 ort_noprecomp_horner", lambda b, r: ort_noprecomp_horner(b, r)),
        ("1.3 ort_mtf_noprecomp", lambda b, r: ort_mtf_noprecomp(b, r)),
        ("1.4 ort_precomp", None),
        ("1.5 ort_precomp_horner", None),
        ("2.1 opss_noprecomp", lambda b, r: opss_noprecomp(b, r)),
        ("2.2 opss_precomp", None),
        ("2.3 opss_direct_inverse_noprecomp", lambda b, r: opss_direct_inverse_noprecomp(b, r)),
        ("2.4 opss_direct_inverse_precomp", None),
        ("2.5 opss_mtf_noprecomp", lambda b, r: opss_mtf_noprecomp(b, r)),
        ("2.6 opss_incremental_noprecomp", lambda b, r: opss_incremental_noprecomp(b, r)),
        ("2.7 opss_incremental_direct_inv_noprecomp", lambda b, r: opss_incremental_direct_inv_noprecomp(b, r)),
        ("2.8 opss_incremental_c_precomp", None),
        ("2.9 opss_incremental_inv_w_precomp", None),
    ]

    # Предвычисления для точных методов с кэшем
    cache_14 = ort_precomp_precompute(bases)
    cache_22 = opss_precomp_precompute(bases)
    cache_24 = opss_direct_inverse_precompute(bases)

    # Заменяем None на вызовы с кэшем
    exact_methods = [
        ("1.1 ort_noprecomp", lambda b, r, c=None: ort_noprecomp(b, r)),
        ("1.2 ort_noprecomp_horner", lambda b, r, c=None: ort_noprecomp_horner(b, r)),
        ("1.3 ort_mtf_noprecomp", lambda b, r, c=None: ort_mtf_noprecomp(b, r)),
        ("1.4 ort_precomp", lambda b, r, c=cache_14: ort_precomp_translate(b, r, c)),
        ("1.5 ort_precomp_horner", lambda b, r, c=cache_14: ort_precomp_horner_translate(b, r, c)),
        ("2.1 opss_noprecomp", lambda b, r, c=None: opss_noprecomp(b, r)),
        ("2.2 opss_precomp", lambda b, r, c=cache_22: opss_precomp_translate(b, r, c)),
        ("2.3 opss_direct_inverse_noprecomp", lambda b, r, c=None: opss_direct_inverse_noprecomp(b, r)),
        ("2.4 opss_direct_inverse_precomp", lambda b, r, c=cache_24: opss_direct_inverse_precomp_translate(b, r, c)),
        ("2.5 opss_mtf_noprecomp", lambda b, r, c=None: opss_mtf_noprecomp(b, r)),
        ("2.6 opss_incremental_noprecomp", lambda b, r, c=None: opss_incremental_noprecomp(b, r)),
        ("2.7 opss_incremental_direct_inv_noprecomp", lambda b, r, c=None: opss_incremental_direct_inv_noprecomp(b, r)),
        ("2.8 opss_incremental_c_precomp", lambda b, r, c=cache_22: opss_incremental_c_precomp_translate(b, r, c)),
        ("2.9 opss_incremental_inv_w_precomp", lambda b, r, c=cache_24: opss_incremental_inv_w_precomp_translate(b, r, c)),
    ]

    # Приближённые методы
    cache_32 = rel_decimal_precomp_precompute(bases, precision)
    cache_34 = rel_mtf_precomp_precompute(bases, precision)
    cache_36 = rel_fixed_point_precomp_precompute(bases, precision)

    approx_methods = [
        ("3.1 rel_decimal_noprecomp", lambda b, r: rel_decimal_noprecomp(b, r, precision)),
        ("3.2 rel_decimal_precomp", lambda b, r: rel_decimal_precomp_translate(b, r, cache_32)),
        ("3.3 rel_mtf_noprecomp", lambda b, r: rel_mtf_noprecomp(b, r, precision)),
        ("3.4 rel_mtf_precomp", lambda b, r: rel_mtf_precomp_translate(b, r, cache_34)),
        ("3.5 rel_fixed_point_noprecomp", lambda b, r: rel_fixed_point_noprecomp(b, r, precision)),
        ("3.6 rel_fixed_point_precomp", lambda b, r: rel_fixed_point_precomp_translate(b, r, cache_36)),
    ]

    # Если модули не все простые — МТФ-методы (1.3, 2.5, 3.3, 3.4) некорректны,
    # их всё равно покажем, но пометим.
    mtf_labels = {"1.3 ort_mtf_noprecomp", "2.5 opss_mtf_noprecomp",
                  "3.3 rel_mtf_noprecomp", "3.4 rel_mtf_precomp"}

    # Сводные счётчики по всем наборам ---
    exact_total = {name: 0 for name, _ in exact_methods}
    exact_bad = {name: 0 for name, _ in exact_methods}
    approx_total = {name: 0 for name, _ in approx_methods}
    approx_bad = {name: 0 for name, _ in approx_methods}

    for idx, residues in enumerate(checks):
        # Для больших P не печатаем каждый набор подробно — только первые 5 и сводку
        verbose = (len(checks) <= 20)

        if verbose:
            print(f"  Набор #{idx + 1}: остатки = {residues}")

        etalon = ort_noprecomp(bases, residues)
        if verbose:
            print(f"Эталон (1.1): A = {etalon}\n")

        # Точные методы
        exact_mismatches = []
        for name, fn in exact_methods:
            try:
                val = fn(bases, residues)
                exact_total[name] += 1
                if val == etalon:
                    status = "OK"
                else:
                    status = f"Расхождение: {val}"
                    exact_mismatches.append(name)
                    exact_bad[name] += 1
                if name in mtf_labels and not all_prime:
                    status += "  (МТФ на составном модуле — ожидаемо неверно)"
                if verbose:
                    print(f"  {name:<40} {status}")
            except Exception as e:
                exact_total[name] += 1
                exact_bad[name] += 1
                exact_mismatches.append(name)
                if verbose:
                    print(f"  {name:<40} Ошибка: {e}")
        if verbose:
            print()

        # Приближённые методы
        approx_mismatches = []
        for name, fn in approx_methods:
            try:
                val = fn(bases, residues)
                approx_total[name] += 1
                dev = abs(Decimal(str(val)) - Decimal(etalon))
                status = f"A ≈ {val}, откл. = {dev}"
                if dev >= Decimal("0.5"):
                    status += "  (Расхождение)"
                    approx_mismatches.append(name)
                    approx_bad[name] += 1
                if name in mtf_labels and not all_prime:
                    status += "  (МТФ на составном модуле — ожидаемо неверно)"
                if verbose:
                    print(f"  {name:<40} {status}")
            except Exception as e:
                approx_total[name] += 1
                approx_bad[name] += 1
                approx_mismatches.append(name)
                if verbose:
                    print(f"  {name:<40} ОШИБКА: {e}")
        if verbose:
            print()

        # Итог по набору (только для подробного режима)
        if verbose:
            print("ИТОГ:")
            if not exact_mismatches:
                print("  Точные методы: расхождений нет.")
            else:
                print(f"  Точные методы: расхождения в {len(exact_mismatches)} методе(ах):")
                for m in exact_mismatches:
                    print(f"    - {m}")
            if not approx_mismatches:
                print("  Приближённые методы: расхождений нет (в пределах порога 0.5).")
            else:
                print(f"  Приближённые методы: расхождения в {len(approx_mismatches)} методе(ах):")
                for m in approx_mismatches:
                    print(f"    - {m}")
            print()

    # Сводка по всем наборам
    print(f"Сводка по всем наборам ({len(checks)} наборов)")

    print("\nТочные методы:")
    for name, _ in exact_methods:
        tot = exact_total[name]
        bad = exact_bad[name]
        if bad == 0:
            print(f"  {name:<40} OK ({tot}/{tot})")
        else:
            print(f"  {name:<40} Расхождения: {bad}/{tot}")

    print("\nПриближённые методы:")
    for name, _ in approx_methods:
        tot = approx_total[name]
        bad = approx_bad[name]
        if bad == 0:
            print(f"  {name:<40} OK ({tot}/{tot})")
        else:
            print(f"  {name:<40} Расхождения: {bad}/{tot}")


if __name__ == "__main__":
    main()
