import time
import tracemalloc
import math
import random
import statistics
import sys
from decimal import Decimal, getcontext, ROUND_HALF_UP
from fractions import Fraction
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

#Вспомогательные функции (только простые модули)
def miller_rabin(n, bases=(2, 3, 5, 7, 11)):
    if n < 2: return False
    for p in bases:
        if n == p: return True
        if n % p == 0: return False
    d = n - 1; s = 0
    while d % 2 == 0:
        d //= 2; s += 1
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == n - 1: continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1: break
        else:
            return False
    return True

def generate_primes(count, low, high, progress=True):
    primes = set()
    attempts = 0
    max_attempts = count * 1000
    while len(primes) < count and attempts < max_attempts:
        attempts += 1
        c = random.randint(low, high)
        if miller_rabin(c):
            primes.add(c)
            if progress:
                bar = "#" * int(30 * len(primes) / count)
                sys.stdout.write(f"\r  Генерация простых: [{bar:<30}] {len(primes)}/{count}")
                sys.stdout.flush()
    if progress:
        sys.stdout.write("\n")
    if len(primes) < count:
        raise ValueError(f"Не удалось найти {count} простых в [{low},{high}] за {attempts} попыток")
    return sorted(primes)

def random_bigint(max_value):
    if max_value <= 0: return 0
    bits = max_value.bit_length()
    while True:
        c = random.getrandbits(bits)
        if c < max_value: return c

def build_systems(n_tests, min_mod, max_mod, min_bases, max_bases, min_product, progress=True):
    systems = []
    for test_idx in range(n_tests):
        if progress:
            bar = "#" * int(30 * test_idx / n_tests)
            sys.stdout.write(f"\r  Генерация систем: [{bar:<30}] {test_idx}/{n_tests}")
            sys.stdout.flush()
        n = random.randint(min_bases, max_bases)
        while True:
            bases = generate_primes(n, min_mod, max_mod, progress=False)
            P = 1
            for b in bases: P *= b
            if P >= min_product: break
        checks = []
        for _ in range(3):
            A = random_bigint(P)
            checks.append({'A': A, 'residues': [A % b for b in bases]})
        systems.append({'bases': bases, 'P': P, 'checks': checks})
    if progress:
        sys.stdout.write(f"\r  Генерация систем: [{'*'*30}] {n_tests}/{n_tests}\n")
        sys.stdout.flush()
    return systems

#Методы из скрипта 1 (без предвычисления, без МТФ)
#1.1 Классический метод ортогональных базисов
def ort_noprecomp(bases, residues):
    n = len(bases); P = 1
    for b in bases: P *= b
    A = 0
    for i in range(n):
        Pi = P // bases[i]
        beta = Pi % bases[i]
        mi = pow(beta, -1, bases[i])
        A += residues[i] * (mi * Pi)
    return A % P

#1.2 Ортогональные базисы со схемой Горнера
def ort_noprecomp_horner(bases, residues):
    n = len(bases); P = 1
    for b in bases: P *= b
    A = 0
    for i in range(n):
        Pi = P // bases[i]
        beta = Pi % bases[i]
        mi = pow(beta, -1, bases[i])
        A = (A + residues[i] * mi * Pi) % P
    return A

#2.1 Классический ОПСС через цепочку c_ij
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
    A = 0; prod_ = 1
    for i in range(n):
        A += opss[i] * prod_
        if i < n - 1: prod_ *= bases[i]
    return A

# 2.3 ОПСС с цифрами через одно обращение w_i, без кэша (без инкрементального накопления)
def opss_direct_inverse_noprecomp(bases, residues):
    n = len(bases)
    opss = [0] * n
    w = 1
    for i in range(n):
        inv_w = pow(w, -1, bases[i]) if w % bases[i] != 0 else 0
        # сумма уже найденных цифр с весами — пересчитывается заново на каждом шаге (O(n^2))
        partial = 0
        wj = 1
        for j in range(i):
            partial += opss[j] * wj
            wj *= bases[j]
        opss[i] = ((residues[i] - partial) % bases[i]) * inv_w % bases[i]
        w *= bases[i]
    # сборка A отдельным проходом (без инкрементального накопления)
    A = 0
    w = 1
    for i in range(n):
        A += opss[i] * w
        w *= bases[i]
    return A

# 2.6 ОПСС с инкрементальным накоплением и цепочкой c_ij, без кэша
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
        A += d * w          # инкрементальное накопление A
        w *= bases[i]
    return A

#3.1 Метод относительных величин. Decimal без предвычисления (с квантованием)
def rel_decimal_noprecomp(bases, residues, precision=10):
    n = len(bases); P = 1
    for b in bases: P *= b
    # адаптивный prec: значащих цифр должно хватить на P + precision + запас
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
    return frac * Decimal(P)   # без финального quantize

#3.5 Метод относительных величин (целочисленная фикс. точка)
def rel_fixed_point_noprecomp(bases, residues, precision=10):
    n = len(bases); P = 1
    for b in bases: P *= b
    s_bits = max(64, int(math.ceil(precision * math.log2(10))) + 8)
    scale = 1 << s_bits
    Ks = []
    for i in range(n):
        Pi = P // bases[i]
        inv = pow(Pi, -1, bases[i])
        Ks.append((inv * scale + bases[i] // 2) // bases[i])
    S = 0
    for i in range(n): S += residues[i] * Ks[i]
    return (((S & (scale - 1)) * P) + (scale // 2)) >> s_bits

#Методы из скрипта 3 (без предвычисления, с МТФ)
#1.3 Метод ортогональных базисов B_i = P_i * beta_i^{p_i-2} mod P (МТФ по p_i)
def ort_mtf_noprecomp(bases, residues):
    n = len(bases); P = 1
    for b in bases: P *= b
    A = 0
    for i in range(n):
        Pi = P // bases[i]
        beta = Pi % bases[i]
        mi = pow(beta, bases[i] - 2, bases[i])
        A += residues[i] * (mi * Pi)
    return A % P

# 2.5 ОПСС: обращение w_i через МТФ, без инкрементального накопления
def opss_mtf_noprecomp(bases, residues):
    n = len(bases)
    opss = [0] * n
    w = 1
    for i in range(n):
        w_mod = w % bases[i]
        inv_w = pow(w_mod, bases[i] - 2, bases[i]) if w_mod != 0 else 0
        partial = 0; wj = 1
        for j in range(i):
            partial += opss[j] * wj
            wj *= bases[j]
        opss[i] = ((residues[i] - partial) % bases[i]) * inv_w % bases[i]
        w *= bases[i]
    A = 0; w = 1
    for i in range(n):
        A += opss[i] * w
        w *= bases[i]
    return A

#3.3 Метод относительных величин: Малая теорема Ферма без предвычисления k_i
def rel_mtf_noprecomp(bases, residues, precision=10):
    n = len(bases); P = 1
    for b in bases: P *= b
    # адаптивный prec: значащих цифр должно хватить на P + precision + запас
    getcontext().prec = max(precision + 50, len(str(P)) + precision + 20)
    getcontext().rounding = ROUND_HALF_UP
    quant = Decimal(1).scaleb(-precision)
    ks = []
    for i in range(n):
        Pi = P // bases[i]
        beta = Pi % bases[i]
        mi = pow(beta, bases[i] - 2, bases[i])          # МТФ по p_i
        k = (Decimal(mi) / Decimal(bases[i])).quantize(quant, rounding=ROUND_HALF_UP)
        ks.append(k)
    s = Decimal(0)
    for i in range(n):
        term = (Decimal(residues[i]) * ks[i]).quantize(quant, rounding=ROUND_HALF_UP)
        s = (s + term).quantize(quant, rounding=ROUND_HALF_UP)
    frac = (s % Decimal(1)).quantize(quant, rounding=ROUND_HALF_UP)
    return frac * Decimal(P)   # без финального quantize

#Эталон
def ort_noprecomp_etalon(bases, residues):
    n = len(bases); P = 1
    for b in bases: P *= b
    A = 0
    for i in range(n):
        Pi = P // bases[i]
        beta = Pi % bases[i]
        mi = pow(beta, -1, bases[i])
        A += residues[i] * (mi * Pi)
    return A % P

#Реестр
METHODS = [
    ('1.1', 'ort_noprecomp', ort_noprecomp, 'O(n^2)', False),
    ('1.2', 'ort_noprecomp_horner', ort_noprecomp_horner, 'O(n^2)', False),
    ('2.1', 'opss_noprecomp', opss_noprecomp, 'O(n^3)', False),
    ('2.3', 'opss_direct_inverse_noprecomp', opss_direct_inverse_noprecomp, 'O(n^2)', False),
    ('2.6', 'opss_incremental_noprecomp', opss_incremental_noprecomp, 'O(n^2)', False),
    ('3.1', 'rel_decimal_noprecomp', rel_decimal_noprecomp, 'O(n^2)', True),
    ('3.5', 'rel_fixed_point_noprecomp', rel_fixed_point_noprecomp, 'O(n^2)', True),
    ('1.3', 'ort_mtf_noprecomp', ort_mtf_noprecomp, 'O(n^2)', False),
    ('2.5', 'opss_mtf_noprecomp', opss_mtf_noprecomp, 'O(n^2)', False),
    ('3.3', 'rel_mtf_noprecomp', rel_mtf_noprecomp, 'O(n^2)', True),
]

#Замеры
def measure_time(fn, bases, checks, repeats, prec):
    times = []
    for ch in checks:
        for _ in range(repeats):
            t0 = time.perf_counter()
            if prec is not None: fn(bases, ch['residues'], prec)
            else: fn(bases, ch['residues'])
            t1 = time.perf_counter()
            times.append(t1 - t0)
    return statistics.median(times) if times else 0.0

def measure_memory(fn, bases, checks, repeats, prec):
    mems = []
    for ch in checks:
        for _ in range(repeats):
            tracemalloc.start()
            try:
                if prec is not None: fn(bases, ch['residues'], prec)
                else: fn(bases, ch['residues'])
                _, peak = tracemalloc.get_traced_memory()
            finally:
                tracemalloc.stop()
            mems.append(peak)
    return statistics.median(mems) if mems else 0.0

def measure_deviation_vs_kto(fn, bases, checks, prec):
    devs = []
    for ch in checks:
        try:
            r = fn(bases, ch['residues'], prec) if prec is not None else fn(bases, ch['residues'])
            kto = ort_noprecomp_etalon(bases, ch['residues'])
            devs.append(abs(Decimal(str(r)) - Decimal(kto)))
        except Exception:
            pass
    return devs

def decimal_median(lst):
    s = sorted(lst); n = len(s)
    if n == 0: return Decimal(0)
    if n % 2 == 1: return s[n // 2]
    return (s[n // 2 - 1] + s[n // 2]) / Decimal(2)

def fmt(x):
    xf = float(x)
    if xf == 0: return "0"
    if xf < 0.001: return f"{xf:.2e}"
    return f"{xf:.6g}"

#Ввод параметров пользователем
print("Скрипт 3 (расширенный): Без предвычисления, модули — простые (методы из скриптов 1 и 3)")
n_tests = int(input('Количество тестирований: '))
min_mod = int(input('Минимальное значение модуля (простое): '))
max_mod = int(input('Максимальное значение модуля (простое): '))
min_bases = int(input('Минимальное количество модулей: '))
max_bases = int(input('Максимальное количество модулей: '))
min_product = int(input('Минимальное произведение модулей: '))
repeats = int(input('Повторов на замер: '))

print("\nНастройка приближений для метода относительных величин:")
n_prec = int(input('  Количество приближений: '))
REL_PRECISIONS = [int(input(f'  Значение {i+1}-го приближения (знаков после запятой): ')) for i in range(n_prec)]
print(f"  Приближения: {REL_PRECISIONS}")

print("\nГенерация систем (только простые модули)...")
systems = build_systems(n_tests, min_mod, max_mod, min_bases, max_bases, min_product)
for idx, sys in enumerate(systems):
    print(f"\nСистема #{idx}: {len(sys['bases'])} модулей, P = {sys['P']} ({len(str(sys['P']))} цифр)")
    print(f"  Основания: {sys['bases']}")
    for ch in sys['checks']:
        print(f"  A = {ch['A']}, остатки = {ch['residues']}")

#Старт программы
methods_with_prec = []
for label, name, fn, asymp, has_prec in METHODS:
    if has_prec:
        for prec in REL_PRECISIONS:
            methods_with_prec.append(((label, name, fn, asymp, has_prec), prec))
    else:
        methods_with_prec.append(((label, name, fn, asymp, has_prec), None))

results = {}
for (label, name, fn, asymp, has_prec), prec in methods_with_prec:
    key = f"{label} {name}_p{prec}" if prec is not None else f"{label} {name}"
    results[key] = {'label': label, 'func': fn, 'name': name, 'precision': prec, 'asymp': asymp,
                    'times': [], 'mems': [], 'deviations': [],
                    'ok': 0, 'total': 0, 'per_system': []}

rel_details = []
REL_LABELS = {'3.1', '3.5', '3.3'}

for sys_id, sys in enumerate(systems):
    bases = sys['bases']; checks = sys['checks']; P = sys['P']; n_b = len(bases)
    print(f"\nЗамер системы: n = {n_b}, P = {P} ({len(str(P))} цифр)")
    for key, r in results.items():
        fn = r['func']; prec = r['precision']
        t = measure_time(fn, bases, checks, repeats, prec)
        m = measure_memory(fn, bases, checks, repeats, prec)
        devs = measure_deviation_vs_kto(fn, bases, checks, prec)
        r['times'].append(t); r['mems'].append(m); r['deviations'].extend(devs)
        for dv in devs:
            r['total'] += 1
            if dv < Decimal('0.5'): r['ok'] += 1
        r['per_system'].append((n_b, P, t, m))
        if r['label'] in REL_LABELS:
            for ch in checks:
                try:
                    res = fn(bases, ch['residues'], prec) if prec is not None else fn(bases, ch['residues'])
                    kto = ort_noprecomp_etalon(bases, ch['residues'])
                    rel_details.append((sys_id, n_b, P, ch['A'], key, prec, res,
                                        abs(Decimal(str(res)) - Decimal(kto))))
                except Exception as e:
                    rel_details.append((sys_id, n_b, P, ch['A'], key, prec, f'EXC: {e}', None))

#Таблица
print("\n" + "=" * 150)
print("  Эффективность (min / median / max)")
print("=" * 150)
hdr = (f"{'Метод':<42} {'Асимпт.':<9} "
       f"{'t_min,мс':>9} {'t_med,мс':>9} {'t_max,мс':>9}  "
       f"{'m_min,КБ':>9} {'m_med,КБ':>9} {'m_max,КБ':>9}  "
       f"{'d_min':>12} {'d_med':>12} {'d_max':>12}  {'OK':>8}")
print(hdr); print("-" * 150)
for key, r in results.items():
    if not r['times']:
        print(f"{key:<42} {r['asymp']:<9}  ERR"); continue
    t = sorted(r['times']); m = sorted(r['mems'])
    d = sorted(r['deviations']) if r['deviations'] else [Decimal(0)]
    ok = f"{r['ok']}/{r['total']}"
    print(f"{key:<42} {r['asymp']:<9} "
          f"{t[0]*1000:>9.3f} {statistics.median(t)*1000:>9.3f} {t[-1]*1000:>9.3f}  "
          f"{m[0]/1024:>9.2f} {statistics.median(m)/1024:>9.2f} {m[-1]/1024:>9.2f}  "
          f"{fmt(d[0]):>12} {fmt(decimal_median(d)):>12} {fmt(d[-1]):>12}  {ok:>8}")
print("=" * 150)

#Графики
plot_data = {key: sorted(r['per_system'], key=lambda x: x[1]) for key, r in results.items()}
all_P = sorted(set(p for pts in plot_data.values() for (_, p, _, _) in pts))
x_labels = []; x_positions = []
for i, P in enumerate(all_P):
    n_b = next((n for pts in plot_data.values() for (n, p, _, _) in pts if p == P), 0)
    ps = str(P)
    x_labels.append(f"n={n_b}\nP={ps if len(ps)<=12 else ps[:9]+'...'}")
    x_positions.append(i)

fig, ax = plt.subplots(figsize=(16, 8))
for key, pts in plot_data.items():
    if not pts: continue
    ax.plot([all_P.index(p) for (_, p, _, _) in pts], [t*1000 for (_, _, t, _) in pts],
            marker='o', label=key, linewidth=1.5, markersize=5)
ax.set_yscale('log'); ax.set_xticks(x_positions)
ax.set_xticklabels(x_labels, fontsize=7, rotation=45, ha='right')
ax.set_xlabel('Количество модулей и их произведение')
ax.set_ylabel('Медианное время (мс, лог. шкала)')
ax.set_title('Скрипт 3 (расширенный): время выполнения')
ax.grid(True, alpha=0.3, which='both'); ax.legend(fontsize=7, ncol=2)
plt.tight_layout(); plt.savefig('script3_time.png', dpi=150); plt.close()

fig, ax = plt.subplots(figsize=(16, 8))
for key, pts in plot_data.items():
    if not pts: continue
    ax.plot([all_P.index(p) for (_, p, _, _) in pts], [m/1024 for (_, _, _, m) in pts],
            marker='s', label=key, linewidth=1.5, markersize=5)
ax.set_yscale('log'); ax.set_xticks(x_positions)
ax.set_xticklabels(x_labels, fontsize=7, rotation=45, ha='right')
ax.set_xlabel('Количество модулей и их произведение')
ax.set_ylabel('Медианная пиковая память (КБ, лог. шкала)')
ax.set_title('Скрипт 3 (расширенный): пиковая память')
ax.grid(True, alpha=0.3, which='both'); ax.legend(fontsize=7, ncol=2)
plt.tight_layout(); plt.savefig('script3_memory.png', dpi=150); plt.close()
print("\nСохранены: script3_time.png, script3_memory.png")

#Результаты метода относительных величин
with open('script3_rel_results.txt', 'w', encoding='utf-8') as f:
    f.write("Результаты методов относительных величин (Скрипт 3, расширенный)\n")
    f.write(f"Приближения: {REL_PRECISIONS}\n\n")
    f.write(f"{'Система':>8} {'n':>4} {'P':>20} {'A_эталон':>22} "
            f"{'Метод':<34} {'prec':>6} {'Результат':>24} {'Отклонение':>16}\n")
    f.write("-" * 160 + "\n")
    for (sys_id, n_b, P, A, key, prec, res, dev) in rel_details:
        P_s = str(P) if len(str(P)) <= 20 else str(P)[:18] + '..'
        A_s = str(A) if len(str(A)) <= 22 else str(A)[:20] + '..'
        res_s = str(res) if len(str(res)) <= 24 else str(res)[:22] + '..'
        dev_s = str(dev) if dev is not None else "N/A"
        f.write(f"{sys_id:>8} {n_b:>4} {P_s:>20} {A_s:>22} "
                f"{key:<34} {str(prec):>6} {res_s:>24} {dev_s:>16}\n")
print("Сохранён файл с результатами rel-методов: script3_rel_results.txt")
