import time
import secrets
import random


# UTILITARE MATEMATICE ȘI CRIPTOGRAFICE

def get_prime(bits): # genereaza un numar prim de n biti (probabilistic)
    while True:
        p = secrets.randbits(bits)
        if p % 2 == 0: continue
        # Test de primalitate rapid (Fermat) pt demonstratie
        if pow(2, p - 1, p) == 1:
            return p


def mod_inverse(a, m): # calculeaza inversul modular
    return pow(a, -1, m)


def square_and_multiply(base, exp, mod): # implementare exponentiere modulara
    res = 1
    base %= mod
    while exp > 0:
        if exp % 2 == 1:
            res = (res * base) % mod
        base = (base * base) % mod
        exp //= 2
    return res

# 3. ADDITION CHAINS (WINDOWED METHOD)

def pow_addition_chain(base, exp, mod, k=4): # implementeaza exponentierea cu un Addition Chain generat prin metoda k-ary (Windowed Binary) pt a reduce nr de inm
    # Pre-calculăm puterile mici pentru fereastra de dimensiune k
    powers = {0: 1, 1: base % mod}
    base_sq = (base * base) % mod
    for i in range(2, 2 ** k):
        powers[i] = (powers[i - 1] * base) % mod

    res = 1
    bit_str = bin(exp)[2:]
    i = 0
    while i < len(bit_str):
        # Luăm o fereastră de biți
        window = bit_str[i: i + k]
        val = int(window, 2)

        # Ridicăm la pătrat pentru fiecare bit din fereastră
        for _ in range(len(window)):
            res = (res * res) % mod

        # Înmulțim cu valoarea pre-calculată din lanț
        if val > 0:
            res = (res * powers[val]) % mod
        i += len(window)
    return res


# 1. MULTI-PRIME RSA (n = p*q*r)

def decrypt_multi_prime(y, d, p, q, r, use_addition_chain=False):
    """Decriptare RSA pentru n = pqr folosind CRT."""
    # 1. Reducem exponentul modulo (p-1), (q-1), (r-1)
    dp, dq, dr = d % (p - 1), d % (q - 1), d % (r - 1)

    # 2. Exponențieri locale (opțional cu Addition Chains)
    if use_addition_chain:
        m1 = pow_addition_chain(y, dp, p)
        m2 = pow_addition_chain(y, dq, q)
        m3 = pow_addition_chain(y, dr, r)
    else:
        m1 = pow(y, dp, p)
        m2 = pow(y, dq, q)
        m3 = pow(y, dr, r)

    # 3. Reconstrucție CRT (Lifting)
    n = p * q * r
    # Gauss CRT: m = sum(mi * Ni * Yi) mod n
    inv_qr_p = mod_inverse(q * r, p)
    inv_pr_q = mod_inverse(p * r, q)
    inv_pq_r = mod_inverse(p * q, r)

    res = (m1 * q * r * inv_qr_p +
           m2 * p * r * inv_pr_q +
           m3 * p * q * inv_pq_r) % n
    return res

# 2. MULTI-POWER RSA (n = p^2 * q)


def hensel_lift_p2(y, d, p):
    """Hensel's Lifting pentru a calcula y^d mod p^2."""
    # Pasul 1: Calculăm m0 = y^d mod p
    m0 = pow(y, d % (p - 1), p)

    # Pasul 2: Ridicăm la p^2
    # Rezolvăm f(m) = m^d - y = 0 mod p^2 plecând de la m0
    # k = [ (y - m0^d) / p ] * [ (d * m0^(d-1))^-1 ] mod p
    m0_d = pow(m0, d, p ** 2)
    diff = (y - m0_d) % (p ** 2)

    derivative = (d * pow(m0, d - 1, p)) % p
    k = ((diff // p) * mod_inverse(derivative, p)) % p

    return (m0 + k * p) % (p ** 2)


def decrypt_multi_power(y, d, p, q):
    """Decriptare RSA pentru n = p^2 * q folosind Hensel Lifting și CRT."""
    # Rezolvăm mod p^2
    m_p2 = hensel_lift_p2(y, d, p)
    # Rezolvăm mod q
    m_q = pow(y, d % (q - 1), q)

    # Combinăm prin CRT
    n = (p ** 2) * q
    inv_q_p2 = mod_inverse(q, p ** 2)
    inv_p2_q = mod_inverse(p ** 2, q)

    res = (m_p2 * q * inv_q_p2 + m_q * p ** 2 * inv_p2_q) % n
    return res


# TESTE ȘI COMPARARE TIMPI

def run_benchmarks():
    BITS = 700
    print(f"--- Generare numere prime de {BITS} biți ---")
    p, q, r = get_prime(BITS), get_prime(BITS), get_prime(BITS)

    # Exponent public și privat simulat (pentru test)
    e = 65537
    phi1 = (p - 1) * (q - 1) * (r - 1)
    phi2 = (p ** 2 - p) * (q - 1)  # Euler pentru p^2*q
    d1 = mod_inverse(e, phi1)
    d2 = mod_inverse(e, phi2)

    n1 = p * q * r
    n2 = (p ** 2) * q
    y = secrets.randbelow(min(n1, n2))

    print("\n--- TASK 1: Multi-Prime RSA (n=pqr) ---")
    # Regular
    start = time.time()
    res_reg = square_and_multiply(y, d1, n1)
    t_reg = time.time() - start

    # CRT
    start = time.time()
    res_crt = decrypt_multi_prime(y, d1, p, q, r)
    t_crt = time.time() - start

    # CRT + Addition Chains
    start = time.time()
    res_chain = decrypt_multi_prime(y, d1, p, q, r, use_addition_chain=True)
    t_chain = time.time() - start

    print(f"Timp Regular: {t_reg:.5f}s")
    print(f"Timp CRT:     {t_crt:.5f}s (Speedup: {t_reg / t_crt:.2f}x)")
    print(f"Timp Chain:   {t_chain:.5f}s (CRT + Windowed Addition Chain)")
    print("Verificare validitate:", "OK" if res_reg == res_crt == res_chain else "FAIL")

    print("\n--- TASK 2: Multi-Power RSA (n=p^2q) ---")
    # Regular
    start = time.time()
    res_reg2 = square_and_multiply(y, d2, n2)
    t_reg2 = time.time() - start

    # Hensel + CRT
    start = time.time()
    res_hensel = decrypt_multi_power(y, d2, p, q)
    t_hensel = time.time() - start

    print(f"Timp Regular: {t_reg2:.5f}s")
    print(f"Timp Hensel:  {t_hensel:.5f}s (Speedup: {t_reg2 / t_hensel:.2f}x)")
    print("Verificare validitate:", "OK" if res_reg2 == res_hensel else "FAIL")


if __name__ == "__main__":
    run_benchmarks()