from itertools import combinations


class ReedSolomon:
    def __init__(self, k, s, p):
        self.k = k
        self.s = s
        self.p = p
        self.n = k + 2 * s
        if self.p <= self.n:
            print(f"ATENȚIE: p ({p}) ar trebui să fie mai mare decât n ({self.n})!")

        # Pre-calculăm inversele modulare pentru viteza (0 nu are invers)
        self._inverse_cache = {i: pow(i, self.p - 2, self.p) for i in range(1, self.p)}

    def encode(self, m_tuple): # codificarea
        """Metoda lui Horner pentru evaluare eficientă"""
        coeffs = list(m_tuple)
        y = []
        for x in range(1, self.n + 1):
            res = 0
            for coeff in coeffs:
                # Horner simplificat: res = (res * x + coeff) % p
                # Adaptat pentru lipsa termenului liber a0
                res = (res * x + coeff) % self.p
            # Deoarece P(x) din cerință este a_{k-1}x^{k-1} + ... + a1*x
            # După bucla de mai sus, mai trebuie să înmulțim o dată cu x
            res = (res * x) % self.p # garantam ca nu mai exista termen liber
            y.append(res)
        return tuple(y)

    def _get_inv(self, n):
        n %= self.p
        return self._inverse_cache[n]

    def compute_fc(self, subset_indices, z_values):
        """Calcul fc (P(0)) optimizat"""
        fc = 0
        for i in subset_indices:
            zi = z_values[i - 1]
            if zi == 0: continue

            num, den = 1, 1
            for j in subset_indices:
                if i == j: continue
                num = (num * j) % self.p
                den = (den * (j - i)) % self.p

            term = (zi * num * self._get_inv(den)) % self.p
            fc = (fc + term) % self.p
        return fc

    def decode(self, z):
        indices = list(range(1, self.n + 1))
        for A in combinations(indices, self.k):
            if self.compute_fc(A, z) == 0:
                return self._reconstruct_message(A, z)
        return "Eroare: Nu s-a găsit un set valid sau sunt prea multe erori."

    def _reconstruct_message(self, A, z):
        # Avem nevoie de k-1 puncte pentru a afla k-1 coeficienți (a_{k-1}...a1)
        subset_A = A[:self.k - 1]
        matrix = []
        target = []
        for i in subset_A:
            row = [pow(i, exp, self.p) for exp in range(self.k - 1, 0, -1)]
            matrix.append(row)
            target.append(z[i - 1])
        return self._solve_linear_system(matrix, target)

    def _solve_linear_system(self, A, B):
        n = len(A)
        for i in range(n):
            inv = self._get_inv(A[i][i])
            for j in range(i, n):
                A[i][j] = (A[i][j] * inv) % self.p
            B[i] = (B[i] * inv) % self.p
            for k in range(n):
                if k != i:
                    factor = A[k][i]
                    for j in range(i, n):
                        A[k][j] = (A[k][j] - factor * A[i][j]) % self.p
                    B[k] = (B[k] - factor * B[i]) % self.p
        return tuple(B)


# --- Exemplu pentru k = 10 ---
if __name__ == "__main__":
    K_VAL = 10
    S_VAL = 1  # Putem corecta 1 eroare
    P_VAL = 31  # Un prim mai mare decât n (10 + 2*1 = 12)

    rs = ReedSolomon(k=K_VAL, s=S_VAL, p=P_VAL)

    # Mesaj de lungime k-1 = 9
    mesaj_original = (1, 0, 3, 4, 0, 6, 7, 0, 9)

    y = rs.encode(mesaj_original)
    print(f"Codat (n={rs.n}): {y}")

    # Introducem o eroare la indexul 4 (schimbăm valoarea)
    z = list(y)
    z[4] = (z[4] + 5) % P_VAL
    print(f"Primit (cu eroare): {tuple(z)}")

    m_decodat = rs.decode(z)
    print(f"Decodat: {m_decodat}")
    print("Succes!" if m_decodat == mesaj_original else "Eșec!")