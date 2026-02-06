from itertools import combinations
from sympy.ntheory.modular import crt
from fractions import Fraction
from functools import reduce
from math import gcd
import time
from modular_polynomial import ModPolynomial
from monomial import Monomial
from polynomial import Polynomial

def first_criterion(f, g, order="lex"):
    """Check if lcm(LM(f), LM(g)) = LM(f) * LM(g) (coprime test)."""
    lm_f = f.leading_monomial(order)
    lm_g = g.leading_monomial(order)
    lcm_fg = lm_f.lcm(lm_g)
    return lcm_fg == (lm_f * lm_g)

def second_criterion(f, g, G, order="lex"):
    """Buchberger's second criterion for skipping pairs."""
    lm_f = f.leading_monomial(order)
    lm_g = g.leading_monomial(order)
    lcm_fg = lm_f.lcm(lm_g)

    for h in G:
        if h is f or h is g:
            continue
        lm_h = h.leading_monomial(order)
        if lm_h is None or not lm_h.divides(lcm_fg):
            continue

        s_fh = spol(f, h, order)
        s_hg = spol(h, g, order)
        if s_fh is None or s_hg is None:
            continue

        if s_fh.reduce(G, order).is_zero() and s_hg.reduce(G, order).is_zero():
            return True
    return False

def critical_pair(f, g, order="lex"):
    """
    Return (h1, h2) forming a critical pair for f, g.
    Handles both Polynomial and ModPolynomial.
    """
    lm_f = f.leading_monomial(order)
    lm_g = g.leading_monomial(order)
    
    if lm_f is None or lm_g is None:
        return None, None
    
    M = lm_f.lcm(lm_g)
    m1 = lm_f.quotient(M)
    m2 = lm_g.quotient(M)
    
    lc_f = f.leading_coefficient(order)
    lc_g = g.leading_coefficient(order)
    
    if hasattr(f, 'prime'):
        # Modular arithmetic: use modular inverse
        inv_lc_f = pow(int(lc_f), f.prime - 2, f.prime)
        inv_lc_g = pow(int(lc_g), g.prime - 2, g.prime)
        h1 = f.mul_monomial(m1, inv_lc_f)
        h2 = g.mul_monomial(m2, inv_lc_g)
    else:
        # Rational arithmetic
        h1 = f.mul_monomial(m1, Fraction(1, lc_f))
        h2 = g.mul_monomial(m2, Fraction(1, lc_g))
    
    return h1, h2

def spol(f, g, order="lex"):
    """Compute S-polynomial: spol(f, g) = h1 - h2."""
    h1, h2 = critical_pair(f, g, order)
    return None if h1 is None else h1 - h2

# -------------------------------------------------
# Buchberger algorithm
# -------------------------------------------------

def buchberger(F, order="lex"):
    """Compute Gröbner basis using Buchberger's algorithm."""
    G = [f.copy() for f in F if not f.is_zero()]
    changed = True
    iteration = 0
    
    while changed:
        changed = False
        iteration += 1
        
        print(f"\n=== Iteration {iteration}, basis size: {len(G)} ===")

        for f, g in combinations(G, 2):
            # if first_criterion(f, g, order) or second_criterion(f, g, G, order):
            #     continue

            s = spol(f, g, order)
            if s is None or s.is_zero():
                continue

            r = s.reduce(G, order)
            if not r.is_zero():
                print(f"New polynomial: {r}")
                G.append(r)
                changed = True

    return G

# -------------------------------------------------
# Grober utils
# -------------------------------------------------

def reduce_groebner_basis(G, order="lex"):
    """Fully reduce G so each polynomial is reduced w.r.t. others."""
    R = []
    for i, f in enumerate(G):
        other = [G[j] for j in range(len(G)) if j != i]
        r = f.reduce(other, order)
        if not r.is_zero():
            R.append(r)
    return R

def is_groebner_basis(G, order="lex"):
    """Check if G is a Gröbner basis (Buchberger criterion)."""
    for f, g in combinations(G, 2):
        s = spol(f, g, order)
        if s is not None and not s.reduce(G, order).is_zero():
            return False
    return True

def normalize_poly(poly):
    """Normalize polynomial to smallest integer/fraction form."""
    if poly.is_zero():
        return poly
    
    # Clr denoms
    denoms = [c.denominator for c in poly.terms.values()]
    lcm_den = reduce(lambda a, b: a * b // gcd(a, b), denoms, 1)
    new_terms = {m: c * lcm_den for m, c in poly.terms.items()}
    
    # Remove common factor from numerators
    nums = [abs(int(c)) for c in new_terms.values()]
    g = reduce(gcd, nums, 1)
    new_terms = {m: Fraction(int(c) // g, 1) for m, c in new_terms.items()}
    
    return Polynomial(new_terms, poly.nvars)

# -------------------------------------------------
# Rational reconstruction
# -------------------------------------------------

def rational_reconstruct(x, M):
    """Reconstruct rational number r/s from x mod M using continued fractions."""
    if x == 0:
        return Fraction(0, 1)
    
    x = x % M
    if x == 0:
        return Fraction(0, 1)
    if x > M // 2:
        x = x - M
    
    a, b = M, x
    s0, s1 = 1, 0
    t0, t1 = 0, 1
    bound = int(M**0.5)
    
    while b != 0 and abs(b) > bound:
        q = a // b
        a, b = b, a - q * b
        s0, s1 = s1, s0 - q * s1
        t0, t1 = t1, t0 - q * t1
    
    if b != 0 and abs(b) <= bound and abs(t1) <= bound and t1 != 0:
        if t1 < 0:
            b, t1 = -b, -t1
        g = gcd(abs(b), abs(t1))
        return Fraction(b // g, t1 // g)
    
    return None

def compute_modular_groebner_basis(polys, primes, order="lex"):
    """
    Compute Gröbner basis modulo multiple primes.
    Returns:
        - G_rational: rational Gröbner basis
        - good_primes: primes for which modular basis matched rational
        - good_bases: modular bases corresponding to lucky primes
    """
    print("Computing rational Gröbner basis...")

    start = time.time()
    G_rational = buchberger(polys, order=order)
    G_rational = reduce_groebner_basis(G_rational, order=order)
    print(f"Rational Buchberger: {time.time() - start:.4f}s")

    expected_size = len(G_rational)
    expected_leading = set(g.leading_monomial(order) for g in G_rational)

    good_primes, good_bases = [], []

    #Modular buchberger shoudl be faster actually
    for p in primes:
        mod_polys = [ModPolynomial(f, p) for f in polys]

        start = time.time()
        G_mod = buchberger(mod_polys, order=order)
        G_mod = reduce_groebner_basis(G_mod, order=order)

        print(f"Prime {p} modular Buchberger: {time.time() - start:.4f}s")

        # Lucky prime check
        mod_size = len(G_mod)
        mod_leading = set(g.leading_monomial(order) for g in G_mod)
        is_lucky = (mod_size == expected_size and mod_leading == expected_leading)

        status = "OK" if is_lucky else "PRIME FAILED"
        print(f"Prime {p}: {mod_size} polynomials {status}")

        if is_lucky:
            good_primes.append(p)
            good_bases.append(G_mod)

    return G_rational, good_primes, good_bases


def reconstruct_from_modular(good_primes, good_bases, nvars):
    """Reconstruct rational Gröbner basis from modular images using CRT."""
    num_polys = len(good_bases[0])
    reconstructed = []

    for idx in range(num_polys):
        all_monomials = set()
        for base in good_bases:
            all_monomials.update(base[idx].terms.keys())

        terms = {}
        for m in all_monomials:
            coeffs_mod = [base[idx].terms.get(m, 0) for base in good_bases]
            x_mod_M, M = crt(good_primes, coeffs_mod)
            frac = rational_reconstruct(int(x_mod_M), int(M))
            if frac is None:
                print(f"Warning: failed to reconstruct {m} in poly {idx}")
                frac = Fraction(0)
            terms[m] = frac

        if terms:
            reconstructed.append(normalize_poly(Polynomial(terms, nvars)))

    return reconstructed


def verify_bases_equivalent(G1, G2, order="lex"):
    """Check if two Gröbner bases generate the same ideal."""
    G1_red = reduce_groebner_basis(G1, order)
    G2_red = reduce_groebner_basis(G2, order)

    G1_in_G2 = all(g.reduce(G2_red, order).is_zero() for g in G1_red)
    G2_in_G1 = all(g.reduce(G1_red, order).is_zero() for g in G2_red)
    is_gb = is_groebner_basis(G2_red, order)

    return G1_in_G2, G2_in_G1, is_gb


# -------------------------------------------------
# Testing Utilities
# -------------------------------------------------

def generate_polynomial_sets():
    """
    Return multiple example sets of polynomials for testing.
    Each set is a list of Polynomial objects.
    """
    sets = []

    sets.append([
        Polynomial({Monomial((1, 0, 0)): 1, Monomial((0, 1, 0)): 1, Monomial((0, 0, 1)): 1}, 3),
        Polynomial({Monomial((1, 1, 0)): 1, Monomial((0, 1, 1)): 1, Monomial((1, 0, 1)): 1}, 3)
    ])

    sets.append([
        Polynomial({Monomial((2, 2, 1, 1)): 1, Monomial((0, 0, 1, 1)): -4, Monomial((3, 0, 1, 5)): -1}, 4),
        Polynomial({Monomial((2, 1, 2, 2)): 13, Monomial((1, 2, 3, 1)): 2, Monomial((3, 2, 4, 2)): 1}, 4),
        Polynomial({Monomial((2, 1, 2, 2)): 1, Monomial((1, 2, 3, 1)): 1, Monomial((3, 2, 4, 2)): 1}, 4)
    ])

    sets.append([
        Polynomial({Monomial((2, 0)): 1, Monomial((0, 1)): -1}, 2),
        Polynomial({Monomial((1, 1)): 1, Monomial((0, 1)): -1}, 2)
    ])

    return sets


def test_modular_reconstruction(primes=None):
    if primes is None:
        primes = [1000000007, 1000000009, 1000000021, 1000000033,
                  1000000087, 1000000093, 1000000097, 1000000103]

    polynomial_sets = generate_polynomial_sets()
    for i, polys in enumerate(polynomial_sets, 1):
        print(f"\n=== Testing Polynomial Set {i} ===")
        G_rational, good_primes, good_bases = compute_modular_groebner_basis(
            polys, primes
        )
        print(f"Lucky primes: {good_primes}")

        G_reconstructed = reconstruct_from_modular(good_primes, good_bases, polys[0].nvars)
        g1_in_g2, g2_in_g1, is_gb = verify_bases_equivalent(G_rational, G_reconstructed)
        print(f"Rational Reconstructed: {g1_in_g2}")
        print(f"Reconstructed Rational: {g2_in_g1}")
        print(f"Reconstructed is Grobner basis: {is_gb}")

        if g1_in_g2 and g2_in_g1 and is_gb:
            print("Modular reconstruction matches rational basis.")
        else:
            print("Failed")


# -------------------------------------------------
# Run Tests
# -------------------------------------------------

if __name__ == "__main__":
    test_modular_reconstruction()
