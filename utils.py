
from polynomial import Polynomial
from monomial import Monomial
from modular_polynomial import ModPolynomial
from fractions import Fraction
def multiply(f, g):
    """Multiply two Polynomials."""
    if f.nvars != g.nvars:
        raise ValueError("Polynomial variable mismatch")

    result = {}

    for m1, c1 in f.terms.items():
        for m2, c2 in g.terms.items():
            m = m1 * m2
            result[m] = result.get(m, 0) + c1 * c2
            if result[m] == 0:
                del result[m]

    return Polynomial(result, f.nvars)

def multiply_in_fp(f, g):
    """Multiply two ModPolynomials."""
    if f.prime != g.prime:
        raise ValueError("Different moduli")
    if f.nvars != g.nvars:
        raise ValueError("Polynomial variable mismatch")

    result = {}

    for m1, c1 in f.terms.items():
        for m2, c2 in g.terms.items():
            m = m1 * m2
            coeff = (c1 * c2) % f.prime
            if coeff != 0:
                result[m] = (result.get(m, 0) + coeff) % f.prime
                if result[m] == 0:
                    del result[m]

    return ModPolynomial(result, f.prime, f.nvars)

def multiply_quotient(a, b, f):
    """
    Multiply two ModPolynomials and reduce modulo f.
    """
    # Regular multiplication
    result = {}
    for m1, c1 in a.terms.items():
        for m2, c2 in b.terms.items():
            m_new = m1 * m2
            c_new = (c1 * c2) % a.prime
            result[m_new] = (result.get(m_new, 0) + c_new) % a.prime
    
    product = ModPolynomial(result, a.prime, a.nvars)
    
    # Reduce mod f
    _, remainder = product.divmod_univariate(f)
    return remainder

def gcd_univariate(f, g):
    assert f.nvars == g.nvars == 1
    
    iteration = 0
    while not g.is_zero():
        print(f"  GCD iteration {iteration}: deg(f)={f.degree()}, deg(g)={g.degree()}")
        _, r = f.divmod_univariate(g)
        f, g = g, r
        iteration += 1
        if iteration > 20:  # Safety break
            print("  GCD: Too many iterations!")
            break
    
    # normalize to monic
    lc = f.leading_coefficient()
    return f.mul_monomial(Monomial((0,)), Fraction(1, lc))

def gcd_mod(f, g):
    """GCD of two ModPolynomials using Euclidean algorithm."""
    assert f.prime == g.prime
    
    while not g.is_zero():
        _, r = f.divmod_univariate(g)
        f, g = g, r
    
    # Make monic
    if not f.is_zero() and f.leading_coefficient() != 1:
        lc_inv = f._mod_inv(f.leading_coefficient())
        f = f.mul_monomial(Monomial((0,)), lc_inv)
    
    return f

def constant_polynomial(c):
    """Create polynomial f(x) = c"""
    poly = Polynomial(nvars=1)
    poly.terms[Monomial((0,))] = c  # x^0 = 1, takže jen konstanta
    return poly

def constant_polynomial_mod(c,prime):
    """Create polynomial f(x) = c"""
    poly = ModPolynomial({Monomial((0,)): c}, prime=prime, nvars=1)
    return poly
