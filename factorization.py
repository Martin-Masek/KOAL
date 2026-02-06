from polynomial import Polynomial
from monomial import Monomial
from modular_polynomial import ModPolynomial
from utils import multiply, multiply_in_fp, gcd_univariate, gcd_mod, constant_polynomial, constant_polynomial_mod

def square_free_factorization(f):
    assert f.nvars == 1
    # Vytknout obsah
    c_gcd = f.content()
    if c_gcd != 1:
        f = f.scale_by_constant(1/c_gcd)

    # 1. Compute GCD of f and its derivative
    diff = f.derivative()
    if diff.is_zero():
        # If derivative is zero in char 0, f is constant.
        # If f is not constant, it's a perfect power (only in modular arithmetic).
        if f.degree() > 0:
             raise ValueError("Derivative is zero for non-constant polynomial.")
        return [(f, 1)]

    c = gcd_univariate(f, diff)
    
    # 2. w is the product of all square-free factors (g1 * g2 * ... * gk)
    w, _ = f.divmod_univariate(c)

    factors = []
    exponent = 1

    # 3. Iteratively peel off factors
    while w.degree() > 0:
        y = gcd_univariate(w, c)
        z, _ = w.divmod_univariate(y)
        
        # z is the factor with multiplicity 'exponent'
        if z.degree() > 0 and not (z.degree() == 0):
             factors.append((z, exponent))
        
        w = y
        c, _ = c.divmod_univariate(y)
        exponent += 1
    if c_gcd != 1:
        factors.insert(0, (constant_polynomial(c_gcd), 1))
    return factors
def fmt(poly):
    """Short formatter for polynomials"""
    return str(poly)

def print_sep():
    print("-" * 60)
def square_free_factorization_mod(f, p, depth=0):
    """
    Square-free factorization over F_p[x] with trace output.
    """
    indent = "  " * depth
    assert f.nvars == 1

    print_sep()
    print(f"{indent}Square-free factorization over F_{p}")
    print(f"{indent}f        = {fmt(f)}")

    diff = f.derivative()
    print(f"{indent}f'       = {fmt(diff)}")

    # Case: p-th power
    if diff.is_zero():
        print(f"{indent}Derivative is zero ⇒ f is a {p}-th power")

        g = p_th_root(f, p)
        print(f"{indent}p-th root g = {fmt(g)}")
        print(f"{indent}Recursing on g...\n")

        g_factors = square_free_factorization_mod(g, p, depth + 1)

        result = [(factor, exp * p) for factor, exp in g_factors]

        print(f"{indent}Returning factors (exponents × {p}):")
        for h, e in result:
            print(f"{indent}  h = {fmt(h)}, exponent = {e}")

        return result

    # Standard case
    c = gcd_mod(f, diff)
    w, _ = f.divmod_univariate(c)

    print(f"{indent}gcd(f, f') = c = {fmt(c)}")
    print(f"{indent}w = f / c  = {fmt(w)}")

    factors = []
    exponent = 1

    print_sep()
    print(f"{indent}i | h_i (square-free factor) | w | c")
    print_sep()

    while w.degree() > 0:
        y = gcd_mod(w, c)
        h, _ = w.divmod_univariate(y)

        if h.degree() > 0:
            factors.append((h, exponent))
            print(f"{indent}{exponent:>2} | {fmt(h):<25} | {fmt(w):<15} | {fmt(c)}")

        w = y
        c, _ = c.divmod_univariate(y)
        print(c, "REDUNDANDCY CHECK")
        exponent += 1
    if not c == constant_polynomial_mod(1, p):
        print(f"{indent}Remaining c = {fmt(c)}")
        print(f"{indent}c has zero derivative ⇒ p-th power")

        g = p_th_root(c, p)
        print(f"{indent}p-th root of c: {fmt(g)}")
        print(f"{indent}Recursing on p-th root...\n")

        subfactors = square_free_factorization_mod(g, p, depth + 1)

        for h, e in subfactors:
            factors.append((h, e * p))
    print_sep()
    return factors

def p_th_root(f, p):
    """
    Compute p-th root of polynomial f over F_p.
    
    Assumes f = g^p, extracts g.
    Lemma 287: pokud f' = 0 in F_p[x], pak all exponents 
    in f divisible by p.
    """
    result_terms = {}
    
    for monomial, coeff in f.terms.items():
        exponent = monomial.exponents[0]  # Univariate
        
        # Check that exponent is divisible by p
        if exponent % p != 0:
            raise ValueError(f"Exponent {exponent} not divisible by {p}")
        
        # New exponent is exponent/p
        new_exp = exponent // p
        
        new_coeff = coeff  # In F_p: coeff^p = coeff, so p-th root is coeff itself
        
        result_terms[Monomial((new_exp,))] = new_coeff
    
    return ModPolynomial(result_terms, prime=p, nvars=1)

def test_square_free(polys, verbose=True):
    """
    Test square-free factorization for a list of rational polynomials.
    polys: list of Polynomial objects
    """
    for i, f in enumerate(polys, 1):
        if verbose:
            print(f"\n=== Square-Free Test {i} ===")
            print(f"Input polynomial: f = {f}")

        factors = square_free_factorization(f)

        if verbose:
            print("Square-free decomposition:")
            for j, (h, e) in enumerate(factors, 1):
                print(f"  h{j} = {h}, exponent = {e}")

        # Verification
        reconstructed = Polynomial({Monomial((0,)): 1}, nvars=f.nvars)
        for h, e in factors:
            for _ in range(e):
                reconstructed = multiply(reconstructed, h)

        if verbose:
            print(f"Reconstructed f: {reconstructed}")
            print(f"Matches original: {reconstructed == f}")


def test_modular_square_free(polys, primes, verbose=True):
    """
    Test modular square-free factorization for multiple primes.
    polys: list of Polynomial objects
    primes: list of primes to reduce modulo
    """
    for i, f in enumerate(polys, 1):
        for p in primes:
            if verbose:
                print(f"\n=== Modular Square-Free Test {i} mod {p} ===")
                print(f"Input polynomial mod {p}: f = {ModPolynomial(f, p)}")

            f_mod = ModPolynomial(f, p)
            sf_factors = square_free_factorization_mod(f_mod, p)

            if verbose:
                print("Square-free decomposition mod p:")
                for j, (h, e) in enumerate(sf_factors, 1):
                    print(f"  h{j} = {h}, exponent = {e}")

            # Verification
            reconstructed = ModPolynomial({Monomial((0,)): 1}, p, f_mod.nvars)
            for h, e in sf_factors:
                for _ in range(e):
                    reconstructed = multiply_in_fp(reconstructed, h)

            if verbose:
                print(f"Reconstructed f mod {p}: {reconstructed}")
                print(f"Matches original: {reconstructed == f_mod}")


# -------------------------------------------------
# Example Polynomials
# -------------------------------------------------

def generate_factorization_tests():
    """
    Return a list of polynomials for square-free testing.
    """
    tests = []

    # Test 1: f(x) = 6x^2 + 12x + 6 = 6*(x+1)^2
    tests.append(Polynomial({
        Monomial((2,)): 6,
        Monomial((1,)): 12,
        Monomial((0,)): 6,
    }, nvars=1))

    # Test 2: f(x) = x^3 - 3x + 2 = (x-1)^2 * (x+2)
    tests.append(Polynomial({
        Monomial((3,)): 1,
        Monomial((1,)): -3,
        Monomial((0,)): 2,
    }, nvars=1))

    # Test 3: f(x) = x^4 - 1 = (x-1)(x+1)(x^2 + 1)
    tests.append(Polynomial({
        Monomial((4,)): 1,
        Monomial((0,)): -1,
    }, nvars=1))

    # Test 4: f(x) = x^6 - 8x^3 + 16 = (x^3 - 4)^2
    tests.append(Polynomial({
        Monomial((6,)): 1,
        Monomial((3,)): -8,
        Monomial((0,)): 16,
    }, nvars=1))
    tests.append(Polynomial({
        Monomial((7,)): 1,
        Monomial((6,)): 1,
        Monomial((5,)): -1,
        Monomial((4,)): -1,
        Monomial((3,)): -1,
        Monomial((2,)): -1,
        Monomial((1,)): 1,
        Monomial((0,)): 1,
    }, nvars=1))

    return tests


# -------------------------------------------------
# Run Tests
# -------------------------------------------------

def run_all_factorization_tests():
    polynomials = generate_factorization_tests()
    primes = [3,7, 13]  # small primes for modular testing

    print("=== Rational Square-Free Factorization ===")
    test_square_free(polynomials)

    print("\n" + "="*50 + "\n")
    print("=== Modular Square-Free Factorization ===")
    test_modular_square_free(polynomials, primes)


if __name__ == "__main__":
    run_all_factorization_tests()