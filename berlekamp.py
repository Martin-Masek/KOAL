from factorization import square_free_factorization_mod
from modular_polynomial import ModPolynomial  
from monomial import Monomial
from utils import multiply_in_fp, multiply_quotient, gcd_mod, constant_polynomial_mod

def berlekamp_factorization(f, p):
    """
    Berlekamp's algorithm for factoring square-free polynomials over F_p.
        f: square-free monic ModPolynomial over F_p (or regular Polynomial)
        p: prime modulus
    
    Returns a ist of irreducible ModPolynomial factors
    """
    # Convert to ModPolynomial if needed
    if not isinstance(f, ModPolynomial):
        f = ModPolynomial(f, p)
    print(f"Original content: {f.original_content}")
    f = f.scale_by_constant(f.original_content)
    print(f)
    assert f.nvars == 1, "Only univariate polynomials"
    
    n = f.degree()
    
    if n == 0:
        return []
    if n == 1:
        return [f]  # Linear polynomials are irreducible
    
    # Make monic if not already
    if f.leading_coefficient() != 1:
        lc_inv = f._mod_inv(f.leading_coefficient())
        f = f.mul_monomial(Monomial((0,)), lc_inv)
    
    print(f"Berlekamp factorization of degree {n} polynomial mod {p}")
    
    # Step 1: Build Berlekamp matrix Q
    Q = build_berlekamp_matrix(f, p, n)
    
    print(f"  Built {n}×{n} Berlekamp matrix")
    
    # Step 2: Solve (Q - I)h = 0 to find null space basis
    basis = solve_null_space(Q, p, n)
    
    r = len(basis)  # Dimension = number of irreducible factors
    
    print(f"  Null space dimension: {r}")    
    if r == 1:
        print(f"  Polynomial is irreducible!")
        return [f]
    
    # Step 3: Use basis vectors to split f
    factors = [f]
    for i in range(1, r):  # Skip h_0 = 1 (constants)
        print(i)
        h = basis[i]
        print(f"  Using basis polynomial h_{i}: {h}")
        
        new_factors = []
        for g in factors:
            if g.degree() == 1:  # Already irreducible
                new_factors.append(g)
                continue
            
            # Split g using h
            splits = split_with_polynomial(g, h, p)
            new_factors.extend(splits)
        
        factors = new_factors
        
        # Check if all factors are irreducible (degree 1)
        if all(f.degree() == 1 for f in factors):
            break

    print(f"  Found {len(factors)} factors")
    return factors


def build_berlekamp_matrix(f, p, n):
    """
    Build the Berlekamp matrix Q where Q[i,j] = coeff of x^j in x^(ip) mod f.
    
    Returns nxn matrix as list of lists (coefficients mod p).
    """
    Q = [[0 for _ in range(n)] for _ in range(n)]
    
    for i in range(n):
        # Compute x^(ip) mod f
        exponent = i * p
        x_power = monomial_power_mod(exponent, f, p)
        
        # Extract coefficients (x^0, x^1, ..., x^(n-1))
        for j in range(n):
            monomial = Monomial((j,))
            Q[i][j] = x_power.terms.get(monomial, 0)
    
    return Q


def monomial_power_mod(exponent, f, p):
    """
    Compute x^exponent mod f over F_p using repeated squaring.
    """
    if exponent == 0:
        return ModPolynomial({Monomial((0,)): 1}, p, nvars=1)
    
    # x^1
    x = ModPolynomial({Monomial((1,)): 1}, p, nvars=1)
    
    # Repeated squaring
    result = ModPolynomial({Monomial((0,)): 1}, p, nvars=1)  # 1
    base = x
    
    while exponent > 0:
        if exponent % 2 == 1:
            result = multiply_quotient(result, base, f)
        base = multiply_quotient(base, base, f)
        exponent //= 2
    
    return result

def solve_null_space(Q, p, n):
    """
    Solve (Q - I)h = 0 over F_p using Gaussian elimination.
    
    Returns basis of null space as list of ModPolynomial objects.
    """
    # Create Q - I
    A = [[Q[i][j] for j in range(n)] for i in range(n)]
    for i in range(n):
        A[i][i] = (A[i][i] - 1) % p
    
    # Gaussian elimination
    A_rref, pivot_cols = gaussian_elimination_mod(A, p)
    
    # Find free variables
    free_vars = [j for j in range(n) if j not in pivot_cols]
    
    # Build basis
    basis = []
    
    # First basis vector: h = 1 (constant)
    basis.append(ModPolynomial({Monomial((0,)): 1}, p, nvars=1))
    
    # For each free variable, create basis vector
    for free_var in free_vars:
        coeffs = {}
        
        # Set free variable to 1
        if free_var > 0:
            coeffs[Monomial((free_var,))] = 1
        else:
            coeffs[Monomial((0,))] = 1
        
        # Back-substitute for pivot variables
        for i in range(len(pivot_cols) - 1, -1, -1):
            row = i
            col = pivot_cols[i]
            
            if col < n and free_var < n:
                val = A_rref[row][free_var] % p
                if val != 0:
                    if col > 0:
                        coeffs[Monomial((col,))] = (-val) % p
                    else:
                        coeffs[Monomial((0,))] = (-val) % p
        
        # Remove zeros
        coeffs = {m: c for m, c in coeffs.items() if c != 0}
        basis.append(ModPolynomial(coeffs, p, nvars=1))
    
    return basis


def gaussian_elimination_mod(A, p):
    "Gaussian elimination over F_p to reduced row echelon form."
    n = len(A)
    m = len(A[0]) if n > 0 else 0
    
    # Work with copy
    A = [[A[i][j] % p for j in range(m)] for i in range(n)]
    
    pivot_cols = []
    current_row = 0
    
    for col in range(m):
        # Find pivot
        pivot_row = None
        for i in range(current_row, n):
            if A[i][col] % p != 0:
                pivot_row = i
                break
        
        if pivot_row is None:
            continue
        
        # Swap rows
        A[current_row], A[pivot_row] = A[pivot_row], A[current_row]
        
        # Scale to make pivot = 1
        pivot_val = A[current_row][col] % p
        pivot_inv = pow(pivot_val, p - 2, p)  # Fermat's little theorem
        
        for j in range(m):
            A[current_row][j] = (A[current_row][j] * pivot_inv) % p
        
        # Eliminate column in other rows
        for i in range(n):
            if i != current_row and A[i][col] != 0:
                factor = A[i][col] % p
                for j in range(m):
                    A[i][j] = (A[i][j] - factor * A[current_row][j]) % p
        
        pivot_cols.append(col)
        current_row += 1
    
    return A, pivot_cols


def split_with_polynomial(g, h, p):
    "Split g using h by computing gcd(g, h - a) for a in F_p."
    all_gcds = []
    remaining = g 
    for a in range(p):
        # Compute h - a
        h_minus_a = h - ModPolynomial({Monomial((0,)): a}, p, nvars=1)
        
        # Compute gcd(g, h - a)
        d = gcd_mod(remaining, h_minus_a)
        
        # Skip trivial factors (constants or g itself)
        if d.degree() > 0 and d.degree() < remaining.degree():
            # Make monic
            if d.leading_coefficient() != 1:
                lc_inv = d._mod_inv(d.leading_coefficient())
                d = d.mul_monomial(Monomial((0,)), lc_inv)
            
            all_gcds.append(d)
            remaining, remainder = remaining.divmod_univariate(d)

    # Add whatever is left
    if remaining.degree() > 0:
        all_gcds.append(remaining)
    
    # If no factors found, g is irreducible (relative to this h)
    if not all_gcds:
        return [g]
    
    return all_gcds


def multiply_factors_mod(factors, p):
    """Multiply list of ModPolynomial factors"""
    result = constant_polynomial_mod(1, p)
    for f in factors:
        result = multiply_in_fp(result, f)
    return result

def run_berlekamp_test(f, p, description):
    print("\n" + "=" * 70)
    print(f"TEST: {description}")
    print("=" * 70)

    print(f"Input polynomial: {f}")

    sf_factors = square_free_factorization_mod(f, p)
    print(sf_factors, "SQUARE FREE FACTORS" )
    factors = []
    for g, exp in sf_factors:
        irr = berlekamp_factorization(g, p)
        for h in irr:
            factors.extend([h] * exp)
        print("\nFactors found:")
        for i, factor in enumerate(factors, 1):
            print(f"  Factor {i}: {factor}")

    product = multiply_factors_mod(factors, p)
    if f.leading_coefficient() != 1:
        lc_inv = f._mod_inv(f.leading_coefficient())
        f = f.mul_monomial(Monomial((0,)), lc_inv)

    print("\nVerification:")
    print(f"  Product:  {product}")
    print(f"  Original: {f}")
    print(f"  Match:    {product == f}")
    # Make monic if needed

    assert product == f, "Factorization incorrect"
def test_berlekamp_suite():
    p = 3

    run_berlekamp_test(
            multiply_in_fp(
                ModPolynomial({Monomial((4,)): 11, Monomial((0,)): -1}, p, 1),
                multiply_in_fp(
                        multiply_in_fp(
                            ModPolynomial({Monomial((2,)): 1}, p, 1),
                            ModPolynomial({Monomial((1,)): 1, Monomial((0,)): -1}, p, 1)
                        ),
                        ModPolynomial({Monomial((5,)): 1, Monomial((0,)): 4}, p, 1)
                ),
            ),
        p,
        "Three linear factors: x(x-1)(x+1)"
    )


if __name__ == "__main__":
    test_berlekamp_suite()