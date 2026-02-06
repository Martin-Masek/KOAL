# polynomial.py

from fractions import Fraction
from monomial import Monomial


class Polynomial:
    """
    Multivariate polynomial with rational coefficients.
    """

    def __init__(self, terms=None, nvars=None):
        self.terms = {}

        if terms:
            for m, c in terms.items():
                if c != 0:
                    self.terms[m] = Fraction(c)
            if self.terms:
                self.nvars = len(next(iter(self.terms)))
            else:
                if nvars is None:
                    raise ValueError("nvars must be provided for zero polynomial")
                self.nvars = nvars
        else:
            if nvars is None:
                raise ValueError("nvars must be provided for zero polynomial")
            self.nvars = nvars

    
    # -----------------------------
    # Basic utilities
    # ------------------------------

    def is_zero(self):
        return not self.terms

    def copy(self):
        return Polynomial(dict(self.terms), self.nvars)

    # -----------------------------
    # Arithmetic
    # -----------------------------

    def __add__(self, other):
        self._check_compatible(other)
        result = dict(self.terms)

        for m, c in other.terms.items():
            result[m] = result.get(m, 0) + c
            if result[m] == 0:
                del result[m]

        return Polynomial(result, self.nvars)

    def __sub__(self, other):
        self._check_compatible(other)
        result = dict(self.terms)

        for m, c in other.terms.items():
            result[m] = result.get(m, 0) - c
            if result[m] == 0:
                del result[m]

        return Polynomial(result, self.nvars)

    def mul_monomial(self, monomial, coeff=1):
        result = {}
        coeff = Fraction(coeff)

        for m, c in self.terms.items():
            result[m * monomial] = c * coeff

        return Polynomial(result, self.nvars)

    # -----------------------------
    # Leading term
    # -----------------------------

    def leading_monomial(self, order="lex"):
        if self.is_zero():
            return None

        if order == "lex":
            return max(self.terms.keys())
        elif order == "grlex":
            return max(self.terms.keys(), key=lambda m: (m.degree(), m.exponents))
        elif order == "grevlex":
            return max(
                self.terms.keys(),
                key=lambda m: (m.degree(), tuple(-e for e in reversed(m.exponents)))
            )
        else:
            raise ValueError("Unknown monomial order")

    def leading_coefficient(self, order="lex"):
        lm = self.leading_monomial(order)
        return self.terms[lm]

    def leading_term(self, order="lex"):
        lm = self.leading_monomial(order)
        return lm, self.terms[lm]

    # -----------------------------
    # Reduction
    # -----------------------------

    def reduce(self, basis, order="lex"):
        """
        Reduce this polynomial by a list of polynomial
        """
        f = self.copy()
        r = Polynomial(nvars=self.nvars)

        while not f.is_zero():
            lm_f, lc_f = f.leading_term(order)
            reduced = False

            for g in basis:
                lm_g = g.leading_monomial(order)
                if lm_g is None:
                    continue

                if lm_g.divides(lm_f):
                    quotient = lm_g.quotient(lm_f)
                    coeff = lc_f / g.leading_coefficient(order)
                    f = f - g.mul_monomial(quotient, coeff)
                    reduced = True
                    break

            if not reduced:
                # move leading term to remainder
                r = r + Polynomial({lm_f: lc_f}, self.nvars)
                del f.terms[lm_f]

        return r

    # -----------------------------
    # Utilities
    # -----------------------------

    def _check_compatible(self, other):
        if self.nvars != other.nvars:
            raise ValueError("Polynomial variable mismatch")

    def __repr__(self):
        if self.is_zero():
            return "0"
        return " + ".join(
            f"{c}*{m.exponents}" for m, c in sorted(self.terms.items(), reverse=True)
        )
    def degree(self):
        if self.is_zero():
            return -1  # convention: degree of zero polynomial is -1
        return max(m.degree() for m in self.terms.keys())
    
    # -----------------------------
    # Derivative
    # -----------------------------

    def derivative(self, var=0):
        result = {}
        for m, c in self.terms.items():
            e = m.exponents[var]
            if e > 0:
                new_exp = list(m.exponents)
                new_exp[var] -= 1
                result[Monomial(tuple(new_exp))] = c * e
        return Polynomial(result, self.nvars)

    def divmod_univariate(self, other):
        assert self.nvars == other.nvars == 1

        f = self.copy()
        q = Polynomial(nvars=1)

        while not f.is_zero() and \
            f.leading_monomial() >= other.leading_monomial():

            lm_f, lc_f = f.leading_term()
            lm_g, lc_g = other.leading_term()

            exp_diff = lm_f.exponents[0] - lm_g.exponents[0]
            coeff = lc_f / lc_g

            m = Monomial((exp_diff,))
            term = other.mul_monomial(m, coeff)

            q = q + Polynomial({m: coeff}, 1)
            f = f - term

        return q, f


    def __eq__(self, other):
        if not isinstance(other, Polynomial):
            return NotImplemented
        if self.nvars != other.nvars:
            return False
        return self.terms == other.terms
    
    def scale_by_constant(self, constant):
        result = {}
        constant = Fraction(constant)
        for m, c in self.terms.items():
            result[m] = c * constant
        return Polynomial(result, self.nvars)
    
    def content(self):
        """Compute GCD of all coefficients"""
        from fractions import Fraction
        from math import gcd
        from functools import reduce    
        
        if not self.terms:
            return Fraction(0)
        
        coeffs = list(self.terms.values())
        
        # Check if all coefficients are integers
        if all(isinstance(c, int) or (isinstance(c, Fraction) and c.denominator == 1) 
            for c in coeffs):
            # For integer coefficients, use standard gcd
            int_coeffs = [int(c) if isinstance(c, Fraction) else c for c in coeffs]
            int_coeffs = [abs(c) for c in int_coeffs]
            return Fraction(reduce(gcd, int_coeffs))
        else:
            # For rational coefficients: gcd(a/b, c/d) = gcd(a,c) / lcm(b,d)
            return _gcd_fractions(coeffs)

def _gcd_fractions(fractions):
    """Compute GCD of a list of Fraction objects"""
    from fractions import Fraction
    from math import gcd, lcm
    from functools import reduce
    
    # Convert all to Fraction
    fracs = [Fraction(f) for f in fractions]
    
    # GCD of fractions: gcd(numerators) / lcm(denominators)
    numerators = [abs(f.numerator) for f in fracs]
    denominators = [f.denominator for f in fracs]
    
    gcd_num = reduce(gcd, numerators)
    lcm_den = reduce(lcm, denominators)
    
    return Fraction(gcd_num, lcm_den)