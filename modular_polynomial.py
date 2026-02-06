# modular_polynomial.py

from fractions import Fraction
from monomial import Monomial
from polynomial import Polynomial
from fractions import Fraction
from math import gcd
from functools import reduce

class ModPolynomial(Polynomial):
    """
    Polynomial with coefficients modulo a prime p.
    Inherits from Polynomial but overrides arithmetic to work mod p.
    """
    
    def __init__(self, terms_or_poly, prime, nvars=None):
        self.prime = prime

        if isinstance(terms_or_poly, Polynomial):
            nvars = terms_or_poly.nvars

            self.content = int(terms_or_poly.content())

            # Primitive part
            primitive_terms = {m: int(c // self.content) for m, c in terms_or_poly.terms.items()}

            # Reduce modulo prime
            mod_terms = {}
            for m, c in primitive_terms.items():
                c_mod = int(c) % prime
                if c_mod != 0:
                    mod_terms[m] = c_mod

            self.original_content = self.content

        else:
            # dict input
            nvars = nvars if nvars is not None else (len(next(iter(terms_or_poly))) if terms_or_poly else None)
            if nvars is None:
                raise ValueError("nvars must be provided")

            mod_terms = {}
            for m, c in terms_or_poly.items():
                c_mod = int(c) % prime
                if c_mod != 0:
                    mod_terms[m] = c_mod

            self.content = 1
            self.original_content = 1

        self.terms = mod_terms
        self.nvars = nvars
        
    def _mod_inv(self, a):
        """Compute modular inverse of a mod p using Fermat's little theorem."""
        # For prime p: a^(p-1) ≡ 1 (mod p), so a^(-1) ≡ a^(p-2) (mod p)
        return pow(a, self.prime - 2, self.prime)
    
    def copy(self):
        return ModPolynomial(dict(self.terms), self.prime, self.nvars)
    
    def __add__(self, other):
        if not isinstance(other, ModPolynomial) or other.prime != self.prime:
            raise ValueError("Can only add ModPolynomials with same prime")
        
        result = dict(self.terms)
        for m, c in other.terms.items():
            result[m] = (result.get(m, 0) + c) % self.prime
            if result[m] == 0:
                del result[m]
        
        return ModPolynomial(result, self.prime, self.nvars)
     
    def __sub__(self, other):
        if not isinstance(other, ModPolynomial) or other.prime != self.prime:
            raise ValueError("Can only subtract ModPolynomials with same prime")
        
        result = dict(self.terms)
        for m, c in other.terms.items():
            result[m] = (result.get(m, 0) - c) % self.prime
            if result[m] == 0:
                del result[m]
        
        return ModPolynomial(result, self.prime, self.nvars)
    
    def mul_monomial(self, monomial, coeff=1):
        result = {}
        coeff = int(coeff) % self.prime
        
        for m, c in self.terms.items():
            new_coeff = (c * coeff) % self.prime
            if new_coeff != 0:
                result[m * monomial] = new_coeff
        
        return ModPolynomial(result, self.prime, self.nvars)
    
    def leading_coefficient(self, order="lex"):
        lm = self.leading_monomial(order)
        if lm is None:
            return None
        return self.terms[lm]
    
    def reduce(self, basis, order="lex"):
        """
        Reduce this polynomial by a list of ModPolynomials.
        """
        f = self.copy()
        r = ModPolynomial({}, self.prime, self.nvars)
        
        while not f.is_zero():
            lm_f = f.leading_monomial(order)
            lc_f = f.leading_coefficient(order)
            reduced = False
            
            for g in basis:
                lm_g = g.leading_monomial(order)
                if lm_g is None:
                    continue
                
                if lm_g.divides(lm_f):
                    quotient_mon = lm_g.quotient(lm_f)
                    lc_g = g.leading_coefficient(order)
                    
                    # Compute (lc_f / lc_g) mod p using modular inverse
                    coeff = (lc_f * self._mod_inv(lc_g)) % self.prime
                    
                    f = f - g.mul_monomial(quotient_mon, coeff)
                    reduced = True
                    break
            
            if not reduced:
                r.terms[lm_f] = lc_f
                del f.terms[lm_f]
        
        return r
    
    def __repr__(self):
        if self.is_zero():
            return "0"
        return " + ".join(
            f"{c}*{m.exponents}" for m, c in sorted(self.terms.items(), reverse=True)
        ) + f" (mod {self.prime})"
    
    def derivative(self, var=0):
        result = {}
        for m, c in self.terms.items():
            e = m.exponents[var]
            if e > 0:
                new_exp = list(m.exponents)
                new_exp[var] -= 1
                new_coeff = (c * e) % self.prime
                if new_coeff != 0:
                    result[Monomial(tuple(new_exp))] = new_coeff
        return ModPolynomial(result, self.prime, self.nvars)

    def divmod_univariate(self, other):
        assert self.nvars == other.nvars == 1
        assert self.prime == other.prime

        f = self.copy()
        q = ModPolynomial({}, self.prime, 1)

        while not f.is_zero() and \
            f.leading_monomial() >= other.leading_monomial():

            lm_f = f.leading_monomial()
            lm_g = other.leading_monomial()

            exp_diff = lm_f.exponents[0] - lm_g.exponents[0]
            coeff = (f.leading_coefficient() *
                    self._mod_inv(other.leading_coefficient())) % self.prime

            m = Monomial((exp_diff,))
            q.terms[m] = coeff

            f = f - other.mul_monomial(m, coeff)

        return q, f


    def __eq__(self, other):
        if not isinstance(other, ModPolynomial):
            return NotImplemented
        if self.nvars != other.nvars:
            return False
        
        return self.terms == other.terms
    
    def scale_by_constant(self, constant):
        result = {}
        # constant = Fraction(constant)
        for m, c in self.terms.items():
            result[m] = c * constant
        return ModPolynomial(result, self.prime, self.nvars)
    
    # def content(self):
    #     "Compute GCD of all coefficients"        
    #     if not self.terms:
    #         return Fraction(0)
        
    #     coeffs = list(self.terms.values())
        
    #     # Check if all coefficients are integers
    #     if all(isinstance(c, int) or (isinstance(c, Fraction) and c.denominator == 1)
    #         for c in coeffs):
    #         # For integer coefficients, use standard gcd
    #         int_coeffs = [int(c) if isinstance(c, Fraction) else c for c in coeffs]
    #         int_coeffs = [abs(c) for c in int_coeffs]
    #         return Fraction(reduce(gcd, int_coeffs))
    #     else:
    #         # For rational coefficients: gcd(a/b, c/d) = gcd(a,c) / lcm(b,d)
    #         return _gcd_fractions(coeffs)
        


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
