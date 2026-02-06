# monomial.py

from functools import total_ordering

@total_ordering
class Monomial:
    """
    Represents a monomial x_1^a1 x_2^a2 ... x_n^an
    using a tuple of exponents (a1, a2, ..., an).
    """

    def __init__(self, exponents):
        if any(e < 0 for e in exponents):
            raise ValueError("Monomial exponents must be non-negative")
        self.exponents = tuple(int(e) for e in exponents)

    def nvars(self):
        return len(self.exponents)
    # -----------------------------
    # Basic properties
    # -----------------------------

    def degree(self):
        return sum(self.exponents)

    def __len__(self):
        return len(self.exponents)

    # -----------------------------
    # Arithmetic
    # -----------------------------

    def __mul__(self, other):
        self._check_compatible(other)
        return Monomial(tuple(a + b for a, b in zip(self.exponents, other.exponents)))

    def divides(self, other):
        """
        Return True if self divides other.
        """
        self._check_compatible(other)
        return all(a <= b for a, b in zip(self.exponents, other.exponents))

    def quotient(self, other):
        """
        Return other / self if divisible, else None.
        """
        if not self.divides(other):
            return None
        return Monomial(tuple(b - a for a, b in zip(self.exponents, other.exponents)))
    def lcm(self, other):
        self._check_compatible(other)
        return Monomial(tuple(max(a, b) for a, b in zip(self.exponents, other.exponents)))

    # -----------------------------
    # Ordering
    # -----------------------------

    def __eq__(self, other):
        return self.exponents == other.exponents

    def __lt__(self, other):
        """
        Lexicographic order: x1 > x2 > ... > xn
        """
        self._check_compatible(other)
        return self.exponents < other.exponents

    # -----------------------------
    # Alternative orderings
    # -----------------------------
    #CHECK THIS PART
    def grlex_lt(self, other):
        """
        Graded lex order
        """
        if self.degree() != other.degree():
            return self.degree() < other.degree()
        return self.exponents < other.exponents

    def grevlex_lt(self, other):
        """
        Graded reverse lex order
        """
        if self.degree() != other.degree():
            return self.degree() < other.degree()
        return tuple(reversed(self.exponents)) > tuple(reversed(other.exponents))

    # ----------------------------- 
    # Utilities
    # -----------------------------

    def _check_compatible(self, other):
        if len(self) != len(other):
            raise ValueError("Monomials have different number of variables")

    def __repr__(self):
        return f"Monomial{self.exponents}"

    # -----------------------------
    # Hashing
    # -----------------------------
    def __hash__(self):
        return hash(self.exponents)