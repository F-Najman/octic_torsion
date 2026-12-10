# basechange8.py -- the curve E with torsion Z/3 x Z/15 over the octic field K (Section 1 of the paper) is not
# the base change of an elliptic curve over F = Q(zeta_3), nor (hence) over Q.
# K is the quartic extension of F of independent/misc8.m (item (4)) and E = [a1,0,a3,0,0] is the curve given there.
# As j(E) = 1331/8 is not 0 or 1728, E is the quadratic twist of the rational curve E0 = 338.d2 = [1,1,1,3,-5] by
# some d in K^*, and an elliptic curve E' over F with E'_K = E has the same j-invariant, so E' is the twist of E0
# by some s in F^*. Then E'_K = E if and only if d*s is a square in K.  If d*s = t^2, then v_P(s) is even for
# every prime P of K that does not divide (d), and so v_p(s) is even for every prime p of F that lies below no
# prime in the support of (d) and is unramified in K.  As F has class number 1, s is then, modulo squares, a
# product of a unit and of generators of the primes in the finite set S of such primes p.  We test all of these.
from itertools import product
from sage.all import CyclotomicField, PolynomialRing, EllipticCurve, QQ, prod, ZZ

F = CyclotomicField(3, 'z'); z = F.gen()
R = PolynomialRing(F, 'u'); u = R.gen()
Kr = F.extension(u**4 - 5*u**3 + 8*u**2 - 6*u + 3, 'w'); w = Kr.gen()
a1 = ((-7*z-8)*w**3 + (23*z+34)*w**2 + (-8*z-43)*w)/6 + (-3*z+10)/2
a3 = ((17*z+13)*w**3 + (-82*z-71)*w**2 + (106*z+119)*w)/12 - 2*z - 5
Kabs = Kr.absolute_field('b'); from_abs, to_abs = Kabs.structure()
E = EllipticCurve(Kabs, [to_abs(a1), 0, to_abs(a3), 0, 0])
E0 = EllipticCurve(QQ, [1, 1, 1, 3, -5])
T = E.torsion_subgroup()
print("BASECHANGE8 E over K: torsion invariants %s ; j(E) = %s ; j(E0) = %s ; conductor(E0) = %s"
      % (list(T.invariants()), E.j_invariant(), E0.j_invariant(), E0.conductor()))
assert sorted(T.invariants()) == [3, 15] and E.j_invariant() == QQ(1331)/8 == E0.j_invariant()
c4, c6 = E.c_invariants(); d4, d6 = E0.c_invariants()
d = (c6*d4)/(d6*c4)
assert E.is_isomorphic(E0.change_ring(Kabs).quadratic_twist(d))
print("BASECHANGE8 E is the twist of E0 = 338.d2 by d: True")
# S: the primes of F below the support of (d) and the primes of F ramified in K
supp = [(P.norm(), e) for P, e in Kabs.ideal(d).factor()]
below = sorted(set(ZZ(n).prime_factors()[0] for n, e in supp))
S = set()
for p in below:
    for P, e in F.ideal(p).factor():
        S.add(P)
rdisc = Kr.relative_discriminant()
for P, e in rdisc.factor():
    S.add(P)
assert Kabs.discriminant() == F.discriminant()**4 * rdisc.norm()
print("BASECHANGE8 support of (d) in K (norm, exponent): %s ; rational primes below it: %s" % (supp, below))
print("BASECHANGE8 relative discriminant of K/F (norm, exponent): %s ; disc(K) = %s"
      % ([(P.norm(), e) for P, e in rdisc.factor()], Kabs.discriminant().factor()))
print("BASECHANGE8 S = primes of F below the support of (d) or ramified in K, norms: %s" % sorted(P.norm() for P in S))
assert F.class_number() == 1
gens = [F(g) for g in F.unit_group().gens_values()]
for P in S:
    gens.append(F(P.gens_reduced()[0]))
hits = []
for exps in product([0, 1], repeat=len(gens)):
    s = prod(g**e for g, e in zip(gens, exps))
    if (d*to_abs(Kr(s))).is_square():
        hits.append(s)
print("BASECHANGE8 tested %d classes s in F^*/F^*2 (units and S-primes); those with d*s a square in K: %s"
      % (2**len(gens), hits))
assert hits == []
print("BASECHANGE8_DONE not_base_change_from_Q(zeta3)=true classes=%d" % 2**len(gens))
