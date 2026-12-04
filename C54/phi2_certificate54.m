/* C54/phi2_certificate54.m: the j-invariants of the H_5-supports of degree at most 8 for Z/54, and
   the certificate that no two of them are 2-isogenous modulo 5.

   Certificate for the paper "Torsion of elliptic curves over number fields of degree 6, 7, 8 and 9",
   Section 10 (the group Z/54): the proof for degrees 7 and 8 at the prime 5. By
   C54/h5_supports_d78.py, the supports of degree at most 8 whose classes lie in H_5 are the three
   supports P_3+P_3' labelled (3,1), (3,12), (3,19) (degree 6) and the record 393 of the census of
   degree 7. Here Y = X_1(27) over F_5 is the model MDX1(27,GF(5)) of mdmagma, and the points are
   taken in the order of C54/C54_lower_reproduce.m, which wrote the labels. The script checks:

   1. Of the 57 non-cuspidal closed points of degree 3 of Y_F5, the elliptic curves of 30 have a
      rational point of order 2. Exactly the 1st, 12th and 19th of these 30 have j-invariant 2, and
      they form one diamond orbit. Of the 4 diamond representatives of the 30 (PlacesUpToDiamondFast
      of common/fast_hecke.m, as in C54/C54_lower_reproduce.m), exactly the 3rd has j-invariant 2. So
      both points of each of the three supports of degree 6 have j-invariant 2.
   2. Record 393 of C54/data/F5_degree7_pointdata.txt: on the Tate normal form computed from its stored
      coordinates, (0,0) has exact order 27; the group order, the number of rational points of
      order 2 and the j-invariant are the stored ones, and the minimal polynomial of j over F_5 is
        f = X^7 + 3X^6 + X^5 + 3X^4 + 4X^2 + 4X + 3,
      which is irreducible. The diamond operators do not change j, so f is the minimal polynomial of
      the j-invariant of every point in the diamond orbit of record 393.
   3. Modulo 5, Phi_2(X,Y) = X^3 + Y^3 - X^2 Y^2 + 3XY(X+Y), which is symmetric and monic of degree 3
      in Y, and Phi_2(2,2) = 3. Phi_2(X,2) = X^3 + 2X^2 + 2X + 3 is coprime to f. The resultant
      R(X) = Res_Y(Phi_2(X,Y), f(Y)) has degree 21 and R = r modulo f, where
        r = X^6 + 2X^4 + 4X^2 + 2X + 2, and
        (X^5 + X^4 + 3X^3 + 2X) f + (4X^6 + X^5 + X^2 + 4X + 3) r = 1   in F_5[X].
      As Phi_2 is monic in Y and f is monic, R(a) = 0 if and only if Phi_2(a,b) = 0 for some root b
      of f; for a root a of f we have R(a) = r(a), which is not 0 by the identity. Together with
      Phi_2(2,2) != 0 and the coprimality, Phi_2(a,b) != 0 for all a, b in S = {2} u {roots of f}:
      no two of these j-invariants are 2-isogenous over the algebraic closure of F_5.
   Positive control: all three points of order 2 of the curve of record 393 are rational; the three
   2-isogenous curves have j-polynomials f_2 != f, and f divides Res_Y(Phi_2(X,Y), f_2(Y)).

   C54/data/F5_degree7_pointdata.txt is the same file, byte for byte, as
   C54/data/degree8/good7_pointdata.txt of nonic-torsion, so record 393 is the same point there.

   Run from the repository root (about one CPU second):
     magma -n -b C54/phi2_certificate54.m > C54/logs/phi2_certificate54.log
   Every check is an assertion and SetQuitOnError(true) stops the run at the first failure, so the
   log ends with the marker OCTIC54_PHI2_CERTIFICATE_DONE only if all checks passed. */
SetColumns(0);SetQuitOnError(true);SetMemoryLimit(4*10^9);tt:=Cputime();
AttachSpec("mdmagma/v2/mdmagma.spec");
Attach("common/fast_hecke.m");
F:=GF(5);R<X>:=PolynomialRing(F);

// 1. The supports of degree 6.
X5:=MDX1(27,F);assert Genus(Curve(X5)) eq 13;
function TwoRoots(E)
 RT<T>:=PolynomialRing(BaseRing(E));b2,b4,b6,b8:=Explode(bInvariants(E));
 return #Roots(4*T^3+b2*T^2+2*b4*T+b6);
end function;
all3:=NoncuspidalPlaces(X5,3);good3:=[Q:Q in all3|TwoRoots(EllipticCurve(X5,Q)) gt 0];
assert #all3 eq 57 and #good3 eq 30;
jpolys:=[R!MinimalPolynomial(jInvariant(EllipticCurve(X5,Q)),F):Q in good3];
idx:=[i:i in [1..30]|jpolys[i] eq X-2];
print "C54_Z_INDICES_WITH_J2",idx;
assert idx eq [1,12,19];
orb:=Seqset(DiamondOrbit(X5,good3[1]));
print "C54_Z_DIAMOND_ORBIT_SIZE",#orb,"equals_j2_set",orb eq {good3[i]:i in idx};
assert orb eq {good3[i]:i in idx};
reps3:=PlacesUpToDiamondFast(X5,good3);
repsj2:=[i:i in [1..#reps3]|R!MinimalPolynomial(jInvariant(EllipticCurve(X5,reps3[i])),F) eq X-2];
print "C54_Z_REPRESENTATIVES count",#reps3,"indices_with_j2",repsj2;
assert #reps3 eq 4 and repsj2 eq [3] and reps3[3] in orb;
printf "C54_DEGREE6_SUPPORTS_J2 supports=(3,1),(3,12),(3,19) all_points_j=2 time=%o\n",Cputime(tt);

// 2. Record 393 of the census of degree 7.
data7:=eval Read("C54/data/F5_degree7_pointdata.txt");def7,records7:=Explode(data7);
assert #records7 eq 828;
K<a>:=ext<F|R!def7>;assert Degree(K) eq 7;
xycoeff,n,r2,jcoeff:=Explode(records7[393]);
assert #xycoeff eq 2;
printf "C54_RECORD393 x_coefficients=%o y_coefficients=%o group_order=%o rational_2torsion=%o j_coefficients=%o\n",xycoeff[1],xycoeff[2],n,r2,jcoeff;
xy:=[Evaluate(R!v,a):v in xycoeff];x,y:=Explode(xy);
r:=(x^2*y-x*y+y-1)/(x*(x*y-1));s:=(x*y-y+1)/(x*y);b:=r*s*(r-1);c:=s*(r-1);
E:=EllipticCurve([1-c,-b,-b,K!0,K!0]);P:=E![0,0];assert 27*P eq E!0 and 9*P ne E!0;
assert #E eq n;
j:=jInvariant(E);assert j eq Evaluate(R!jcoeff,a);
f:=R!MinimalPolynomial(j,F);assert Degree(f) eq 7 and IsIrreducible(f);
assert f eq X^7+3*X^6+X^5+3*X^4+4*X^2+4*X+3;
print "C54_RECORD393_J_MINPOLY",f;

// 3. Phi_2 modulo 5 and the pairs of elements of S = {2} u {roots of f}.
S<Y>:=PolynomialRing(R);Phi:=Evaluate(ClassicalModularPolynomial(2),[S!X,Y]);
assert Phi eq X^3+Y^3-X^2*Y^2+3*X*Y*(X+Y);
assert Degree(Phi) eq 3 and LeadingCoefficient(Phi) eq 1;
assert Evaluate(Evaluate(Phi,2),2) eq 3;
print "C54_MOD5_MODULAR_POLYNOMIAL",Phi;
print "C54_J2_SELF_ISOGENY_OBSTRUCTION",Evaluate(Evaluate(Phi,2),2);
phi2at2:=Evaluate(Phi,2);assert phi2at2 eq X^3+2*X^2+2*X+3 and GCD(f,phi2at2) eq 1;
printf "C54_J2_ROOT_PAIRS phi2_at_Y_2=%o gcd_with_f=%o\n",phi2at2,GCD(f,phi2at2);
result:=R!Resultant(Phi,Evaluate(f,Y));assert Degree(result) eq 21;rem:=result mod f;
g,u,v:=XGCD(f,rem);assert g eq 1 and u*f+v*rem eq 1;
assert rem eq X^6+2*X^4+4*X^2+2*X+2;
assert u eq X^5+X^4+3*X^3+2*X and v eq 4*X^6+X^5+X^2+4*X+3;
print "C54_J7_MINIMAL_POLYNOMIAL",f;
print "C54_PHI2_RESULTANT_REMAINDER",rem;
print "C54_BEZOUT_COEFFICIENT_F",u;
print "C54_BEZOUT_COEFFICIENT_REMAINDER",v;
print "C54_BEZOUT_IDENTITY_VERIFIED",u*f+v*rem;

// Positive control: the three 2-isogenies of the curve of record 393.
RK<T>:=PolynomialRing(K);b2,b4,b6,b8:=Explode(bInvariants(E));roots:=Roots(4*T^3+b2*T^2+2*b4*T+b6);
assert #roots eq 3 and #roots eq r2;
for root in roots do
 E2,iso:=IsogenyFromKernel(E,T-root[1]);j2:=jInvariant(E2);
 f2:=R!MinimalPolynomial(j2,F);posres:=R!Resultant(Phi,Evaluate(f2,Y));
 assert posres mod f eq 0;assert f2 ne f;
 printf "C54_POSITIVE_ISOGENY_CONTROL neighbor_j_polynomial=%o resultant_divisible_by_source=true\n",f2;
end for;
printf "OCTIC54_PHI2_CERTIFICATE_DONE degree6_supports_j2=true record393_f_degree7_irreducible=true phi2_pairs_in_S_excluded=true positive_controls=3 complete=true cpu=%o\n",Cputime(tt);
quit;
