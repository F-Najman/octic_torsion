/* The closed cusps of X1(6,12) over F_7 (Proposition 10.7): the poles of j on the model
   mdmagma/models_X1_m_n/X1_6_12.txt that C6x12/model_6_12_root.m (MDX612) restores.
   Run from the repository root. */
SetColumns(0);SetQuitOnError(true);SetMemoryLimit(4*10^9);
F:=GF(7);
A<u,v>:=AffineSpace(F,2);
data:=Split(Read("mdmagma/models_X1_m_n/X1_6_12.txt"));
for line in data do
 val:=Split(Split(line,"=")[2],";")[1];
 if line[1] eq "X" then equation:=eval(val);end if;
 if line[1] eq "r" then r:=eval(val);end if;
 if line[1] eq "s" then s:=eval(val);end if;
 if line[1] eq "E" then es:=eval(val);end if;
end for;
C:=ProjectiveClosure(Curve(A,equation));FF:=FunctionField(C);
print "GENUS",Genus(C);
E:=EllipticCurve([FF!a:a in es]);
degs:=Sort([Degree(P):P in Poles(jInvariant(E))]);
print "CUSP_DEGREES_F7",#degs,degs,&+degs;
assert degs eq [1^^16] cat [2^^8];
print "M6N12_CUSPS_F7_DONE closed_cusps=24 degrees=1^16,2^8";
quit;
