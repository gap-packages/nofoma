gap> START_TEST("nofoma");
gap> ReadPackage("nofoma", "tst/utils.g");
true
gap> A := [ [ Z(5^4), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5) ], [ 0*Z(5), Z(5)^0, 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5) ], [ 0*Z(5), 0*Z(5), Z(5)^0, 0*Z(5), 0*Z(5), Z(5)^0, 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5) ], [ 0*Z(5), 0*Z(5), Z(5)^0, 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5) ], [ 0*Z(5), 0*Z(5), 0*Z(5), Z(5)^0, 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5) ], [ 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), Z(5)^0, 0*Z(5), 0*Z(5), 0*Z(5) ], [ 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), Z(5)^0, 0*Z(5), 0*Z(5), Z(5)^0, 0*Z(5), 0*Z(5) ], [ 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), Z(5)^2, 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5) ], [ 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), Z(5)^0, 0*Z(5) ], [ 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), 0*Z(5), Z(5^4)^623 ] ];;
gap> A := Matrix(IsPlistMatrixRep, GF(5^4), A);; ## convert to matrix obj
gap> N := FrobeniusNormalForm(A);; # compute frobenius normal form 
gap> ConstructingFilter(A) = ConstructingFilter(N[2]);     
true
gap> CheckFrobForm(A, N);
true

# IsGenericMatrixRep does not support row access via M[i], see issue #103.
# It is not available in GAP 4.15.
#@if IsBound(IsGenericMatrixRep)
gap> CheckGeneric := function(F, mat)
>   local A, N, L;
>   A := Matrix(IsGenericMatrixRep, F, mat);
>   N := FrobeniusNormalForm(A);
>   CheckFrobForm(A, N);
>   L := FrobeniusNormalForm(mat);
>   if not IsGenericMatrixRep(N[2]) or [N[1], Unpack(N[2]), N[3]] <> L then
>     Error("wrong Frobenius normal form");
>   elif InvariantFactorsMat(A) <> L[1] then
>     Error("wrong invariant factors");
>   fi;
>   return N[3];
> end;;
gap> CheckGeneric(GF(5^4), Unpack(A));
[ 1, 9, 10 ]
gap> several := [ [ 2, 2, 0, 1, 0, 2, 1 ], [ 0, 4, 0, 0, 0, 1, 0 ],
>   [ 0, 1, 1, 0, 0, 1, 1 ], [ 0, -1, 0, 1, 0, -1, 0 ],
>   [ 0, -7, 0, 0, 1, -5, 0 ], [ 0, -2, 0, 0, 0, 1, 0 ],
>   [ 0, -1, 0, 0, 0, -1, 1 ] ];;
gap> CheckGeneric(Rationals, several);
[ 1, 5, 7 ]
gap> CheckGeneric(GF(1009), Z(1009)^0 * several);
[ 1, 5, 7 ]
gap> CheckGeneric(Rationals, [ [ 0, 1, 0 ], [ 0, 0, 1 ], [ 1, 2, 3 ] ]);
[ 1 ]
gap> CheckGeneric(Rationals, [ [ 2, 0, 0 ], [ 1, 2, 0 ], [ 0, 0, 2 ] ]);
[ 1, 3 ]
#@fi

#
gap> STOP_TEST("nofoma");
