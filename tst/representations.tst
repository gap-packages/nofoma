gap> START_TEST("representations");
gap> ReadPackage("nofoma", "tst/utils.g");
true

## Plain list over integers, and a matrix object over rationals
gap> rat := [ [ 1, 1, 0 ], [ 0, 1, 0 ], [ 0, 0, 2 ] ];;
gap> ratm := Matrix(Rationals, rat);;

## Plain list over a small extension field, with some entries in the prime field
gap> smallplain := [ [ Z(3^2), Z(3)^0, 0*Z(3) ],
> [ 0*Z(3), Z(3^2)^3, Z(3)^0 ],
> [ 0*Z(3), 0*Z(3), Z(3^2) ] ];;

## Compressed matrices over GF(2) and over a small field of order > 2
gap> gf2 := [ [ Z(2)^0, Z(2)^0, 0*Z(2) ],
> [ 0*Z(2), Z(2)^0, Z(2)^0 ],
> [ 0*Z(2), 0*Z(2), Z(2)^0 ] ];;
gap> ConvertToMatrixRep(gf2);;
gap> gf9 := StructuralCopy(smallplain);;
gap> ConvertToMatrixRep(gf9);;

## Plain list and matrix object over a finite field of order > 257
gap> bigplain := [ [ Z(5^5)^7, Z(5)^0, 0*Z(5) ],
> [ 0*Z(5), Z(5^5)^11, Z(5)^0 ],
> [ 0*Z(5), 0*Z(5), Z(5^5)^13 ] ];;
gap> bigm := Matrix(GF(5^5), bigplain);;

## Invariant factors should work for all these matrix families
gap> nfmCheckInvariantFactorsForMatrix(rat);
true
gap> nfmCheckInvariantFactorsForMatrix(ratm);
true
gap> nfmCheckInvariantFactorsForMatrix(smallplain);
true
gap> nfmCheckInvariantFactorsForMatrix(gf2);
true
gap> nfmCheckInvariantFactorsForMatrix(gf9);
true
gap> nfmCheckInvariantFactorsForMatrix(bigplain);
true
gap> nfmCheckInvariantFactorsForMatrix(bigm);
true

## Jordan-Chevalley decomposition should work for all these matrix families
gap> CheckJordanChev(rat, JordanChevalleyDecMat(rat, MinimalPolynomial(rat)));
[ 1, x_1^2 ]
gap> CheckJordanChev(ratm, JordanChevalleyDecMat(ratm, MinimalPolynomial(ratm)));
[ 1, x_1^2 ]
gap> CheckJordanChev(smallplain, JordanChevalleyDecMat(smallplain, MinimalPolynomial(smallplain)));
[ Z(3)^0, x_1^2 ]
gap> CheckJordanChev(gf2, JordanChevalleyDecMat(gf2, MinimalPolynomial(gf2)));
[ Z(2)^0, x_1^3 ]
gap> CheckJordanChev(gf9, JordanChevalleyDecMat(gf9, MinimalPolynomial(gf9)));
[ Z(3)^0, x_1^2 ]
gap> CheckJordanChev(bigplain, JordanChevalleyDecMat(bigplain, MinimalPolynomial(bigplain)));
[ Z(5)^0, x_1 ]
gap> CheckJordanChev(bigm, JordanChevalleyDecMat(bigm, MinimalPolynomial(bigm)));
[ Z(5)^0, x_1 ]

## Primary decomposition should work for all these matrix families
gap> nfmCheckPrimaryDecompositionForMatrix(rat);
true
gap> nfmCheckPrimaryDecompositionForMatrix(ratm);
true
gap> nfmCheckPrimaryDecompositionForMatrix(smallplain);
true
gap> nfmCheckPrimaryDecompositionForMatrix(gf2);
true
gap> nfmCheckPrimaryDecompositionForMatrix(gf9);
true
gap> nfmCheckPrimaryDecompositionForMatrix(bigplain);
true
gap> nfmCheckPrimaryDecompositionForMatrix(bigm);
true

## The zero matrix is its own primary form
gap> zeros := [ NullMat(2, 2), NullMat(2, 2, GF(2)), NullMat(2, 2, GF(9)),
> Matrix(GF(5^5), NullMat(2, 2, GF(5))) ];;
gap> ConvertToMatrixRep(zeros[2]);;
gap> ConvertToMatrixRep(zeros[3]);;
gap> List(zeros, nfmCheckPrimaryDecompositionForMatrix);
[ true, true, true, true ]
gap> List(zeros, Z -> nfmMatrixFamily(PrimaryDecomposition(Z)[1]));
[ "plain", "gf2", "8bit", "matobj" ]

## Jordan normal form should preserve the input matrix family
gap> nfmJordanNormalformFamilies(smallplain);
[ "plain", "plain" ]
gap> nfmJordanNormalformFamilies(gf2);
[ "gf2", "gf2" ]
gap> nfmJordanNormalformFamilies(gf9);
[ "8bit", "8bit" ]
gap> nfmJordanNormalformFamilies(bigplain);
[ "plain", "plain" ]
gap> nfmJordanNormalformFamilies(bigm);
[ "matobj", "matobj" ]

## Non-cyclic plain lists over GF(1009) and the rationals, which have no
## compressed matrix representation
gap> B := Z(1009)^0 * [ [ 0, 1, 0 ], [ 0, 0, 1 ], [ 3, 2, 5 ] ];;
gap> gf1009 := DirectSumMat(B, B);;
gap> nc := [ [ 2, 3, 4, -7, -2 ], [ -3, 14, 15, -27, -6 ],
> [ -1, 8, 13, -19, -5 ], [ -2, 9, 12, -19, -5 ], [ 1, 0, -1, 1, 2 ] ];;
gap> nc1009 := Z(1009)^0 * nc;;
gap> List([ gf1009, nc, nc1009 ], nfmCheckPrimaryFormNonCyclic);
[ true, true, true ]
gap> List([ gf1009, nc, nc1009 ],
>         A -> nfmMatrixFamily(PrimaryDecomposition(A)[1]));
[ "plain", "plain", "plain" ]
gap> List([ gf1009, nc, nc1009 ], nfmJordanNormalformFamilies);
[ [ "plain", "plain" ], [ "plain", "plain" ], [ "plain", "plain" ] ]
gap> List(gf1009^Inverse(JordanNormalForm(gf1009)[1]), r -> List(r, IntFFESymm));
[ [ 128, 0, 0, 0, 0, 0 ], [ 0, 128, 0, 0, 0, 0 ], [ 0, 0, 0, 1, 0, 0 ],
  [ 0, 0, 402, -123, 0, 0 ], [ 0, 0, 0, 0, 0, 1 ], [ 0, 0, 0, 0, 402, -123 ] ]
gap> nc^Inverse(JordanNormalForm(nc)[1]);
[ [ 3, 0, 0, 0, 0 ], [ 0, 3, 0, 0, 0 ], [ 0, 0, 2, 0, 0 ], [ 0, 0, 0, 2, 1 ],
  [ 0, 0, 0, 0, 2 ] ]
gap> List(nc1009^Inverse(JordanNormalForm(nc1009)[1]), r -> List(r, IntFFESymm));
[ [ 2, 0, 0, 0, 0 ], [ 0, 2, 1, 0, 0 ], [ 0, 0, 2, 0, 0 ], [ 0, 0, 0, 3, 0 ],
  [ 0, 0, 0, 0, 3 ] ]

## The same as non-cyclic IsPlistMatrixRep matrices, and nc over GF(5) and
## GF(5^5)
gap> plist := [ Matrix(IsPlistMatrixRep, GF(5), Z(5)^0 * nc),
>   Matrix(IsPlistMatrixRep, GF(5^5), Z(5)^0 * nc),
>   Matrix(IsPlistMatrixRep, GF(1009), nc1009),
>   Matrix(IsPlistMatrixRep, Rationals, nc),
>   Matrix(IsPlistMatrixRep, GF(1009), gf1009) ];;
gap> List(plist, nfmCheckPrimaryFormNonCyclic);
[ true, true, true, true, true ]
gap> ForAll(plist, A -> nfmSameRep(A, PrimaryDecomposition(A)[1])
>                       and nfmSameRep(A, JordanNormalForm(A)[1]));
true
gap> List(plist{[ 1, 2 ]}, A -> List(Unpack(A^Inverse(JordanNormalForm(A)[1])),
>                                     r -> List(r, IntFFESymm)));
[ [ [ -2, 0, 0, 0, 0 ], [ 0, -2, 0, 0, 0 ], [ 0, 0, 2, 0, 0 ],
      [ 0, 0, 0, 2, 1 ], [ 0, 0, 0, 0, 2 ] ],
  [ [ -2, 0, 0, 0, 0 ], [ 0, -2, 0, 0, 0 ], [ 0, 0, 2, 0, 0 ],
      [ 0, 0, 0, 2, 1 ], [ 0, 0, 0, 0, 2 ] ] ]
gap> List(plist{[ 3 .. 5 ]}, A -> Unpack(A^Inverse(JordanNormalForm(A)[1])))
> = List([ nc1009, nc, gf1009 ], A -> A^Inverse(JordanNormalForm(A)[1]));
true

## IsGenericMatrixRep has no row access M[i]; GAP 4.15 lacks it.  Only
## non-cyclic input with irreducible minimal polynomial: the other paths need
## SemiEchelonMat methods for it from GAP (gap-system/gap#6639).
#@if IsBound(IsGenericMatrixRep)
gap> C := [ [ 0, 1, 0 ], [ 0, 0, 1 ], [ 3, 2, 5 ] ];;
gap> T := List([ 0 .. 5 ], i -> List([ 0 .. 5 ], j -> Binomial(j, i)));;
gap> irred := [ Z(2)^0 * DirectSumMat(C, C)^T, DirectSumMat(C, C)^T,
>   Z(1009)^3 * IdentityMat(4, GF(1009)) ];;
gap> generic := List(irred,
>   A -> Matrix(IsGenericMatrixRep, DefaultFieldOfMatrix(A), A));;
gap> J := List(generic, JordanNormalForm);;
gap> ForAll([ 1 .. 3 ], i -> nfmSameRep(generic[i], J[i][1]));
true
gap> List([ 1 .. 3 ], i -> [ Unpack(generic[i]^Inverse(J[i][1])), J[i][2] ])
> = List(irred, function(A)
>      local L;
>      L := JordanNormalForm(A);
>      return [ A^Inverse(L[1]), L[2] ];
>    end);
true
#@fi

#
gap> STOP_TEST("representations");
