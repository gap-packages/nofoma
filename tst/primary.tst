gap> START_TEST("PrimaryDecompositionosition");
gap> ReadPackage("nofoma", "tst/utils.g");
true

##Test Primary decomposition
gap> nfmCheckPrimaryDecomposition(GF(5),50);
true
gap> nfmCheckPrimaryDecomposition(GF(25),25);
true
gap> nfmCheckPrimaryDecomposition(GF(7),150);
true
gap> nfmCheckPrimaryDecompositionNonCyclic(GF(5),50);
true
gap> nfmCheckPrimaryDecompositionNonCyclic(GF(5^5),10);
true

## The second entry holds the collected factors of the minimal polynomial,
## also for cyclic and zero matrices
gap> A := Z(5)^0 * [ [ 1, 1, 0 ], [ 0, 1, 0 ], [ 0, 0, 2 ] ];;
gap> PrimaryDecomposition(A){[ 2, 3 ]};
[ [ [ x_1-Z(5)^0, 2 ], [ x_1+Z(5)^3, 1 ] ], [ 2, 1 ] ]
gap> A := Z(5)^0 * [ [ 1, 1, 0, 0 ], [ 0, 1, 0, 0 ], [ 0, 0, 2, 0 ],
> [ 0, 0, 0, 2 ] ];;
gap> PrimaryDecomposition(A){[ 2, 3 ]};
[ [ [ x_1-Z(5)^0, 2 ], [ x_1+Z(5)^3, 1 ] ], [ 2, 2 ] ]
gap> PrimaryDecomposition(NullMat(2, 2, GF(5)));
[ [ [ Z(5)^0, 0*Z(5) ], [ 0*Z(5), Z(5)^0 ] ], [ [ x_1, 1 ] ], [ 2 ] ]

## Stop test
gap> STOP_TEST("PrimaryDecompositionosition");
