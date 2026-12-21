This file describes changes in the nofoma package.

## Unreleased

- Fix `FrobeniusNormalForm` failing for some `MatrixObj` inputs (#99)
- Fix `PrimaryDecomposition` for cyclic and zero matrices (the correct
  results were computed but not returned)
- Fix `JordanNormalForm` and `PrimaryDecomposition` failing for non-cyclic
  matrices given as plain lists over GF(q) with q > 256 or over the
  rationals (#109)
- Drop the dependency on the AutPGrp package (#111)
- Fix `JordanNormalForm` and `PrimaryDecomposition` failing for non-cyclic
  `IsPlistMatrixRep` matrices (#112)
- Fix `JordanNormalForm` failing for non-cyclic `IsGenericMatrixRep` matrices
  with irreducible minimal polynomial

## 1.0.1 (2026-05-17)

- Turn `PrimaryDecomposition` into an attribute, for compatibility with the
  Modules package (#97)

## 1.0 (2026-05-17)

- Initial release
