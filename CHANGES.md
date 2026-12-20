This file describes changes in the nofoma package.

## Unreleased

- Fix `FrobeniusNormalForm` failing for some `MatrixObj` inputs (#99)
- Fix `PrimaryDecomposition` returning the elementary divisors instead of
  the collected factors of the minimal polynomial for cyclic matrices, and
  a bare identity matrix for zero matrices

## 1.0.1 (2026-05-17)

- Turn `PrimaryDecomposition` into an attribute, for compatibility with the
  Modules package (#97)

## 1.0 (2026-05-17)

- Initial release
