# symbolic_operators

`symbolic_operators` is a C++20 library for symbolic manipulation of canonical creation and annihilation operators.
The standard API supports fermionic and bosonic operators and can expand higher-order expressions into Wick
contractions.

## Requirements

Building the library requires:

- A C++20 compiler.
- CMake 3.30 or newer.
- Eigen3.
- Boost with the `serialization` and `iostreams` components.

Boost is a required build dependency, not an optional feature.

## Build and test

From the repository root, configure and build the symbolic-operators component and its tests:

```bash
cmake -S PhdUtility -B build \
  -DMROCK_BUILD_SYMBOLIC_OPERATORS=ON \
  -DMROCK_BUILD_UTILITY=OFF \
  -DMROCK_BUILD_IEOM=OFF \
  -DBUILD_TESTING=ON
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

To install the configured project, run `cmake --install build --prefix <install-prefix>`. CMake consumers link
against `mrock::symbolic_operators` and include headers from `mrock/symbolic_operators/`.

## Basic usage

User-facing functionality is defined in `mrock::symbolic_operators`. A typical workflow creates `Term` objects,
computes expressions such as commutators, and applies Wick's theorem using `WickOperatorTemplate` objects:

```cpp
// Given H, right, and templates:
TermCollector result = commutator(H, right);
result.clean_up();

WickTermCollector contractions = wicks_theorem(result, templates);
contractions.clean_up();
```

Commutators return normally ordered terms. Multiplication with `operator*` does not normal-order the product; when
needed, call `normal_order()` before `clean_up()`. The library produces symbolic expressions, not a general numerical
evaluator. Evaluating coefficients, expectation values, and sums is model-specific and remains the caller's
responsibility.

## Experimental Wick-ordered operators

The separate API in `mrock::symbolic_operators::experimental` represents explicitly Wick-ordered strings such as
`:c^\dagger c^\dagger c c:` alongside their expectation-value operators. It includes decomposition, multiplication,
commutators, and cleanup operations. This API is experimental: it has only been tested and used with a Fermi-sea
reference state, and its ordering routines require fermionic operators. Validate it independently before using it
with other reference states; it is not a general bosonic normal-ordering implementation.

## Examples and further information

- [`tests/bcs.cpp`](tests/bcs.cpp) demonstrates the standard workflow, including model-specific evaluation.
- The [user guide](SymbolicOperators_User_Guide.pdf) covers the API, Wick-contraction setup, symmetry handling, and
  the experimental Wick-ordered API.
