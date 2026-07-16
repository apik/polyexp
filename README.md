# polyexp

`polyexp` is a C++/GiNaC command-line tool for finding asymptotic
expansion regions from Mathematica-style propagator input.

The program builds Feynman parameters `x1...xN`, constructs the Symanzik
polynomials `U` and `F`, and analyzes the Newton polytope of a polynomial in
the small expansion parameter and the Feynman parameters. By default it
analyzes the Lee-Pomeransky polynomial

```text
G = U + F
```

An optional `--asy` mode instead analyzes `U*F` through the implemented core
Asy-style projective region finder.

Convex-hull support hyperplanes are computed with Normaliz.

## Features

- Parses compact Mathematica/GiNaC-style list input.
- Constructs Feynman parameters automatically as `x1`, `x2`, ...
- Builds `U` and `F` from quadratic propagator denominators.
- Applies scalar-product and invariant replacement rules before region
  extraction.
- Finds regions from the Newton polytope of `G = U + F` by default.
- Provides `--asy` mode for the core `PExpand`-style `U*F` path.
- Prints either a verbose diagnostic trace or only the regions vector.
- Supports compact JSON output for callers that do not want to parse
  Mathematica-style lists.

## Dependencies

The root build expects the following development packages to be available to
the compiler and linker:

- C++14-capable compiler
- GiNaC and CLN
- Normaliz with e-antic C++ runtime
- GMP
- `pkg-config` entries for GiNaC and CLN

The Makefile uses `pkg-config --cflags ginac cln` and
`pkg-config --libs ginac cln`.

Normaliz-related libraries are linked through:
```make
NORMALIZ_LIBS = -lnormaliz -leanticxx -lgmp
```

Override `CXX`, `CXXFLAGS`, or `NORMALIZ_LIBS` on the `make` command line if
your installation uses different paths or library names.

## Build And Test

From the repository root:

```bash
make
make test
make clean
```

## Usage

```bash
./polyexp [-q] [--asy] [--json] spec-file
./polyexp -q input.m
./polyexp --asy <spec-file>
./polyexp --json input.m
./polyexp -q - < input.m
```

Arguments:

- `spec-file`: input file to parse. Use `-` to read from standard input.
- `-q`: quiet mode. Print only the region vector.
- `--asy`: analyze `U*F` with the Asy-style region finder instead of the
  default `U + F` mode.
- `--json`: print the regions vector as JSON. Input remains the same
  Mathematica-style format.

## Input Format

Input is a four-element Mathematica-style list:

```mathematica
{propagators, loopMomenta, invariantRules, smallSymbol}
```

where:

- `propagators` is a list of quadratic denominator expressions.
- `loopMomenta` is the list of loop-momentum symbols.
- `invariantRules` is a list of two-element replacement rules written as
  pairs, for example `{q^2, rho}`.
- `smallSymbol` is the expansion parameter symbol.

Example, from `tests/fixtures/one_loop.input`:

```mathematica
{{(q-l)^2, l^2}, {l}, {{q^2, rho}}, rho}
```

Another one-loop large-momentum example:

```mathematica
{{v1^2 + m^2, (v1+p0)^2 + m^2}, {v1}, {{p0^2, -1}, {m, rho}}, rho}
```

## Output Format

Quiet mode prints only the regions vector in Mathematica-style list syntax:

```bash
./polyexp -q tests/fixtures/one_loop.input
```

```text
{{-1, -1}}
```

JSON mode prints only the regions vector as a compact JSON list of lists:

```bash
./polyexp --json tests/fixtures/one_loop.input
```

```json
[[-1,-1]]
```

Integer region entries are JSON numbers. Non-integer rational entries are
printed as exact strings, for example `"1/2"`.

Verbose mode prints the polynomial mode, Feynman parameters, `U`, `F`, the
analyzed polynomial, Newton polytope points, and the final regions:

```bash
./polyexp tests/fixtures/one_loop.input
```

```text
Polynomial mode: U+F
Feynman parameters: {x1, x2}
U: x1+x2
F: x1*rho*x2
G: x1+x2+x1*rho*x2
Newton polytope points:
        {0, 0, 1}
        {0, 1, 0}
        {1, 1, 1}

Regions: {{-1, -1}}
```

In all modes, each region vector has one entry per Feynman parameter.

## Examples

Default `U + F` mode:

```bash
./polyexp -q tests/fixtures/one_loop.input
```

```text
{{-1, -1}}
```

Simple Euclidean Asy-style example:

```bash
./polyexp -q --asy tests/fixtures/asy_large_momentum_massless_asy.input
```

```text
{{0, 0}, {0, 2}}
```
