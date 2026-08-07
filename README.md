# Counterexample to the printed letter-frequency conjecture

This repository gives a small, reproducible counterexample to the `rho`
inequality in Conjecture 3.1 of:

- Miklós Bóna, Balázs Maga, and Jacob Richey, *Letter frequency in shifts of
  finite type with one forbidden word*,
  [arXiv:2606.06655v1](https://arxiv.org/abs/2606.06655), submitted 2026-06-04.

The conclusion here is deliberately limited to Conjecture 3.1 **as printed in
v1**. It does not claim to address a later or repaired version.

## The printed scope and the counterexample

For a binary word `u`, Definition 2.4 writes `rho^u` for the limiting
proportion of `1` symbols in uniformly sampled long binary words that avoid
`u` as a factor. Section 3.1 defines

```text
R_k = {1^(k-1)0, 10^(k-1), 0^(k-1)1, 01^(k-1)}
```

and Conjecture 3.1 predicts that equal-length words `v,w` outside `R` with
`|v|_1 < |w|_1` satisfy `rho^v > rho^w` (as well as a second inequality).

Take

```text
v = 0000,  |v|_1 = 0
w = 0010,  |w|_1 = 1.
```

The complete printed exceptional set at length four is

```text
R_4 = {0001, 0111, 1000, 1110},
```

so both words are in the printed quantified scope. In particular, v1 does not
add a condition that forbidden words must contain both symbols. The actual
ordering is reversed:

```text
rho^0000 = 0.566342887702651534849280952809...
rho^0010 = 0.581801754676656578006434699054...
rho^0010 - rho^0000 > 0.015458866974005043157153746245.
```

Thus the printed `rho^v > rho^w` conclusion fails. The second conclusion need
not be decided to establish this failure.

## Exact certificate

Fact 2.9 gives a bivariate generating function with denominator

```text
D_u(x,y) = 1 - x(1+y) + 1/B^u(x^-1,y^-1),
```

where `B^u` is the border polynomial. Prefix/suffix comparison gives

```text
B^0000(x,y) = x + x^2 + x^3 + x^4,
B^0010(x,y) = x + x^4 y.
```

At `y=1`, the relevant roots are the unique roots in `(1/2,1)` of

```text
x^4 + x^3 + x^2 + x - 1 = 0,
x^4 - x^3 + 2x - 1 = 0,
```

respectively. If `r_u(y)` is the dominant positive root of `D_u=0`, implicit
differentiation gives

```text
rho^u = -r_u'(1)/r_u(1) = D_y(r_u,1)/(r_u D_x(r_u,1)).
```

`verify_letter_frequency_counterexample.py` checks the scope, derives both
border and root polynomials, isolates the roots by exact rational bisection,
evaluates this formula by rational interval arithmetic, and certifies two
disjoint `rho` intervals. It uses only Python's standard library.

## Reproduce

Python 3.10 or later is recommended. From the repository root:

```console
python -m pip install -r requirements.txt
python -I verify_letter_frequency_counterexample.py
python crosscheck_letter_frequency.py
```

The exact verifier ends with:

```text
CERTIFIED: rho(0000) < rho(0010), opposite to the conjectured rho(0000) > rho(0010).
```

The independent cross-check does not use the border-polynomial calculation.
It builds KMP avoidance automata, computes Parry edge measures from independent
transfer matrices, and performs exact-integer dynamic programming over all
avoiding words of lengths 50, 200, and 1000. It ends with a negative value for
`difference_rho_0000_minus_0010` and asserts the same strict ordering.

GitHub Actions installs the pinned NumPy dependency and runs the exact
verifier in both isolated modes plus the independent cross-check.

## Search context and limits

- An all-word exhaustive comparison for lengths 2--4 found the first
  violation at length 4. It did **not** test all words through length 18.
- A separate exhaustive search restricted to nonconstant forbidden words for
  lengths 4--18 found no violation. This restriction is only an
  interpretation-risk audit and is not part of the printed conjecture.
- The witness uses the constant word `0000`. The authors could repair the
  conjecture by adding an exclusion; this repository does not claim to refute
  such a repaired statement.
- This is a recent v1 preprint. No author response or external peer review is
  claimed.

## License

The verification code and repository text are released under the MIT License.
