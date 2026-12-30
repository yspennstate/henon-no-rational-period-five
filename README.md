# The quadratic Hénon map (x,y) ↦ (y, x+y²+c) has no rational points of period five

Zenodo: [10.5281/zenodo.25627163](https://doi.org/10.5281/zenodo.25627163)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25103502.svg)](https://doi.org/10.5281/zenodo.25103502)

Yitzchak Shmalo, December 2026.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25103502

Current version on Zenodo: https://doi.org/10.5281/zenodo.25158767

## Abstract

For c ∈ ℚ let F_c(x,y) = (y, x+y²+c). Ingram conjectured that every rational periodic point of F_c has least period 1, 2, 3, 4, 6 or 8, and suggested as a first step to show that no rational point has least period five. We prove that for every rational c the map F_c has no rational point of least period five. A five-cycle satisfies an algebraic identity between the parameter and the sum of its coordinates, and so gives a rational point, other than a Weierstrass point, on the genus-two curve Y² = X(X+3)(X³+4X²+5X+5). A 2-descent shows that the Jacobian of this curve has rank zero, and its only rational points are the three rational Weierstrass points.

## Files

- `henon-period-five.tex`, [`henon-period-five.pdf`](henon-period-five.pdf): the paper.
- `check_period5.py`: exact-arithmetic checks of every computation used in the proof (Python 3, standard library only).
- `CHECK.log`: its output.

To rerun the checks:

```
python3 check_period5.py
```

The last line of the output is `ALL CHECKS PASSED`.

## License

Text and figures: CC BY 4.0. Code: MIT.
