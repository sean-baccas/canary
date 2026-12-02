### The B-H Curve id=bh-curve

The steel is specified by the 24 tabulated $(B, H)$ points of Table 1 of [!cite](nakata1990), up to
$B = 1.65$ T and $H = 2913$ A/m, and above that by their Eq. (1),

!equation
B = \mu_0 H + \left(a H^2 + b H + c\right), \qquad B > 1.65~\text{T},

with $a = -1.213 \times 10^{-9}$, $b = 5.688 \times 10^{-5}$ and $c = 1.491$. The measured flux densities
this example is validated against come from the same paper, so the steel is taken from it too. The LS-DYNA
validation report EM-VAL-6.1 gives a different version of the curve, tabulated to 1.8 T with different
constants in Eq. (1). The two agree to 1.65 T but not above: at $H = 7189$ A/m the paper's curve gives
1.85 T where the report's gives 1.75 T.

`bh_curve.py` fits a monotone cubic (Fritsch-Carlson) through the tabulated points, as for
[TEAM Problem 20](team_problem_20.md#bh-curve). Above 1.65 T it inverts Eq. (1) exactly. Written as a
quadratic in $H$, its rising root and slope are

!equation
H = \frac{2 (B - c)}{\beta + \sqrt{D}}, \qquad
\frac{dH}{dB} = \frac{1}{\sqrt{D}}, \qquad
\beta = b + \mu_0, \quad D = \beta^2 + 4a(B - c),

in a form that avoids subtracting nearly equal numbers. The curve reproduces every tabulated point
exactly, and $H(B)$ is monotone throughout.

Two liberties are taken with the specification, and `./bh_curve.py --check` reports both:

- +The join at 1.65 T.+ Eq. (1) gives $B = 1.65006$ T at the last tabulated field, not 1.65 T. The last
  spline knot is moved by those 0.06 mT onto Eq. (1). The spline's end slope is clamped to the
  quadratic's, 19581 A/m/T against 19580 A/m/T for the last tabulated interval, so the curve is
  continuously differentiable across the join.
- +Saturation.+ Eq. (1) is given with no upper limit, but on its own it turns over. The magnetisation
  $aH^2 + bH + c$ peaks at $H^* = -b/2a = 23446$ A/m, at $M_s = c - b^2/4a = 2.1578$ T, where
  $B = 2.1873$ T. Beyond that, $B$ would fall as $H$ rises. The curve is continued from $H^*$ by the
  saturation line $B = \mu_0 H + M_s$, which meets the quadratic with the same slope, $1/\mu_0$.

The solver uses the reluctivity $\nu = H/B$ and, for the Newton Jacobian, $B\,d\nu/dB = H'(B) - H/B$.
`bh_curve.py` therefore emits $H(B)$ and $H'(B)$ as two piecewise expressions in $\lvert B \rvert$, and
`team10.i` forms $\nu$ and $B\,d\nu/dB$ from them. The reluctivity runs from 6400 m/H as
$B \rightarrow 0$, down to 340 m/H near $B = 1$ T, and rises steeply above the knee.

!media media/team10_bh_curve.png
       id=bh-figure
       caption=The B-H curve as the input uses it: the monotone spline through the 24 points of Table 1 of
               Nakata and Fujiwara (1990), continued above 1.65 T by their Eq. (1) and, beyond the peak of
               its magnetisation, by the saturation line.
       style=width:80%;margin-left:auto;margin-right:auto;

#### Regenerating the curve id=bh-regenerate

The expressions in `team10.i` are generated, not edited by hand. To change the curve, edit the table or
constants in `bh_curve.py`, then run the following from `test/tests/electromagnetics/team/problem_10/`:

```bash
./bh_curve.py --check        # report the joins, monotonicity and reluctivity range
./bh_curve.py --plot         # redraw doc/content/media/team10_bh_curve.png
./bh_curve.py                # print the H(B) and dH/dB expressions
```

Paste the two expressions printed by the last command into the `expression` parameters of the `h_of_b`
and `dh_db` functions in `team10.i`.
