# Development record

The reference drift in this problem has one flat stretch at zero and one stretch at the full cap. We compared work on critical tilts, sawtooth potentials, bounds involving stationary dissipation, and the periodic peaked waves of the Novikov equation. The note identifies the specific formulas and comparison method taken from those works. Searches cannot exclude earlier solutions.

## Analytic checks

The I+ and I− formulas in the diffusion literature agree with the periodic corrector calculation. Two independent checks covered the substitution by the accumulated drift, including positive-drift approximation at fixed integral, and the extrema argument for the resulting quartic energy. An additional comparison must be made after matching energies on different circumferences. A same-circumference point mass could have the wrong total mass. The error estimates retain the factor given by the excess width, even if this factor is exponentially small.

At the endpoint of the comparison curve the partial derivative in height is zero. This justifies the use of the partial derivative in the minimum when following the energy boundary. The symbolic file also checks the signs and factors in the expansion at the optimal scaled width.

## Finite checks

Exploratory evaluations suggested that at cap four the single interval could not beat unit diffusivity. We factored both endpoint zeros before applying interval arithmetic. A one-box negative control exposed a problem in a draft routine that compared an indeterminate interval to a stored minimum. The final routine rejects nonfinite results. At the stated resolution all signs are strict. The second computation derives the numerator directly from the positive and zero drift intervals, evaluates rational polynomial coefficients, and bounds the effect of the series tails after cancelling the endpoint factors. It works independently of the ball arithmetic.

The large-cap theorem and the strict inequality at four leave a question about the set of intermediate caps. No sharp transition value is claimed.
