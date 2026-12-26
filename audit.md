# Audit of the liquid drop proposal

26 December 2026

## Related problems

Shao's 2023 note motivates the search for periodic drops. The simple spectral setting in its Conjecture 2.2 does not cover the two modes used here. Natarajan and Brown studied the physical cubic resonance and amplitude equations. We checked their 1987 paper's abstract and bibliographic record and have not compared their full coefficient tables. Baldi, Julin and La Manna give the boundary Hamiltonian and construct rotating profiles. We checked the main formulas and scope of their 2026 version. Our question specifies a standing wave with three reflection symmetries, a combined space and time symmetry and a bound on its fourth-degree admixture. We did not find an exact construction or exclusion of that branch in these sources, searches for resonant capillary drops, or the Physics Commons search. Other prior work may exist.

## Analytic checks

1. The volume coordinate eliminates the degree-zero constraint exactly. The factor R squared in boundary work cancels the variation of radius per unit volume coordinate. Both the stationary-action calculation and direct Bernoulli equation use a potential derivative at fixed spatial point.
2. The symmetry restriction leaves azimuthal order two at both low resonances. The cubic test uses no assumption that every higher linear mode is off resonance. Two high resonant modes cannot feed either low frequency quadratically. Inverting only the nonzero unperturbed multipliers costs at most one derivative.
3. The leading profile may converge arbitrarily slowly after normalization. Its complementary projection is of second order after bounding the detuning. Only that projection enters the necessary cubic equations with the prescribed first-order combination. The case of vanishing leading quadrupole is outside this argument.
4. The finite angular problem retains the exact interior Neumann solve. Its pressure equation is projected, and the time variable has no truncation. The implicit function neighborhoods may depend on the angular cutoff. The bound of four times the shape order on harmonics gives the order-64 full residual by Taylor expansion at cutoff 256.
5. Neither a high-order residual nor finite-dimensional branches decide the existence of the required sequence. The argument provides no uniform inverse or branch radius at nonzero amplitudes as the cutoff grows.

## Independent calculations

The first method expands the stationary kinetic functional, differentiates the cubic action in 28 directions and eliminates the complementary modes. The second uses the normal flux and pressure in Cartesian squares, with angular and temporal projections obtained as polynomials in differential operators. An initial mismatch led to a correction of the spherical averaging denominator in the independent method. The denominator of the average of X to the power 2i times Z to the power 2j is (2i + 2j + 1) double factorial. With this correction the two methods agree exactly.

Each cubic projection was compared at four rational arguments. The second-order flux and pressure residuals were tested symbolically. The verifier rejected five changed quartic coefficients and twelve shifted intervals. Direct integer tests over even degrees through 256 found only the two stated resonance pairs. A clean copy reproduced the numerical output, figure and extracted paper text. The checks cover algebra, with the smoothness and existence arguments left for proof review.
