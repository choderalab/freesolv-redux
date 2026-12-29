# Table extractions

One CSV per paper, holding a whole published table as printed, including compounds that are not in FreeSolv.
File names are the source keys in `../sources.csv`. `<` marks an upper limit and `*` marks a value the paper
estimated from its own regression. Blank means the paper prints nothing.

Each table was transcribed twice from page images by AI agents. The second reader did not see the first result.

| File | Table | Entries | Numeric differences between the two readings |
|---|---|---|---|
| altschuh1999henry.csv | Table 1, pp. 1874-1875 | 86 | 0 |
| kondoh1997optimization.csv | Table 3, p. 84 | 54 | 0 |
| buttery1969food.csv | Table I, p. 387 | 24 | 0 |
| li1993stripping.csv | Tables III and IV, pp. 3217-3218 (this work, and vapor pressure) | 31 | 0 |

Probable misprints in Kondoh Table 3, kept as printed: regression coefficient A for 1,1,2,2-tetrachloroethane
(1.395; the paper's own data give about 13.9) and for o-xylene (5.209; about 5.02). Use the measured values, not
these regressions.

Buttery Table I gives total solute in water, so its values for the smaller aldehydes include the hydrated form.
FreeSolv v0.52 lists nearly the same numbers without a hydration correction.

Li Table IV K values were checked against the activity coefficients and vapor pressures in the same paper, using its
equation 1; all agree within 1.2%. Solutes were measured relative to benzene as an internal standard.
