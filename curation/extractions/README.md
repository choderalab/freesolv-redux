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
| leighton1981distribution.csv, _fit.csv | Tables I-V and Table VI, pp. 383-384 | 200, 23 | 0 |
| shiu1997henry.csv | Table 1, pp. 28-29 (only compounds measured in that work) | 22 | 0 |
| tse1992infinite.csv | Table I, pp. 2020-2021 (without chloroform, the reference) | 58 | 0 |
| gossett1987measurement.csv, _fit.csv | Tables I and II, p. 205 | 52, 13 | 0 |
| falabella2008gasoline.csv | Table 2, p. 399 | 20 | 0 |
| dewulf1999determination.csv, _fit.csv | Tables 1 and 3, pp. 357 and 362 | 100, 20 | 0 |

Probable misprints in Kondoh Table 3, kept as printed: regression coefficient A for 1,1,2,2-tetrachloroethane
(1.395; the paper's own data give about 13.9) and for o-xylene (5.209; about 5.02). Use the measured values, not
these regressions.

Buttery Table I gives total solute in water, so its values for the smaller aldehydes include the hydrated form.
FreeSolv v0.52 lists nearly the same numbers without a hydration correction.

Li Table IV K values were checked against the activity coefficients and vapor pressures in the same paper, using its
equation 1; all agree within 1.2%. Solutes were measured relative to benzene as an internal standard.

Leighton K is a mole-fraction ratio (gas/water). The Table IV values for 1,2-dichloroethane are 24-34% above the
paper's own Table VI fit. The text says these coefficients were corrected using Brown's data, so the fit is not an
independent measurement. The fits for 1,5-dichloropentane and 1,2,3-trichloropropane also depart from some of the
tabulated points, and the 12.5 C entry for 1,5-dichloropentane is partly illegible (read as 28.87). The paper says
chlorobenzene may be up to 15% too high.

Tse measured activity coefficients relative to chloroform, using vapor pressures from elsewhere (estimated ones for
bromodichloromethane and chlorodibromomethane). 1,1,2,2-Tetrachloroethane at 30 C (3726) is probably a misprint for
3276: the retention ratio and the printed H both fit 3276. Printed H values are about 2% above those calculated from
the activity coefficient and vapor pressure, so convert from the latter.

Shiu reports lower accuracy for compounds with H below 10 Pa m3/mol. Falabella measured only at 313-343 K and does
not print the unit of H.

Dewulf H is the gas/water concentration ratio. The paper itself notes that its pyridine, nitrobenzene and biphenyl
values are 3-20 times higher than air-stripping results, and its 3-hexanone and ethyl acetate values do not change
significantly with temperature. Treat these five as doubtful. The second temperature for 1,2,4-trichlorobenzene is
printed as 6.9 C, probably a misprint for 6.0.
