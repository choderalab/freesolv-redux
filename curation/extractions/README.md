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
| chao2017henry.csv | Table 2, p. 242 | 45 | 0 |
| li1993measurement.csv | Table III, p. 1448 (this work) | 37 | 0 |
| leighton1981distribution.csv, _fit.csv | Tables I-V and Table VI, pp. 383-384 | 200, 23 | 0 |
| shiu1997henry.csv | Table 1, pp. 28-29 (only compounds measured in that work) | 22 | 0 |
| tse1992infinite.csv | Table I, pp. 2020-2021 (without chloroform, the reference) | 58 | 0 |
| gossett1987measurement.csv, _fit.csv | Tables I and II, p. 205 | 52, 13 | 0 |
| falabella2008gasoline.csv | Table 2, p. 399 | 20 | 0 |
| dewulf1999determination.csv, _fit.csv | Tables 1 and 3, pp. 357 and 362 | 100, 20 | 0 |
| mcauliffe1966solubility.csv | Tables I-IV, pp. 1270-1272 (this work) | 63 | 0 |
| dohnal1995water.csv | Table 7, p. 482 | 10 | 0 |
| ruth2001interactions.csv | Table 1, p. 2410 (distilled water) | 20 | 0 |
| buttery1971considerations.csv | Table II, p. 1047 | 9 | 0 |
| ashworth1988air.csv | Tables 1-2, pp. 28-29 | 45 | 0 |
| butler1935hydration.csv | Table IV, p. 283 | 15 | 0 |
| butler1935solubility.csv | Two tables, p. 953 | 20 | 0 |
| wauchope1972aqueous.csv | Table 2, p. 136 | 21 | 0 |
| rytting1978thermodynamic.csv | Table I, p. 616 | 19 | 0 |
| andon1954phase.csv | Tables 1-2, pp. 3191 and 3195 | 13 | 0 |
| przyjazny1983headspace.csv | Table I, pp. 254-255 (distilled water) | 25 | 0 |
| welke1998sorption.csv | Table 1, p. 1101 (rows with an air/water value) | 40 | 0 |
| christie1967activity.csv | Tables III-V, p. 13 (partial pressures) | 12 | 0 |
| zhou1990apparent.csv | Table I, p. 1867 (fresh water, 25 °C) | 13 | 0 |
| hovorka2019water.csv | Table 3, p. 5767 (298.15 K) | 10 | 0 |
| ryu1999rapid.csv | Tables 2-3, p. 299 | 21 | 0 |
| hansen1993determination.csv | Tables II-III, p. 548 (lowest temperature) | 15 | 0 |
| karl2003dynamic.csv | Table 2, p. 393 | 18 | 0 |
| kim2014recent.csv | Table 3, p. 84 (this work) | 14 | 0 |
| hovorka2002determination.csv | Table 2, pp. 141-142 (20-30 °C) | 11 | 0 |
| hawthorne1985organic.csv | Table III, p. 995 (distilled water) | 11 | 0 |
| tremp1993phenols.csv | Table 2, p. 118 | 17 | 0 |
| ruth2002lactoglobulin.csv | Table 1, p. 159 (no protein) | 20 | 0 |
| ondo2007temperature.csv | Tables 2 and 6, pp. 125 and 127 (298.15 K) | 7 | 0 |
| souchon2004liquid.csv | Table 2, p. 43 (water/air) | 10 | 0 |
| ji2007internal.csv | Table 2, p. 234 (25 °C) | 11 | 0 |
| park1997water.csv | Tables 2, 3 and 5, pp. 917-919 | 18 | 0 |
| brunner1990henry.csv | Table I, p. 1753 (entries 1-55) | 55 | 0 |
| dunnivant1988experimentally.csv | Table II, p. 451 (own values, 25 °C) | 17 | 0 |
| ji2008henry.csv | Tables 1-2, p. 1094 | 17 | 0 |
| benes1999limiting.csv | Table 4, p. 1100 | 16 | 0 |
| falabella2006henry.csv | Table 2, p. 1941 (pure water) | 15 | 0 |
| ioffe1984preparation.csv | Table I, p. 2502 (water) | 12 | 0 |
| richon1985infinite.csv | Table VI, p. 1163 (pure water) | 10 | 0 |
| hiatt2013determination.csv | Table 2, pp. 906-907 (this study) | 90 | 0 |

`freesolv_matches.csv` lists every value from these tables that matches a FreeSolv entry, with conversion inputs,
whether it is used, and why. `../tools/build_records.py` reads it.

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

McAuliffe measured gases at 1 atm and liquids at saturation, at 25 +/- 1.5 C. Only the gases give a Henry constant
directly; the liquids also need a vapor pressure. 2-Pentene and 2-heptene are cis/trans mixtures or unassigned.

Dohnal's Kaw at 25 C comes from a fit that combines measurements at 76-99 C with vapor pressure and solubility data
near 25 C, some of it from the literature.

Van Ruth 2001 measured at 37 C. Sander's bulk file lists the unchanged numbers at 298.15 K, which would make the
hydration free energies about 0.5 kcal/mol too positive. The values are corrected to 25 C with Sander's temperature
slopes. The two 2002 papers by the same group are set aside until their temperature is checked.

Hiatt calibrated against averages from an earlier version of Sander's compilation, so its values are not independent
of the others listed there. Its most volatile compounds (below about 0.06 mol/(kg bar)) are not used: cyclohexane and
methylcyclohexane come out three to five times the paper's own reference values.

Chao 2017 is a kinetic method that needs an estimated air-side transfer coefficient, so it is tier C with a 30% floor.
Li and Carr 1993 (`li1993measurement`) combines measured water-hexadecane partitioning with published gas-hexadecane
values, so it is tier C with a 10% floor.

`abraham1990thermodynamics.csv` comes from the PDF text layer and was read once. Only rows whose free energy and log Lw
agree were kept (289 of 297). It is a compilation, so it is used to trace FreeSolv values, never as evidence.

`sander2023_notes.csv` holds notes shown on Sander's web pages but missing from the bulk file, mainly the temperature of
the measurement. Values measured away from 25 C are corrected with it.

Park 1997 and Ryu 1999 come from one group. Park's table gives Kaw = 0.30 for cis-1,2-dichloroethylene while its Figs. 1
and 4 show about 0.16, and both papers reverse the order of the cis and trans isomers. Park prints log Kaw = -0.0269
for tetrachloromethane, but its H gives +0.027, so H is used. Ryu's Kaw and H for ethylbenzene disagree by 16%.

Ondo prints vapor pressure constants (Table 1) that do not reproduce its own Henry constants for tetrahydropyran and
1,2-dimethoxyethane. The Henry constants of Table 6 are used for all seven ethers. The other five agree with the measured
activity coefficients within 7%.
