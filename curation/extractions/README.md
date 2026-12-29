# Table extractions

One CSV per paper, holding a whole published table as printed, including compounds that are not in FreeSolv.
File names are the source keys in `../sources.csv`. `<` marks an upper limit and `*` marks a value the paper
estimated from its own regression. Blank means the paper prints nothing.

Each table was transcribed twice from page images by AI agents. The second reader did not see the first result.

| File | Table | Entries | Numeric differences between the two readings |
|---|---|---|---|
| altschuh1999henry.csv | Table 1, pp. 1874-1875 | 86 | 0 |
| kondoh1997optimization.csv | Table 3, p. 84 | 54 | 0 |

Probable misprints in Kondoh Table 3, kept as printed: regression coefficient A for 1,1,2,2-tetrachloroethane
(1.395; the paper's own data give about 13.9) and for o-xylene (5.209; about 5.02). Use the measured values, not
these regressions.
