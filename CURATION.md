# How the experimental values were curated

This describes the audit of the experimental hydration free energies in FreeSolv v0.52. It is a working draft. "FreeSolv v0.52" always means the published data that are being audited. In the tables in `extractions/`, "FreeSolv" alone means the same. Values reach
the database files only once they are settled and read twice (see `scripts/update_experimental.py`).

## What a value means

Transfer free energy of the neutral molecule drawn in the SMILES, from gas to water, at 298.15 K, with a standard state of
1 M ideal gas and 1 M ideal dilute solution. A pressure of 1 atm is the condition of the measurement, not the standard
state of the gas; using a 1 atm gas standard state would shift every value by 1.89 kcal/mol.

**The SMILES says which compound an entry is.** The calculations were run on that structure. If a name disagrees with the SMILES, the name
is corrected, and a measurement counts only if it was made on the compound in the SMILES. We compared all 642 names with the structures
using the OPSIN name parser. It could read 610 of them; for the other 32, mostly common names of pesticides
and drugs, an AI agent compared the formula and the connections between atoms with the known structure, but not the stereochemistry.
Four names were corrected: two described another form of the compound (an ion for dinoseb, another tautomer for propanil), and two had a
typing error. They are in `extractions/name_corrections.csv`. Another 32 names leave out stereochemistry that the SMILES gives; they do not
contradict it and were left alone.

## Where the evidence is

| File | Content |
|---|---|
| `curation/molecules/*.yaml` | One record per molecule: every measurement, how it was converted, whether it was used and why, the combined value, the decision and its rationale |
| `curation/experimental_evidence.json` | All records and sources in one file |
| `curation/sources.csv` | Citations, DOIs, and whether the paper itself was read |
| `curation/extractions/` | Tables as printed in the papers |
| `curation/tools/` | Conversion, combination and checking code |

## Process

1. Measured values are located through Sander's 2023 compilation and the references cited by FreeSolv v0.52.
2. Papers are read, and their tables are copied as printed. A separate second reader who has not seen the first copy reads the page
   images again. All differences are resolved against the page.
3. Scripts convert each value to the standard state above. Every stored number is recomputed from its inputs on each check.
4. Measurements are combined with a random-effects mean. Each measurement has a minimum uncertainty that depends on the
   kind of evidence, and values known only from a compilation get a larger one.
5. A FreeSolv v0.52 value changes only if papers that were read support the change. Otherwise it is kept, and the record says why. A value that could not be checked is kept only in the unsafe files (see "FreeSolv redux and FreeSolv unsafe").
   - When two or more papers with sound methods were read, those papers set the value, and numbers known only from a
     compilation are kept as a cross-check. This applies whether or not the result agrees with FreeSolv v0.52.
   - A compilation, handbook, review or paper that quotes others is never averaged with a paper that was read, because its number may come from that same paper. (Extended on 2026-12-29 from databases to all such sources. Entries in the Guthrie database name their original papers, so they are left out only when they repeat a number already read.)
   - Papers whose methods have shown consistent offsets can't justify a change alone, and have an uncertainty of at least
     0.30 kcal/mol.
   - A single value for one molecule read from an indirect method can't change a FreeSolv v0.52 value, except to correct a copying error.
   - **Copying errors** (added 2026-12-31). FreeSolv v0.52's value is corrected even if it rests on one measurement when the trail of
     FreeSolv v0.52's number ends in a paper we have read, the paper reports a measurement and not an estimate, and the result printed
     there, correctly converted, differs from FreeSolv v0.52's by more than 0.1 kcal/mol. The number must have been read twice, the
     usual limit on the uncertainty applies, and the record says that the value rests on one measurement. The rule doesn't apply
     when FreeSolv v0.52 copied its source correctly and only our own calculation from the same data differs, or when the source
     selected or combined several values.
   - **Limits** (added 2027-01-01). Some papers report only a limit, such as a solubility below 10 ppm. A limit is never averaged, but
     it can rule a value out. If a limit measured in a paper that was read contradicts the combined value by more than 1.96 times
     their joint uncertainty, the molecule stays unsettled.
   - No change is made when the difference is smaller than the uncertainty of the combined value.
   - The record counts as supported, with the value kept, when the combined value is within 0.1 kcal/mol of FreeSolv v0.52 and a
     paper that was read is within 0.2, or when the sound papers read average within 0.1 and only unread values differ.
     Agreement with FreeSolv v0.52 decides only whether the value is kept. It never decides which measurements are used.
6. J. D. Chodera looks over each batch and flags molecules where a rule seems to have failed.

The reading, second reading and checking were done with AI agents (Claude), under his direction.

Two things are never used as evidence: calculated values, and agreement with the current FreeSolv v0.52 value.

Verification levels in the records:

| Level | Meaning |
|---|---|
| `primary` | Read in the paper |
| `transcription` | Read in a published copy of the paper's data table: NIST's ThermoML archive or an IUPAC Solubility Data Series sheet. The paper itself was not read |
| `abstract` | Read in the paper's abstract |
| `compilation` | Known only from a compilation |

The IUPAC Solubility Data Series is free from NIST. Each sheet reprints one paper's solubilities with its method and purity, so it
counts as a transcription of that paper, never as a measurement of its own. Sheets used so far: Price 1976, from volumes 37 and 38
(Shaw 1989) and 81, and the works whose `access` in `sources.csv` starts with "data sheets read".

The first two can support a change. An abstract that prints the number is enough to keep FreeSolv v0.52's value, but not to
change it. ThermoML values are used only as given in the paper's own units, because NIST's
unit conversions could not be matched to print for two papers. They are in `extractions/thermoml2020.csv` and come from a
scripted read of the NIST files. The second reading of these values used NIST's original XML files and a separately written
program; all agreed (2026-12-30). It checks our copying, not NIST's transcription of the papers.

**Two separate readers (rule since 2027-01-01).** Every number used from a paper, including a vapor pressure or solubility that
is paired with a measurement from another paper, must be read by two different agents:

1. The second reader is a new agent that did not take the first reading. It gets only the source, the compound, the quantity to
   find and where to look. It doesn't get the first number, our record or the FreeSolv v0.52 value, and it is told not to look for them.
2. It reads the number from the image of the page, and uses the text of the file only to find the page and as a cross-check.
3. The two readings are compared side by side: value, unit, temperature, compound and direction of the ratio.
4. If they differ, a third new agent reads the page. The difference and how it was settled stay in the log.
5. Both readings are in `extractions/readings.csv`, with who made them. A number without both can't put a molecule in
   FreeSolv redux, and `validate.py` fails if one agent did both readings.

A value calculated from several readings, such as a fit to measured points, is calculated again from the second reading. By 2027-01-01,
1669 entries from 320 papers had been compared this way. No misread value was found. 2 entries were corrected: a wrong temperature
range in a note, and a fit that had to be replaced (isophorone, 30.6 to 33.9 Pa).

*Limits.* The readers are instances of the same AI model, so they can share a mistake, for example on an unclear digit. The rule
catches slips, wrong rows and wrong units better than it catches these. The readers are kept away from the first reading by
instruction and by working on copies in a separate folder; no technical barrier prevents them from looking.

*Older readings.* Before this rule, `extractions/second_readings.csv` recorded only the date of a second reading, not who did it.
Many of those were done by separate agents, but nothing in the repository shows which. They are listed in
`extractions/readings_undocumented.csv` and described in the records as "an independent second reading is not documented". They
have since been read again by new agents wherever we hold the paper. 23 entries from 20 papers remain, because we have no
file of those papers to give to a second reader. They stay in use, marked as such. That list can only shrink.

*What "not read" means.* We never keep a paper without reading it. When a record says that we don't have a paper, it also says
whether we looked for it and why we couldn't get it, or that we have not tried yet. When a compilation credits a number to a paper we
did read, the record says whether that paper only collected or calculated its values (`extractions/collections.csv`), or that we
have not yet looked for the number in it.

*Values copied by program.* Numbers from NIST's ThermoML files are copied by a program and checked with a separately written one,
so they don't need two readers.

**Records from the earlier pilot.** 24 records began in an earlier pilot and hold readings that are not in
`extractions/freesolv_matches.csv`, so `build_records.py` does not rebuild them. Since 2026-12-31 they follow the same rules as
all others: a paper read later replaces the entry taken from a compilation, and the same function (`settle` in
`build_records.py`) makes the final decision.

### Explaining each decision

Each record has an `explanation`, written as a scientific justification by `tools/explain.py`:

1. **Genealogy.** The path from FreeSolv v0.52 back towards the original experiment, one step per publication: what it prints, whether
   we read it, saw it in Guthrie's database or only saw it cited, and whether the newer work names it or merely lists the same
   number. `trail` says how the path ends: a measurement that was read, a measurement that is named but unread, inputs to an
   indirect estimate, a copying discrepancy, a number that is not a measurement, or no experiment found. Paths for
   proposed changes were traced by hand. For other molecules they come from Table IV of Hine and Mookerjee (1975) and Table 1
   of Abraham et al. (1990), transcribed in `extractions/`, when those list FreeSolv v0.52's number. All are in
   `extractions/genealogy.csv`. Its `source` column gives the key in `sources.csv` of every
   work in the chain, so each step has a full citation. Works are written as first author and year ("Abraham 1994"),
   with a letter where two share both; `references` in each explanation says which source a label means.
   Each step also says where its number went. `feeds` names the later work that took it, by its position in the list, and how:
   `copied`, `units_converted`, `standard_state_converted`, `calculated` (used in a calculation, such as a vapor pressure combined
   with a solubility), `averaged`, `same_number` (the numbers agree, but no citation was found) or `not_seen` (cited as the source, but
   we haven't seen the number there). `quantity` says what was taken. The work that took it is the one that names it. A paper
   that measured one quantity and took the other from an earlier work has `own`, the quantity it measured; the earlier work feeds that
   paper, not FreeSolv v0.52, which calculated nothing. `validate.py` rejects a solubility or vapor pressure that feeds FreeSolv v0.52 directly.
2. **Shortcomings** of FreeSolv v0.52's value, or why it is kept. Each is marked `shown`, `likely` or `unknown`. A source we could not
   read is a reason for caution, not evidence of an error. A number with no experiment behind it can't be audited, which does not
   prove it wrong either.
3. **Measurements**, most recent first. Each has a trust grade and an appraisal of how the experiment was done: temperature
   control, purity, replicates, equilibrium, losses, calibration, and anything specific to the compound. The appraisals come from
   `source_quality.csv`. They never depend on whether a value agrees with FreeSolv v0.52 or with other papers. A value known only from a
   compilation or a data table is marked "not assessed".
4. **Synthesis.** The weights, the scatter, what was set aside, and the range of results when any one paper is left out. Each
   result is graded:
   - `strong`: at least two research groups with papers rated good or better, and no single paper moves the value by more than 0.1.
   - `moderate`: at least two papers read, one of them rated good or better, and no single paper moves the value by more than 0.2.
   - `provisional`: anything else, including any value that rests on one paper.

   The grade is a guide for reviewers. It does not change the value, its uncertainty or the decision.

**Every proposed change must say why and how FreeSolv v0.52 went wrong.** The cause is written by hand in
`extractions/freesolv_diagnosis.csv`. `validate.py` rejects a proposal without one.

- `extractions/freesolv_origins.csv` lists older publications that print FreeSolv v0.52's number (`tools/origins.py`). An equal number
  shows a likely route, not proof of one.

Two findings came from this:

- 22 entries cite Abraham et al. (1990). For 21 of them, FreeSolv v0.52's note says the paper was used only for the 0.20 kcal/mol
  uncertainty, but the paper gives that figure for water-to-hexadecane transfer, not hydration.
- Sander's bulk file does not flag every value measured away from 25 °C. For 28 values, Guthrie's database lists the same number
  at another temperature. They are in `extractions/guthrie_temperatures.csv` and are corrected to 25 °C. The temperature is
  taken from that database, not from the papers, unless a record says otherwise.

- Eleven FreeSolv v0.52 values turned out to be measurements at 20 °C listed as if made at 25 °C: seven nitrates from Kames and
  Schurath (1992) and four heterocycles from Wolfenden (1987). The papers state 20 °C, and the values are now corrected.
- Sander's compilation lists 2-chlorophenol from Sheikheldin (2001) at 298 K, but the paper measured it at 20 °C. Correcting
  that removed a proposed change.

### Sources we could not obtain

Some works in a chain could not be obtained after trying: print-only books, laboratory reports, journals outside the library
subscription. `extractions/not_obtained.csv` lists each one with the reason. In the chain such a step carries `not_obtained` and has
**low confidence**: we know only what later works say about it. The dashboard shows it in purple. `search_closed` is `yes` only when a
person has decided that the work can't be obtained. It then no longer holds up review of the proposal, but keeps its low-confidence mark.

### When the trail behind a value ends

An unsettled value can be hard to check for two very different reasons, and they are treated differently. The rule is
`origin_class` in `tools/completeness.py`. It applies to every molecule alike.

| What was found at the end of the trail | What it means |
|---|---|
| **No measurement identified.** Every work in the trail was read, the last one is an estimate or does not say where the number was measured, and no other evidence is known | Nothing supports the value |
| **Source known but not obtained.** The trail leads to a named work that we looked for and could not get, for example because of a paywall | The value may be good, but we could not check it. This says nothing against it |
| **Not followed to the end yet**, or other evidence is still unread or too weak | The work continues |

In all three cases the molecule is left out of FreeSolv redux, and the record says which case applies.
If a measurement we have read exists, the usual rules use it, whatever the trail shows.

Each trail continues to the works that the last source names for that compound, for example the solubility and the vapor pressure
that a review cites. Every branch that stops short of a measurement is marked in the record (`trail_end`):

| `trail_end` | Meaning |
|---|---|
| `cold` | We read the work, and it does not say where the number was measured |
| `not_obtained` | We looked for the next source and could not get it |
| `to_check` | Work still to do: a source has to be retrieved, read, or followed further |

On the dashboard an hourglass marks a cited work that we still have to retrieve or read. A longer trail explains an old number. It
never changes a value by itself.

### FreeSolv redux and FreeSolv unsafe

*Decided on 2026-12-31. Before that there was one set of files, in which unverified values were kept, and a few were withdrawn.*

People use FreeSolv to test and train methods, and rarely read a note about one value. A label such as "low confidence" in a single
file would be missed, and the value used like any other. Removing the unverified molecules altogether would make it impossible to
compare with earlier work. So there are two sets, written by the same script from the same records:

- **FreeSolv redux** (`database.*`) holds a molecule only if its record is settled, at least one measurement behind the value was read,
  that measurement is good enough (see "One lowest-rated paper is not enough"), and every number used from a paper was read twice. A *new* value also needs every source it uses to have been read.
- **FreeSolv unsafe** (`database_unsafe.*`) holds all 642 molecules. Those in redux have the same values. The others keep their v0.52
  values and uncertainties unchanged, and are marked `UNVERIFIED`.

`evidence_class` in `tools/completeness.py` assigns each molecule, by the same rule for all:

| Class | Meaning | Files |
|---|---|---|
| `supported` | The value rests on at least one measurement that we have read, from a paper without the lowest trust rating, or on two papers with that rating that agree, without an estimated input | redux and unsafe |
| `weak_evidence` | A measurement was read, but it is too weak, or conflicts too much with others, to settle the value | unsafe only |
| `compiled_only` | Numbers are known only from compilations or later works | unsafe only |
| `source_not_obtained` | The source is known, but we could not obtain it | unsafe only |
| `no_usable_number` | No usable measurement found yet | unsafe only |
| `no_measurement` | All sources were read, and none reports a measurement | unsafe only |

Agreement with FreeSolv v0.52 or with calculated values plays no part in this. A paper behind *FreeSolv v0.52's own* number that we have not read
doesn't keep a molecule out of redux if the new value rests on measurements we did read; the paper stays on the list of papers sought.
A molecule moves to redux as soon as its evidence meets the rule, and back if that evidence fails. `REVISIONS.md` logs each move,
and `tools/test_database_files.py` checks that the two sets agree with each other, with the records and with v0.52.

### Steps where the number went wrong

`mark_problems` in `tools/explain.py` marks the step of a trail at which a number was miscopied, misconverted or misattributed, and the
dashboard draws that step as a dotted red line. A step is marked if we read the cited work and

1. the work that took the number gives a value that differs by more than 0.06 kcal/mol, which is more than rounding (averages, and numbers
   that we converted ourselves, don't count); or
2. the number was measured at 20 °C and used as if it were for 25 °C; or
3. the number is not in the cited work.

The mark explains FreeSolv v0.52's number. It has no effect on the new value.

## How papers are cited

Every paper is named the same way everywhere: first author and year, for example Guthrie 1976, with a letter added when several sources share both. Each label links to the DOI. Works without a DOI carry a complete citation in `sources.csv`. A step in the origin of a FreeSolv v0.52 value is marked as a dead end when it is a compilation that does not name its primary data.

## When a value is left out because of its quality

Two rules handle old or poorly documented experiments. Both are applied by script to every record. They were written
down before being applied to any molecule, except the addition to rule 2 dated below.

1. **Trust sets weight.** The trust rating is given from the paper's own description of its method, before comparing it with
   other values. It adds to the uncertainty (table above), so a poorly documented value counts for less.
2. **Two conditions to leave a value out.** A value is left out only if its paper has the lowest trust rating *and* it disagrees
   with at least two better documented papers that agree with one another. "Agree" means within twice their combined
   uncertainty. A low rating alone is not enough, and neither is disagreement alone.
   If the better papers do not agree with one another, the value is left out only if it disagrees with every one of them and lies
   further from them than they lie from each other. (Added 2026-12-30 after 1,3,5-trichlorobenzene was questioned; no other
   molecule changed.)

A paper's age is never a reason. Old papers are often rated low because they say little about purity, temperature or
equilibrium, but some are excellent. FreeSolv v0.52's value and calculated values play no part. A value that is left out stays in the
record with its reason, and `tools/validate.py` fails if the rule is not followed. This is the approach of critical data
evaluation in general: judge the method first, require independent agreement, state the rule beforehand, and show what was
left out.

## Rules instead of case-by-case acceptance

### One lowest-rated paper is not enough

*Extended on 2027-01-01. Before that, one lowest-rated paper could not change a value, but could confirm one.*

A value is settled, and the molecule is in redux, only if at least one measurement we have read comes from a paper rated better than the
lowest trust rating, or if two independent papers with the lowest rating agree within their uncertainties. This holds for new values and
for v0.52 values that are kept. Agreement between v0.52 and one weakly documented paper proves little, and v0.52 may have taken
its number from that same paper. The rating describes what the paper reports about its method, so a low rating doesn't mean that the number is
wrong. Papers that have not been rated yet don't count as lowest. When the rule was extended, 22 molecules moved from redux to the unsafe set.

### Both inputs must be measured

*Added on 2027-01-01.*

Many values are a solubility combined with a vapor pressure. If one of the two was only estimated, for example a vapor pressure worked out from a
boiling point, the result is half an estimate, and estimates are never used as evidence here. Such a measurement therefore can't by itself
support a value, whatever the paper's rating. It stays in the record. `extractions/estimated_inputs.csv` lists the measurements this applies to.
Extrapolating a measured vapor pressure to 25 °C is allowed, with added uncertainty. When the rule was added it moved one more
molecule, 1,1,1-trimethoxyethane, from redux to the unsafe set.

### Bubble stripping of large, water-avoiding compounds

*Added on 2027-01-01.*

In gas stripping, bubbles carry a compound out of the water, and the rate of loss gives its Henry's law constant. Large compounds that avoid
water also collect on the surface of the bubbles. Some of that surface layer leaves with the gas, so the compound looks more volatile than
it is, and its hydration free energy comes out too positive. Shunthirasingham 2007
([doi:10.1021/es062957t](https://doi.org/10.1021/es062957t)) compared published stripping results with vapor pressures, solubilities and
adjusted data. The error, where it occurs, always has this sign. It grows with the size of the compound and at lower temperature, and becomes noticeable when the
coefficient for adsorption from air to the water surface exceeds about 10⁻³ m (pp. 3808–3810).

- **Compounds.** PAHs with more than three fused rings, phenanthrene and anthracene, the larger organochlorine pesticides, and PCBs with four or
  more chlorines. `extractions/bubble_stripping_compounds.csv` lists each one with the reason. The review names no exact limit for PCBs. It places PCB-28, with three
  chlorines, at the threshold, so the limit of four is our reading. Benzene, naphthalene, hexachlorobenzene and the small PCBs are not affected.
- **Studies.** All stripping studies except those with gas flows of 500 mL/min or more, or designed for large bubbles. The review finds less
  bias in the studies with high flow and suggests larger bubbles as the cause (p. 3810). Large bubbles were later shown to reduce the error
  (Shunthirasingham 2013, [doi:10.1021/je301326t](https://doi.org/10.1021/je301326t)). The choice depends only on the method: Cetin 2006 is not exempt, although the review finds its results unbiased, because nobody can say why.
  `extractions/bubble_stripping.csv` lists the studies.
- **Effect.** Each such result gets 0.3 kcal/mol of extra uncertainty, and can't change a FreeSolv v0.52 value by itself: at least one
  measurement by another method must have been read and must also differ from v0.52, in the same direction, by more than 0.1 kcal/mol. Stripping can still confirm a value. We don't correct the values, because the size of the error depends on the bubbles, which most papers don't describe. The 0.3 kcal/mol
  is the median difference between stripping and other methods in our own records for molecules with 12 or more heavy atoms (0.28 kcal/mol). It doesn't
  use FreeSolv v0.52 or calculated values. The error is shared by similar studies, so averaging several of them may still understate it.

### Rating the part of a paper that is used

*Added on 2027-01-01.*

A rating describes a whole paper. When we use only one of its measurements and replace the rest, the rating of that part applies. This
concerns Guthrie 1992 ([doi:10.1139/v92-210](https://doi.org/10.1139/v92-210)), rated lowest mainly because its vapor pressures were estimated. For three esters and amides we
combine only its measured solubility with a vapor pressure measured elsewhere, and the solubility part rates one level better.
`extractions/part_ratings.csv` lists these cases with the reason.

Molecules in redux whose value rests on one source are labelled on the dashboard and in its plot, and the statistics are given with and
without them, because nothing independent confirms such a value.

No value is accepted or adjusted by hand. A person flags molecules whose result looks wrong. Each flag is logged in
`extractions/flags.csv` with the problem, the rule that failed and how the rule was changed. The new rule then applies to every
molecule, and all the changes it causes are listed. An earlier version of this process had a person accept values one by one;
that history is kept in `extractions/reviews.csv` but has no effect.

A new value needs every measurement it uses to have been read. Papers behind FreeSolv v0.52's own number that are still unread are listed
with the proposal; reading them can explain better how FreeSolv v0.52's number arose.

## Known ways the literature goes wrong

Pontolillo and Eganhouse (2001, USGS Water-Resources Investigations Report 01-4201) traced every published solubility and
octanol-water value for DDT and DDE. In the compilations they pooled, repeated, miscited and garbled entries outnumbered
correctly cited original data by three to one. We checked our process against each problem they describe.

| Problem | What we do | Status |
|---|---|---|
| Later papers repeat a number, which then looks like independent agreement | Only entries marked as measured are used. The same number from the same authors counts once. A change must survive counting every repeated number once, except when both papers were read and each made its own measurement | In place |
| Wrong, incomplete or non-existent references | Each DOI is checked against Crossref for existence, year, volume and first page. This found one wrong reference in the compilation (Nelson and Hoff 1968) and one non-existent DOI in FreeSolv v0.52 (10.1139/v91-2) | In place; sources without a DOI are unchecked |
| Garbled digits | Two independent readings of each paper. 567 values read in papers were compared with the compilation's listing of the same papers: 530 agree within 0.06 kcal/mol, and the largest difference is 0.35 | In place for papers read |
| Wrong quantity, isomer, temperature or medium | Structures are matched by InChIKey, not by name. Isotope-labelled compounds, the other E/Z isomer and other diastereomers are rejected; enantiomers are treated as the same compound. Units are converted explicitly. Temperature and seawater notes missing from the compilation's data file are read from its web pages | In place |
| Values with no stated origin | Never used | In place |
| "Recommended" or "selected" values | Never counted as measurements | In place |
| Averages that hide copies and understate the uncertainty | Repeats are removed, between-laboratory scatter is included, and minimum uncertainties apply | In place |
| "Good agreement with the literature" taken as proof | Agreement with FreeSolv v0.52 is not evidence. Method bias is judged against other laboratories | In place |
| Data judged by a trend within a chemical series | Trends may prompt a second look but never decide a value | In place |
| Direct, indirect and calculated values mixed together | Evidence is ranked in tiers; calculated values are never used | In place |
| Poorly documented experiments | Papers that were read are rated in `curation/source_quality.csv` on eight points: temperature control, purity, water and pH, precision, equilibrium, losses, concentration and independence. Each point counts 0 if documented and adequate, 0.5 if partly, 1 if missing or inadequate. A total of 0 to 1 is rating 1 (high trust: well controlled and reported), 1.5 to 2.5 is 2 (good: minor gaps), 3 to 4 is 3 (limited: several gaps), and above 4 is 4 (low: weak). An indirect method, or one calibrated on earlier values of the same quantity, cannot rate better than 3. The rating also sets part of the uncertainty of each value, and so its weight: 0, 0.05, 0.15 or 0.30 kcal/mol is added in quadrature for ratings 1 to 4, and 0.20 for a paper that was not read. Neither the age of a paper nor its agreement with others changes its weight | 249 papers rated. Ratings were made by one reader and have not been checked by a second |
| Very insoluble compounds, where solubilities can be wrong by orders of magnitude | Vapor pressure/solubility values get a larger uncertainty and cannot justify a change unless read in the paper | Partly in place: no separate rule for the least soluble compounds yet |
| Incomplete searches | The compilation is supplemented by separate literature searches | In progress |
- **A printed "Henry constant" that isn't one.** In Tabai et al. (1997) it equals the activity coefficient times the vapor
  pressure *minus* the vapor pressure of water, and compilations copied it. Check a printed Henry constant against the
  activity coefficient and vapor pressure in the same table.
- **Gas standard state of 1 atm.** Guthrie's free energies of transfer go from 1 atm to 1 M, so 1.89 kcal/mol is subtracted.
- **Estimates listed as experiments.** Some values in FreeSolv v0.52 come from papers that estimated the solubility, the vapor
  pressure or both, for example methyl trifluoroacetate in Guthrie (1976).
- **Losses too small for the method.** Chao et al. (2017) follow how fast a compound evaporates from an open dish. A value is
  left out if evaporation would remove less than 15% in their longest run (18 h), because they accepted 15% differences
  between duplicates and ran no control for other losses. The loss is calculated from the printed constant and the mean
  of the five evaporation coefficients in their Table 1. We looked for such a limit because the paper's least volatile
  compounds are 1.4 to 4.9 kcal/mol more volatile there than in other papers, while the others agree. The limit itself uses only
  numbers from the paper. With the fastest stirring instead of the mean, 4-nitrophenol, propanil and benzyl alcohol would
  stay in.
- **Liquids that take up much water.** A solubility is paired with the vapor pressure of the dry liquid. Alcohols such as the
  hexanols hold 5 to 6% water by weight when saturated, which lowers their vapor pressure. This is noted in the record and
  covered by the uncertainty, not corrected.
- **Papers that quote rather than measure.** Compilations sometimes list a paper as the source of a measurement when it took
  the number from elsewhere, for example Bagno et al. (1991). These are not counted.
- **Estimates listed as measurements.** Hwang et al. (1992) call their values accurate to an order of magnitude. Not counted. Burkhard et al. (1985) predict all their constants for PCBs from correlations. A source marked as tier E in `sources.csv` is never averaged and never used to check a proposal.
- **Labelled compounds taken for normal ones.** Until 2026-12-30, matching to NIST's files compared only the first block of the
  InChIKey, so vapor pressures of deuterated hydrocarbons (measured by [Zhao 2008](https://doi.org/10.1021/je800091s)) were counted for toluene, benzene, hexane and
  others, and those of geraniol for nerol. The match now also checks isotopes and stereochemistry. No value moved by more than
  0.001 kcal/mol.
- **Quoted values inside a measuring paper.** Some tables mix new measurements with values repeated from earlier papers. The
  repeated ones are kept in the record but not averaged. Example: the unfluorinated alkanols in Eger 1999.
- **Measurements inside a collecting paper.** The reverse also happens. Hine 1965 was first treated as a collection only, but it
  measured five compounds itself, including the dimethyl ether value that FreeSolv v0.52 uses.
- **Wrong isomer in a compilation.** Sander files the iso-pentyl alcohol of Kaneko et al. (1994) under 2-methyl-1-butanol.
- **Seawater or saline.** Values in seawater are not used. Values in 0.3 M salt are used, with a note.

## Aldehydes and their hydrates

In water, part of an aliphatic aldehyde turns into a hydrate (a gem-diol). FreeSolv v0.52 draws the free aldehyde, but most papers
measure the total. `extractions/hydration_constants.csv` lists the hydration constants K_h = [hydrate]/[free aldehyde]
measured for acetaldehyde, propanal, butanal, 2-methylpropanal, pentanal and hexanal. For these six:

- every air/water ratio that counts the hydrate is multiplied by 1 + K_h, with K_h at the temperature of the measurement;
- K_h is the geometric mean of the measured constants. Reviews, calculations, values replaced by their own authors and values
  measured in heavy water are left out;
- the scatter of K_h is added once to the combined uncertainty, because all values share it;
- values known only from a compilation are left out, because it is not known whether they count the hydrate.

Most constants were taken from Doussin 2013, which cites the original papers; we have not read those. The correction assumes
that the hydrate was at equilibrium during the measurement. Kutsuna 2021 found that hexanal takes minutes to reach it, so fast
gas-stripping measurements may be slightly overcorrected. Heptanal, octanal and nonanal have no measured constant
that we know of. Li 2014 states, citing Buschmann 1982, that the constant does not depend on the length of a straight chain, and the
constants of butanal, pentanal and hexanal agree with each other. The three longer aldehydes therefore use the pooled constant of
those three, with one and a half times its scatter. This is an inference, not a measurement. Formaldehyde has its own record, with its own constant.

## Limits

- A record marked `pending_primary` names the papers to read next. When the only unread values come from reviews, handbooks or
  databases, it says so: the original measurements then have to be identified first.
- A record marked `insufficient_data` carries a reason from `curation/extractions/unresolved.csv`.
- Most measurements are still known only through Sander's compilation. The records mark these.
- A copied number that was rounded or converted differently may escape the check for repeats.
- Many FreeSolv v0.52 values derive from papers that are also used here as evidence, through earlier compilations. Agreement
  between FreeSolv v0.52 and those papers confirms the conversions, not the measurements.
