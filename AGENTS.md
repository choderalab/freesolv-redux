# Guide for agents working in FreeSolv

FreeSolv is a database of experimental and calculated hydration free energies for 642 small neutral molecules (v0.52). People use
it to test force fields, free energy methods and machine-learned models, so one wrong experimental value affects many
published comparisons. `README.md` is the user documentation. This file is for AI agents and other automated tools.

## What a value means

- Transfer free energy of the neutral molecule drawn in the SMILES, from gas to water, in kcal/mol, at 298.15 K.
- Standard state: 1 M ideal gas to 1 M ideal dilute solution. 1 atm is the pressure, **not** the gas standard state. Using
  a 1 atm gas standard state would shift every value by 1.89 kcal/mol.
- More negative means more soluble relative to the gas.
- An experimental uncertainty of 0.60 is usually a placeholder for "not available". It isn't a measured uncertainty.
- `expt_h` and `expt_s` come from their own source, and `expt_s` uses a 1 atm gas standard state. Don't recompute them from `expt`.
- Compounds are identified by ID (`mobley_<number>`). Match on the ID, not the name or SMILES string,
  because both can be written in several ways.
- The SMILES is authoritative for which compound an entry is. If a name disagrees with it, correct the name through
  `curation/extractions/name_corrections.csv`, never the SMILES. A measurement counts only if it was made on the compound in the SMILES.

## What is here

| Path | Content |
|---|---|
| `database.txt` | **FreeSolv redux**, the main table: only molecules whose experimental value rests on a measurement that was read. Semicolon-delimited; the header describes the fields |
| `database.json`, `database.pickle` | The same molecules with extra fields: groups, PubChem IDs, enthalpies and their components |
| `database_unsafe.txt`, `.json`, `.pickle` | **FreeSolv unsafe**: all 642 molecules. Those not in redux have unverified v0.52 values, notes that start with `UNVERIFIED`, and a reason in `evidence_class` |
| `primary-data/primary-data.pickle` | Data from which the database files can be regenerated |
| `groups.txt`, `iupac_to_cid.*`, `smiles_to_cid.*` | Functional groups, and lookups from name or SMILES to compound ID |
| `*.tar.gz` | Structures, and simulation input files for several packages |
| `gromacs_mdpfiles/`, `gromacs_analysis/`, `simulation_comparison_input/` | Simulation settings, plots and conversion checks |
| `scripts/` | Scripts that build the database and its files; several need OpenEye tools |
| `CURATION.md` | How the experimental values are being audited. Read it before touching `curation/` |
| `curation/` | The evidence behind each experimental value (below) |
| `PAPERS-SOUGHT.md` | Papers the audit still needs |
| `docs/images/` | Dashboard screenshots used in `README.md`. They show values, so replace them when one of those molecules changes |

In `database.json`, `expt` and `d_expt` are the experimental value and its uncertainty, `calc` and `d_calc` the calculated
ones, and `expt_reference` the source of the experimental value. That source is often a compilation, not the measurement.

## The experimental audit

Every experimental value is being checked against the original measurements. **`database.*`
(FreeSolv redux) holds a molecule only where the record is settled, a measurement behind the value was read, its support is more than one paper with the
lowest trust rating and does not depend on an estimated vapor pressure or solubility (`good_enough` in `completeness.py`, `extractions/estimated_inputs.csv`), and every number used was read twice. `database_unsafe.*` holds every molecule, and the rest keep their v0.52 values there, marked as unverified.** Use redux for any
benchmark or training set unless the user asks for all molecules; if you use the unsafe set, say so and report the unverified
molecules separately. `evidence_class` in `curation/tools/completeness.py` decides, and `scripts/update_experimental.py` writes the files; never edit them by hand. Values follow
from the rules in `CURATION.md`; no value is accepted or adjusted by hand.

| Path in `curation/` | Content |
|---|---|
| `molecules/<id>.yaml` | The record for one molecule, and the source of truth: each measurement as printed, its conversion, whether it was used and why, the combined value, the decision and its rationale |
| `experimental_evidence.json` | All records and sources in one file. Generated: never edit it |
| `extractions/*.csv` | Tables as printed in the papers; `freesolv_matches.csv` links them to compound IDs; `collections.csv` lists works that we read but that only collected or calculated values; `readings.csv` holds both readings of each number and who made them; `readings_undocumented.csv` lists older readings without a documented second reader; `second_readings.csv` gives the dates of older second readings; `flags.csv` lists molecules a person flagged because a rule gave a doubtful result; `reviews.csv` is the history of an earlier acceptance step and is no longer used; `not_obtained.csv` lists sources we tried and could not get, which count as low confidence (only a person sets `search_closed` to `yes`) |
| `sources.csv`, `source_quality.csv` | Citations and whether each paper was read; quality ratings of papers read |
| `REVISIONS.jsonl`, `REVISIONS.md` | Log of every change written to the database files, with UTC time. Generated: never edit them |
| `schema/`, `baseline/` | JSON Schema for the records; reference copy of the original data |
| `tools/` | Conversion, combination, building and checking code |

`decision` in a record is one of:

- `revised_value`, `revised_within_uncertainty`: a new value is proposed.
- `revised_uncertainty`, `confirmed`: the value is kept, and papers that were read support it.
- `pending_primary`: not settled, so the molecule is only in the unsafe files, with its v0.52 value. Its `consensus` is **not** a proposed value and can
  be badly wrong.
- `insufficient_data`: no usable measurement found yet. The reason is in `curation/extractions/unresolved.csv`.
- `unreliable`: may only be set by a person.

## Commands

```
python curation/tools/validate.py            # recomputes every number and checks every record; must report 0 problems
python curation/tools/explain.py             # rewrites the explanations; run after any change to a record
python curation/tools/build_evidence.py      # regenerates experimental_evidence.json
python scripts/update_experimental.py         # previews what would be written to the database files; --apply writes and logs it
python curation/tools/compare_calc.py        # calculated vs current and proposed experimental values
(cd curation && python -m pytest tools)      # conversion tests
python curation/tools/build_records.py DIR   # rebuilds the scripted records; DIR holds HscpSI.f90 and henry.bib from Sander 2023
```

`build_records.py` overwrites the records it created. It does not rebuild the 24 pilot records, but newer readings are added to them and the same
rules decide (see `CURATION.md`). To change a scripted record, change
its inputs or the rules, not the YAML file.

## Rules

1. **Never invent or fill in a number, citation or DOI.** If a source wasn't read, say so in the record.
2. **Don't use calculated values, predictions or agreement with FreeSolv v0.52 to choose, weight or exclude a measurement.**
3. Copy numbers as printed, with table and page, then convert with `convert.py`. Never type in a converted value.
4. A compilation shows where to look. It isn't an independent measurement, and the same number in several compilations is
   one measurement.
5. A value changes only if a paper that was read supports it. Large differences usually mean a unit, temperature, standard
   state or compound mix-up, so check those first. One indirect measurement can't change a value, unless FreeSolv v0.52 took its number
   from that same paper and miscopied or misconverted it (the copying-error rule in `CURATION.md`).
6. Watch for species: ionized acids and amines, and aldehydes that form hydrates in water, don't match the drawn molecule.
7. Keep excluded measurements in the record, with the reason. **Every proposed change must also explain why and how FreeSolv v0.52 went
   wrong**, in `curation/extractions/freesolv_diagnosis.csv`, marked `shown`, `likely` or `unknown`, and trace the number towards
   its original experiment in `curation/extractions/genealogy.csv`. Appraise each paper read in `curation/source_quality.csv`, from
   its methods and never from its agreement with other values. An unread source is a reason for caution, not proof of an error.
8. Every number copied from a paper must be read by two different agents. **Never do both readings yourself.** Give a new agent
   only the source, the compound, the quantity and where to look, never the first number, the record or the v0.52 value. Compare
   the two, settle a difference with a third new agent, and log both readings in `extractions/readings.csv`. This includes a
   vapor pressure or solubility paired with another paper's measurement. Until then the number can't put a molecule in redux.
   `readings_undocumented.csv` lists older readings whose second reader isn't documented; never add to it. See "Two separate
   readers" in `CURATION.md`.
   In all text, write `FreeSolv v0.52` for the published data, not only `FreeSolv`, and give the unit with every value (kcal/mol for free
   energies and their uncertainties). `explain.py` adds both to the records.
   Use one reference style in all text: first author and year, such as `Guthrie 1976`, with a letter (`Guthrie 1976a`) when several
   entries in `sources.csv` share both. `explain.py` writes these labels and links each to its DOI. Never leave a bare DOI in running
   text, and give a complete citation for a work that has no DOI.
   A lower trust rating adds uncertainty, so the paper counts for less. A measurement is left out for quality only if its paper has the
   lowest rating **and** it disagrees with at least two better-rated papers that agree with each other (or with
   every better-rated paper, by more than they differ from each other). Age alone is never a reason.
   Two rules adjust single measurements (`paper_rules` in `completeness.py`; reasons and citations in `CURATION.md`): gas stripping of large,
   water-avoiding compounds gets 0.3 kcal/mol of extra uncertainty and can't change a value by itself (Shunthirasingham 2007;
   `extractions/bubble_stripping.csv`, `bubble_stripping_compounds.csv`), and a paper used only in part is rated for that part (`part_ratings.csv`).
9. Values come from the rules, not from case-by-case acceptance. When a person flags a molecule, log it in `flags.csv`, find which
   rule failed, change the rule for every molecule, and list everything else that changed. Never patch the one record. A new
   value needs every measurement it uses to have been read. Unread papers behind FreeSolv v0.52's own number are listed with the proposal, but
   don't hold it back. `evidence_class` in `curation/tools/completeness.py` then puts every molecule in redux or only in the unsafe
   files, by the same rule for all. A source that is known but could not be obtained (paywall, library, out of print) says nothing
   against a value: record it as `source_not_obtained`, never as `no_measurement`, which needs every source to have been read.
10. Don't change calculated values, structures, compound IDs or existing field names as part of the experimental audit.
11. When database values are changed, update `.txt`, `.json` and `.pickle` together, and log each change with the old and new
    value, reason, citation and UTC time.
12. Don't commit copies of papers. Extracted numbers and citations are fine.

Data are licensed under CC-BY 4.0 (`LICENSE`) and code under MIT (`LICENSE_code`).
