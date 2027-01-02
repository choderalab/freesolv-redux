# FreeSolv redux: An agentically assisted re-curation of FreeSolv primary literature

FreeSolv redux is an agentically assisted re-curation of [FreeSolv](https://github.com/MobleyLab/FreeSolv), the database of experimental
and calculated hydration free energies of small neutral molecules. AI agents, working under human direction, trace each experimental value in
FreeSolv v0.52 back to the original measurement where they can, and check it against the primary literature. Where
the measurements support a different value, FreeSolv redux gives the new value, its uncertainty, the evidence and the reason.

**[Explore the dashboard](https://choderalab.github.io/freesolv-redux/)**: the evidence for every molecule, the papers read, and the papers still sought.

> **This work is in progress.** Values can still change as more papers are read. [`curation/REVISIONS.md`](curation/REVISIONS.md) logs every change.

## Authors

* **John D. Chodera**, Computational and Systems Biology Program, Sloan Kettering Institute, Memorial Sloan Kettering Cancer Center,
  john.chodera@choderalab.org (for correspondence)

The curation was driven primarily by Anthropic Claude Opus 5.6, with manual retrieval of primary literature.

## Citing FreeSolv redux

> *Citation to be added.*

Until then, please link to this repository and give the commit you used. **Please also cite FreeSolv itself** (below).

## An update to FreeSolv v0.52

**This work is intended as an update to [FreeSolv v0.52](https://doi.org/10.5281/zenodo.1161245), not as a separate or competing database.** It
changes only the experimental side: values, uncertainties, references, notes and four compound names. The molecules, their
identifiers, the structures, the simulation input files and the calculated values are those of FreeSolv v0.52. We plan to offer the changes to the
original repository as a pull request.

| FreeSolv | |
|---|---|
| Repository | https://github.com/MobleyLab/FreeSolv |
| Primary citation | Mobley, D. L.; Guthrie, J. P. FreeSolv: A database of experimental and calculated hydration free energies, with input files. *J. Comput.-Aided Mol. Des.* **2014**, 28, 711-720. [doi:10.1007/s10822-014-9747-x](https://doi.org/10.1007/s10822-014-9747-x) |
| Update, versions 0.5 and 0.51 | Duarte Ramos Matos, G.; Kyu, D. Y.; Loeffler, H. H.; Chodera, J. D.; Shirts, M. R.; Mobley, D. L. Approaches for calculating solvation free energies and enthalpies demonstrated with an update of the FreeSolv database. *J. Chem. Eng. Data* **2017**, 62, 1559-1569. [doi:10.1021/acs.jced.7b00104](https://doi.org/10.1021/acs.jced.7b00104) |
| Version 0.52 | [doi:10.5281/zenodo.1161245](https://doi.org/10.5281/zenodo.1161245) |

**Credits.** FreeSolv was created and is maintained by David L. Mobley and the Mobley Lab (University of California, Irvine), with
J. Peter Guthrie (University of Western Ontario), co-author of the database paper, and with Guilherme Duarte Ramos
Matos, Daisy Y. Kyu, Caitlin Bannan, Nathan M. Lim, Hannes H. Loeffler, Michael R. Shirts, John D. Chodera and the participants in the SAMPL
challenges. The full list is under [Contributors](#contributors). The [original FreeSolv documentation](#original-freesolv-documentation) is kept below.

## What is here

| Files | Molecules | Experimental values |
|---|---|---|
| **FreeSolv redux**: `database.txt`, `database.json`, `database.pickle` | Only those for which we tracked down and reviewed a publication with a primary measurement that supports the value. One paper with our lowest trust rating is not enough, and neither is a measurement paired with an estimated vapor pressure or solubility | Re-curated value and uncertainty, or the v0.52 value where the measurements agree with it |
| **FreeSolv unsafe**: `database_unsafe.txt`, `database_unsafe.json`, `database_unsafe.pickle` | All 642 molecules of v0.52 | The same as redux for the molecules in redux. All others keep their **unverified v0.52 values** |

**Use FreeSolv redux to test or train methods.** Use the unsafe set only if you need all of the original molecules, for example to
compare with work done on v0.52, and report results for the verified and unverified molecules separately.

"Unsafe" doesn't mean that a value is wrong, or say anything about chemical hazards. It means that we found no good evidence either way:
we could not trace the number to a measurement, or could not get or settle that measurement. In `database_unsafe.json` and
`.pickle` the field `evidence_class` gives the reason, and in every format the notes of such a molecule start with `UNVERIFIED`.

<!-- evidence classes: start -->
| Evidence | Molecules |
|---|---|
| In FreeSolv redux: we tracked down and reviewed a publication with a primary measurement, and it supports the value (`supported`) | 484 |
| Unsafe only: we tracked down and reviewed a publication with a primary measurement, but it is too weak or conflicting to settle the value (`weak_evidence`) | 49 |
| Unsafe only: numbers are known only from compilations, and the original measurement has not been read (`compiled_only`) | 35 |
| Unsafe only: the source is known, but we could not obtain it, for example because of a paywall (`source_not_obtained`) | 43 |
| Unsafe only: no usable measurement found yet (`no_usable_number`) | 11 |
| Unsafe only: the sources were read to the end, and none reports a measurement (`no_measurement`) | 20 |
| Total, all in the unsafe set | 642 |
<!-- evidence classes: end -->

A molecule moves from the unsafe set to redux when a measurement is found, read and checked. If you have a paper listed in
`PAPERS-SOUGHT.md`, please open an issue. The rule is the same for every molecule and is described in `CURATION.md`.
Compared with v0.52, `database.*` therefore has fewer molecules. The structure archives, simulation files, lookup files, `groups.txt`
and `primary-data/` still cover all 642.

| Where | What |
|---|---|
| [Dashboard](https://choderalab.github.io/freesolv-redux/) | The evidence for every molecule, to browse |
| [`curation/molecules/`](curation/molecules) | One readable file per molecule: every measurement, its conversion, whether it was used and why |
| [`curation/experimental_evidence.json`](curation/experimental_evidence.json) | The same evidence in one file, for programs |
| [`curation/REVISIONS.md`](curation/REVISIONS.md) | Every change, with the time, old and new values, reason and sources |
| [`CURATION.md`](CURATION.md) | The full rules |
| [`PAPERS-SOUGHT.md`](PAPERS-SOUGHT.md) | Papers we still need |
| [`AGENTS.md`](AGENTS.md) | Guide for AI agents that use or edit this repository |

The simulation files and lookups of FreeSolv v0.52 are listed in the [Manifest](#manifest).

## What the experimental values mean

* Transfer free energy of the neutral molecule, as drawn in the SMILES, from gas to water at 298.15 K, in kcal/mol.
* Standard states: 1 M ideal gas and 1 M ideal dilute solution. The pressure is 1 atm, but 1 atm is **not** the gas standard state. Using
  it as one would shift every value by 1.89 kcal/mol.
* The 11 experimental entropies (`expt_s`) are the exception. They come from their own source and use a 1 atm gas standard state, so
  `expt_h` - T `expt_s` is about 1.9 kcal/mol higher than `expt`.

## How the re-curation works

1. **Trace.** Each FreeSolv v0.52 value is followed from paper to paper, back towards the experiment.
2. **Search.** Other measurements of the same compound are found through the references in those papers and through collections such as
   [Sander 2023](https://doi.org/10.5194/acp-23-10901-2023) and the Guthrie database. A collection shows where to look. It never counts as a measurement.
3. **Read.** Numbers are copied as printed, with the table and page, and read a second time before they are used.
4. **Convert.** Scripts convert every number to one standard state and to 298.15 K. No converted number is typed by hand.
5. **Appraise.** Each paper is rated on how the experiment was done, never on whether it agrees with FreeSolv v0.52, with calculations or with other papers.
6. **Combine and decide.** Written rules combine the measurements and decide whether to keep or change the value. The same rules apply to every molecule.
7. **Explain.** Every change says what went wrong in the old value, and whether that is shown, likely or unknown.

Causes found so far include a value copied for another compound or temperature, an estimate listed as a measurement, a vapor pressure and a
solubility that don't belong together, and aldehyde values that count the hydrate as well as the aldehyde.

## Examples of changed molecules

<!-- changed values: start -->
**79 of the 484 molecules in FreeSolv redux have a new experimental value.** The other 405 keep their v0.52 value, 391 of them with a revised uncertainty.
<!-- changed values: end -->

Here are four that show common causes. The dashboard has them all.

### 1. Methyl methanesulfonate: −4.87 → −7.16 ± 0.40 kcal/mol

FreeSolv v0.52 listed −4.87 kcal/mol for both this ester and methanesulfonyl chloride, and cited Guthrie 1998 for both. That paper gives different values for them. Converted to the FreeSolv standard state, −4.86 kcal/mol belongs to the chloride, and the ester's value is −7.16 kcal/mol. The new value rests on that one paper, so it is marked provisional.

[![Dashboard entry for Methyl methanesulfonate: summary, lineage of the FreeSolv v0.52 value, and what went wrong](docs/images/methyl-methanesulfonate.png)](docs/images/methyl-methanesulfonate-full.png)

*Shortened entry. Select the image for the full one, with every source and measurement.*

### 2. Chloroethylene (vinyl chloride): −0.59 → +0.02 ± 0.08 kcal/mol

A 1981 compilation copied the 10 °C entry from a table instead of the 25 °C entry, and later papers passed the number on. The original measurement (Hayduk 1974) was sound. It and three later measurements agree on a value near zero.

[![Dashboard entry for Chloroethylene (vinyl chloride): summary, lineage of the FreeSolv v0.52 value, and what went wrong](docs/images/chloroethylene.png)](docs/images/chloroethylene-full.png)

*Shortened entry. Select the image for the full one, with every source and measurement.*

### 3. 1,2,3-Trichlorobenzene: −1.24 → −1.79 ± 0.12 kcal/mol

The old value was not measured. It was calculated from a vapor pressure of the supercooled liquid and a solubility of the solid, and those two don't belong together. Eight measurements support the new value.

[![Dashboard entry for 1,2,3-Trichlorobenzene: summary, lineage of the FreeSolv v0.52 value, and what went wrong](docs/images/trichlorobenzene.png)](docs/images/trichlorobenzene-full.png)

*Shortened entry. Select the image for the full one, with every source and measurement.*

### 4. 2-Isopropoxypropane (diisopropyl ether): −0.53 → −1.43 ± 0.09 kcal/mol

The old value was calculated from a vapor pressure and a solubility of 0.02 M, a number good to one significant figure at best. A later paper measured 0.088 M. Correcting the solubility alone moves the old estimate to −1.41 kcal/mol, close to five direct measurements.

[![Dashboard entry for 2-Isopropoxypropane (diisopropyl ether): summary, lineage of the FreeSolv v0.52 value, and what went wrong](docs/images/2-isopropoxypropane.png)](docs/images/2-isopropoxypropane-full.png)

*Shortened entry. Select the image for the full one, with every source and measurement.*

## Details of the curation process

[`CURATION.md`](CURATION.md) is the full description. In short:

**What counts as evidence**
* A measurement counts only if it was made on the compound drawn in the SMILES, as the neutral molecule and not as an ion or hydrate.
* Calculated values and agreement with FreeSolv v0.52 are never used to choose, weight or exclude a measurement.
* The same number in several papers is one measurement.
* Measurements that are left out stay in the record, with the reason.

**How measurements are combined**
* The result is a random-effects mean, so disagreement between papers makes the uncertainty larger.
* Each measurement has a minimum uncertainty. Direct gas-water measurements have a smaller one than values calculated from a vapor pressure and a solubility. A lower trust rating adds more.
* Age is never a reason to leave out a paper. One is left out for quality only if it has the lowest rating and also disagrees with better-rated papers.

**When a value changes**
* Only papers whose numbers were read can change a value: in the paper itself, or in a published copy of its data table.
* One indirect measurement can't change a value, except to correct a copying or conversion error from that same paper.
* If the evidence is too weak or conflicting, the v0.52 value stays and the molecule is only in the unsafe set.

**People and AI agents**
* AI agents (Claude) read, extracted, converted and checked the data. John D. Chodera directs the work, sets the rules, retrieves papers the agents can't reach, and looks over the results.
* Nobody accepts or adjusts single values by hand. If a result looks wrong, the rule is fixed for every molecule, and everything that changes is listed.
* Errors are still possible. If you find one, or have a paper from [`PAPERS-SOUGHT.md`](PAPERS-SOUGHT.md), please open an issue.

**Checking it yourself**

```
python curation/tools/validate.py       # recomputes every number and checks every record
python scripts/update_experimental.py   # previews what would be written to the database files
```

---

# Original FreeSolv documentation

*From FreeSolv v0.52, kept with small changes for the files added here. "We" in this part means the FreeSolv authors.*

FreeSolv releases get DOIs from Zenodo: [![DOI](https://zenodo.org/badge/24502203.svg)](https://zenodo.org/badge/latestdoi/24502203)

### Abstract

This work provides a curated database of experimental and calculated hydration free energies for small molecules in water, along with experimental values and input files. Experimental values are taken from prior literature and will continue to be curated, with updated experimental references and data added as it becomes available. Calculated values are based on the GAFF small molecule force field in TIP3P water with AM1-BCC charges, as in the provided parameter files. Values were calculated using the GROMACS simulation package, with full details given in references cited within the database itself. This database builds on previous work from the Mobley lab and others, and extends the prior database. With deposition in eScholarship, the database is now versioned, allowing citation of specific versions of the database, and easier updates.

### Background

This page provides an update of David Mobley's hydration free energy database. The current goal is to provide curated calculated and experimental values for every molecule which the Mobley group has studied at any point, and to allow these to be updated in a versioned manner as issues are found, better experimental data is tracked down or obtained, and so on.

The prior database gives calculated and experimental values for a 504 molecule set which has been called the "504 molecule set", or "the Mobley set" or similar variants. The explicit solvent study on this set was published in (1) and the implicit solvent version in (2), and the full database is in the supporting information. The "504 molecule set" built on earlier sets, notably that from Rizzo (3) and earlier hydration studies by David Mobley and collaborators.

The current set and format is motivated by several factors:
* There were several problems with specific molecules and/or experimental values in the 504 molecule set which needed correcting
* We have studied many additional molecules since then and these need adding to the set
* We need a way to continue sharing and expanding our set, providing both experimental data with references and calculated values (with parameters) as these are used as inputs to test other methods
* We want to be able to update the set in a versioned manner without having to write a new paper for every update, which necessitates migrating away from journal supporting information.

### What FreeSolv v0.52 provides

The database consists of a .tar.gz file containing:
* `database.txt`: A semicolon delimited text file containing compound IDs, SMILES, IUPAC names or similar, experimental values and uncertainties, calculated values, DOIs for references, and notes. Format described in the header
* `database_unsafe.txt`, `database_unsafe.json`, `database_unsafe.pickle`: The same formats for all 642 molecules, including those whose experimental values could not be verified. See "Two sets of files" above.
* `database.pickle`: Python pickle file containing the same database, with some extra fields as well including 'groups', which provides functional groups for the compounds as assigned by checkmol), PubChem compound IDs, calculated enthalpies of hydration, some experimental enthalpies of hydration (from ORCHYD), and components of the enthalpy of hydration and hydration free energy (as described in our forthcoming paper, to be linked here soon).
* `groups.txt`: Functional groups for compounds as assigned by checkmol. Semicolon delimited. First field is compound ID, second field is compound name, and subsequent fields are functional groups.
* `iupac_to_cid.pickle, smiles_to_cid.pickle`: Python pickle files containing conversion of IUPAC name to compound id and SMILES string to compound id, stored in dictionaries
* Structure files:
  * `mol2files_sybyl.tar.gz`: `mol2` files with partial charges as written by OEChem in Sybyl format/Sybyl atom types
  * `mol2files_gaff.tar.gz`: `mol2` files with partial charges as used for our hydration free energy calculations (AMBER GAFF atom types)
  * `sdffiles.tar.gz`: `sdf` files with partial charges as written by OEChem
  * `gromacs_original.tar.gz`: GROMACS format topology and coordinate files as used for our AM1-BCC GAFF hydration free energy calculations. Technical note: There may be some variation as to whether water molecules are or are not included in these files; these are intended to be used for the small molecule parameters only.

(See the Manifest below for a more complete list of all available files.)


### Distribution

The database is maintained on the cite-able eScholarship repository of the University of California. It is currently available on that site at www.escholarship.org/uc/item/6sd403pz. Updated versions will be maintained there, mirroring point releases provided via this GitHub site.

Please cite:
> Mobley, David L. (2013). Experimental and Calculated Small Molecule Hydration Free Energies. UC Irvine: Department of Pharmaceutical Sciences, UCI. Retrieved from: http://www.escholarship.org/uc/item/6sd403pz

## License

To the extent possible/allowable by law, the data here is covered by the enclosed LICENSE file, specifying CC-BY 4.0, and the code covered by LICENSE_code, an MIT license. However, it is worth attaching caveats to the data, as the authors of this repository are not lawyers, and the data is derived from various sources and may be subject to other licenses that we are not aware of. To the extent that the data is ours to license, we make it available under the attached license; to the extent that it is not, it is subject to any original licensing restrictions.

## Manifest
- `gromacs_analysis`: Contains plots resulting from GROMACS analysis of some of the data in FreeSolv.
- `gromacs_energies`: Contains XVG files associated with the most recent (2017) update of FreeSolv calculated values; these files are large and are only available in the archived version of the database and not on GitHub.
- `gromacs_mdpfiles`: Contains GROMACS run (.mdp) files used for the calculations connected with the most recent (2017) update of the calculated hydration free energies and enthalpies reported here.
- `mol2files_gaff.tar.gz`: contains mol2 files for all compounds with AM1-BCC charges and GAFF atom types
- `mol2files_sybyl.tar.gz`: contains mol2 files for all compounds with AM1-BCC charges and SYBYL atom types
- `primary-data`: Primary data from which the contents of this database can be re-generated; obtained from full database via `scripts/extract-primary-data.py`
- `scripts`: Scripts pertaining to the material deposited here
- `sdffiles.tar.gz`: SDF-format files for all of the molecules deposited here (as in `mol2files_gaff` and `mol2files_sybyl`)
- `amber.tar.gz`: AMBER format parameter, coordinate, and frcmod files corresponding to the systems we ultimately simulated in GROMACS.
- `gromacs_original.tar.gz`: GROMACS format topology and coordinate files for the calculations associated with the computed values in FreeSolv, for calculations in gas phase. These were generated from AMBER files via acpype, prior to our more recent migration to ParmEd.
- `gromacs_solvated.tar.gz`: GROMACS format topology and coordinate files for the calculations associated with the computed values in FreeSolv, for calculations in solution, again generated from AMBER files via acpype.
- `lammps.tar.gz`: LAMMPS format topology and coordinate files for the calculations associated with the computed values in FreeSolv, automatically converted using InterMol from the AMBER files
- `charmm.tar.gz`: CHARMM format topology and coordinate files for the calculations associated with the computed values in FreeSolv, automatically converted using ParmEd (via InterMol) from the AMBER files
- `gromacs.tar.gz`: GROMACS format topology and coordinate files for the calculations associated with the computed values in FreeSolv, automatically converted using ParmEd (via InterMol) from the AMBER files
- `desmond.tar.gz`: DESMOND format topology and coordinate files for the calculations associated with the computed values in FreeSolv, automatically converted using InterMol from the AMBER files
- `simulation_comparison_input/`: directory containing input files used for the validation of the input conversion files by comparing energy files, description of automated conversion process, and the energy comparisons. See `simulation_comparison_input/README.md` for more details.
- `README.md`: This file
- `CURATION.md`: How the experimental values were re-curated: sources, conversions, rules and limits
- `curation/`: The evidence for every experimental value, one readable file per molecule, plus `experimental_evidence.json` with everything in one file
- `curation/REVISIONS.jsonl` and `curation/REVISIONS.md`: Log of every change to an experimental value, for programs and for readers
- `PAPERS-SOUGHT.md`: Papers the re-curation still needs
- `AGENTS.md`: Guide for AI agents and other automated tools
- `database.pickle`: Python pickle file of FreeSolv redux, the molecules with verified experimental values
- `database.json`: JSON format version of the same database
- `database.txt`: Text format version of some of the fields from the database
- `database_unsafe.pickle`, `database_unsafe.json`, `database_unsafe.txt`: All 642 molecules, with unverified v0.52 values where no good evidence was found
- `groups.txt`: Functional groups assigned to the different compounds in the database
- `iupac_to_cid.pickle` and `.json`: Python pickle file and JSON file containing a dictionary for converting IUPAC names to FreeSolv compound IDs
- `smiles_to_cid.pickle` and `.json`: Python pickle and JSON file containing a dictionary for converting SMILES strings to FreeSolv compound IDs
- `notebooks/OrionDB.ipynb`: iPython notebook providing an example of concatenating molecules and associating generic data.

## Rebuilding FreeSolv

The input files deposited here can be rebuilt (from SMILES strings) using the script `scripts/rebuild_freesolv.py`, which requires the Chodera lab's `openmoltools` package and the Mobley Lab's `SolvationToolkit`, both of which are `conda` installable from the `omnia` channel.

## Change log/version history:

This dataset started by taking all of the compounds we have studied previously with hydration free energies (references 1, 2, 4-9) including those from SAMPL4 and compiling them all into one big set, removing any redundancies and providing data, references, etc. for all of them. Details of changes for specific versions are found below.

On 12/20/2013 this database was moved to the eScholarship site of the University of California, at http://www.escholarship.org/uc/item/6sd403pz.

### Version 0.1:
* We corrected the following problems from the 504 molecule set (1-2):
  * Removal of 504/triacetyl glycerol, which was not the intended molecule (and the intended molecule, glycerol triacetate, is present in v0.1 anyway as it comes in via reference (5)
  * Correction of the experimental value for hexafluoropropene, which had (via (3)) incorrectly been the value for hexafluoro-propan-2-ol
  * Removed several duplicates within the set:
    * 2-methylbut-2-ene under two names
    * 3-methylbut-1-ene
    * benzonitrile vs cyanobenzene
  * Removed a "duplicate" butanal which had an incorrect experimental value
* We also corrected issues from other sets:
  * The molecule labeled pentan-2-one in the set of (4) was pentan-3-one; the corresponding experimental value was corrected from -3.52 kcal/mol to -3.41 kcal/mol.
  * The molecule "lindane" was removed from the set of reference (6) because the 3D structure has the incorrect stereoisomer and thus the calculations were wrong; this issue seems to have originated with the Guthrie 2009 experimental paper providing the source data.
  * We removed 'prometryn' (set of reference 6)  because chemical structure (3D/2D) does not match the name -- an ethyl where there should be a dimethyl. Again this seems to have originated from Guthrie 2009 experimental paper with the source data.
  * We removed 'ethylene glycol diacetate' from the set of reference (5) because the 3D structure does not match the 2D structure as indicated in the paper. [See v0.2 notes -- this revision was actually a mistake, and in fact this was the correct compound, though the tools we were using did not properly parse the alternative name, "ethylene glycol diacetate".
  * Sulfonyl urea compounds with questionable vapor pressure were removed from the set of SAMPL1 (6) after consultation with J. Peter Guthrie, who had concerns about the quality of this data.
* Based on a cross-comparison with data from J. Peter Guthrie's dataset (in preparation), we updated several experimental values. Details of how these were changed and why are provided in the 'notes' field within the database itself. The compounds affected were:
  * 4-propylphenol
  * 4-bromophenol
  * 3-hydroxybenzaldehyde
  * 2-methoxyethanol
  * dimethyl sulfoxide (methanesulfinylmethane)
* Notes were added in a few other cases, especially for formaldehyde, and a number of IUPAC names were standardized

Version 0.52 contains 642 molecules. In this re-curation all of them are in `database_unsafe.*`, and those with verified experimental values are in `database.*`. Full details will be provided in a paper reporting this database.
Please also note that some discrepancies between experimental values here and values in J. Peter Guthrie's database are still being investigated, so we expect that a new version will be released relatively shortly which will update some subset of the experimental values (less than 60, but more than zero).

### Version 0.2:

* Corrected the experimental references from one of our earlier papers (10.1021/jp0667442) which incorrectly reported the data as having come from the Rizzo set, but it instead came from Abraham et al. 1990 (10.1039/P29900000291). Updated experimental uncertainty estimates for this set to match the Abraham et al. "suggestion" of 0.2 kcal/mol
* Corrected the experimental value for 1,3-butadiene (and the experimental reference), as pointed out by Christopher Bayly (OpenEye Software). Specifically, the Hine and Mookerjee paper (JOC (1975) 40:292) finds two experimental values for 1,3-butadiene: -log(cg)=1.39 and -log(cw)=1.87. From these, he derives a value of -0.41 for the former minus the latter, which leads to a transfer free energy of 0.56 kcal/mol. The correct difference is -0.48 not -0.41, which leads to a transfer free energy of 0.65 kcal/mol. This applies to compound mobley_511661, IUPAC 'butadiene'. The prior value was listed as 0.6 kcal/mol in this set (0.56 kcal/mol rounded). The citation was updated as well to point to this original experimental data.
* Updating 2,6-dichlorosyringaldehyde (mobley_6195751) and 3,5-dichloro-2,6-methoxyphenol (mobley_6688723) with improved values from J. Peter Guthrie's SAMPL4 writeup which were NOT used in the SAMPL4 challenge, as he didn't make final changes until many people's manuscripts were submitted. These took the values for 2,6-dichlorosyringaldehyde from -8.24+/-0.76 to -8.68+/-0.76, and 3,5-dichloro-2,6-methoxyphenol from -6.24+/-0.38 kcal/mol to -6.44+/-0.38 kcal/mol
* Updated (2E)-hex-2-enal, mobley_2792521, with detailed experimental references and a slight update to the hydration free energy (-3.60 kcal/mol, vs previous value of -3.68 kcal/mol) based on a weighted average of the available experimental data.
* Re-added "ethylene glycol diacetate" (which was removed under v0.1) from reference (5) as this was in fact the correct compound, and had been removed because of issues relating to handling of the name. This has been assigned the more standard name, "2-acetoxyethyl acetate".
* Updated uncertainty estimates for experimental values in the set of reference (5) to 0.2 rather than 0.6 kcal/mol, to match the estimate given in reference (5).
* Experimental references were updated/corrected, typically by drilling down (for example, in v0.1, the experimental citation for the 504 molecule set was listed as reference (2); now, references point to reference (3), the reference for the Bordner set, and to original source data, depending on the compound). Much more could be done here, but as substantial manual intervention is needed it is unlikely to happen soon.
* In v0.1, IUPAC names for various compounds were supposed to have been modified to make them easier to parse (essentially, standardization of various nonstandard names) and this was reflected in the notes field for these compounds. However, the IUPAC names themselves were never updated. These have now been corrected.
* In preparation for adding PubChem compound IDs, we detected several IUPAC name/SMILES string pairs which did not lead to a compound on PubChem. Alternate IUPAC names were assigned as follows:
  * mobley_2636578, formerly 1,3-bis-(nitrooxy)propane, renamed as 3-nitrooxypropyl nitrate
  * mobley_819018, formerly trans-3,7-Dimethylocta-2,6-dien-1-ol, renamed as (2E)-3,7-dimethylocta-2,6-dien-1-ol
* PubChemIDs for all compounds were added automatically using PubChemPy by looking up compounds via IUPAC name, with a fallback to SMILES string. In several cases cases (mobley_6843802, [(1R)-1,2,2-trifluoroethoxy]benzene; mobley_7869158,  [(2S)-butan-2-yl] nitrate; and mobley_9741965, 1,3-bis-(nitrooxy)butane) the PubChem ID was assigned manually because of issues with PubChem's name for the compound and/or issues relating to PubChem not specifying stereochemistry for a chiral center.

### Version 0.21:
* The structure files for 2-acetoxyethyl acetate, mobley_4689084, SMILES CC(=O)OCCOC(=O)C, contained multiple conformations of the molecule. This was corrected. Additionally, the .sdf file for this molecule had been written in mol2 format.

### Version 0.3 (Feb. 4, 2014):
* Due to bug(s) in [Checkmol](http://merian.pch.univie.ac.at/~nhaider/cheminf/cmmm.html) and issues with its handling of the `.mol2` file format, functional groups assigned to some molecules were incorrect (for example, around eight molecules were incorrectly labeled as cations, with no other groups correctly assigned). After correspondence with the authors, we switched to running checkmol on the associated `.sdf` files, which are better supported by the program, eliminating these problems. All functional groups were re-computed and re-stored.

### Version 0.31 (Sept. 25, 2014):
* Repaired partial charges in some .mol2/.sdf files: Due to a human error in retrieving old files, the .mol2 and .sdf files for the compounds from the Dumont set (calculated value reference key 10.1021/jp0667442) contained partial charges which were inconsistent with those used for the calculated values. In six cases, the partial charges in the distributed files were zero, whereas in the remainder of cases they were only slightly different due to use of an apparently different charge calculation procedure. The six compounds with zero charges were mobley_186894, mobley_2005792, mobley_3738859, mobley_5157661, mobley_5449201, and mobley_9055303, while the full list of affected compounds was IDs mobley_1323538, mobley_5449201, mobley_3053621, mobley_3738859, mobley_8427539, mobley_1873346, mobley_5157661, mobley_9979854, mobley_2005792, mobley_9055303, mobley_1923244, mobley_3727287, mobley_20524, mobley_2068538, mobley_1875719, mobley_186894, mobley_2049967, mobley_511661, mobley_2972906, mobley_4035953, mobley_525934, mobley_1728386, mobley_2178600.
* Some .mol2 files had residue names listed as <0>, which can cause problems for some codes. All .mol2 files were standardized to use the residue name “MOL”.
* Corrected expt_reference field for 423 molecules to correctly point to the Rizzo et al. work (10.1021/ct050097l) rather than the Mobley et al. 504 molecule study. Corrected expt_reference field for mobley_8809274 as it had been in error in the Rizzo work (personal correspondence, RC Rizzo)
* Minor details:
  * Updated database.txt to have correct release date and version, and to list units of free energies in the headers.
  * Added citation detail for FreeSolv to the References section below.
  * Corrected IUPAC name of ‘biphenyle’ to ‘biphenyl’; the notes already said this had been done, but the name had not been updated.

### Version 0.32 (Sept. 29, 2015):
* Corrected SMILES strings (and other files) for nitro-containing compounds mobley_3802803 and mobley_9741965. Due to some type of earlier error, the GAFF and SYBYL .mol2 files for these contained incorrect bonding in the nitro group(s), which resulted in generation of incorrect SMILES when generating FreeSolv. These SMILES strings have now been corrected, as has the bond type in the .mol2 files. Partial charges in the topology files and .mol2 files were retained as use for the calculations reported here, and will be updated in a subsequent release when the calculations are repeated. Checkmol groups for these compounds were also updated. Thanks to Christopher Bayly for noticing these issues. (9/29/15)
* Added (temporarily?) unique, short nicknames to all compounds in database.txt and database.pickle; these consist of IUPAC names when short, or common/other names which are unique and lead to useful hits when used as search terms. (Approx. 10/21/14)
* Removed mobley_4689084, which duplicates mobley_352111 (same experimental value and source data, but the calculated value of the former is older, and topology/coordinate file were less well curated). (10/24/14)

### Version 0.320:
Same as the above but initiates Zenodo DOIs. DOI http://dx.doi.org/10.5281/zenodo/159499

### Version 0.5 (Jan. 26, 2017) ([10.5281/zenodo.264280](http://doi.org/10.5281/zenodo.264280)):
* Re-generates all input files (`.mol2`, `.sdf`, GROMACS and AMBER format files, etc.) from primary data (SMILES strings)
* Deposits scripts used for re-generating the database in the `scripts` directory
* Re-calculates all calculated values (in conjunction with forthcoming paper)
* Adds calculated enthalpies of hydration and components of enthalpy
* Adds charge and non-polar components of hydration free energy
* Adds a few experimental enthalpies of hydration obtained from the ORCHYD dataset
* Adds `README.md` files in some of the sub-directories better indicating their contents
* Corrects `tripos_mol2` back to `mol2files_sybyl` for consistency with `mol2files_gaff` (as in a prior version, but we had lost this change)
* Provides JSON versions of database files

### Version 0.51 (April 5, 2017) ([10.5281/zenodo.495235](http://doi.org/10.5281/zenodo.495235)):
* Introduced automatically-generated input files for CHARMM, DESMOND, and LAMMPS, and alternate GROMACS files generated via ParmEd rather than acpype 
* Reorganizes naming convention of simulation structure files
* Provides energy comparison of all automatically generated files in `simulation_comparison_input`
* Addition of `notebooks` directory

**The changes made in the Version 0.5 and 0.51 updates are described in our recent FreeSolv update/mini-review paper in the [Journal of Chemical and Engineering Data](http://pubs.acs.org/doi/abs/10.1021/acs.jced.7b00104)**.

### Version 0.52 (Jan. 26, 2018, but changes made in Aug. 2017) ([10.5281/zenodo.1161245])(http://dx.doi.org/10.5281/zenodo.1161245)):
- Remove redundant molecule mobley_4689084 (which duplicates  mobley_352111 had the same experimental value, and a calculated value within uncertainty) 
- Add utility functionality to easily check for duplicates; rebuild database after removing above duplicate and checking for others
- Update reference for calculated values to refer to the J Chem Engr Data reference.


### Changes not yet in a release: 
- Add information on licensing terms (2026-04-03)
- Begin re-curating experimental values and uncertainties against primary literature; changes are logged in `curation/REVISIONS.md`
- Add the evidence behind each experimental value in `curation/`, and describe the process in `CURATION.md`
- State the standard states and conditions of the experimental values
- Correct four compound names that disagreed with their SMILES or had typing errors (`curation/extractions/name_corrections.csv`); `iupac_to_cid.*` finds both the old and the new names
- Add `scripts/update_experimental.py`, which writes the re-curated values to the database files

## Contributors

(Please let us know if your name should be on this list but isn't)
- David L. Mobley (UC Irvine)
- J. Peter Guthrie (University of Western Ontario)
- The many people who contributed to the SAMPL challenges over the years and our early studies on hydration free energies, prior to construction of this database.
- Guilherme Duarte Ramos Matos (UC Irvine)
- Daisy Y. Kyu (UC Irvine)
- Caitlin Bannan (UC Irvine)
- John D. Chodera (MSKCC)
- Michael R. Shirts (Colorado)
- Hannes H. Loeffler (STFC Daresbury)
- Nathan M. Lim (UC Irvine)


## References
* (1) Mobley, D. L., Bayly, C. I., Cooper, M. D., Shirts, M. R., & Dill, K. A. (2009). Small Molecule Hydration Free Energies in Explicit Solvent: An Extensive Test of Fixed-Charge Atomistic Simulations. Journal of Chemical Theory and Computation, 5(2), 350–358.
* (2) Mobley, D. L., Dill, K., & Chodera, J. D. (2008). Treating entropy and conformational changes in implicit solvent simulations of small molecules.The Journal of Physical Chemistry B,112(3), 938.

* (3) Rizzo, R. C., Aynechi, T., Case, D. A., & Kuntz, I. D. (2006). Estimation of Absolute Free Energies of Hydration Using Continuum Methods:  Accuracy of Partial Charge Models and Optimization of Nonpolar Contributions.Journal of Chemical Theory and Computation,2(1), 128–139. doi:10.1021/ct050097l
* (4) Mobley, D. L., Dumont, É., Chodera, J. D., & Dill, K. (2007). Comparison of charge models for fixed-charge force fields: Small-molecule hydration free energies in explicit solvent.The Journal of Physical Chemistry B,111(9), 2242–2254.
* (5) Nicholls, A., Mobley, D. L., Guthrie, J. P., Chodera, J. D., Bayly, C. I., Cooper, M. D., & Pande, V. S. (2008). Predicting small-molecule solvation free energies: an informal blind test for computational chemistry.Journal of Medicinal Chemistry,51(4), 769–779. doi:10.1021/jm070549+
* (6) Mobley, D. L., Bayly, C. I., Cooper, M. D., & Dill, K. A. (2009). Predictions of hydration free energies from all-atom molecular dynamics simulations.The Journal of Physical Chemistry B,113(14), 4533–4537. doi:10.1021/jp806838b
* (7) Klimovich, P., & Mobley, D. L. (2010). Predicting hydration free energies using all-atom molecular dynamics simulations and multiple starting conformations.Journal of Computer-Aided Molecular Design,24(4), 307–316.
* (8) Mobley, D. L., Liu, S., Cerutti, D. S., Swope, W. C., & Rice, J. E. (2012). Alchemical prediction of hydration free energies for SAMPL.Journal of Computer-Aided Molecular Design,26(5), 551–562. doi:10.1007/s10822-011-9528-8
* (9) Mobley, D. L., Wymer, K. L., Lim, N. M., Guthrie, J. P.  (2014) "Blind prediction of solvation free energies from the SAMPL4 challenge", Journal of Computer-Aided Molecular Design, 28:135-150 (2014).
* (10) Mobley, D. L., and Guthrie, J. P., "FreeSolv: A database of experimental and calculated hydration free energies, with input files", Journal of Computer-Aided Molecular Design, 28(7):711-720 (2014)
* (11) Duarte Ramos Matos, G. et al., "Approaches for calculating solvation free energies and enthalpies demonstrated with an update of the FreeSolv database", Journal of Chemical and Engineering Data 62(5):1559-1569 (2017) [10.1021/acs.jced.7b00104](https://doi.org/10.1021/acs.jced.7b00104)
