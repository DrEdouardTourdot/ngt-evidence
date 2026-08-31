# ngt-evidence

Reusable evidence pack for **Category 1 NGT molecular characterisation** under Regulation (EU) 2026/1388.

The technical note explains *what* must be demonstrated:

> Tourdot, E. (2026). *Proving Category 1 NGT: the molecular characterisation burden under Regulation (EU) 2026/1388*. Zenodo. https://doi.org/10.5281/zenodo.22007934

This repository turns that argument into **tables**. From a variant call against an isogenic parent plus a breeding log, it assembles the register that documents Annex I compliance for an Art. 6 / Art. 7 verification request.

Status: **v0.4**. Schema, toy inputs, stdlib script. Three-state off-target field, event-level flags, and an **attribution** field so somaclonal alleles can be present without consuming the Annex I ceiling. No production caller. No public event coordinates.

## What this is

- A structured **modification register** mapped to Annex I (ceilings of 20 per monoploid genome and 3 per protein-coding sequence; cisgenesis conditions; present off-targets).
- A place to record **how** each modification entered the genome (targeted mutagenesis / cisgenesis versus conventional crossing). Recital 21 and Art. 3(13) treat those routes differently.
- Toy data only. Nothing here is a real event, a detection method, or an EFSA risk assessment.

## What this is not

- Not an NGT detection pipeline (EURL mandate).
- Not a substitute for EFSA GMO Panel guidance (the 2022 criteria remain qualitative).
- Not legal advice. Counting rules that the Regulation leaves open (homeologous edits, alternative qualification of templated alleles) are flagged, not closed.
- Not a reanalysis of a published cultivar. Public WGS of edited plants is useful later as a *worked example in a notebook*, not as committed testdata that could be read as a verification pack.

## Annex I questions this pack is built to answer

| ID | Question the dossier has to close | Artefact |
|----|-----------------------------------|----------|
| Q0 | Which present alleles were introduced by the NGT step, not by tissue culture? | `regenerant_control.vcf` + register `attribution` |
| Q1 | Which sequence changes are *present* in the submitted plant versus the isogenic parent? | `testdata/variants_vs_isogenic_parent.vcf` |
| Q2 | Which of those changes were intended target sites? | `testdata/intended_sites.bed` |
| Q3 | Which nominated off-targets are present, absent with evidence, or untested? | `nominated_offtargets.bed` + `assayed_sites.tsv` + register `present` |
| Q4 | How many present modifications fall in each protein-coding sequence (ceiling of 3)? | register columns `cds_id`, `counts_against_cds` |
| Q5 | How many present modifications count against the monoploid ceiling of 20, and under which imputation rule? | register columns `counts_against_20`, `homeolog_group`, `imputation_rule` |
| Q6 | If cisgenesis: gene-pool origin, endogenous-gene interruption, chimeric protein? | register columns `technique_class`, `gene_pool_ok`, `interrupts_endogenous`, `chimeric_protein` |
| Q7 | Did this allele enter by a new NGT step (restarts verification, added to the ceiling) or by conventional crossing (status retained)? | `testdata/breeding_log.tsv` + register `entry_route` |
| Q8 | Is a residual insert or regenerant chimera documented? | `testdata/event_flags.yaml` + register `residual_insert`, `chimerism` |

## Repository layout

```
ngt-evidence/
  README.md
  LICENSE
  CITATION.cff
  scripts/
    fill_register.py
  testdata/
    README.md
    sample_metadata.yaml
    event_flags.yaml
    intended_sites.bed
    nominated_offtargets.bed
    assayed_sites.tsv
    variants_vs_isogenic_parent.vcf
    regenerant_control.vcf
    breeding_log.tsv
    annex_I_register.tsv
```

Run the filler (Python 3, no extra packages):

```bash
python3 scripts/fill_register.py \
  --vcf testdata/variants_vs_isogenic_parent.vcf \
  --intended testdata/intended_sites.bed \
  --offtargets testdata/nominated_offtargets.bed \
  --assayed testdata/assayed_sites.tsv \
  --regenerant testdata/regenerant_control.vcf \
  --breeding testdata/breeding_log.tsv \
  --metadata testdata/sample_metadata.yaml \
  --flags testdata/event_flags.yaml \
  --out testdata/annex_I_register.tsv
```

Toy result written back into `testdata/annex_I_register.tsv`:

| present | of which NGT | somaclonal | unassigned | absent | untested | sum against the 20 |
|---------|--------------|------------|------------|--------|----------|--------------------|
| 5 | 3 | 1 (`SOM.TC.1`) | 1 (`UNK.PRIV.1`) | 1 | 1 | 3 |

Only `present=yes` **and** `attribution=NGT` consume the Annex I budget. A somaclonal allele stays in the table at 0. An unassigned private allele also stays at 0: the regenerant excludes what it shares, it does not prove that every leftover is NGT-induced.

Event flags on this toy: `residual_insert=no`, `chimerism=untested`. They are copied onto every row. They do not add to the ceiling unless a residual insert is also called as a sequence change in the VCF.

## The register

`testdata/annex_I_register.tsv` is the filled toy register. One row = one present allele or one nominated site that is not in the VCF.

Column contract (v0.4; added `attribution`, `attribution_evidence`):

| Column | Meaning |
|--------|---------|
| `mod_id` | Stable identifier inside this pack |
| `chrom` `pos` `ref` `alt` | Coordinates versus the isogenic parent assembly |
| `intended` | `yes` / `no` |
| `nominated_ot` | `yes` if the site was on the design-time off-target list |
| `present` | `yes` / `no` / `untested` |
| `evidence_present` | short method tag for a called allele (`toy_VCF`, `WGS`, `amplicon`, …) |
| `evidence_absent` | short method tag when `present=no` (`amplicon`, `WGS`, …) |
| `attribution` | `NGT` / `somaclonal` / `preexisting` / `unassigned` / `.` |
| `attribution_evidence` | `intended_site` / `nominated_ot_present` / `regenerant_VCF` / `private_to_event` |
| `technique_class` | `SDN1` / `SDN2` / `cisgenesis` / `preexisting` / `unknown` |
| `entry_route` | `transformation` / `crossing` / `unknown` |
| `cds_id` | protein-coding sequence hit, or `.` |
| `counts_against_cds` | `1` / `0` |
| `counts_against_20` | `1` / `0` |
| `homeolog_group` | identifier if homeologues of the same gene are edited together |
| `imputation_rule` | `literal` (each allele counts) or `ST15275_homeolog` (documented Council reading: equivalent homeologues of one gene count as one) |
| `gene_pool_ok` | cisgenesis only |
| `interrupts_endogenous` | cisgenesis / large disruption |
| `chimeric_protein` | cisgenesis (Annex I point 2 language; not regenerant mosaicism) |
| `residual_insert` | event-level flag (Qin 2025 conceptual link): `yes` / `no` / `untested` |
| `chimerism` | event-level flag (Santoro 2025 conceptual link): `yes` / `no` / `untested` |
| `notes` | free text; use for open legal questions |

Rule of thumb applied by `scripts/fill_register.py`:

- A nominated off-target that is **absent** (assayed, no allele) does not consume the Annex I budget.
- A nominated off-target that is **untested** also does not consume it, but the gap stays in the table.
- A sequence change that is **present and attributed to the NGT step** is a genetic modification for Annex I. Somaclonal presence is documented and excluded.
- Toy attribution order: intended site → NGT; allele shared with `--regenerant` → somaclonal; nominated and present → NGT; otherwise → unassigned.
- Re-editing adds new present modifications to the same cumulative ceiling. Crossing Category 1 plants does not restart Art. 6/7 and does not add a new NGT step.

Until Commission / EFSA guidance exists, keep `imputation_rule` explicit. Do not hide a homeologue collapse in a single integer.

## Public data

v0.4 does not ingest SRA runs or published event VCFs.

A usable public pack would need, for the same plant: (1) variants versus a named isogenic parent, (2) the design-time nominated off-target list, (3) which of those sites were assayed, (4) a breeding log that separates NGT steps from crossing. Almost no paper publishes that quartet. Committing a partial reanalysis would look like a verification file it is not.

If a later version adds a worked example, it belongs under `examples/` with the paper citation and a one-line disclaimer, not under `testdata/`.

## Roadmap

- **v0.1**: schema + toy inputs + empty register.
- **v0.2**: script fills the register under `imputation_rule=literal`, including untested nominated off-targets.
- **v0.3**: three-state off-target field; event-level residual-insert and chimerism flags.
- **v0.4** (this commit): `attribution` so a regenerant control can exclude somaclonal alleles from the ceiling; unassigned private alleles stay visible at 0.
- **Later**: optional `examples/` notebook on a published WGS pair, labelled as reanalysis; homeologue grouping only when `homeolog_group` is supplied.

## Licence and citation

Code and testdata: MIT (see `LICENSE`).

Please cite the technical note (DOI above) and this repository if you reuse the schema.

## Contact

Edouard Tourdot — independent researcher, plant functional genomics and NGT molecular characterisation.

ORCID: [0000-0002-5446-1457](https://orcid.org/0000-0002-5446-1457)
