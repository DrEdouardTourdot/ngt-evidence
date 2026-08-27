# ngt-evidence

Reusable evidence pack for **Category 1 NGT molecular characterisation** under Regulation (EU) 2026/1388.

The technical note explains *what* must be demonstrated:

> Tourdot, E. (2026). *Proving Category 1 NGT: the molecular characterisation burden under Regulation (EU) 2026/1388*. Zenodo. https://doi.org/10.5281/zenodo.22007934

This repository turns that argument into **tables**. From a variant call against an isogenic parent plus a breeding log, it assembles the register that documents Annex I compliance for an Art. 6 / Art. 7 verification request.

Status: **v0.1 scaffold**. Schema, toy inputs, empty register. No production caller yet.

## What this is

- A structured **modification register** mapped to Annex I (ceilings of 20 per monoploid genome and 3 per protein-coding sequence; cisgenesis conditions; present off-targets).
- A place to record **how** each modification entered the genome (targeted mutagenesis / cisgenesis versus conventional crossing). Recital 21 and Art. 3(13) treat those routes differently.
- Toy data only. Nothing here is a real event, a detection method, or an EFSA risk assessment.

## What this is not

- Not an NGT detection pipeline (EURL mandate).
- Not a substitute for EFSA GMO Panel guidance (the 2022 criteria remain qualitative).
- Not legal advice. Counting rules that the Regulation leaves open (homeologous edits, alternative qualification of templated alleles) are flagged, not closed.

## Annex I questions this pack is built to answer

| ID | Question the dossier has to close | v0.1 artefact |
|----|-----------------------------------|---------------|
| Q1 | Which sequence changes are *present* in the submitted plant versus the isogenic parent? | `testdata/variants_vs_isogenic_parent.vcf` |
| Q2 | Which of those changes were intended target sites? | `testdata/intended_sites.bed` |
| Q3 | Which nominated off-targets are present, and which are evidenced as absent? | `testdata/nominated_offtargets.bed` + `status` column in the register |
| Q4 | How many present modifications fall in each protein-coding sequence (ceiling of 3)? | register columns `cds_id`, `counts_against_cds` |
| Q5 | How many present modifications count against the monoploid ceiling of 20, and under which imputation rule? | register columns `counts_against_20`, `homeolog_group`, `imputation_rule` |
| Q6 | If cisgenesis: gene-pool origin, endogenous-gene interruption, chimeric protein? | register columns `technique_class`, `gene_pool_ok`, `interrupts_endogenous`, `chimeric_protein` |
| Q7 | Did this allele enter by a new NGT step (restarts verification, added to the ceiling) or by conventional crossing (status retained)? | `testdata/breeding_log.tsv` + register `entry_route` |

## Repository layout

```
ngt-evidence/
  README.md
  LICENSE
  CITATION.cff
  testdata/
    README.md
    sample_metadata.yaml
    intended_sites.bed
    nominated_offtargets.bed
    variants_vs_isogenic_parent.vcf
    breeding_log.tsv
    annex_I_register.tsv      # header-only template (empty register)
```

## The register

`testdata/annex_I_register.tsv` is the empty template. One row = one present or nominated modification.

Column contract (v0.1, stable unless a later schema bump):

| Column | Meaning |
|--------|---------|
| `mod_id` | Stable identifier inside this pack |
| `chrom` `pos` `ref` `alt` | Coordinates versus the isogenic parent assembly |
| `intended` | `yes` / `no` |
| `nominated_ot` | `yes` if the site was on the design-time off-target list |
| `present` | `yes` / `no` / `untested` |
| `evidence_present` | short method tag (`WGS`, `amplicon`, `WGBS`, …) |
| `technique_class` | `SDN1` / `SDN2` / `cisgenesis` / `preexisting` / `unknown` |
| `entry_route` | `transformation` / `crossing` / `unknown` |
| `cds_id` | protein-coding sequence hit, or `.` |
| `counts_against_cds` | `1` / `0` |
| `counts_against_20` | `1` / `0` |
| `homeolog_group` | identifier if homeologues of the same gene are edited together |
| `imputation_rule` | `literal` (each allele counts) or `ST15275_homeolog` (documented Council reading: equivalent homeologues of one gene count as one) |
| `gene_pool_ok` | cisgenesis only |
| `interrupts_endogenous` | cisgenesis / large disruption |
| `chimeric_protein` | cisgenesis |
| `notes` | free text; use for open legal questions |

Rule of thumb encoded in the schema, not yet in code:

- A nominated off-target that is **absent** does not consume the Annex I budget.
- A sequence change that is **present**, intended or not, is a genetic modification for Annex I.
- Re-editing adds new present modifications to the same cumulative ceiling. Crossing Category 1 plants does not restart Art. 6/7 and does not add a new NGT step.

Until Commission / EFSA guidance exists, keep `imputation_rule` explicit. Do not hide a homeologue collapse in a single integer.

## Roadmap

- **v0.1** (this commit): schema + toy inputs + empty register.
- **v0.2**: script that reads the toy VCF + BEDs + breeding log and fills the register, including CDS and ceiling counts.
- **v0.3**: present-versus-nominated off-target module and a chimera / residual-insert flag (conceptual link to Santoro 2025 and Qin 2025; no third-party data).

## Licence and citation

Code and testdata: MIT (see `LICENSE`).

Please cite the technical note (DOI above) and this repository if you reuse the schema.

## Contact

Edouard Tourdot — independent researcher, plant functional genomics and NGT molecular characterisation.

ORCID: [0000-0002-5446-1457](https://orcid.org/0000-0002-5446-1457)
