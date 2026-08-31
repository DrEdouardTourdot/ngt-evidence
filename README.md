# ngt-evidence

Reusable evidence pack for **Category 1 NGT molecular characterisation** under Regulation (EU) 2026/1388.

The technical note explains *what* must be demonstrated:

> Tourdot, E. (2026). *Proving Category 1 NGT: the molecular characterisation burden under Regulation (EU) 2026/1388*. Zenodo. https://doi.org/10.5281/zenodo.22007934

This repository turns that argument into **tables**. From a variant call against an isogenic parent plus a breeding log, it assembles the register that documents Annex I compliance for an Art. 6 / Art. 7 verification request.

Status: **v0.5**. Schema aligned on the adopted Annex I text (points 1(a), 1(b), 2(a)(i–iii), 3). Formal column contract in `spec/register_schema.json`. Toy inputs are a hexaploid wheat MLO pack. No production caller. No public event coordinates.

## Deliverable scope

The filled register is a **structured evidentiary input** for the molecular characterisation section of an Article 6 or Article 7 verification request. Generating the table does not replace the scientific and legal narrative of the dossier:

- Establishing causal attribution (`NGT` versus `somaclonal`) requires experimental comparison with the isogenic parent and, where used, a regenerant control.
- Choosing between alternative qualification routes (Annex I point 1 versus point 2(a)(ii), technical note §3.9) and defending an imputation rule (`literal` versus `ST15275_homeolog`) remain drafting tasks. They are not automatable.

The empty schema is public so a team can reuse the container internally. A filled register, with justified `annex_I_basis` and `imputation_rule` values, is the dossier product and stays private. The schema is not the advantage; the judgement written into those two columns, and the ability to defend it before an authority, is.

## What this is

- A structured **modification register** mapped to Annex I (ceilings of 20 per monoploid genome and 3 per protein-coding sequence under point 1; cisgenesis conditions under point 2; present off-targets).
- Distinct columns for the laboratory technique (`technique_class`) and the Annex I qualification (`annex_I_basis`). The Regulation does not assign the choice when an event can sit under either point 1 or point 2 (technical note §3.9).
- A place to record **how** each modification entered the genome (targeted mutagenesis / cisgenesis versus conventional crossing). Recital 21 and Art. 3(13) treat those routes differently.
- Toy data only. Nothing here is a real event, a detection method, or an EFSA risk assessment.

## What this is not

- Not an NGT detection pipeline (EURL mandate).
- Not a substitute for EFSA GMO Panel guidance. Statement 7618 (2022) and opinion 7621 remain qualitative. Scientific opinion 8894 (2024) later endorsed the biological plausibility of the Annex I numerical thresholds; it did not convert those thresholds into EFSA-defined risk criteria, and it supplies no sequencing-depth or variant-calling standard for Annex I counting.
- Not legal advice. Counting rules that the Regulation leaves open (homeologous edits, complex NHEJ outcomes, alternative qualification of templated alleles) are flagged, not closed.
- Not a reanalysis of a published cultivar.

## Annex I questions this pack is built to answer

| ID | Question the dossier has to close | Artefact |
|----|-----------------------------------|----------|
| Q0 | Which present alleles were introduced by the NGT step, not by tissue culture? | `regenerant_control.vcf` + register `attribution` |
| Q1 | Which sequence changes are *present* in the submitted plant versus the isogenic parent? | `variants_vs_isogenic_parent.vcf` |
| Q2 | Which of those changes were intended target sites? | `intended_sites.bed` |
| Q3 | Which nominated off-targets are present, absent with evidence, or untested? | `nominated_offtargets.bed` + `assayed_sites.tsv` + `evidence_method` / `evidence_ref` |
| Q4 | How many present point-1 modifications fall in each protein-coding sequence (ceiling of 3), after the intron / regulatory exemption? | `annex_I_basis`, `feature_class`, `cds_id`, `counts_against_cds` |
| Q5 | How many present modifications count against the monoploid ceiling of 20, and under which imputation rule? | `counts_against_20`, `homeolog_group`, `imputation_rule` |
| Q6 | If cisgenesis: which limb of point 2(a), gene-pool origin, endogenous-gene interruption, chimeric protein? | `annex_I_basis` (`2a(i)` / `2a(ii)` / `2a(iii)`), `gene_pool_ok`, `interrupts_endogenous`, `chimeric_protein` |
| Q7 | Did this allele enter by a new NGT step (restarts verification, added to the ceiling) or by conventional crossing (status retained)? | `breeding_log.tsv` + register `entry_route` |
| Q8 | Is a residual insert or regenerant chimera documented? | `event_flags.yaml` + register `residual_insert`, `chimerism` |
| Q9 | Is a complex NHEJ outcome one modification or two? | `repair_event_id` (per-row sum versus unique-event sum) |

## Repository layout

```
ngt-evidence/
  README.md
  LICENSE
  CITATION.cff
  spec/
    register_schema.json
  scripts/
    fill_register.py
  testdata/
    README.md
    wheat_mlo_trihomeolog/
      sample_metadata.yaml
      event_flags.yaml
      intended_sites.bed
      nominated_offtargets.bed
      assayed_sites.tsv
      variants_vs_isogenic_parent.vcf
      regenerant_control.vcf
      breeding_log.tsv
      annex_I_register.tsv
      README.md
```

Run the filler (Python 3, no extra packages):

```bash
python3 scripts/fill_register.py --pack testdata/wheat_mlo_trihomeolog
```

Default `--imputation-rule literal`. The alternative `ST15275_homeolog` (Council document ST 15275/23 ADD 4) is accepted as a flag and must be justified; it is not inferred. The script checks that `REGISTER_COLUMNS` matches `spec/register_schema.json`.

Toy result under `literal` (see `testdata/wheat_mlo_trihomeolog/README.md` for the row-level walk-through):

| present | of which NGT | somaclonal | unassigned | absent | untested | sum against the 20 (rows) | unique repair events in budget |
|---------|--------------|------------|------------|--------|----------|---------------------------|--------------------------------|
| 8 | 6 | 1 (`SOM.TC.1`) | 1 (`UNK.PRIV.1`) | 1 | 1 | 6 | 5 |

`INT.MLO-B.del` and `INT.MLO-B.ins` share `repair_event_id=EVT.MLO-B`. Only `present=yes` **and** `attribution=NGT` consume the Annex I budget.

## The register

Column contract: `spec/register_schema.json`. Summary:

| Column | Meaning |
|--------|---------|
| `mod_id` | Stable identifier inside this pack |
| `chrom` `pos` `ref` `alt` | Coordinates versus the isogenic parent assembly |
| `variant_class` | `SNV` / `substitution` / `insertion` / `deletion` / `complex_indel` / `inversion` / `translocation` |
| `nt_change_length` | Nucleotides substituted, inserted, deleted, or inverted. Point 1(a) caps substitution and insertion at 20 nt; point 1(b) does not cap deletions |
| `feature_class` | `exon` / `intron` / `regulatory` / `intergenic` / `UTR`. Point 1 exempts introns and regulatory sequences from the ceiling of three |
| `annex_I_basis` | `1a` / `1b` / `2a(i)` / `2a(ii)` / `2a(iii)`. Legal qualification, distinct from `technique_class` |
| `repair_event_id` | Shared by rows that are one NHEJ outcome (technical note §3.4) |
| `intended` | `yes` / `no` |
| `nominated_ot` | `yes` if the site was on the design-time off-target list |
| `present` | `yes` / `no` / `untested` |
| `zygosity` | VCF `GT`. Council document ST 15275/23 ADD 4: zygosity is indifferent to the count |
| `evidence_method` | How `present` was established (`toy_VCF`, `WGS`, `targeted_amplicon`, `none`, …) |
| `evidence_ref` | Accession, file, or report section. A nominated site shown absent needs its own proof |
| `attribution` | `NGT` / `somaclonal` / `preexisting` / `unassigned` / `.` |
| `attribution_evidence` | `intended_site` / `nominated_ot_present` / `regenerant_VCF` / `private_to_event` |
| `technique_class` | `SDN1` / `SDN2` / `SDN3` / `cisgenesis` / `preexisting` / `unknown`. Laboratory route, not the Annex I limb |
| `entry_route` | `transformation` / `crossing` / `unknown` |
| `cds_id` | protein-coding sequence hit, or `.` |
| `counts_against_cds` | `1` / `0`. Set only when `annex_I_basis` is `1a` or `1b` **and** `feature_class=exon` |
| `counts_against_20` | `1` / `0`. Points 1 and 2 both count under point 3 |
| `homeolog_group` | identifier if homeologues of the same gene are edited together |
| `imputation_rule` | `literal` (default, conservative) or `ST15275_homeolog` (Council document ST 15275/23 ADD 4; justify case by case) |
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
- `imputation_rule=literal` is the default conservative rule. Do not hide a homeologue collapse in a single integer.

## Public data

v0.5 does not ingest SRA runs or published event VCFs.

A usable public pack would need, for the same plant: (1) variants versus a named isogenic parent, (2) the design-time nominated off-target list, (3) which of those sites were assayed, (4) a breeding log that separates NGT steps from crossing. Almost no paper publishes that quartet. Committing a partial reanalysis would look like a verification file it is not.

If a later version adds a worked example, it belongs under `examples/` with the paper citation and a one-line disclaimer, not under `testdata/`.

## Licence

Code, schema and testdata: MIT (see `LICENSE`).

Please cite the technical note (DOI above) and this repository if you reuse the schema.

## Roadmap

- **v0.1**: schema + toy inputs + empty register.
- **v0.2**: script fills the register under `imputation_rule=literal`, including untested nominated off-targets.
- **v0.3**: three-state off-target field; event-level residual-insert and chimerism flags.
- **v0.4**: `attribution` so a regenerant control can exclude somaclonal alleles from the ceiling.
- **v0.5** (this commit): Annex I columns; `spec/register_schema.json`; hexaploid wheat MLO pack; `literal` declared as the conservative default.
- **Later**: optional `examples/` notebook on a published WGS pair, labelled as reanalysis.

## Contact

Edouard Tourdot — independent researcher, plant functional genomics and NGT molecular characterisation.

ORCID: [0000-0002-5446-1457](https://orcid.org/0000-0002-5446-1457)
