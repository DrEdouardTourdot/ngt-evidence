# testdata/wheat_mlo_trihomeolog (v0.5)

Synthetic hexaploid bread-wheat event modelled on the Council MLO example (document ST 15275/23 ADD 4). Coordinates are invented. Do not treat them as a published line. No BAM or FASTQ is bundled.

This pack is the only testdata. A diploid Arabidopsis toy does not instantiate homeologue imputation, which is the contested counting rule the schema exists to record.

| File | Role |
|------|------|
| `sample_metadata.yaml` | Species, ploidy, parent, verification context |
| `intended_sites.bed` | Three TaMLO homeologues + one inversion |
| `nominated_offtargets.bed` | Three design-time off-target sites |
| `assayed_sites.tsv` | Which nominated sites were actually tested, with `evidence_ref` |
| `event_flags.yaml` | Residual insert and regenerant chimerism (event-level) |
| `variants_vs_isogenic_parent.vcf` | Alleles present versus the stated parent (NGT + noise) |
| `regenerant_control.vcf` | Alleles seen in a no-nuclease tissue-culture regenerant |
| `breeding_log.tsv` | How each generation was produced |
| `annex_I_register.tsv` | Register filled by `scripts/fill_register.py` |

## Scenarios instantiated

1. Joint edit of three homeologues (TaMLO-A1 / B1 / D1), `homeolog_group=TaMLO`.
2. Complex NHEJ on the B genome: deletion + insertion at the same DSB, shared `repair_event_id=EVT.MLO-B` (technical note §3.4).
3. Nominated off-target assayed absent (`OT.MLO.absent`, targeted amplicon) — consumes 0. Proof lives in `evidence_method` + `evidence_ref`.
4. Nominated off-target confirmed present in an intron (`OT.MLO.intron`) — counts against the 20, exempt from the three-per-CDS ceiling.
5. Somaclonal allele shared with the regenerant (`SOM.TC.1`) — documented, budget 0.
6. Private unassigned SNV (`UNK.PRIV.1`) — regenerant does not prove leftovers are NGT-induced, budget 0.
7. Nominated site never assayed (`OT.UNT.mm4`) — `present=untested`, budget 0.
8. Endogenous inversion (`INT.INV-2A`) — `technique_class=cisgenesis`, `annex_I_basis=2a(iii)`. No CDS ceiling. Counts against the 20.

## Counting under `--imputation-rule literal` (default, conservative)

| CDS | `counts_against_cds` | Note |
|-----|----------------------|------|
| TraesCS5A02G273000 | 1 | MLO-A exon deletion |
| TraesCS4B02G302700 | 2 | MLO-B del + ins (two rows, one repair event) |
| TraesCS4D02G298100 | 1 | MLO-D insertion |
| TraesCS5B02G890100 | 0 | intron exemption of point 1 |

Against the 20 (per-row): MLO-A + MLO-B.del + MLO-B.ins + MLO-D + inversion + intron OT = **6**. Unique `repair_event_id` in budget = **5**.

Under `--imputation-rule ST15275_homeolog` the TaMLO group collapses to one unit against the 20; inversion + intron OT remain. That reading must be justified from Council document ST 15275/23 ADD 4 and is not the default. The script collapses every row that shares `homeolog_group`, which is coarser than "functionally equivalent knock-outs".

Event flags on every row: `residual_insert=no`, `chimerism=untested`.
