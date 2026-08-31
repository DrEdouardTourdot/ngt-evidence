# testdata (v0.4)

Synthetic Arabidopsis-like toy event. Coordinates are invented. Do not treat them as a published line.

| File | Role |
|------|------|
| `sample_metadata.yaml` | Species, ploidy, parent, verification context |
| `intended_sites.bed` | Design-time on-targets |
| `nominated_offtargets.bed` | Design-time off-target list (3 sites) |
| `assayed_sites.tsv` | Which nominated sites were actually tested |
| `event_flags.yaml` | Residual insert and regenerant chimerism (event-level) |
| `variants_vs_isogenic_parent.vcf` | Alleles present versus the stated parent (NGT + noise) |
| `regenerant_control.vcf` | Alleles seen in a no-nuclease tissue-culture regenerant |
| `breeding_log.tsv` | How each generation was produced |
| `annex_I_register.tsv` | Register filled by `scripts/fill_register.py` |

Present alleles in the event VCF:

- two intended SDN-1 SNVs (`INT.EDS1`, `INT.RPS2`) → `attribution=NGT`
- one present nominated off-target (`OT.EDS1.mm2`) → `attribution=NGT`
- one allele shared with the regenerant (`SOM.TC.1`) → `attribution=somaclonal`, budget 0
- one private unassigned SNV (`UNK.PRIV.1`) → `attribution=unassigned`, budget 0

The other two nominated sites stay as in v0.3:

- `OT.RPS2.mm3` is in `assayed_sites.tsv` with `call=absent` (amplicon) so `present=no`, budget 0
- `OT.UNT.mm4` is nominated only so `present=untested`, budget 0

Event flags on every row: `residual_insert=no` (toy junction PCR), `chimerism=untested`. Those flags are not Annex I counts. A residual insert that changes sequence would have to appear as a VCF record to consume the ceiling.

No public event coordinates are included. See the main README.
