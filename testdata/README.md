# testdata (v0.5)

One pack:

```
testdata/wheat_mlo_trihomeolog/
```

Hexaploid bread wheat, three TaMLO homeologues, the Council counting example (document ST 15275/23 ADD 4). See that folder's README.

There is no Arabidopsis pack. A diploid instantiates none of the contested Annex I counting rules.

Conventional filenames inside a pack (what `--pack` expects):

| File | Role |
|------|------|
| `sample_metadata.yaml` | Species, ploidy, parent |
| `intended_sites.bed` | Design-time on-targets |
| `nominated_offtargets.bed` | Design-time off-target list |
| `assayed_sites.tsv` | Which nominated sites were tested |
| `event_flags.yaml` | Residual insert / chimerism |
| `variants_vs_isogenic_parent.vcf` | Alleles versus the isogenic parent |
| `regenerant_control.vcf` | No-nuclease tissue-culture control |
| `breeding_log.tsv` | NGT step versus crossing |
| `annex_I_register.tsv` | Filled register |

```bash
python3 scripts/fill_register.py --pack testdata/wheat_mlo_trihomeolog
```
