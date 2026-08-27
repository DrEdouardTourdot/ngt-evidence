# testdata (v0.1)

Synthetic Arabidopsis-like toy event. Coordinates are invented. Do not treat them as a published line.

| File | Role |
|------|------|
| `sample_metadata.yaml` | Species, ploidy, parent, verification context |
| `intended_sites.bed` | Design-time on-targets |
| `nominated_offtargets.bed` | Design-time off-target list (presence still untested in v0.1) |
| `variants_vs_isogenic_parent.vcf` | Minimal VCF of present alleles versus the stated parent |
| `breeding_log.tsv` | How each generation was produced |
| `annex_I_register.tsv` | Empty register template (header only) |

The VCF contains three present alleles so that v0.2 has something to count:

- two intended SDN-1 SNVs in different CDS
- one present off-target SNV that was on the nominated list

Absence of the second nominated off-target is *not* yet evidenced in these files. That gap is deliberate: the register must be able to record `present=untested`.
