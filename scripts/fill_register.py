#!/usr/bin/env python3
"""Fill the Annex I modification register from toy molecular inputs.

v0.4 of ngt-evidence. Standard library only.

Annex I counts genetic modifications *introduced by NGTs* (chapeau).
A present allele therefore has an attribution, not only a presence flag:

  NGT          present and attributed to the nuclease / cisgenesis step
  somaclonal   present also in the tissue-culture regenerant control
  preexisting  present in the isogenic parent (should not reach this VCF)
  unassigned   present, neither intended/nominated nor shared with regenerant

Only present == yes AND attribution == NGT consume the Annex I budget.

Toy attribution rule (explicit, not a legal test):
  1. intended site            -> NGT
  2. allele in --regenerant   -> somaclonal
  3. nominated off-target     -> NGT
  4. otherwise                -> unassigned

A private-to-event allele is not automatically an off-target. The regenerant
excludes what it shares. It does not prove that every leftover is NGT-induced.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path


REGISTER_COLUMNS = [
    "mod_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "intended",
    "nominated_ot",
    "present",
    "evidence_present",
    "evidence_absent",
    "attribution",
    "attribution_evidence",
    "technique_class",
    "entry_route",
    "cds_id",
    "counts_against_cds",
    "counts_against_20",
    "homeolog_group",
    "imputation_rule",
    "gene_pool_ok",
    "interrupts_endogenous",
    "chimeric_protein",
    "residual_insert",
    "chimerism",
    "notes",
]


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Populate testdata/annex_I_register.tsv from toy inputs."
    )
    p.add_argument("--vcf", type=Path, required=True)
    p.add_argument("--intended", type=Path, required=True, help="Intended sites BED")
    p.add_argument("--offtargets", type=Path, required=True, help="Nominated OT BED")
    p.add_argument(
        "--assayed",
        type=Path,
        required=True,
        help="Nominated sites assayed for presence/absence (TSV)",
    )
    p.add_argument(
        "--regenerant",
        type=Path,
        required=True,
        help="Variants seen in a no-nuclease tissue-culture regenerant (VCF)",
    )
    p.add_argument("--breeding", type=Path, required=True)
    p.add_argument("--metadata", type=Path, required=True)
    p.add_argument("--flags", type=Path, required=True, help="Event-level flags YAML")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument(
        "--imputation-rule",
        default="literal",
        choices=("literal", "ST15275_homeolog"),
        help="Written into every row. Default: each NGT allele counts.",
    )
    return p.parse_args()


def read_flat_yaml(path: Path) -> dict[str, str]:
    meta: dict[str, str] = {}
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or ":" not in line:
            continue
        key, value = line.split(":", 1)
        meta[key.strip()] = value.strip().strip('"')
    return meta


def read_bed(path: Path) -> list[dict]:
    rows = []
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            raise ValueError(f"{path}: need at least chrom/start/end: {raw!r}")
        rows.append(
            {
                "chrom": parts[0],
                "start": int(parts[1]),
                "end": int(parts[2]),
                "name": parts[3] if len(parts) > 3 else ".",
            }
        )
    return rows


def read_assayed(path: Path) -> list[dict]:
    with path.open(newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    out = []
    for row in rows:
        missing = [k for k in ("chrom", "start", "end", "name", "method", "call") if k not in row]
        if missing:
            raise ValueError(f"{path}: missing columns {missing}")
        rec = {
            "chrom": row["chrom"],
            "start": int(row["start"]),
            "end": int(row["end"]),
            "name": row["name"],
            "method": row["method"],
            "call": row["call"].strip().lower(),
        }
        if rec["call"] not in {"absent", "present"}:
            raise ValueError(f"{path}: call must be absent or present, got {row['call']!r}")
        out.append(rec)
    return out


def point_in_intervals(chrom: str, pos_1based: int, intervals: list[dict]) -> dict | None:
    for iv in intervals:
        if iv["chrom"] == chrom and iv["start"] < pos_1based <= iv["end"]:
            return iv
    return None


def interval_match(iv: dict, assayed: list[dict]) -> dict | None:
    for rec in assayed:
        if (
            rec["chrom"] == iv["chrom"]
            and rec["start"] == iv["start"]
            and rec["end"] == iv["end"]
        ):
            return rec
    return None


def parse_vcf_info(info: str) -> dict[str, str]:
    out: dict[str, str] = {}
    if info == ".":
        return out
    for token in info.split(";"):
        if not token:
            continue
        if "=" in token:
            k, v = token.split("=", 1)
            out[k] = v
        else:
            out[token] = "true"
    return out


def read_vcf_records(path: Path) -> list[dict]:
    records = []
    for raw in path.read_text().splitlines():
        if not raw or raw.startswith("#"):
            continue
        parts = raw.split("\t")
        if len(parts) < 8:
            raise ValueError(f"{path}: malformed VCF line: {raw!r}")
        info = parse_vcf_info(parts[7])
        records.append(
            {
                "chrom": parts[0],
                "pos": int(parts[1]),
                "id": parts[2],
                "ref": parts[3],
                "alt": parts[4],
                "info": info,
            }
        )
    return records


def allele_key(rec: dict) -> tuple[str, int, str, str]:
    return rec["chrom"], rec["pos"], rec["ref"], rec["alt"]


def read_breeding_log(path: Path) -> list[dict]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def infer_entry_from_breeding(log: list[dict]) -> tuple[str, str]:
    ngt_steps = [row for row in log if row.get("ngt_step", "").lower() == "yes"]
    if not ngt_steps:
        return "unknown", "unknown"
    last = ngt_steps[-1]
    method = last.get("method", "")
    if "SDN1" in method:
        technique = "SDN1"
    elif "SDN2" in method:
        technique = "SDN2"
    elif "cisgen" in method.lower():
        technique = "cisgenesis"
    else:
        technique = "unknown"
    if method.startswith("transformation"):
        route = "transformation"
    elif method.startswith("crossing"):
        route = "crossing"
    else:
        route = "unknown"
    return technique, route


def empty_row() -> dict[str, str]:
    return {col: "." for col in REGISTER_COLUMNS}


def counts_for(present: str, attribution: str, cds_id: str) -> tuple[str, str]:
    """Budget only for present alleles attributed to the NGT step."""
    if present == "yes" and attribution == "NGT":
        against_20 = "1"
        against_cds = "1" if cds_id not in (".", "") else "0"
    else:
        against_20 = "0"
        against_cds = "0"
    return against_cds, against_20


def apply_event_flags(row: dict, flags: dict[str, str]) -> None:
    row["residual_insert"] = flags.get("residual_insert", ".")
    row["chimerism"] = flags.get("chimerism", ".")


def attribute_present(
    intended_flag: str,
    nominated_flag: str,
    in_regenerant: bool,
) -> tuple[str, str, str]:
    """Return attribution, evidence tag, note fragment."""
    if intended_flag == "yes":
        return "NGT", "intended_site", "present intended allele; attributed to NGT"
    if in_regenerant:
        return (
            "somaclonal",
            "regenerant_VCF",
            "present in no-nuclease regenerant; excluded from Annex I budget",
        )
    if nominated_flag == "yes":
        return (
            "NGT",
            "nominated_ot_present",
            "present nominated off-target; attributed to NGT; consumes Annex I budget",
        )
    return (
        "unassigned",
        "private_to_event",
        "present only in the event, not intended/nominated; not attributed; does not consume budget",
    )


def build_rows(
    vcf: list[dict],
    intended: list[dict],
    offtargets: list[dict],
    assayed: list[dict],
    regenerant_keys: set[tuple[str, int, str, str]],
    technique: str,
    route: str,
    imputation_rule: str,
    flags: dict[str, str],
) -> list[dict]:
    rows: list[dict] = []
    seen_ot_keys: set[tuple[str, int]] = set()

    for rec in vcf:
        hit_int = point_in_intervals(rec["chrom"], rec["pos"], intended)
        hit_ot = point_in_intervals(rec["chrom"], rec["pos"], offtargets)
        if hit_ot:
            seen_ot_keys.add((hit_ot["chrom"], hit_ot["start"]))

        intended_flag = "yes" if hit_int or "INTENDED" in rec["info"] else "no"
        nominated_flag = "yes" if hit_ot or "NOMINATED_OT" in rec["info"] else "no"
        cds_id = rec["info"].get("CDS", ".")
        if cds_id == "true":
            cds_id = "."

        present = "yes"
        in_regenerant = allele_key(rec) in regenerant_keys
        attribution, attr_ev, attr_note = attribute_present(
            intended_flag, nominated_flag, in_regenerant
        )
        against_cds, against_20 = counts_for(present, attribution, cds_id)

        row = empty_row()
        row.update(
            {
                "mod_id": rec["id"] if rec["id"] != "." else f"{rec['chrom']}:{rec['pos']}",
                "chrom": rec["chrom"],
                "pos": str(rec["pos"]),
                "ref": rec["ref"],
                "alt": rec["alt"],
                "intended": intended_flag,
                "nominated_ot": nominated_flag,
                "present": present,
                "evidence_present": "toy_VCF",
                "evidence_absent": ".",
                "attribution": attribution,
                "attribution_evidence": attr_ev,
                "technique_class": technique,
                "entry_route": route,
                "cds_id": cds_id,
                "counts_against_cds": against_cds,
                "counts_against_20": against_20,
                "homeolog_group": ".",
                "imputation_rule": imputation_rule,
                "gene_pool_ok": ".",
                "interrupts_endogenous": "no",
                "chimeric_protein": "no",
                "notes": attr_note,
            }
        )
        apply_event_flags(row, flags)
        rows.append(row)

    for iv in offtargets:
        key = (iv["chrom"], iv["start"])
        if key in seen_ot_keys:
            continue

        assay = interval_match(iv, assayed)
        pos = iv["end"]
        row = empty_row()

        if assay and assay["call"] == "absent":
            present = "no"
            evidence_absent = assay["method"]
            notes = (
                "nominated off-target assayed and absent; "
                "does not consume the Annex I budget"
            )
        elif assay and assay["call"] == "present":
            present = "untested"
            evidence_absent = "."
            notes = (
                "assayed_sites says present but no VCF record; "
                "left untested rather than inventing REF/ALT"
            )
        else:
            present = "untested"
            evidence_absent = "."
            notes = (
                "nominated off-target with no assay and no variant call; "
                "does not consume the Annex I budget until presence is shown"
            )

        attribution = "."
        against_cds, against_20 = counts_for(present, "NGT", ".")
        row.update(
            {
                "mod_id": iv["name"],
                "chrom": iv["chrom"],
                "pos": str(pos),
                "ref": ".",
                "alt": ".",
                "intended": "no",
                "nominated_ot": "yes",
                "present": present,
                "evidence_present": "none",
                "evidence_absent": evidence_absent,
                "attribution": attribution,
                "attribution_evidence": ".",
                "technique_class": technique,
                "entry_route": route,
                "cds_id": ".",
                "counts_against_cds": against_cds,
                "counts_against_20": against_20,
                "homeolog_group": ".",
                "imputation_rule": imputation_rule,
                "gene_pool_ok": ".",
                "interrupts_endogenous": ".",
                "chimeric_protein": ".",
                "notes": notes,
            }
        )
        apply_event_flags(row, flags)
        rows.append(row)

    return rows


def write_register(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=REGISTER_COLUMNS,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, ".") for k in REGISTER_COLUMNS})


def summarise(rows: list[dict]) -> str:
    n = len(rows)
    n_present = sum(1 for r in rows if r["present"] == "yes")
    n_absent = sum(1 for r in rows if r["present"] == "no")
    n_untested = sum(1 for r in rows if r["present"] == "untested")
    n_ngt = sum(1 for r in rows if r["attribution"] == "NGT")
    n_soma = sum(1 for r in rows if r["attribution"] == "somaclonal")
    n_unassigned = sum(1 for r in rows if r["attribution"] == "unassigned")
    n_ot_present = sum(
        1 for r in rows if r["nominated_ot"] == "yes" and r["present"] == "yes"
    )
    budget_20 = sum(int(r["counts_against_20"]) for r in rows)
    budget_cds = sum(int(r["counts_against_cds"]) for r in rows)
    return (
        f"rows={n} present={n_present} absent={n_absent} untested={n_untested} "
        f"attribution_NGT={n_ngt} somaclonal={n_soma} unassigned={n_unassigned} "
        f"present_nominated_ot={n_ot_present} "
        f"sum(counts_against_20)={budget_20} "
        f"sum(counts_against_cds)={budget_cds}"
    )


def main() -> int:
    args = parse_args()
    meta = read_flat_yaml(args.metadata)
    flags = read_flat_yaml(args.flags)
    vcf = read_vcf_records(args.vcf)
    intended = read_bed(args.intended)
    offtargets = read_bed(args.offtargets)
    assayed = read_assayed(args.assayed)
    regenerant = read_vcf_records(args.regenerant)
    regenerant_keys = {allele_key(r) for r in regenerant}
    breeding = read_breeding_log(args.breeding)
    technique, route = infer_entry_from_breeding(breeding)

    rows = build_rows(
        vcf=vcf,
        intended=intended,
        offtargets=offtargets,
        assayed=assayed,
        regenerant_keys=regenerant_keys,
        technique=technique,
        route=route,
        imputation_rule=args.imputation_rule,
        flags=flags,
    )
    write_register(args.out, rows)

    sample = meta.get("sample_id", "?")
    print(f"sample={sample} technique={technique} entry_route={route}", file=sys.stderr)
    print(
        "residual_insert={0} chimerism={1} regenerant_alleles={2}".format(
            flags.get("residual_insert", "."),
            flags.get("chimerism", "."),
            len(regenerant_keys),
        ),
        file=sys.stderr,
    )
    print(summarise(rows), file=sys.stderr)
    print(f"wrote {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
