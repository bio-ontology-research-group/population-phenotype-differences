#!/usr/bin/env python3
"""Diagnostic context of published cases and the regional difference in bedside and test-based findings.

Joins the diagnostic-context extraction (context_extract.py) to the case tables and, among cases of the same
causative gene (gene fixed effects, bootstrap of genes), reports for each context variable X:

  region_on_x    difference of X between each regional group and EUR
  x_on_findings  association of X with the number of bedside and test-based findings, adjusted for region
  mediation      regional difference in bedside and test-based findings and in test share before and after
                 adjustment for X, and after adjustment for all context variables jointly

Abstract-derived and full-text-derived cases are analysed separately (--set NAME:cases.tsv:context.jsonl[:idcol]).

  python3 context_analysis.py --termclass results/termclass.jsonl \
      --set abstracts:results/v4/fine2/cases_abs.tsv:results/v5/context/abs.jsonl:pmid \
      --set patient_summaries:results/v4/fine2/cases_pmcp_map2.tsv:results/v5/context/pmcp.jsonl:id \
      --out results/v5/context/context_analysis
"""
import argparse, collections, csv, json
import numpy as np
from clinician_validation import grp
from abs_to_cases import parse_age

R = ("EUR", "EASIA", "MENA", "SASIA", "LATAM")
B = 500
INV = ("blood_or_urine_laboratory", "metabolic_or_enzyme_assay", "brain_mri_or_ct", "other_imaging", "cardiac_tests",
       "neurophysiology", "biopsy_or_histology", "ophthalmological_examination", "hearing_test")
WIDE = {"exome", "genome"}
NARROW = {"single_gene_sequencing", "targeted_variant_test"}


def num(x):
    try: return float(x)
    except (TypeError, ValueError): return None


def features(c):
    """Context variables of one document; None where the document does not state the item."""
    eq = lambda k, *v: None if c.get(k) in (None, "not_stated") else float(c.get(k) in v)
    yn = lambda k: float(c.get(k) == "yes")
    inv = c.get("investigations") or {}
    st = [inv.get(k) for k in INV]
    first = c.get("first_genetic_test"); meth = set(c.get("genetic_methods") or [])
    on, ev, dx, rp = (parse_age(c.get(k))[0] for k in ("age_at_onset", "age_at_first_evaluation", "age_at_genetic_diagnosis", "age_at_report"))
    last = dx if dx is not None else rp
    f = {
        "clinical_diagnosis_specific": eq("clinical_diagnosis_before_genetic_test", "specific_disease"),
        "clinical_diagnosis_none": eq("clinical_diagnosis_before_genetic_test", "none"),
        "first_test_exome_or_genome": None if first in (None, "not_stated") else float(first in WIDE),
        "first_test_single_gene": None if first in (None, "not_stated") else float(first in NARROW),
        "any_exome_or_genome": float(bool(meth & WIDE)) if meth else None,
        "ascertained_by_symptoms": eq("ascertainment", "symptomatic"),
        "single_case_report": float(c.get("report_type") == "single_case"),
        "cohort_or_series": float(c.get("report_type") in ("case_series", "cohort_study")),
        "focus_novel_variant_or_gene": float(bool(set(c.get("report_focus") or []) & {"novel_gene", "novel_variant"})),
        "focus_treatment": float("treatment_or_management" in (c.get("report_focus") or [])),
        "previous_misdiagnosis": yn("previous_misdiagnosis"),
        "stage_advanced": eq("disease_stage", "advanced_or_severe"),
        "deceased": yn("deceased"),
        "treated_disease_specific": float(c.get("treatment_before_report") == "disease_specific"),
        "consanguinity_reported": float(c.get("consanguinity") == "reported"),
        "affected_relatives": float((num(c.get("affected_relatives")) or 0) > 0),
        "investigation_types_mentioned": float(sum(s in ("abnormal", "normal", "both") for s in st)),
        "investigation_types_normal": float(sum(s in ("normal", "both") for s in st)),
        "normal_results_reported": min(num(c.get("n_normal_results")) or 0.0, 10.0),
        "test_stated_not_done": yn("test_not_done"),
        "resource_constraint": yn("resource_constraint"),
        "examination_detailed": float(c.get("physical_examination") == "detailed"),
        "examination_none": float(c.get("physical_examination") == "none"),
        "dysmorphology_described": yn("dysmorphology_described"),
        "growth_measurements": yn("growth_measurements"),
        "developmental_assessment": yn("developmental_assessment"),
        "specialty_clinical_genetics": float("genetic" in str(c.get("specialty") or "").lower()),
        "tertiary_hospital": eq("care_level", "university_or_tertiary_hospital"),
        "referred": yn("referred"),
        "log2_age_at_onset": None if on is None else float(np.log2(1 + on)),
        "log2_age_at_diagnosis_or_report": None if last is None else float(np.log2(1 + last)),
        "log2_years_onset_to_diagnosis": None if on is None or last is None or last < on else float(np.log2(1 + last - on)),
    }
    return f


def fe(sub, y, xs, rng):
    """Gene fixed effects; region dummies against EUR plus covariates xs; percentile intervals from a gene bootstrap."""
    by = collections.defaultdict(list)
    for i, c in enumerate(sub): by[c["gene"]].append(i)
    genes = [g for g, v in by.items() if len({sub[i]["region"] for i in v}) > 1]
    if len(genes) < 20: return None
    blocks = []
    for g in genes:
        Y = np.array([y(sub[i]) for i in by[g]], float)
        X = np.array([[float(sub[i]["region"] == r) for r in R[1:]] + [x(sub[i]) for x in xs] for i in by[g]], float)
        blocks.append((Y - Y.mean(), X - X.mean(0)))
    fit = lambda bl: np.linalg.lstsq(np.vstack([b[1] for b in bl]), np.concatenate([b[0] for b in bl]), rcond=None)[0]
    beta = fit(blocks); bs = np.array([fit([blocks[j] for j in rng.integers(0, len(blocks), len(blocks))]) for _ in range(B)])
    lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
    names = list(R[1:]) + [f"x{j}" for j in range(len(xs))]
    return {"cases": sum(len(by[g]) for g in genes), "genes": len(genes),
            "coef": {n: {"est": float(beta[k]), "ci": [float(lo[k]), float(hi[k])]} for k, n in enumerate(names)}}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--termclass", required=True); ap.add_argument("--set", action="append", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args(); rng = np.random.default_rng(7); csv.field_size_limit(10 ** 9)
    tc = {x["id"]: x["class"] for x in map(json.loads, open(a.termclass)) if x.get("class")}
    rep, rows_out = {}, []
    for spec in a.set:
        name, cases_f, ctx_f, idcol = (spec.split(":") + ["pmid"])[:4]
        ctx = {}
        for f in ctx_f.split(","):
            for l in open(f):
                d = json.loads(l)
                if d.get("ok") and isinstance(d.get("result"), dict): ctx[str(d["id"])] = features(d["result"])
        cases = []
        for r in csv.DictReader(open(cases_f), delimiter="\t"):
            if r["region"] not in R or not r["gene"] or ";" in r["gene"] or r[idcol] not in ctx: continue
            g = [grp(tc.get(t)) for t in set(r["terms"].split(";")) if t.startswith("HP:")]
            t, b = g.count("test"), g.count("bed")
            cases.append({"gene": r["gene"], "region": r["region"], "t": t, "b": b, "share": 100 * t / (t + b) if t + b else None, "x": ctx[r[idcol]]})
        S = {"cases": len(cases), "by_region": dict(collections.Counter(c["region"] for c in cases)), "variables": {}}
        names = list(next(iter(ctx.values())))
        base = {o: fe(cases, lambda c, o=o: c[o], [], rng) for o in ("b", "t")}
        sh = [c for c in cases if c["share"] is not None]; base["share"] = fe(sh, lambda c: c["share"], [], rng)
        S["regional_difference"] = base
        for v in names:
            sub = [c for c in cases if c["x"][v] is not None]
            if len(sub) < 300: continue
            X = [lambda c, v=v: c["x"][v]]
            res = {"known": len(sub), "mean_by_region": {r: float(np.mean([c["x"][v] for c in sub if c["region"] == r] or [np.nan])) for r in R},
                   "region_on_x": fe(sub, lambda c, v=v: c["x"][v], [], rng)}
            for o in ("b", "t"):
                u, adj = fe(sub, lambda c, o=o: c[o], [], rng), fe(sub, lambda c, o=o: c[o], X, rng)
                res[o] = None if not u or not adj else {"x_on_findings": adj["coef"]["x0"], "region_unadjusted": {r: u["coef"][r] for r in R[1:]},
                                                        "region_adjusted": {r: adj["coef"][r] for r in R[1:]}}
            S["variables"][v] = res
            for r in R[1:]:
                if not res["region_on_x"] or not res["b"]: continue
                rx = res["region_on_x"]["coef"][r]; xb, xt = res["b"]["x_on_findings"], res["t"]["x_on_findings"]
                rows_out.append({"set": name, "variable": v, "known": len(sub), "region": r, "mean_EUR": res["mean_by_region"]["EUR"], "mean_region": res["mean_by_region"][r],
                                 "region_minus_EUR": rx["est"], "lo": rx["ci"][0], "hi": rx["ci"][1],
                                 "x_on_bedside": xb["est"], "xb_lo": xb["ci"][0], "xb_hi": xb["ci"][1], "x_on_test": xt["est"], "xt_lo": xt["ci"][0], "xt_hi": xt["ci"][1],
                                 "bedside_diff_unadjusted": res["b"]["region_unadjusted"][r]["est"], "bedside_diff_adjusted": res["b"]["region_adjusted"][r]["est"]})
        # joint adjustment: variables stated for every document (no missing values)
        full = [v for v in names if all(c["x"][v] is not None for c in cases)]
        X = [lambda c, v=v: c["x"][v] for v in full]
        S["joint"] = {"variables": full}
        for o, sub in (("b", cases), ("t", cases), ("share", sh)):
            adj = fe(sub, lambda c, o=o: c[o], X, rng)
            S["joint"][o] = None if not adj else {"region_adjusted": {r: adj["coef"][r] for r in R[1:]},
                                                  "x": {v: adj["coef"][f"x{j}"] for j, v in enumerate(full)}}
        rep[name] = S
        print(name, S["cases"], S["by_region"], flush=True)
    json.dump(rep, open(a.out + ".json", "w"), indent=1)
    if rows_out:
        with open(a.out + ".csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows_out[0])); w.writeheader(); w.writerows(rows_out)


if __name__ == "__main__":
    main()
