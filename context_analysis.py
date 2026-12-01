#!/usr/bin/env python3
"""Diagnostic context of published cases and the regional difference in bedside and test-based findings.

Joins the diagnostic-context extraction (context_extract.py) to the case tables.  All estimates compare cases of
the same causative gene (gene fixed effects) and carry 95% percentile intervals from a bootstrap of genes.
Outcomes: log(1 + bedside findings), log(1 + test-based findings), test share (percent; cases with a classified
finding).  Abstract-derived cases and full-text patient summaries are analysed separately.

  regional      region minus EUR: unadjusted; adjusted for report length; for publication year (abstracts); for the
                context set (CONTEXT below); within journal (abstracts; gene and journal fixed effects)
  variables     each context variable: mean per region, region minus EUR, and its association with the two counts
  statements    resource or access constraints stated by the authors, by what they concern; investigations stated
                as not done; genetic testing in a foreign laboratory
  classes       findings per finding class (laboratory, imaging, physiological test, pathology, examination, history)
  expenditure   slope of each outcome on log10 health expenditure per capita of the country of care, unadjusted and
                adjusted for the context set

  python3 context_analysis.py --termclass results/termclass.jsonl --documents results/v5/context/documents.tsv \
      --index results/phenopackets/index.tsv --wb-dir results/v4/worldbank \
      --set abstracts:results/v4/fine2/cases_abs.tsv:results/v5/context/extraction/abs.jsonl.gz:pmid:abs \
      --set full_text:results/v4/fine2/cases_pmcp_map2.tsv:results/v5/context/extraction/pmcp.jsonl.gz:id:pmcp \
      --out results/v5/context/context_analysis
"""
import argparse, collections, csv, gzip, json, re
import numpy as np
from abs_to_cases import parse_age
from healthspend import load_wb, at_year, ALIAS

R = ("EUR", "MENA", "SASIA", "LATAM", "EASIA")
B = 500
TEST = ("laboratory", "imaging", "physiological_test", "pathology")
BED = ("clinical_exam", "symptom_history")
INV = ("blood_or_urine_laboratory", "metabolic_or_enzyme_assay", "brain_mri_or_ct", "other_imaging", "cardiac_tests",
       "neurophysiology", "biopsy_or_histology", "ophthalmological_examination", "hearing_test")
WIDE = {"exome", "genome"}
BASIS_TEST = {"biochemical_or_enzyme", "imaging", "pathology", "neurophysiology"}
# what a stated constraint concerns, from the quoted evidence
Q_INV = re.compile(r"test|assay|analys|sequenc|genetic|imaging|\bMRI\b|\bCT\b|PET|biops|measur|level|screen|laborator|investigat|diagnos|"
                   r"electrophysiol|PCR|enzym|karyotyp|exome|evaluat|assess|stud(?:y|ies)|facilit|equipment|checked|examination", re.I)
Q_TRT = re.compile(r"treat|therap|drug|medicat|transplant|\bERT\b|dose|tablet|formula|acid|inhibitor|blocker|\bGH\b|hemin|hematin|heme|"
                   r"trientine|procure|reimburs|immunoglobulin|IVIG|vaccin|surg|implant", re.I)
# report features entered jointly; each is defined for every document
CONTEXT = ("log2_words", "single_case_report", "case_series_or_cohort", "focus_novel_gene_or_variant", "focus_treatment",
           "treated_disease_specific", "consanguinity_reported", "affected_relatives", "previous_misdiagnosis", "deceased",
           "stage_advanced", "ascertained_by_screening", "clinical_diagnosis_specific", "clinical_diagnosis_based_on_test",
           "exome_or_genome", "specialty_clinical_genetics")
LABEL = {"log2_words": "Report length, $\\log_2$ words", "single_case_report": "Single case report", "case_series_or_cohort": "Case series or cohort",
         "focus_novel_gene_or_variant": "Focus on a novel gene or variant", "focus_treatment": "Focus on treatment",
         "treated_disease_specific": "Disease-specific treatment before report", "consanguinity_reported": "Consanguinity reported",
         "affected_relatives": "Affected relatives mentioned", "previous_misdiagnosis": "Previous misdiagnosis", "deceased": "Deceased",
         "stage_advanced": "Advanced or severe stage", "ascertained_by_screening": "Found by screening or prenatally",
         "clinical_diagnosis_specific": "Specific clinical diagnosis before genetic test", "clinical_diagnosis_based_on_test": "Clinical diagnosis based on a test",
         "exome_or_genome": "Exome or genome sequencing", "specialty_clinical_genetics": "Clinical genetics report",
         "investigation_types": "Investigation types mentioned (0 to 9)", "normal_results": "Normal results reported",
         "examination_none": "No examination finding", "examination_detailed": "Detailed examination", "dysmorphology": "Dysmorphology described",
         "developmental_assessment": "Developmental assessment", "growth_measurements": "Growth measurements",
         "log2_age_onset": "Age at onset, $\\log_2(1+\\text{years})$", "log2_age_report": "Age at diagnosis or report, $\\log_2(1+\\text{years})$",
         "log2_onset_to_diagnosis": "Onset to diagnosis, $\\log_2(1+\\text{years})$",
         "constraint": "Resource or access constraint stated", "constraint_investigation": "\\quad concerning an investigation",
         "constraint_treatment": "\\quad concerning treatment", "test_not_done": "Investigation stated as not done", "foreign_laboratory": "Genetic test in a foreign laboratory"}
DESCRIBE = ("investigation_types", "normal_results", "examination_none", "examination_detailed", "dysmorphology", "developmental_assessment",
            "growth_measurements", "log2_age_onset", "log2_age_report", "log2_onset_to_diagnosis")
STATE = ("constraint", "constraint_investigation", "constraint_treatment", "test_not_done", "foreign_laboratory")


def num(x):
    try: return float(x)
    except (TypeError, ValueError): return None


def features(c, words):
    is_ = lambda k, *v: float(c.get(k) in v)
    st = [(c.get("investigations") or {}).get(k) for k in INV]
    focus = set(c.get("report_focus") or []); basis = set(c.get("basis_of_clinical_diagnosis") or [])
    on, dx, rp = (parse_age(c.get(k))[0] for k in ("age_at_onset", "age_at_genetic_diagnosis", "age_at_report"))
    last = dx if dx is not None else rp
    q = str(c.get("resource_constraint_evidence") or ""); con = c.get("resource_constraint") == "yes"
    qi, qt = bool(Q_INV.search(q)), bool(Q_TRT.search(q))
    return {
        "log2_words": float(np.log2(1 + words)),
        "single_case_report": is_("report_type", "single_case"), "case_series_or_cohort": is_("report_type", "case_series", "cohort_study"),
        "focus_novel_gene_or_variant": float(bool(focus & {"novel_gene", "novel_variant"})), "focus_treatment": float("treatment_or_management" in focus),
        "treated_disease_specific": is_("treatment_before_report", "disease_specific"), "consanguinity_reported": is_("consanguinity", "reported"),
        "affected_relatives": float((num(c.get("affected_relatives")) or 0) > 0), "previous_misdiagnosis": is_("previous_misdiagnosis", "yes"),
        "deceased": is_("deceased", "yes"), "stage_advanced": is_("disease_stage", "advanced_or_severe"),
        "ascertained_by_screening": is_("ascertainment", "newborn_screening", "family_screening", "prenatal_finding"),
        "clinical_diagnosis_specific": is_("clinical_diagnosis_before_genetic_test", "specific_disease"),
        "clinical_diagnosis_based_on_test": float(bool(basis & BASIS_TEST)),
        "exome_or_genome": float(bool(set(c.get("genetic_methods") or []) & WIDE)),
        "specialty_clinical_genetics": float("genetic" in str(c.get("specialty") or "").lower()),
        "investigation_types": float(sum(s in ("abnormal", "normal", "both") for s in st)),
        "normal_results": min(num(c.get("n_normal_results")) or 0.0, 10.0),
        "examination_none": is_("physical_examination", "none"), "examination_detailed": is_("physical_examination", "detailed"),
        "dysmorphology": is_("dysmorphology_described", "yes"), "developmental_assessment": is_("developmental_assessment", "yes"),
        "growth_measurements": is_("growth_measurements", "yes"),
        "log2_age_onset": None if on is None else float(np.log2(1 + on)), "log2_age_report": None if last is None else float(np.log2(1 + last)),
        "log2_onset_to_diagnosis": None if on is None or last is None or last < on else float(np.log2(1 + last - on)),
        "constraint": float(con), "constraint_investigation": float(con and qi and not qt), "constraint_treatment": float(con and qt and not qi),
        "test_not_done": is_("test_not_done", "yes"), "foreign_laboratory": is_("genetic_test_site", "foreign_laboratory"),
    }


class Model:
    """Least squares with gene fixed effects (and optionally a second absorbed factor); bootstrap of genes."""

    def __init__(self, rng): self.rng = rng

    def fit(self, sub, y, xs=(), region=True, absorb=None):
        gene = np.unique([c["gene"] for c in sub], return_inverse=True)[1]
        cols = [[y(c) for c in sub]] + ([[float(c["region"] == r) for c in sub] for r in R[1:]] if region else []) + [[x(c) for c in sub] for x in xs]
        M = np.array(cols, float).T
        # genes that do not contribute: a single case, or (regional contrasts) a single regional group
        keep = np.ones(len(sub), bool)
        by = collections.defaultdict(list)
        for i, g in enumerate(gene): by[g].append(i)
        for g, v in by.items():
            if len(v) < 2 or (region and len({sub[i]["region"] for i in v}) < 2): keep[v] = False
        M, gene = M[keep], np.unique(gene[keep], return_inverse=True)[1]
        second = None if absorb is None else np.unique([absorb(c) for c, k in zip(sub, keep) if k], return_inverse=True)[1]

        def demean(M, idx):
            n = np.bincount(idx)
            return M - np.column_stack([np.bincount(idx, weights=M[:, k]) / n for k in range(M.shape[1])])[idx]
        for _ in range(30 if second is not None else 1):
            M = demean(M, gene)
            if second is not None: M = demean(M, second)
        rows = collections.defaultdict(list)
        for i, g in enumerate(gene): rows[g].append(i)
        rows = [np.array(v) for v in rows.values()]
        ols = lambda ii: np.linalg.lstsq(M[ii, 1:], M[ii, 0], rcond=None)[0]
        beta = ols(np.arange(len(M)))
        bs = np.array([ols(np.concatenate([rows[j] for j in self.rng.integers(0, len(rows), len(rows))])) for _ in range(B)])
        lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
        names = (list(R[1:]) if region else []) + [f"x{j}" for j in range(len(xs))]
        return {"cases": int(len(M)), "genes": len(rows), "coef": {n: [float(beta[k]), float(lo[k]), float(hi[k])] for k, n in enumerate(names)}}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--termclass", required=True); ap.add_argument("--documents", required=True); ap.add_argument("--index", required=True)
    ap.add_argument("--wb-dir", required=True); ap.add_argument("--set", action="append", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args(); csv.field_size_limit(10 ** 9); m = Model(np.random.default_rng(7))
    tc = {x["id"]: x["class"] for x in map(json.loads, open(a.termclass)) if x.get("class")}
    docs = {(r["set"], r["id"]): r for r in csv.DictReader(open(a.documents), delimiter="\t")}
    care = {r["id"]: r["place_of_care"] for r in csv.DictReader(open(a.index), delimiter="\t")}
    names, wb = load_wb(a.wb_dir)
    rep = {}
    for spec in a.set:
        name, cases_f, ctx_f, idcol, dset = spec.split(":")
        ctx = {}
        for l in gzip.open(ctx_f, "rt"):
            d = json.loads(l)
            if d.get("ok") and isinstance(d.get("result"), dict): ctx[str(d["id"])] = d["result"]
        C = []
        for r in csv.DictReader(open(cases_f), delimiter="\t"):
            doc = docs.get((dset, r[idcol]))
            if r["region"] not in R or not r["gene"] or ";" in r["gene"] or r[idcol] not in ctx or not doc: continue
            k = collections.Counter(tc.get(t) for t in set(r["terms"].split(";")) if t.startswith("HP:"))
            t, b = sum(k[x] for x in TEST), sum(k[x] for x in BED)
            year = int(doc["year"]) if doc["year"].isdigit() else None
            c = care.get(r["id"], ""); iso = names.get(ALIAS.get(c, c)); e = at_year(wb["health_exp_pc"].get(iso), year or 2015) if iso else None
            C.append({"gene": r["gene"], "region": r["region"], "lb": np.log1p(b), "lt": np.log1p(t), "share": 100 * t / (t + b) if t + b else None,
                      "k": k, "x": features(ctx[r[idcol]], int(doc["words"])), "year": year, "journal": doc["journal"].lower() or None,
                      "exp": float(np.log10(e)) if e and e > 0 else None})
        S = {"cases": len(C), "by_region": {r: sum(c["region"] == r for c in C) for r in R}}
        X = lambda vs: [lambda c, v=v: c["x"][v] for v in vs]
        out = lambda o, sub=C: [c for c in sub if c[o] is not None]
        # regional differences under successive adjustments
        S["regional"] = {}
        steps = [("unadjusted", C, [], None), ("report length", C, X(["log2_words"]), None), ("context set", C, X(CONTEXT), None)]
        Y = [c for c in C if c["year"] is not None]; J = [c for c in C if c["journal"]]
        if len(Y) > 0.9 * len(C): steps += [("publication year", Y, [lambda c: c["year"] - 2010], None), ("2015 or later", [c for c in Y if c["year"] >= 2015], [], None)]
        if len(J) > 0.9 * len(C): steps.append(("within journal", J, [], lambda c: c["journal"]))
        for lab, sub, xs, ab in steps:
            S["regional"][lab] = {o: m.fit(out(o, sub), lambda c, o=o: c[o], xs, absorb=ab) for o in ("lb", "lt", "share")}
        # context variables
        S["variables"] = {}
        for v in CONTEXT + DESCRIBE + STATE:
            sub = [c for c in C if c["x"][v] is not None]
            if len(sub) < 300: continue
            S["variables"][v] = {"known": len(sub), "mean": {r: float(np.mean([c["x"][v] for c in sub if c["region"] == r])) for r in R},
                                 "region": m.fit(sub, lambda c: c["x"][v]),
                                 "on_lb": m.fit(sub, lambda c: c["lb"], X([v]))["coef"]["x0"], "on_lt": m.fit(sub, lambda c: c["lt"], X([v]))["coef"]["x0"]}
        # finding classes
        S["classes"] = {cl: m.fit(C, lambda c, cl=cl: np.log1p(c["k"][cl])) for cl in TEST + BED}
        # expenditure
        E = [c for c in C if c["exp"] is not None]
        S["expenditure"] = {"cases": len(E)}
        for o in ("lb", "lt", "share"):
            sub = out(o, E); xe = [lambda c: c["exp"]]
            S["expenditure"][o] = {"unadjusted": m.fit(sub, lambda c, o=o: c[o], xe, region=False)["coef"]["x0"],
                                   "context set": m.fit(sub, lambda c, o=o: c[o], xe + X(CONTEXT), region=False)["coef"]["x0"]}
        rep[name] = S
        print(name, S["cases"], S["by_region"], flush=True)
    json.dump(rep, open(a.out + ".json", "w"), indent=1)

    # LaTeX rows for the supplementary tables
    f3 = lambda c, d=2: f"${c[0]:+.{d}f}$" + ("$^{*}$" if c[1] > 0 or c[2] < 0 else "")
    with open(a.out + "_tables.tex", "w") as f:
        for name, S in rep.items():
            f.write(f"% {name}: regional differences\n")
            for lab, res in S["regional"].items():
                for o, ol in (("lb", "Bedside"), ("lt", "Test-based"), ("share", "Test share")):
                    f.write(f"{lab} & {ol} & {res[o]['cases']:,} & " + " & ".join(f3(res[o]["coef"][r], 1 if o == "share" else 2) for r in R[1:]) + " \\\\\n")
            f.write(f"% {name}: variables\n")
            for v, x in S["variables"].items():
                pct = v not in ("log2_words", "investigation_types", "normal_results") and not v.startswith("log2_")
                sc = 100 if pct else 1
                f.write(f"{LABEL[v]} & {x['known']:,} & {sc * x['mean']['EUR']:.{0 if pct else 2}f} & " +
                        " & ".join(f3([sc * z for z in x["region"]["coef"][r]], 0 if pct else 2) for r in R[1:]) + f" & {f3(x['on_lb'])} & {f3(x['on_lt'])} \\\\\n")
            f.write(f"% {name}: classes\n")
            for cl, res in S["classes"].items(): f.write(f"{cl} & " + " & ".join(f3(res["coef"][r]) for r in R[1:]) + " \\\\\n")
            f.write(f"% {name}: expenditure {json.dumps(S['expenditure'])}\n")


if __name__ == "__main__":
    main()
