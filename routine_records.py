#!/usr/bin/env python3
"""Routine clinical records against published cases: finding classes and causative-gene rank.

Routine clinical exome records (PAVS Saudi and US cohorts, source-reported solved diagnosis) are compared with
published cases (Phenopacket Store, PMC-Patients, PubMed abstracts, PAVS Saudi literature).

  composition   per group: test-based and bedside findings per case, cases without a test-based finding, test share
  matched       routine records minus published cases of the same causative gene; gene strata weighted by the
                number of routine records, intervals from a bootstrap of genes
  rank          saved annotation-free ranks (recovery_main.py) of routine queries by number of test-based findings,
                and a linear model of log2 rank on log2(1 + test-based) and log2(1 + bedside) with a gene bootstrap

  python3 routine_records.py --pavs-status combined_normalized-gpt4oss.tsv --cases results/cases_pavs.tsv \
      --cases results/v4/fine2/cases_store.tsv --cases results/v4/fine2/cases_pmcp_map2.tsv \
      --cases results/v4/fine2/cases_abs.tsv --termclass results/termclass.jsonl \
      --ranks results/v4/recovery/recovery_MENA_recovery_percase.csv --out results/v5/routine_records/routine_records
"""
import argparse, collections, csv, json
from pathlib import Path
import numpy as np
from clinician_validation import grp

B = 2000


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pavs-status", required=True); ap.add_argument("--cases", action="append", required=True)
    ap.add_argument("--termclass", required=True); ap.add_argument("--ranks", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args(); rng = np.random.default_rng(11); csv.field_size_limit(10 ** 9)
    tc = {}
    for x in map(json.loads, open(a.termclass)):
        if x.get("class"): tc[x["id"]] = x["class"]
    status = {r["pavs_id"]: r["result_status"] for r in csv.DictReader(open(a.pavs_status), delimiter="\t")}
    rank = {r["id"]: float(r["rank"]) for r in csv.DictReader(open(a.ranks))}
    cases = []
    for f in a.cases:
        for r in csv.DictReader(open(f), delimiter="\t"):
            if not r["gene"] or ";" in r["gene"]: continue
            g = [grp(tc.get(t)) for t in set(r["terms"].split(";")) if t.startswith("HP:")]
            t, b = g.count("test"), g.count("bed"); c = r["corpus"]
            if c in ("pavs_clin", "pavs_us"):
                if status.get(r["id"]) != "Solved": continue
                group = "Saudi routine clinical" if c == "pavs_clin" else "US routine clinical"
            elif c == "pavs_lit": group = "Saudi literature (PAVS)"
            else: group = "Published, " + (r["region"] if r["region"] in ("EUR", "MENA") else "other regions")
            cases.append({"id": r["id"], "gene": r["gene"], "group": group, "published": c not in ("pavs_clin", "pavs_us"),
                          "t": t, "b": b, "n": len(g), "zero": float(t == 0), "share": 100 * t / (t + b) if t + b else 0.0,
                          "rank": rank.get(r["id"])})
    out = Path(a.out); out.parent.mkdir(parents=True, exist_ok=True); rep = {}
    M = ("t", "b", "zero", "share")

    # composition
    order = ["Saudi routine clinical", "US routine clinical", "Saudi literature (PAVS)", "Published, MENA", "Published, EUR", "Published, other regions"]
    comp = []
    for G in order:
        v = [c for c in cases if c["group"] == G]
        comp.append({"group": G, "cases": len(v), "genes": len({c["gene"] for c in v}), "test_based_per_case": np.mean([c["t"] for c in v]),
                     "bedside_per_case": np.mean([c["b"] for c in v]), "no_test_based_pct": 100 * np.mean([c["zero"] for c in v]),
                     "no_classified_pct": 100 * np.mean([c["t"] + c["b"] == 0 for c in v]), "test_share_mean": np.mean([c["share"] for c in v]),
                     "test_share_pooled": 100 * sum(c["t"] for c in v) / max(1, sum(c["t"] + c["b"] for c in v))})
    rep["composition"] = comp

    # gene-matched contrasts: routine minus reference, weighted by routine records per gene
    def matched(A, R):
        ga, gr = collections.defaultdict(list), collections.defaultdict(list)
        for c in cases:
            if c["group"] == A: ga[c["gene"]].append(c)
            elif R(c): gr[c["gene"]].append(c)
        genes = sorted(set(ga) & set(gr))
        if not genes: return None
        w = np.array([len(ga[g]) for g in genes], float)
        d = {m: np.array([np.mean([c[m] for c in ga[g]]) - np.mean([c[m] for c in gr[g]]) for g in genes]) for m in M}
        lv = {m: (np.array([np.mean([c[m] for c in ga[g]]) for g in genes]), np.array([np.mean([c[m] for c in gr[g]]) for g in genes])) for m in M}
        idx = rng.integers(0, len(genes), (B, len(genes))); res = {"genes": len(genes), "routine_records": int(w.sum()), "reference_cases": sum(len(gr[g]) for g in genes)}
        for m in M:
            bs = (d[m][idx] * w[idx]).sum(1) / w[idx].sum(1)
            res[m] = {"routine": float((lv[m][0] * w).sum() / w.sum()), "reference": float((lv[m][1] * w).sum() / w.sum()),
                      "diff": float((d[m] * w).sum() / w.sum()), "ci": [float(x) for x in np.percentile(bs, [2.5, 97.5])]}
        return res
    rep["matched"] = {}
    for A in ("Saudi routine clinical", "US routine clinical"):
        for name, R in (("all published cases", lambda c: c["published"]), ("Saudi literature (PAVS)", lambda c: c["group"] == "Saudi literature (PAVS)"),
                        ("Published, MENA", lambda c: c["group"] == "Published, MENA"), ("Published, EUR", lambda c: c["group"] == "Published, EUR")):
            rep["matched"][f"{A} vs {name}"] = matched(A, R)

    # rank of routine queries by number of test-based findings
    def summ(v):
        r = np.array([c["rank"] for c in v])
        return {"queries": len(v), "median_rank": float(np.median(r)), "top1_pct": 100 * float(np.mean(r <= 1)), "top10_pct": 100 * float(np.mean(r <= 10)),
                "test_based": float(np.mean([c["t"] for c in v])), "bedside": float(np.mean([c["b"] for c in v])), "findings": float(np.mean([c["n"] for c in v]))}

    def model(v):
        genes = sorted({c["gene"] for c in v}); gi = {g: i for i, g in enumerate(genes)}
        y = np.log2([c["rank"] for c in v]); X = np.column_stack([np.ones(len(v)), np.log2([1 + c["t"] for c in v]), np.log2([1 + c["b"] for c in v])])
        beta = np.linalg.lstsq(X, y, rcond=None)[0]; by = collections.defaultdict(list)
        for i, c in enumerate(v): by[gi[c["gene"]]].append(i)
        bs = []
        for _ in range(B):
            ii = np.concatenate([by[g] for g in rng.integers(0, len(genes), len(genes))]); bs.append(np.linalg.lstsq(X[ii], y[ii], rcond=None)[0])
        ci = np.percentile(np.array(bs), [2.5, 97.5], axis=0); dd = np.array(bs)[:, 1] - np.array(bs)[:, 2]
        f = lambda j: {"log2_rank_per_doubling": float(beta[j]), "ci": [float(ci[0][j]), float(ci[1][j])], "rank_factor": float(2 ** beta[j]), "rank_factor_ci": [float(2 ** ci[0][j]), float(2 ** ci[1][j])]}
        return {"queries": len(v), "genes": len(genes), "test_based": f(1), "bedside": f(2),
                "test_minus_bedside": {"diff": float(beta[1] - beta[2]), "ci": [float(x) for x in np.percentile(dd, [2.5, 97.5])]}}
    rep["rank"] = {}
    for A in ("Saudi routine clinical", "US routine clinical", "Saudi literature (PAVS)", "Published, MENA", "Published, EUR"):
        v = [c for c in cases if c["group"] == A and c["rank"] is not None]
        if not v: continue
        rep["rank"][A] = {"all": summ(v), "by_test_based": {k: summ(s) for k, s in (("0", [c for c in v if c["t"] == 0]), ("1", [c for c in v if c["t"] == 1]),
                          ("2+", [c for c in v if c["t"] >= 2])) if s}, "model": model(v)}
    with open(str(out) + "_composition.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(comp[0])); w.writeheader(); w.writerows(comp)
    json.dump(rep, open(str(out) + ".json", "w"), indent=1); print(json.dumps(rep, indent=1))


if __name__ == "__main__":
    main()
