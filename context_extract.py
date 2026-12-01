#!/usr/bin/env python3
"""Extract the diagnostic context of published case descriptions with Qwen (vLLM endpoint).

One request per document (abstract, full text, or patient summary).  The answer records how the patient came to
medical attention and to a molecular diagnosis, what was investigated, and how the case was reported.  The fields
serve tests of why the mix of bedside and test-based findings differs between care settings:

  route         clinical diagnosis before the genetic test, genetic methods, first genetic test, testing site
  ascertainment symptoms, newborn screening, family screening, prenatal or incidental finding
  timing        ages at onset, first evaluation, genetic diagnosis and report; stated delay; earlier misdiagnosis
  stage         disease stage at report, death, treatment before the report
  family        consanguinity, affected relatives, number of patients described
  workup        investigation types performed and whether their results were normal or abnormal; tests stated as
                unavailable or not done; resource constraints
  description   detail of the physical examination, dysmorphology, growth measurements, developmental assessment
  report        report type, focus, clinical specialty, level of care, referral, evaluation abroad

Input lines: {id, kind, title, text[, journal, year]}.  Output lines: {id, kind, ok, result, error}.
Resumable; the API key is read from a file and never printed.

  python3 context_extract.py --docs docs.jsonl --out context.jsonl --key-file KEY --endpoint http://127.0.0.1:8100 --jobs 128
"""
import argparse, json, os, re
from qwen_tasks import post, run_pool, done_keys

PROMPT = """Below is a published description of one or more patients with a genetic (monogenic) disease: {kindtext}.

Record the DIAGNOSTIC CONTEXT of the patient(s) with the genetic diagnosis. Use only what the text states. When the text does not state something, answer "not_stated" (or null for free-text and number fields). Do not guess from the disease name or from general knowledge. If several patients are described, answer for the index patient and, where patients differ, for the majority.

Return one JSON object with exactly these fields:

{
 "report_type": "single_case | family | case_series | cohort_study | review_with_case | other",
 "n_patients_described": <number of patients with the genetic diagnosis described, or null>,
 "report_focus": [any of "novel_gene", "novel_variant", "phenotype_expansion", "diagnostic_challenge", "treatment_or_management", "prenatal_or_screening", "population_or_founder", "typical_presentation", "other"],
 "specialty": "<main clinical specialty of the report, one or two words, e.g. clinical genetics, neurology, paediatrics, endocrinology, ophthalmology, nephrology, or null>",

 "ascertainment": "symptomatic | newborn_screening | family_screening | prenatal_finding | incidental_finding | not_stated",
 "clinical_diagnosis_before_genetic_test": "specific_disease | disease_group | none | not_stated",
 "clinical_diagnosis_evidence": "<quote, max 20 words, or null>",
 "basis_of_clinical_diagnosis": [any of "clinical_features", "biochemical_or_enzyme", "imaging", "pathology", "neurophysiology", "family_history"],
 "genetic_methods": [any of "single_gene_sequencing", "gene_panel", "exome", "genome", "microarray_or_karyotype", "linkage_or_homozygosity_mapping", "targeted_variant_test", "other"],
 "first_genetic_test": "single_gene_sequencing | gene_panel | exome | genome | microarray_or_karyotype | linkage_or_homozygosity_mapping | targeted_variant_test | other | not_stated",
 "genetic_test_site": "local_or_national | foreign_laboratory | commercial_laboratory | not_stated",

 "age_at_onset": "<as stated, or null>",
 "age_at_first_evaluation": "<as stated, or null>",
 "age_at_genetic_diagnosis": "<as stated, or null>",
 "age_at_report": "<age at the last described examination, as stated, or null>",
 "diagnostic_delay": "<time from first symptoms to diagnosis as stated, or null>",
 "previous_misdiagnosis": "yes | no | not_stated",
 "disease_stage": "presymptomatic | early_or_mild | established | advanced_or_severe | not_stated",
 "deceased": "yes | no | not_stated",
 "treatment_before_report": "disease_specific | supportive_only | none | not_stated",

 "consanguinity": "reported | denied | not_stated",
 "affected_relatives": <number of affected relatives mentioned besides the index patient, or null>,

 "investigations": {
   "blood_or_urine_laboratory": "abnormal | normal | both | not_stated",
   "metabolic_or_enzyme_assay": "abnormal | normal | both | not_stated",
   "brain_mri_or_ct": "abnormal | normal | both | not_stated",
   "other_imaging": "abnormal | normal | both | not_stated",
   "cardiac_tests": "abnormal | normal | both | not_stated",
   "neurophysiology": "abnormal | normal | both | not_stated",
   "biopsy_or_histology": "abnormal | normal | both | not_stated",
   "ophthalmological_examination": "abnormal | normal | both | not_stated",
   "hearing_test": "abnormal | normal | both | not_stated"
 },
 "n_normal_results": <number of distinct investigations or examinations explicitly reported as normal or negative>,
 "test_not_done": "yes | no",
 "test_not_done_evidence": "<quote stating that an investigation was unavailable, not performed, declined or not affordable, max 25 words, or null>",
 "resource_constraint": "yes | no",
 "resource_constraint_evidence": "<quote on limited resources, cost, insurance, distance or access to care, max 25 words, or null>",

 "physical_examination": "none | brief | detailed",
 "dysmorphology_described": "yes | no",
 "growth_measurements": "yes | no",
 "developmental_assessment": "yes | no",

 "care_level": "university_or_tertiary_hospital | genetics_clinic | general_hospital | primary_care | not_stated",
 "referred": "yes | no | not_stated",
 "evaluated_abroad": "yes | no | not_stated"
}

Definitions.
- clinical_diagnosis_before_genetic_test: "specific_disease" if a named disease or syndrome was diagnosed or suspected on clinical, biochemical, imaging or pathological grounds before the genetic result (e.g. "clinically diagnosed with Marfan syndrome", "suspected Gaucher disease"); "disease_group" if only a broad category was suspected (e.g. "a mitochondrial disorder", "skeletal dysplasia", "inherited neuropathy"); "none" if the genetic test was done without a clinical diagnosis (e.g. unexplained developmental delay, undiagnosed patient); "not_stated" if the text does not allow a decision.
- first_genetic_test: the first genetic test performed on the patient in the order of the text.
- investigations: "abnormal" if only abnormal results are reported for that type, "normal" if only normal results, "both" if both, "not_stated" if no investigation of that type is mentioned. A finding that requires the investigation (e.g. "cerebellar atrophy", "elevated creatine kinase") means it was performed.
- physical_examination: "detailed" if several examination findings in two or more body systems are described; "brief" if one or a few; "none" if no examination finding is given.
- growth_measurements: "yes" if height, weight, head circumference, percentiles or standard deviations are given.

Output JSON only, no markdown.

{meta}TEXT:
{text}
"""
KIND = {"abstract": "the abstract of the publication", "fulltext": "the full text of the publication",
        "patient_summary": "the summary of one patient taken from the full text of a case report"}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--docs", required=True); ap.add_argument("--out", required=True); ap.add_argument("--key-file", required=True)
    ap.add_argument("--endpoint", default="http://127.0.0.1:8100"); ap.add_argument("--model", default="qwen3.8-27b")
    ap.add_argument("--jobs", type=int, default=128); ap.add_argument("--max-chars", type=int, default=80000)
    a = ap.parse_args()
    key = open(os.path.expanduser(a.key_file)).read().strip()
    docs = [json.loads(l) for l in open(a.docs)]
    done = done_keys(a.out, "id"); todo = [d for d in docs if d["id"] not in done and d.get("text")]
    print(f"context: {len(docs)} documents, {len(todo)} to do", flush=True)

    def fn(d):
        meta = "".join(f"{k}: {d[f]}\n" for k, f in (("Title", "title"), ("Journal", "journal"), ("Year", "year")) if d.get(f))
        p = PROMPT.replace("{kindtext}", KIND[d["kind"]]).replace("{meta}", meta).replace("{text}", d["text"][:a.max_chars])
        txt, err = post(a, key, p, 1500)
        parsed = None
        if txt:
            m = re.search(r"\{.*\}", txt, flags=re.S)
            try: parsed = json.loads(m.group(0)) if m else None
            except Exception: parsed = None  # noqa: BLE001
        return [{"id": d["id"], "kind": d["kind"], "ok": parsed is not None, "result": parsed, "error": err}]
    run_pool(todo, fn, a.out, a.jobs, "context")


if __name__ == "__main__":
    main()
