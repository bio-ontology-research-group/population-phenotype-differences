# Independent review of phenotype extraction from 20 rare disease case reports

Version 1.0.0. Licence: CC BY 4.0 for the annotations (see "Licence" for quoted text).

## What this is

Two reviewers (Paul N. Schofield, code `PNS`, https://orcid.org/0000-0002-5111-7263, University of
Cambridge; Marwa Abdelhakim, code `MA`, https://orcid.org/0000-0001-6816-2119, King Abdullah University
of Science and Technology) independently read the
abstract and the full text of 20 published case reports of Mendelian disorders and recorded, for the
patients with the named causative gene:

- every phenotypic finding, with the supporting phrase, whether it was present or explicitly absent,
  its Human Phenotype Ontology (HPO) class, and how the finding was established in that report
  (history, examination, laboratory, imaging, physiological test, pathology, mixed, unclear);
- each patient or group of patients, with diagnosis, causal gene, variant, allelic state, stated
  ancestry and country of care;
- explicit frequency statements (reviewer `MA` only);
- whether the document was complete.

The dataset also contains the output of the automated extraction and HPO mapping procedure of the
accompanying study for the same 40 documents, so that the published agreement figures can be
recomputed. It can serve as a small reference set for phenotype extraction, HPO normalisation and
inter-annotator agreement.

## How it was made

- Sample: 20 publications drawn at random within six regional groups (EUR 4, MENA 4, East Asia 4,
  Latin America 4, South Asia 2, sub-Saharan Africa 2; `prepare_human_review.py`, seed 20261031)
  from publications with both a PubMed abstract and an open-access PubMed Central full text.
- Presentation: abstract and full text as 40 separate documents in random order with neutral
  identifiers (D001 to D040). Model output and regional group were withheld. Geography that is
  stated in the text remained visible.
- Instructions given to the reviewers: `protocol.txt` (verbatim).
- The reviewers worked independently. Disagreements were not adjudicated; this is two parallel
  references, not a consensus.
- For document D038 (an abstract) reviewer `MA` recorded no finding and reviewer `PNS` one finding
  without an HPO class. Reviewer `PNS` returned no frequency or document-assessment sheet.
- Reviewer `PNS` pre-populated the sheets for all 40 documents with Claude Opus 5.5 (Anthropic) and then
  checked every entry against the document, correcting, deleting and adding findings.
- Reviewer `MA` extracted the findings of 27 documents manually, started from findings pre-populated
  by the OpenAI model `gpt-6.1-sol` (accessed through Codex, 2026-11-22) for the other 13 (D003, D005,
  D010, D011, D018, D023, D025, D026, D027, D032, D033, D034, D035), and used the same model to check
  HPO mappings.
- Version history: reviewer `MA` corrected the document identifier of 19 findings (D038 to D004)
  on 2026-11-26; this dataset contains the corrected sheet. In addition, ten findings of reviewer
  `MA` that carried the identifier of an adjacent document were assigned to the document that
  contains their source phrase (sheet rows 693, 704, 712 and 717 from D011 to D010; rows 726 to 728
  and 738 to 740 from D006, D007 and D008 to D005); the reviewer confirmed the corrections on
  2026-11-29.
- HPO release: 2026-01-08 (`http://purl.obolibrary.org/obo/hp/releases/2026-01-08/hp.obo`).

## Files

All tables are UTF-8, tab-separated, one header row, empty string for missing values.
`datapackage.json` (Frictionless Data Package) gives every column with type, description, allowed
values, keys and a SHA-256 checksum per file.

| File | Rows | Content |
|---|---|---|
| `documents.tsv` | 40 | Document key: PMID, PMCID, DOI, title, licence, target gene, regional group |
| `findings.tsv` | 1,788 | Findings recorded by the reviewers |
| `patients.tsv` | 90 | Patients and aggregates recorded by the reviewers |
| `frequencies.tsv` | 91 | Frequency statements (reviewer MA) |
| `document_assessments.tsv` | 40 | Completeness of each document (reviewer MA) |
| `workflow_findings.tsv` | 614 | Automated extraction and HPO mapping for the same documents |
| `finding_classes.tsv` | 758 | Finding class assigned to each HPO class in the study |
| `protocol.txt` | | Reviewer instructions |
| `datapackage.json` | | Machine-readable description of all tables |

`document_id` links every table to `documents.tsv`. Publications are identified by PMID
(`https://pubmed.ncbi.nlm.nih.gov/<pmid>`), PMCID and DOI; HPO classes by CURIE (`HP:0001250`,
resolving to `http://purl.obolibrary.org/obo/HP_0001250`); genes by HGNC symbol.

## Raw and normalised values

Reviewer entries are kept as entered in the columns ending in `_as_entered`. The columns `hpo_id`,
`hpo_label`, `status` and `observation_basis` are normalised:

- cells listing several HPO identifiers give one row per identifier (same `row` number);
- identifiers are resolved in the HPO release above (alternative identifiers replaced by the primary
  one; `hpo_id` is empty if the identifier is not in that release, which affects 45 rows);
- a basis cell with several values becomes that value if the others are "unclear", otherwise `mixed`.

Free-text columns of `patients.tsv` and `frequencies.tsv` are as entered, with line breaks removed.

## Reproducing the agreement figures

The scripts are in the code repository
(https://github.com/bio-ontology-research-group/population-phenotype-differences):
`clinician_review_normalize.py`, `clinician_validation.py`, `clinician_validation_patients.py`,
`clinician_agreement.py`, and `build_review_dataset.py`, which wrote this dataset. Summary outputs
are in `results/v5/clinician_validation/` of the repository.

## Licence

The annotations and tables are released under CC BY 4.0. The source documents are not included.
Phrases quoted from them (`source_phrase`, `source_locator`, evidence columns) remain under the
licence of the publication given in `documents.tsv` (CC BY, CC BY-NC, CC BY-NC-SA or CC BY-NC-ND) and
are attributed by PMID and DOI.

## Citation

Please cite the accompanying article and this dataset (DOI assigned by Zenodo on deposit).
