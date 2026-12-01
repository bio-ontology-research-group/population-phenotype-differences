#!/usr/bin/env python3
"""Fetch the text of publications by PubMed ID for the diagnostic-context extraction (context_extract.py).

Title, journal, year and abstract come from PubMed (E-utilities efetch, batches of 100).  Full text is requested
from the PMC open-access BioC service by PMID; where it is available the body passages are kept, otherwise the
record keeps the abstract.  Each output line: {id, pmid, kind: "fulltext"|"abstract"|"none", title, journal, year,
text}.  Resumable; rate-limited.

  python3 context_fetch.py --pmids pmids.txt --out texts.jsonl
"""
import argparse, json, os, socket, time, urllib.error, urllib.request
import xml.etree.ElementTree as ET

EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&retmode=xml&id="
BIOC = "https://www.ncbi.nlm.nih.gov/research/bionlp/RESTful/pmcoa.cgi/BioC_json/{}/unicode"
SKIP = {"REF", "TABLE", "FIG", "SUPPL", "ACK_FUND", "AUTH_CONT", "COMP_INT", "TITLE", "ABSTRACT", "KEYWORD", "APPENDIX", "ABBR", "REVIEW_INFO"}
_gai = socket.getaddrinfo
socket.getaddrinfo = lambda *x, **k: [r for r in _gai(*x, **k) if r[0] == socket.AF_INET]  # IPv4 only


def get(url):
    for i in range(4):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "context-fetch/1.0"}), timeout=60).read()
        except urllib.error.HTTPError as e:
            if e.code < 500 and e.code != 429: return None
            time.sleep(2 * (i + 1))
        except Exception:  # noqa: BLE001
            time.sleep(2 * (i + 1))
    return None


def pubmed(pmids):
    out = {}; raw = get(EU + ",".join(pmids))
    if not raw: return out
    for art in ET.fromstring(raw).iter("PubmedArticle"):
        pmid = art.findtext(".//MedlineCitation/PMID")
        ab = "\n".join("".join(t.itertext()).strip() for t in art.iter("AbstractText"))
        t = art.find(".//ArticleTitle")
        out[pmid] = {"title": "".join(t.itertext()).strip() if t is not None else "", "journal": art.findtext(".//Journal/Title") or "",
                     "year": art.findtext(".//JournalIssue/PubDate/Year") or (art.findtext(".//JournalIssue/PubDate/MedlineDate") or "")[:4], "abstract": ab}
    return out


def fulltext(pmid):
    raw = get(BIOC.format(pmid))
    if not raw or not raw.lstrip().startswith(b"["): return ""
    try: docs = json.loads(raw)
    except Exception: return ""  # noqa: BLE001
    parts = []
    for coll in docs:
        for doc in coll.get("documents", []):
            for p in doc.get("passages", []):
                if p.get("infons", {}).get("section_type", "") not in SKIP and p.get("text"): parts.append(p["text"].strip())
    return "\n".join(parts)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pmids", required=True); ap.add_argument("--out", required=True); ap.add_argument("--delay", type=float, default=0.35)
    a = ap.parse_args()
    done = {json.loads(l)["pmid"] for l in open(a.out)} if os.path.exists(a.out) else set()
    todo = [p for p in (l.strip() for l in open(a.pmids)) if p and p not in done]
    out = open(a.out, "a")
    for i in range(0, len(todo), 100):
        batch = todo[i:i + 100]; meta = pubmed(batch); time.sleep(a.delay)
        for pmid in batch:
            m = meta.get(pmid, {}); rec = {"id": pmid, "pmid": pmid, "kind": "none", "title": m.get("title", ""), "journal": m.get("journal", ""), "year": m.get("year", ""), "text": ""}
            txt = fulltext(pmid); time.sleep(a.delay)
            if len(txt) > 2000: rec.update(kind="fulltext", text=((m.get("abstract", "") + "\n\n") if m.get("abstract") else "") + txt)
            elif m.get("abstract"): rec.update(kind="abstract", text=m["abstract"])
            out.write(json.dumps(rec) + "\n"); out.flush()
        print(f"{min(i + 100, len(todo))}/{len(todo)}", flush=True)
    print("finished", flush=True)


if __name__ == "__main__":
    main()
