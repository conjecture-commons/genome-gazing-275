"""Collect assembly accessions for the carrier phyla from NCBI Datasets."""
import json, sys, time, urllib.request, urllib.parse

OUT = "{D}/in/accessions.tsv"
TAXA = ["Myxococcota", "Spirochaetota", "Fibrobacterota"]
BASE = "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/taxon/{}/dataset_report"

def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "research-client"})
    for attempt in range(5):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)
        except Exception as exc:
            if attempt == 4:
                raise
            time.sleep(4 * (attempt + 1))

rows, seen = [], set()
for taxon in TAXA:
    token, n = None, 0
    while True:
        q = {"page_size": "1000", "filters.assembly_version": "current"}
        if token:
            q["page_token"] = token
        url = BASE.format(urllib.parse.quote(taxon)) + "?" + urllib.parse.urlencode(q)
        d = get(url)
        for r in d.get("reports", []):
            acc = r.get("accession", "")
            if not acc or acc in seen:
                continue
            seen.add(acc)
            ai = r.get("assembly_info", {}) or {}
            ck = r.get("checkm_info", {}) or {}
            org = (r.get("organism", {}) or {}).get("organismName", "")
            rows.append("\t".join([
                acc, taxon, org.replace("\t", " "),
                ai.get("assembly_level", ""),
                str(ck.get("completeness", "")),
                str(ck.get("contamination", "")),
                str((r.get("assembly_stats", {}) or {}).get("total_sequence_length", "")),
            ]))
            n += 1
        token = d.get("next_page_token")
        if not token:
            break
        time.sleep(0.25)
    print(f"{taxon}: {n}", flush=True)

with open(OUT, "w") as fh:
    fh.write("accession\tphylum\torganism\tlevel\tcompleteness\tcontamination\tlength\n")
    fh.write("\n".join(rows) + "\n")
print("TOTAL", len(rows), "->", OUT)
