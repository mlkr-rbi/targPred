"""Assign Fig. 4A colour groups from EFO ancestry (OLS4 API, EFO ontology).
Groups as in Results 2.3: cancer MONDO:0004992, immune MONDO:0005046, asthma MONDO:0004979,
metabolic MONDO:0005066, psychiatric MONDO:0002025, else Other. Asthma is checked before immune.
Obsolete terms are followed to their replacement (OLS "term replaced by").
Fig. 4A, step 4 (after generate_fig4a.R); needs internet access to OLS4.
Usage: cd <project_dir> && python3 src/analysis/figure4_scripts/figure4a/efo_groups_all.py
       -> data/analysis/figure4/figure4a/outputs/fig4a_all_top30_efo_groups.tsv"""
import sys, json, time, urllib.parse, urllib.request, csv
D = "data/analysis/figure4/figure4a/outputs"
GROUPS = [("Asthma", "MONDO:0004979"), ("Cancer", "MONDO:0004992"), ("Metabolic", "MONDO:0005066"),
          ("Psychiatric", "MONDO:0002025"), ("Immune", "MONDO:0005046")]
def iri(cur):
    p, n = cur.split(":")
    base = "http://purl.obolibrary.org/obo/" if p in ("MONDO", "HP", "GO") else "http://www.ebi.ac.uk/efo/"
    return base + f"{p}_{n}"
def get(url):
    for _ in range(3):
        try:
            with urllib.request.urlopen(url, timeout=60) as r: return json.load(r)
        except Exception as e: err = e; time.sleep(2)
    raise err
def resolve(cur, seen=()):
    """Follow 'term replaced by' for obsolete EFO terms; returns (current id, label, replaced chain)."""
    t = get(f"https://www.ebi.ac.uk/ols4/api/ontologies/efo/terms?obo_id={cur}")["_embedded"]["terms"][0]
    rep = t.get("term_replaced_by")
    if t.get("is_obsolete") and rep and cur not in seen:
        rep = rep[0] if isinstance(rep, list) else rep
        nid = rep.rsplit("/", 1)[-1].replace("_", ":")
        return resolve(nid, seen + (cur,))
    return cur, t["label"], list(seen)
def ancestors(cur):
    enc = urllib.parse.quote(urllib.parse.quote(iri(cur), safe=""), safe="")
    url = f"https://www.ebi.ac.uk/ols4/api/ontologies/efo/terms/{enc}/hierarchicalAncestors?size=1000"
    out = {}
    while url:
        d = get(url)
        for t in d.get("_embedded", {}).get("terms", []): out[t["obo_id"]] = t["label"]
        url = d.get("_links", {}).get("next", {}).get("href")
    return out
rows = list(csv.DictReader(open(f"{D}/fig4a_all_top30.tsv"), delimiter="\t"))
w = csv.writer(open(f"{D}/fig4a_all_top30_efo_groups.tsv", "w"), delimiter="\t")
w.writerow(["MAPPED_TRAIT", "EFO_ID", "current_group", "group_source", "efo_groups_matched", "efo_group", "agrees", "current_id", "current_label", "top_level_ancestors"])
for r in rows:
    cid, lab, chain = resolve(r["EFO_ID"])
    anc = ancestors(cid); anc[cid] = lab
    hit = [g for g, c in GROUPS if c in anc]
    eg = hit[0] if hit else "Other"
    keyl = sorted(v for k, v in anc.items() if k.startswith(("MONDO", "EFO")) and k != cid)
    w.writerow([r["MAPPED_TRAIT"], r["EFO_ID"], r["group"], r["group_source"], ";".join(hit), eg, eg == r["group"], cid, lab, "; ".join(keyl)])
    print(f'{r["MAPPED_TRAIT"]:42s} {r["group"]:12s} -> {eg:12s} {";".join(hit):25s} {cid if chain else ""} {lab if chain else ""}')
