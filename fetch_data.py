import json
import time
from datetime import datetime
from pathlib import Path

import pandas as pd
import requests

STRING_API = "https://string-db.org/api/json"
UNIPROT_API = "https://rest.uniprot.org/uniprotkb/search"

# 8 species from Task 1
TARGET_SPECIES = {
    "human": "9606",
    "mouse": "10090",
    "rat": "10116",
    "bovine": "9913",
    "chicken": "9031",
    "frog": "8355",
    "zebrafish": "7955",
    "fly": "7227",
}


def fetch_json(url, params):
    time.sleep(1.0)  # Wait 1 second between requests
    res = requests.get(url, params=params, timeout=30)
    res.raise_for_status()
    return res.json()


def retrieve_ppi_string(target_protein):
    params = {
        "identifiers": target_protein,
        "species": 9606,
        "required_score": 700,
        "limit": 300,
        "caller_identity": "secb3103_allisya",
    }
    data = fetch_json(f"{STRING_API}/interaction_partners", params)
    df = pd.DataFrame(data)
    if df.empty:
        return df

    df = df[df["score"] >= 0.7].copy()
    # Keep STRING order when scores tie
    df["orig_order"] = range(len(df))
    df = df.sort_values(["score", "orig_order"], ascending=[False, True]).drop(columns=["orig_order"])
    return df.reset_index(drop=True)


def get_uniprot_family(gene_name):
    tax_filter = " OR ".join(f"taxonomy_id:{tid}" for tid in TARGET_SPECIES.values())
    query = f"(gene_exact:{gene_name}) AND (reviewed:true) AND ({tax_filter})"
    params = {
        "query": query,
        "format": "json",
        "size": 100,
        "fields": "accession,organism_id,gene_primary,sequence",
    }
    try:
        data = fetch_json(UNIPROT_API, params)
    except Exception:
        return None

    id_to_sp = {v: k for k, v in TARGET_SPECIES.items()}
    family = {}

    for entry in data.get("results", []):
        tax_id = str(entry.get("organism", {}).get("taxonId", ""))
        sp_name = id_to_sp.get(tax_id)
        if not sp_name or sp_name in family:
            continue

        gene_names = set()
        for g in entry.get("genes", []):
            if "geneName" in g and "value" in g["geneName"]:
                gene_names.add(g["geneName"]["value"].upper())
            for syn in g.get("synonyms", []):
                if "value" in syn:
                    gene_names.add(syn["value"].upper())

        if gene_name.upper() not in gene_names:
            continue

        acc = entry.get("primaryAccession", "")
        seq = entry.get("sequence", {}).get("value", "").strip().upper()
        if acc and seq:
            family[sp_name] = {"accession": acc, "seq": seq}

    # Reviewed entry in at least 3 species + human sequence <= 1000 residues
    if len(family) < 3:
        return None
    if "human" not in family or len(family["human"]["seq"]) > 1000:
        return None

    return family


def retrieve_network_21(proteins):
    params = {
        "identifiers": "%0d".join(proteins),
        "species": 9606,
        "required_score": 700,
        "caller_identity": "secb3103_allisya",
    }
    data = fetch_json(f"{STRING_API}/network", params)
    df = pd.DataFrame(data)
    if df.empty:
        return df
    return df[df["score"] >= 0.7].reset_index(drop=True)


def get_cached_or_fetch_data(seed_protein="CASP3", cache_dir="cache_casp3", force_refresh=False):
    folder = Path(cache_dir)
    cache_file = folder / "casp3_bundle.json"

    if cache_file.exists() and not force_refresh:
        with open(cache_file, "r", encoding="utf-8") as f:
            saved = json.load(f)
        saved["partners_df"] = pd.DataFrame(saved["partners_rows"])
        saved["net_df"] = pd.DataFrame(saved["net_rows"])
        return saved

    folder.mkdir(parents=True, exist_ok=True)
    retrieved_date = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    partners_df = retrieve_ppi_string(seed_protein)
    families = {}

    seed_fam = get_uniprot_family(seed_protein)
    if seed_fam is None:
        raise ValueError(f"{seed_protein} did not pass UniProt criteria")
    families[seed_protein] = seed_fam

    selected_partners = []
    for _, row in partners_df.iterrows():
        partner = str(row["preferredName_B"]).strip()
        if partner == seed_protein or partner in families:
            continue
        fam = get_uniprot_family(partner)
        if fam is not None:
            families[partner] = fam
            selected_partners.append(partner)
            if len(selected_partners) == 20:
                break

    all_21 = [seed_protein] + selected_partners
    net_df = retrieve_network_21(all_21)

    bundle = {
        "seed": seed_protein,
        "retrieved_date": retrieved_date,
        "proteins": all_21,
        "families": families,
        "partners_rows": partners_df.to_dict(orient="records"),
        "net_rows": net_df.to_dict(orient="records"),
    }

    with open(cache_file, "w", encoding="utf-8") as f:
        json.dump(bundle, f, indent=2)

    bundle["partners_df"] = partners_df
    bundle["net_df"] = net_df
    return bundle