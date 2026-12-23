"""Preuzima sa ChEMBL-a merenja aktivnosti molekula protiv Escherichia coli.

MIC = minimalna inhibitorna koncentracija: najmanja koncentracija koja zaustavlja rast
bakterije. Manji MIC znaci jaci antibiotik.

Pokretanje:  python -I -X utf8 preuzmi_chembl.py
Rezultat:    podaci/ecoli_mic.csv  (jedan red = jedno merenje)
"""
import csv
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

OSNOVA = "https://www.ebi.ac.uk/chembl/api/data/activity.json"
ORGANIZAM = "Escherichia coli"
PO_STRANI = 1000
POLJA = [
    "molecule_chembl_id", "canonical_smiles", "standard_type", "standard_relation",
    "standard_value", "standard_units", "target_chembl_id", "target_organism",
    "assay_chembl_id", "document_chembl_id", "pchembl_value",
]
IZLAZ = Path(__file__).resolve().parent / "podaci" / "ecoli_mic.csv"


def strana(pomak):
    upit = urllib.parse.urlencode({
        "target_organism": ORGANIZAM,
        "standard_type": "MIC",
        "limit": PO_STRANI,
        "offset": pomak,
        "only": ",".join(POLJA),
    })
    for pokusaj in range(5):
        try:
            with urllib.request.urlopen(f"{OSNOVA}?{upit}", timeout=120) as o:
                return json.load(o)
        except Exception as greska:  # mreza zna da zastane; probaj ponovo
            print(f"  greska ({greska}), pokusaj {pokusaj + 2}/5 za 10 s", flush=True)
            time.sleep(10)
    raise SystemExit("ChEMBL ne odgovara; pokreni skriptu ponovo kasnije.")


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    IZLAZ.parent.mkdir(parents=True, exist_ok=True)
    prva = strana(0)
    ukupno = prva["page_meta"]["total_count"]
    print(f"ChEMBL ima {ukupno:,} MIC merenja za {ORGANIZAM}. Preuzimam...", flush=True)

    with open(IZLAZ, "w", newline="", encoding="utf-8") as f:
        pisac = csv.DictWriter(f, fieldnames=POLJA, extrasaction="ignore")
        pisac.writeheader()
        pomak, zapisano = 0, 0
        podaci = prva
        while True:
            for red in podaci["activities"]:
                pisac.writerow(red)
                zapisano += 1
            pomak += PO_STRANI
            print(f"  {min(pomak, ukupno):>7,} / {ukupno:,}", flush=True)
            if pomak >= ukupno:
                break
            time.sleep(0.3)  # ne opterecuj ChEMBL
            podaci = strana(pomak)
    print(f"Sacuvano {zapisano:,} merenja u {IZLAZ}")


if __name__ == "__main__":
    main()
