"""Preuzima sa NCBI-ja genome sest bakterija koje model koristi (ukupno oko 30 MB).

Genomi nisu u repozitorijumu jer su javni podaci koji se uvek mogu ponovo preuzeti.
Pokretanje:  python -I -X utf8 preuzmi_genome.py
"""
import time
import urllib.request
from pathlib import Path

GENOMI = Path(__file__).resolve().parent / "genomi"
ADRESA = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={}&rettype=fasta&retmode=text"
SPISAK = {
    "kuenenia_stuttgartiensis_MBR1": ["NZ_LT934425.1"],
    "accumulibacter_phosphatis_UW1": ["NC_013194.1"],
    "nitrospira_inopinata_ENR4": ["NZ_LN885086.1"],
    "v_natriegens_ATCC14048": ["NZ_CP009977.1", "NZ_CP009978.1"],
    "h_bluephagenesis_TD01": ["NZ_CP133631.1"],
    "c_necator_H16": ["NC_008313.1", "NC_008314.1"],
}

for folder, oznake in SPISAK.items():
    (GENOMI / folder).mkdir(parents=True, exist_ok=True)
    for oznaka in oznake:
        cilj = GENOMI / folder / f"{oznaka}.fasta"
        if cilj.exists() and cilj.stat().st_size > 100000:
            print(f"vec postoji  {cilj.name}")
            continue
        print(f"preuzimam    {oznaka} ...", flush=True)
        urllib.request.urlretrieve(ADRESA.format(oznaka), cilj)
        time.sleep(1)  # NCBI dozvoljava najvise 3 zahteva u sekundi
print("Gotovo.")
