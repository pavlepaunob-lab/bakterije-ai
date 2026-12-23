"""Preuzima NCBI AMRFinderPlus bazu referentnih gena rezistencije (oko 13 MB).

Pokretanje:  python -I -X utf8 preuzmi_bazu.py
"""
import urllib.request
from pathlib import Path

OSNOVA = "https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest/"
FAJLOVI = ["AMR_CDS.fa", "ReferenceGeneCatalog.txt"]
PODACI = Path(__file__).resolve().parent / "podaci"

PODACI.mkdir(parents=True, exist_ok=True)
for naziv in FAJLOVI:
    cilj = PODACI / naziv
    if cilj.exists() and cilj.stat().st_size > 100000:
        print(f"vec postoji  {naziv}")
        continue
    print(f"preuzimam    {naziv} ...", flush=True)
    urllib.request.urlretrieve(OSNOVA + naziv, cilj)
print("Gotovo.")
