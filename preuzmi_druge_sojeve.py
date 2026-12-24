"""Preuzima genome DRUGIH sojeva, za proveru da li model prepoznaje vrstu,
a ne samo soj na kom je ucio (vidi model_bakterije/proveri_drugi_soj.py).

Postoji samo za tri od sest vrsta: za Accumulibacter phosphatis i
Halomonas bluephagenesis u javnim bazama nema drugog kompletnog genoma,
a za Nitrospira inopinata nema drugog soja te vrste.

Pokretanje:  python -I -X utf8 preuzmi_druge_sojeve.py
"""
import time
import urllib.request
from pathlib import Path

CILJ = Path(__file__).resolve().parent / "genomi_drugi_soj"
ADRESA = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={}&rettype=fasta&retmode=text"
SPISAK = {
    # folder                      oznake replikona (samo hromozomi, bez plazmida)
    "v_natriegens_CCUG16371": ["NZ_CP016347.1", "NZ_CP016348.1"],   # umesto ATCC 14048
    "c_necator_N1": ["NC_015726.1"],                                # umesto H16
    "kuenenia_CSTR1": ["NZ_CP049055.1"],                            # umesto MBR1
}

for folder, oznake in SPISAK.items():
    (CILJ / folder).mkdir(parents=True, exist_ok=True)
    for oznaka in oznake:
        put = CILJ / folder / f"{oznaka}.fasta"
        if put.exists() and put.stat().st_size > 100000:
            print(f"vec postoji  {put.name}")
            continue
        print(f"preuzimam    {oznaka} ...", flush=True)
        urllib.request.urlretrieve(ADRESA.format(oznaka), put)
        time.sleep(1)
print("Gotovo.")
