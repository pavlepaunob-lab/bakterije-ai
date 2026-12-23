"""Pita model na koju klasu antibiotika dati gen daje otpornost.

Upotreba:
  python -I -X utf8 proveri_gen.py ATGAGT...                  (DNK sekvenca gena)
  python -I -X utf8 proveri_gen.py putanja\\do\\gena.fasta
  python -I -X utf8 proveri_gen.py --test                     (nekoliko gena iz baze)

Model vraca verovatnocu za svaku klasu. Ako je svuda niska, gen verovatno nije
nijedan od poznatih tipova gena rezistencije.
"""
import sys
from pathlib import Path

import joblib

OVDE = Path(__file__).resolve().parent
sys.path.insert(0, str(OVDE))
sys.path.insert(0, str(OVDE.parent / "model_bakterije"))
from kmer import ucitaj_fasta  # noqa: E402
from treniraj_rezistenciju import osobine_proteina  # noqa: E402


def main(argumenti):
    sys.stdout.reconfigure(encoding="utf-8")
    put = OVDE / "model_rezistencija.joblib"
    if not put.exists():
        raise SystemExit(f"Nema modela: {put}\nPrvo pokreni treniraj_rezistenciju.py")
    paket = joblib.load(put)
    model, klase = paket["model"], paket["klase"]

    if argumenti and argumenti[0] == "--test":
        svi = ucitaj_fasta(OVDE / "podaci" / "AMR_CDS.fa")
        zapisi = [svi[i] for i in range(0, len(svi), max(1, len(svi) // 6))][:6]
    elif argumenti and Path(argumenti[0]).is_file():
        zapisi = ucitaj_fasta(argumenti[0])
    elif argumenti:
        zapisi = [("unesena sekvenca", argumenti[0])]
    else:
        raise SystemExit(__doc__)

    for zaglavlje, sekv in zapisi:
        print(f"\n{zaglavlje[:88]}  ({len(sekv):,} bp)")
        p = model.predict_proba([osobine_proteina(sekv)])[0]
        for klasa, v in sorted(zip(klase, p), key=lambda x: -x[1])[:4]:
            print(f"  {klasa:38s} {v * 100:6.2f} %")


if __name__ == "__main__":
    main(sys.argv[1:])
