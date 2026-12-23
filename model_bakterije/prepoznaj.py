"""Pita istrenirani model kojoj bakteriji pripada DNK sekvenca.

Upotreba:
  python -I -X utf8 prepoznaj.py ATGCGT...            (sekvenca direktno)
  python -I -X utf8 prepoznaj.py putanja\\do\\fajla.fasta
  python -I -X utf8 prepoznaj.py --stari ATGCGT...    (prva verzija modela, nad 4-merima)
"""
import sys
from pathlib import Path

OVDE = Path(__file__).resolve().parent
sys.path.insert(0, str(OVDE))
from kmer import kodiraj, osobine, ucitaj_fasta  # noqa: E402


def ucitaj_cnn():
    import numpy as np
    import torch
    from treniraj_cnn import Mreza

    paket = torch.load(OVDE / "model_cnn.pt", map_location="cpu")
    model = Mreza(len(paket["vrste"]), paket["kanali"])
    model.load_state_dict(paket["stanje"])
    model.eval()

    def verovatnoce(sekv):
        kod = torch.from_numpy(kodiraj(sekv).astype(np.int64))[None]
        with torch.no_grad():
            return torch.softmax(model(kod), 1)[0].tolist()

    return paket["vrste"], verovatnoce


def ucitaj_stari():
    import joblib

    paket = joblib.load(OVDE / "model.joblib")
    return paket["vrste"], lambda sekv: paket["model"].predict_proba([osobine(kodiraj(sekv))])[0]


def main(argumenti):
    sys.stdout.reconfigure(encoding="utf-8")
    stari = "--stari" in argumenti
    arg = [a for a in argumenti if a != "--stari"][0]
    vrste, verovatnoce = ucitaj_stari() if stari else ucitaj_cnn()
    zapisi = ucitaj_fasta(arg) if Path(arg).is_file() else [("unesena sekvenca", arg)]
    for naziv, sekv in zapisi:
        sekv = sekv[:20000]
        print(f"{naziv[:70]}  ({len(sekv):,} bp)")
        for vrsta, p in sorted(zip(vrste, verovatnoce(sekv)), key=lambda x: -x[1]):
            print(f"  {vrsta:36s} {p * 100:6.2f} %")


if __name__ == "__main__":
    main(sys.argv[1:])
