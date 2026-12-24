"""Proverava da li model prepoznaje vrstu i na soju koji nikad nije video.

Model je treniran na po jednom soju svake vrste. Pitanje je da li je naucio
sta je zajednicko vrsti, ili samo kako izgleda bas taj soj. Ovde se testira
na genomu drugog soja iste vrste, preuzetom posebno (preuzmi_druge_sojeve.py).

Pokretanje:  python -I -X utf8 proveri_drugi_soj.py
"""
import sys
from pathlib import Path

import numpy as np
import torch

OVDE = Path(__file__).resolve().parent
sys.path.insert(0, str(OVDE))
from kmer import fragmenti, kodiraj, ucitaj_folder  # noqa: E402
from treniraj_cnn import GENOMI, VRSTE, Mreza  # noqa: E402

DRUGI = OVDE.parent / "genomi_drugi_soj"
# folder drugog soja -> naziv vrste onako kako ga model zna
PAROVI = {
    "v_natriegens_CCUG16371": "Vibrio natriegens",
    "c_necator_N1": "Cupriavidus necator",
    "kuenenia_CSTR1": "Kuenenia stuttgartiensis (anamoks)",
}
DUZINE = [150, 500, 2000]
PO_DUZINI = 1500
SEME = 0


@torch.no_grad()
def predvidi(model, fr, uredjaj, serija=128):
    izlazi = []
    for i in range(0, len(fr), serija):
        X = torch.from_numpy(np.array(fr[i:i + serija]).astype(np.int64)).to(uredjaj)
        with torch.autocast(uredjaj.type, enabled=uredjaj.type == "cuda"):
            izlazi.append(model(X).argmax(1).cpu())
    return torch.cat(izlazi).numpy()


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    rng = np.random.default_rng(SEME)
    uredjaj = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    paket = torch.load(OVDE / "model_cnn.pt", map_location=uredjaj)
    nazivi = paket["vrste"]
    model = Mreza(len(nazivi), paket["kanali"]).to(uredjaj)
    model.load_state_dict(paket["stanje"])
    model.eval()

    print(f"Uredjaj: {uredjaj}\n")
    print(f"  {'vrsta':36s} {'soj':22s} {'duzina':>8s} {'tacnost':>9s}")
    for folder, vrsta in PAROVI.items():
        put = DRUGI / folder
        if not put.exists():
            print(f"  nema {put}; pokreni preuzmi_druge_sojeve.py")
            continue
        tacan = nazivi.index(vrsta)
        kodovi = [kodiraj(s) for _, s in ucitaj_folder(put)]
        # isti soj, radi poredjenja: deo genoma koji je model video u treningu
        svoj = [kodiraj(s) for _, s in ucitaj_folder(GENOMI / VRSTE[vrsta])]
        for duzina in DUZINE:
            for ime, izvor in (("drugi soj", kodovi), ("svoj soj", svoj)):
                fr = [f for d in izvor for f in fragmenti(d, duzina)]
                if len(fr) > PO_DUZINI:
                    fr = [fr[j] for j in rng.choice(len(fr), PO_DUZINI, replace=False)]
                t = 100 * np.mean(predvidi(model, fr, uredjaj) == tacan)
                oznaka = folder if ime == "drugi soj" else "(soj iz treninga)"
                print(f"  {vrsta if ime == 'drugi soj' else '':36s} {oznaka:22s} "
                      f"{duzina:>6d} bp {t:>8.1f}%")
        print()


if __name__ == "__main__":
    main()
