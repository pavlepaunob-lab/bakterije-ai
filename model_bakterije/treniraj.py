"""Trenira model koji iz kratkog komada DNK prepoznaje industrijsku bakteriju.

Pokretanje:  python -I -X utf8 treniraj.py
Model se cuva u model.joblib pored ove skripte.
"""
import sys
import time
from pathlib import Path

import joblib
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, confusion_matrix
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).resolve().parent))
from kmer import fragmenti, gc_udeo, kodiraj, osobine, ucitaj_folder  # noqa: E402

GENOMI = Path(__file__).resolve().parent.parent / "genomi"
VRSTE = {
    "Kuenenia stuttgartiensis (anamoks)": "kuenenia_stuttgartiensis_MBR1",
    "Accumulibacter phosphatis (fosfor)": "accumulibacter_phosphatis_UW1",
    "Nitrospira inopinata (komamoks)": "nitrospira_inopinata_ENR4",
    "Vibrio natriegens": "v_natriegens_ATCC14048",
    "Halomonas bluephagenesis": "h_bluephagenesis_TD01",
    "Cupriavidus necator": "c_necator_H16",
}
DUZINE_TRENING = [150, 300, 500, 1000]   # bp; mesavina duzina da model radi i na kratkim komadima
DUZINE_TEST = [100, 150, 300, 500, 2000]
UDEO_TEST = 0.2           # poslednjih 20 % svakog replikona model nikad ne vidi u treningu
MAX_PO_VRSTI = 3000       # po vrsti i po duzini, da klase budu ujednacene
SEME = 0


def pripremi(delovi, duzina, rng, maks):
    """delovi: lista nizova kodova -> (matrica osobina, GC kolona)."""
    fr = [f for d in delovi for f in fragmenti(d, duzina)]
    if len(fr) > maks:
        izbor = rng.choice(len(fr), size=maks, replace=False)
        fr = [fr[i] for i in izbor]
    X = np.array([osobine(f) for f in fr])
    gc = np.array([[gc_udeo(f)] for f in fr])
    return X, gc


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    rng = np.random.default_rng(SEME)
    nazivi = list(VRSTE)
    trening, test = {}, {}
    print("Genomi:")
    for naziv, folder in VRSTE.items():
        zapisi = ucitaj_folder(GENOMI / folder)
        tr, te = [], []
        ukupno = 0
        for _, sekv in zapisi:
            kod = kodiraj(sekv)
            ukupno += len(kod)
            granica = int(len(kod) * (1 - UDEO_TEST))
            tr.append(kod[:granica])
            te.append(kod[granica:])
        trening[naziv], test[naziv] = tr, te
        svi = np.concatenate([k for k in tr + te])
        print(f"  {naziv:36s} {len(zapisi)} replikon(a), {ukupno:>10,} bp, GC {gc_udeo(svi) * 100:.1f} %")

    Xtr, gctr, ytr = [], [], []
    for i, naziv in enumerate(nazivi):
        for duzina in DUZINE_TRENING:
            X, gc = pripremi(trening[naziv], duzina, rng, MAX_PO_VRSTI)
            Xtr.append(X); gctr.append(gc); ytr.append(np.full(len(X), i))
    Xtr, gctr, ytr = np.vstack(Xtr), np.vstack(gctr), np.concatenate(ytr)
    print(f"\nTrening: {len(ytr):,} fragmenata duzina {DUZINE_TRENING} bp, {Xtr.shape[1]} osobina")

    t0 = time.time()
    osnovni = make_pipeline(StandardScaler(), LogisticRegression(max_iter=1000)).fit(gctr, ytr)
    model = MLPClassifier(hidden_layer_sizes=(128,), max_iter=150, random_state=SEME).fit(Xtr, ytr)
    print(f"Treniranje trajalo {time.time() - t0:.1f} s")

    print("\nTacnost na delu genoma koji model nije video:")
    print(f"  {'fragment':>9s} {'broj':>7s} {'samo GC':>9s} {'moj model':>10s}")
    for duzina in DUZINE_TEST:
        Xte, gcte, yte = [], [], []
        for i, naziv in enumerate(nazivi):
            X, gc = pripremi(test[naziv], duzina, rng, 2000)
            Xte.append(X); gcte.append(gc); yte.append(np.full(len(X), i))
        Xte, gcte, yte = np.vstack(Xte), np.vstack(gcte), np.concatenate(yte)
        a0 = accuracy_score(yte, osnovni.predict(gcte))
        a1 = accuracy_score(yte, model.predict(Xte))
        print(f"  {duzina:>6d} bp {len(yte):>7,} {a0 * 100:>8.2f}% {a1 * 100:>9.2f}%")
        if duzina == 150:
            print("  matrica zabune za 150 bp (redovi = stvarna vrsta, kolone = predvidjena):")
            for naziv, red in zip(nazivi, confusion_matrix(yte, model.predict(Xte))):
                print(f"    {naziv:36s} {red}")

    izlaz = Path(__file__).resolve().parent / "model.joblib"
    joblib.dump({"model": model, "vrste": nazivi}, izlaz)
    print(f"\nModel sacuvan: {izlaz}")


if __name__ == "__main__":
    main()
