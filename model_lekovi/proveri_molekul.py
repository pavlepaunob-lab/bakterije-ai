"""Pita model da li bi molekul mogao da deluje protiv Escherichia coli.

Upotreba:
  python -I -X utf8 proveri_molekul.py "CC1=C(C(=O)O)N2C(=O)..."     (SMILES zapis)
  python -I -X utf8 proveri_molekul.py --primeri                      (poznati antibiotici)

SMILES je tekstualni zapis strukture molekula; nalazi se na stranici svakog jedinjenja
u bazama PubChem, ChEMBL i DrugBank.
"""
import sys
from pathlib import Path

import joblib
import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
OVDE = Path(__file__).resolve().parent
sys.path.insert(0, str(OVDE))
from treniraj_aktivnost import osobine  # noqa: E402

PRIMERI = {
    "ciprofloksacin (hinolon, deluje na E. coli)":
        "OC(=O)c1cn(C2CC2)c3cc(N4CCNCC4)c(F)cc3c1=O",
    "ampicilin (beta-laktam)":
        "CC1(C)SC2C(NC(=O)C(N)c3ccccc3)C(=O)N2C1C(=O)O",
    "tetraciklin":
        "CC1c2cccc(O)c2C(=O)C3=C(O)C4(O)C(=O)C(C(N)=O)=C(O)C(N(C)C)C4CC13O",
    "vankomicin-like jezgro (ne deluje na E. coli)":
        "CC(C)CC(N)C(=O)NC(Cc1ccccc1)C(=O)O",
    "kofein (nije antibiotik)":
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "glukoza (nije antibiotik)":
        "OCC1OC(O)C(O)C(O)C1O",
}


PRAG_SLICNOSTI = 0.20   # rezervna vrednost; pravu racuna treniraj_aktivnost.py


def slicnost_sa_treningom(x, otisci):
    """Najveca Tanimoto slicnost sa bilo kojim molekulom iz treninga.

    Model je ucio samo na jedinjenjima koja je neko testirao kao antibakterijska.
    Za molekul koji ni na sta od toga ne lici procena nema osnova, pa se to kaze
    umesto da se izbaci broj. U struci se to zove domen primenljivosti modela.
    """
    a = (x[:2048] > 0).astype(np.uint8)
    presek = otisci @ a
    unija = otisci.sum(1) + a.sum() - presek
    return float(np.max(presek / np.maximum(unija, 1)))


def proceni(paket, smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    x = osobine(mol)
    p = float(paket["model"].predict_proba([x])[0][1])
    otisci = paket.get("otisci_treninga")
    s = slicnost_sa_treningom(x, otisci) if otisci is not None else None
    return p, s


def main(argumenti):
    sys.stdout.reconfigure(encoding="utf-8")
    put = OVDE / "model_aktivnosti.joblib"
    if not put.exists():
        raise SystemExit(f"Nema modela: {put}\nPrvo pokreni treniraj_aktivnost.py")
    paket = joblib.load(put)
    print(f"Model: {paket['vrsta']}; aktivan znaci MIC <= {paket['prag_um']:g} uM protiv E. coli")
    prag_slic = paket.get("prag_slicnosti", PRAG_SLICNOSTI)
    print(f"'slicnost' je najveca slicnost sa molekulima iz treninga; ispod {prag_slic:g} "
          f"model nema osnova za procenu\n")
    print(f"  {'procena':>8s} {'slicnost':>9s}   molekul")

    stavke = PRIMERI.items() if (not argumenti or argumenti[0] == "--primeri") \
        else [(s, s) for s in argumenti]
    for ime, smiles in stavke:
        ishod = proceni(paket, smiles)
        if ishod is None:
            print(f"  {'-':>8s} {'-':>9s}   neispravan SMILES: {ime[:50]}")
            continue
        p, slic = ishod
        if slic is not None and slic < prag_slic:
            print(f"  {'van domena':>8s} {slic:>9.2f}   {ime[:50]}")
        else:
            print(f"  {p * 100:>7.1f} % {slic if slic is not None else 0:>9.2f}   {ime[:50]}")
    print("\nBroj je procena modela, a ne merenje. Model je treniran na jednoj bazi i gresi;")
    print("jedini dokaz aktivnosti je laboratorijsko merenje.")


if __name__ == "__main__":
    main(sys.argv[1:])
