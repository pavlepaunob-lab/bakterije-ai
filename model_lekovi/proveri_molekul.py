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


def proceni(model, smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return float(model.predict_proba([osobine(mol)])[0][1])


def main(argumenti):
    sys.stdout.reconfigure(encoding="utf-8")
    put = OVDE / "model_aktivnosti.joblib"
    if not put.exists():
        raise SystemExit(f"Nema modela: {put}\nPrvo pokreni treniraj_aktivnost.py")
    paket = joblib.load(put)
    model, prag = paket["model"], paket["prag_um"]
    print(f"Model: {paket['vrsta']}; aktivan znaci MIC <= {prag:g} uM protiv E. coli\n")

    if not argumenti or argumenti[0] == "--primeri":
        for ime, smiles in PRIMERI.items():
            p = proceni(model, smiles)
            print(f"  {p * 100:6.1f} %   {ime}")
    else:
        for smiles in argumenti:
            p = proceni(model, smiles)
            if p is None:
                print(f"  neispravan SMILES: {smiles[:60]}")
            else:
                print(f"  {p * 100:6.1f} %   {smiles[:60]}")
    print("\nBroj je procena modela, a ne merenje. Model je treniran na jednoj bazi i gresi;")
    print("jedini dokaz aktivnosti je laboratorijsko merenje.")


if __name__ == "__main__":
    main(sys.argv[1:])
