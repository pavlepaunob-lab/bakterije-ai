"""Trenira model koji iz strukture molekula predvidja da li deluje protiv Escherichia coli.

Podaci: ChEMBL merenja MIC (preuzmi_chembl.py). MIC je najmanja koncentracija koja
zaustavlja rast bakterije, pa manji MIC znaci jaci antibiotik.

Vazno o podeli podataka: u ChEMBL-u se oko iste hemijske osnove (skeleta) vrti mnogo
slicnih molekula iz istog rada. Nasumicna podela bi modelu u testu davala molekule cije
je bliske rodjake vec video, pa bi tacnost bila lazno visoka. Zato se podela radi po
skeletu molekula: svi molekuli istog skeleta idu ili u trening ili u test.
Skripta racuna oba broja da se razlika vidi.

Pokretanje:  python -I -X utf8 treniraj_aktivnost.py
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

import joblib
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, roc_auc_score

RDLogger.DisableLog("rdApp.*")

OVDE = Path(__file__).resolve().parent
ULAZ = OVDE / "podaci" / "ecoli_mic.csv"
PRAG_UM = 10.0        # molekul se racuna kao aktivan ako je MIC <= 10 mikromolara
NAJVECI_MIC_UM = 1e6  # ocigledne greske u bazi se izbacuju
SEME = 0


def u_mikromolare(vrednost, jedinica, mol):
    """Svodi MIC na mikromolare. Iz ug/mL se racuna preko molekulske mase."""
    try:
        v = float(vrednost)
    except (TypeError, ValueError):
        return None
    if v <= 0:
        return None
    j = (jedinica or "").strip()
    if j in ("uM", "umol/L", "umol.L-1"):
        return v
    if j in ("nM", "nmol/L"):
        return v / 1000.0
    if j in ("mM",):
        return v * 1000.0
    if j in ("ug.mL-1", "ug/ml", "ug/mL", "mg.L-1", "mg/L"):
        masa = Descriptors.MolWt(mol)        # g/mol; ug/mL = mg/L
        return (v / masa) * 1000.0 if masa > 0 else None
    if j in ("mg.mL-1", "mg/ml", "g/L"):
        masa = Descriptors.MolWt(mol)
        return (v / masa) * 1e6 if masa > 0 else None
    return None   # nepoznata jedinica: preskoci merenje


_GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def otisak(mol):
    """Morganov otisak: za svaki atom se gleda okolina do dva vezivna koraka,
    pa se te podstrukture upisu u 2048 mesta. Standardni nacin da se molekul
    pretvori u brojeve za masinsko ucenje."""
    niz = np.zeros(2048, dtype=np.float32)
    for i in _GEN.GetFingerprint(mol).GetOnBits():
        niz[i] = 1.0
    return niz


def osobine(mol):
    """Otisak + nekoliko osnovnih fizickih osobina molekula."""
    dodatno = np.array([
        Descriptors.MolWt(mol) / 500.0,
        Descriptors.MolLogP(mol) / 5.0,          # rastvorljivost u mastima
        Descriptors.TPSA(mol) / 150.0,           # polarna povrsina
        Descriptors.NumHDonors(mol) / 5.0,
        Descriptors.NumHAcceptors(mol) / 10.0,
        Descriptors.NumRotatableBonds(mol) / 10.0,
        Descriptors.RingCount(mol) / 5.0,
        Descriptors.FractionCSP3(mol),
    ], dtype=np.float32)
    return np.concatenate([otisak(mol), dodatno])


def ucitaj():
    """CSV merenja -> po jedan red za svaki molekul (srednji MIC, aktivan ili ne)."""
    po_molekulu = defaultdict(list)
    smiles = {}
    ukupno, neupotrebljivo = 0, 0
    with open(ULAZ, encoding="utf-8") as f:
        for red in csv.DictReader(f):
            ukupno += 1
            s = red["canonical_smiles"]
            if not s or red["standard_relation"] not in ("=", "~"):
                neupotrebljivo += 1       # preskoci merenja tipa "> 64" bez tacne vrednosti
                continue
            mol = Chem.MolFromSmiles(s)
            if mol is None or mol.GetNumHeavyAtoms() < 5:
                neupotrebljivo += 1
                continue
            v = u_mikromolare(red["standard_value"], red["standard_units"], mol)
            if v is None or v > NAJVECI_MIC_UM:
                neupotrebljivo += 1
                continue
            kljuc = red["molecule_chembl_id"]
            po_molekulu[kljuc].append(v)
            smiles[kljuc] = s
    print(f"Procitano {ukupno:,} merenja; {neupotrebljivo:,} preskoceno "
          f"(nepoznata jedinica, nepotpuna vrednost ili neispravna struktura)")

    stavke = []
    for kljuc, vrednosti in po_molekulu.items():
        mol = Chem.MolFromSmiles(smiles[kljuc])
        srednji = median(vrednosti)
        skelet = MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or "bez_skeleta"
        stavke.append({
            "id": kljuc, "mic": srednji, "aktivan": int(srednji <= PRAG_UM),
            "skelet": skelet, "x": osobine(mol),
        })
    return stavke


def podeli_po_skeletu(stavke):
    """Standardna podela po Bemis-Murcko skeletu: grupe se redjaju od najvece ka
    najmanjoj i pune trening do 80 % molekula, a sve ostale grupe idu u test.
    Tako trening i test nemaju nijedan zajednicki skelet."""
    grupe = defaultdict(list)
    for s in stavke:
        grupe[s["skelet"]].append(s)
    trening, test = [], []
    granica = int(len(stavke) * 0.8)
    for grupa in sorted(grupe.values(), key=len, reverse=True):
        (trening if len(trening) + len(grupa) <= granica else test).extend(grupa)
    return trening, test


def oceni(naziv, trening, test):
    Xtr = np.array([s["x"] for s in trening], dtype=np.float32)
    ytr = np.array([s["aktivan"] for s in trening])
    Xte = np.array([s["x"] for s in test], dtype=np.float32)
    yte = np.array([s["aktivan"] for s in test])
    najcesca = Counter(ytr).most_common(1)[0][0]
    redovi = []
    for ime, model in (
        ("logisticka regresija", LogisticRegression(max_iter=3000, class_weight="balanced")),
        ("nasumicna suma", RandomForestClassifier(n_estimators=300, min_samples_leaf=2,
                                                  class_weight="balanced", random_state=SEME, n_jobs=2)),
    ):
        model.fit(Xtr, ytr)
        p = model.predict_proba(Xte)[:, 1]
        redovi.append((ime, model, accuracy_score(yte, p >= 0.5), roc_auc_score(yte, p)))
    print(f"\nPodela {naziv}: {len(trening):,} molekula za trening, {len(test):,} za test "
          f"({100 * yte.mean():.1f} % aktivnih u testu)")
    print(f"  {'uvek najcesci odgovor':24s} {accuracy_score(yte, np.full(len(yte), najcesca)) * 100:6.1f}%")
    for ime, _, t, auc in redovi:
        print(f"  {ime:24s} {t * 100:6.1f}%   AUC {auc:.3f}")
    return max(redovi, key=lambda r: r[3])


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    if not ULAZ.exists():
        raise SystemExit(f"Nema podataka: {ULAZ}\nPrvo pokreni preuzmi_chembl.py")
    rng = np.random.default_rng(SEME)
    stavke = ucitaj()
    aktivnih = sum(s["aktivan"] for s in stavke)
    print(f"Razlicitih molekula: {len(stavke):,}")
    print(f"  aktivni (MIC <= {PRAG_UM:g} uM):  {aktivnih:,} ({100 * aktivnih / len(stavke):.1f} %)")
    print(f"  neaktivni:                  {len(stavke) - aktivnih:,}")
    print(f"  razlicitih skeleta:         {len({s['skelet'] for s in stavke}):,}")

    trening_s, test_s = podeli_po_skeletu(stavke)
    izmesano = rng.permutation(len(stavke))
    granica = len(stavke) // 5
    test_n = [stavke[i] for i in izmesano[:granica]]
    trening_n = [stavke[i] for i in izmesano[granica:]]

    print("\nAUC je vaznija mera od tacnosti kad klase nisu ujednacene: 0.5 je nasumicno, 1.0 savrseno.")
    oceni("nasumicna (lazno dobra)", trening_n, test_n)
    ime, model, tacnost, auc = oceni("po skeletu molekula (postena)", trening_s, test_s)

    izlaz = OVDE / "model_aktivnosti.joblib"
    joblib.dump({"model": model, "prag_um": PRAG_UM, "vrsta": ime}, izlaz, compress=3)
    print(f"\nSacuvan model: {ime}, AUC {auc:.3f} na podeli po skeletu")
    print(f"Fajl: {izlaz}")


if __name__ == "__main__":
    main()
