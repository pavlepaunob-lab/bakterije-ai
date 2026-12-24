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
PROTIVPRIMERI = Path(__file__).resolve().parent / "podaci" / "protivprimeri.csv"
TEZINA_PROTIVPRIMERA = 60.0   # koliko merenja "vredi" jedan pretpostavljeni protivprimer
KOFEIN = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"   # nezavisna provera; nije na spisku protivprimera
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
    """CSV merenja -> po jedan red za svaki molekul (aktivan ili ne).

    Koriste se i merenja bez tacne vrednosti, jer i ona nose informaciju:
      "> 128 ug/mL"  znaci da lek nije delovao ni na toj koncentraciji -> NEAKTIVAN
      "<= 0.5 ug/mL" znaci da je delovao vec na toj koncentraciji      -> AKTIVAN
    Takvo merenje se koristi samo kad je jednoznacno u odnosu na prag od PRAG_UM;
    "> 2 uM" uz prag 10 uM ne govori nista, pa se preskace.
    """
    tacna = defaultdict(list)          # molekul -> tacno izmerene vrednosti
    sigurno_neaktivan = set()
    sigurno_aktivan = set()
    smiles = {}
    ukupno = brojaci = 0
    razlog = Counter()
    with open(ULAZ, encoding="utf-8") as f:
        for red in csv.DictReader(f):
            ukupno += 1
            s = red["canonical_smiles"]
            if not s:
                razlog["bez strukture"] += 1
                continue
            mol = Chem.MolFromSmiles(s)
            if mol is None or mol.GetNumHeavyAtoms() < 5:
                razlog["neispravna ili premala struktura"] += 1
                continue
            v = u_mikromolare(red["standard_value"], red["standard_units"], mol)
            if v is None or v > NAJVECI_MIC_UM:
                razlog["nepoznata jedinica ili besmislena vrednost"] += 1
                continue
            kljuc = red["molecule_chembl_id"]
            smiles[kljuc] = s
            odnos = red["standard_relation"]
            if odnos in ("=", "~"):
                tacna[kljuc].append(v)
            elif odnos in (">", ">=") and v >= PRAG_UM:
                sigurno_neaktivan.add(kljuc)
                brojaci += 1
            elif odnos in ("<", "<=") and v <= PRAG_UM:
                sigurno_aktivan.add(kljuc)
                brojaci += 1
            else:
                razlog["nepotpuna vrednost koja ne presuduje"] += 1
    print(f"Procitano {ukupno:,} merenja.")
    print(f"  iskorisceno bez tacne vrednosti (tipa '> 128'): {brojaci:,}")
    for r, n in razlog.most_common():
        print(f"  preskoceno, {r}: {n:,}")

    stavke = []
    for kljuc in set(tacna) | sigurno_neaktivan | sigurno_aktivan:
        if kljuc in tacna:
            aktivan = int(median(tacna[kljuc]) <= PRAG_UM)   # tacna merenja imaju prednost
        elif kljuc in sigurno_aktivan:
            aktivan = 1
        else:
            aktivan = 0
        mol = Chem.MolFromSmiles(smiles[kljuc])
        stavke.append({
            "id": kljuc, "aktivan": aktivan,
            "skelet": MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or "bez_skeleta",
            "x": osobine(mol),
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


def oceni(naziv, trening, test, dodatni=(), tezina=1.0):
    Xtr = np.array([s["x"] for s in trening + list(dodatni)], dtype=np.float32)
    ytr = np.array([s["aktivan"] for s in trening + list(dodatni)])
    w = np.concatenate([np.ones(len(trening)), np.full(len(dodatni), tezina)])
    Xte = np.array([s["x"] for s in test], dtype=np.float32)
    yte = np.array([s["aktivan"] for s in test])
    najcesca = Counter(ytr).most_common(1)[0][0]
    redovi = []
    for ime, model in (
        ("logisticka regresija", LogisticRegression(max_iter=3000, class_weight="balanced")),
        ("nasumicna suma", RandomForestClassifier(n_estimators=300, min_samples_leaf=2,
                                                  class_weight="balanced", random_state=SEME, n_jobs=2)),
    ):
        model.fit(Xtr, ytr, sample_weight=w)
        p = model.predict_proba(Xte)[:, 1]
        redovi.append((ime, model, accuracy_score(yte, p >= 0.5), roc_auc_score(yte, p)))
    print(f"\nPodela {naziv}: {len(trening):,} molekula za trening, {len(test):,} za test "
          f"({100 * yte.mean():.1f} % aktivnih u testu)")
    print(f"  {'uvek najcesci odgovor':24s} {accuracy_score(yte, np.full(len(yte), najcesca)) * 100:6.1f}%")
    for ime, _, t, auc in redovi:
        print(f"  {ime:24s} {t * 100:6.1f}%   AUC {auc:.3f}")
    return max(redovi, key=lambda r: r[3])


def ucitaj_protivprimere(rng):
    """Obicna jedinjenja sa PubChem-a (preuzmi_protivprimere.py).

    Ovo nisu merenja nego pretpostavka da obicni secer ili aminokiselina ne
    zaustavljaju rast bakterije. Zato pola ide u trening, a pola se cuva kao
    nezavisna provera, i zato se nikad ne mesaju sa pravim test skupom:
    tacnost na izmisljenim oznakama ne bi nista znacila.
    """
    if not PROTIVPRIMERI.exists():
        return [], []
    stavke = []
    with open(PROTIVPRIMERI, encoding="utf-8") as f:
        for red in csv.DictReader(f):
            mol = Chem.MolFromSmiles(red["smiles"])
            if mol is None or mol.GetNumHeavyAtoms() < 5:
                continue
            stavke.append({"id": red["ime"], "aktivan": 0, "skelet": "protivprimer",
                           "x": osobine(mol)})
    izmesano = rng.permutation(len(stavke))
    pola = len(stavke) // 2
    return ([stavke[i] for i in izmesano[:pola]],
            [stavke[i] for i in izmesano[pola:]])


def domen_primenljivosti(trening, test, model, uzorak_otisaka):
    """Proverava da li model radi losije na molekulima koji malo lice na trening.

    Za svaki test molekul se nadje najveca Tanimoto slicnost sa trening molekulima,
    pa se test podeli na opsege po toj slicnosti i u svakom se racuna AUC. Granica
    domena se postavlja tamo gde AUC padne blizu nasumicnog pogadjanja.
    """
    Xte = np.array([s["x"] for s in test], dtype=np.float32)
    yte = np.array([s["aktivan"] for s in test])
    A = (Xte[:, :2048] > 0).astype(np.uint8)
    presek = A @ uzorak_otisaka.T
    unija = A.sum(1, keepdims=True) + uzorak_otisaka.sum(1)[None, :] - presek
    slicnost = (presek / np.maximum(unija, 1)).max(1)
    p = model.predict_proba(Xte)[:, 1]

    print("\nDa li model radi losije na molekulima koji malo lice na trening:")
    print(f"  {'slicnost':>14s} {'molekula':>9s} {'aktivnih':>9s} {'AUC':>7s}")
    granice = [(0.0, 0.2), (0.2, 0.3), (0.3, 0.4), (0.4, 0.6), (0.6, 1.01)]
    prva_dobra = None
    for a, b in granice:
        m = (slicnost >= a) & (slicnost < b)
        if m.sum() < 30 or len(set(yte[m])) < 2:
            print(f"  {a:.1f} - {b:.1f}      {int(m.sum()):>9,} {'':>9s} {'premalo':>7s}")
            continue
        auc = roc_auc_score(yte[m], p[m])
        print(f"  {a:.1f} - {b:.1f}      {int(m.sum()):>9,} {100 * yte[m].mean():>8.1f}% {auc:>7.3f}")
        if auc >= 0.70 and prva_dobra is None:
            prva_dobra = a
    prag = prva_dobra if prva_dobra is not None else 0.2
    print(f"  -> granica domena postavljena na {prag:.2f} "
          f"(ispod toga AUC pada ispod 0.70)")
    return prag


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

    pp_trening, pp_provera = ucitaj_protivprimere(rng)
    if pp_trening:
        print(f"\nProtivprimeri (obicna jedinjenja sa PubChem-a): "
              f"{len(pp_trening)} u trening, {len(pp_provera)} za nezavisnu proveru")

    print("\nAUC je vaznija mera od tacnosti kad klase nisu ujednacene: 0.5 je nasumicno, 1.0 savrseno.")
    oceni("nasumicna (lazno dobra)", trening_n, test_n)
    ime0, model0, _, auc0 = oceni("po skeletu molekula (postena)", trening_s, test_s)

    model, ime, auc = model0, ime0, auc0
    if pp_trening:
        ime, model, _, auc = oceni("po skeletu + protivprimeri", trening_s, test_s,
                                   pp_trening, TEZINA_PROTIVPRIMERA)
        Xpp = np.array([s["x"] for s in pp_provera], dtype=np.float32)
        kof = np.array([osobine(Chem.MolFromSmiles(KOFEIN))], dtype=np.float32)
        print("\nSta su protivprimeri promenili:")
        print(f"  {'':34s} {'bez njih':>10s} {'sa njima':>10s}")
        print(f"  {'AUC na pravom testu (postena)':34s} {auc0:>10.3f} {auc:>10.3f}")
        print(f"  {'prosek na obicnim jedinjenjima':34s} "
              f"{model0.predict_proba(Xpp)[:, 1].mean() * 100:>9.1f}% "
              f"{model.predict_proba(Xpp)[:, 1].mean() * 100:>9.1f}%")
        print(f"  {'kofein (nije bio na spisku)':34s} "
              f"{model0.predict_proba(kof)[0][1] * 100:>9.1f}% "
              f"{model.predict_proba(kof)[0][1] * 100:>9.1f}%")
        print("  (prva dva reda treba da ostanu isti odnosno da padnu; AUC ne sme da padne)")

    # Nasumican uzorak trening otisaka (ne prvih N, jer su oni poredjani po velicini
    # grupe skeleta, pa bi uzorak bio pristrasan). Sluzi za provedu domena u
    # proveri_molekul.py i za racunanje granice ispod.
    izbor = rng.choice(len(trening_s), min(12000, len(trening_s)), replace=False)
    uzorak = np.array([(trening_s[i]["x"][:2048] > 0) for i in izbor], dtype=np.uint8)
    prag_slicnosti = domen_primenljivosti(trening_s, test_s, model, uzorak)

    izlaz = OVDE / "model_aktivnosti.joblib"
    joblib.dump({"model": model, "prag_um": PRAG_UM, "vrsta": ime,
                 "otisci_treninga": uzorak, "prag_slicnosti": prag_slicnosti}, izlaz, compress=3)
    print(f"\nSacuvan model: {ime}, AUC {auc:.3f} na podeli po skeletu")
    print(f"Fajl: {izlaz}")


if __name__ == "__main__":
    main()
