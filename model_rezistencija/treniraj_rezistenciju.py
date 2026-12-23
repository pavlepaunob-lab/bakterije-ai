"""Trenira model koji iz gena prepoznaje na koju klasu antibiotika taj gen daje otpornost.

Podaci: NCBI AMRFinderPlus baza referentnih gena rezistencije (preuzmi_bazu.py).

Vazno o podeli podataka: baza sadrzi hiljade skoro identicnih varijanti istog gena
(npr. stotine oblika gena blaTEM). Ako bi se podela radila nasumicno, model bi u testu
dobijao gene cije je bliske rodjake vec video, pa bi tacnost bila lazno visoka.
Zato se podela radi po genskim familijama: cela familija ide ili u trening ili u test.
Skripta racuna oba broja da se razlika vidi.

Dva nacina opisivanja gena se porede:
  DNK      - ucestalosti k-mera u samoj DNK sekvenci
  protein  - gen se prvo prevede u protein, pa se broje k-meri aminokiselina.
Otpornost nastaje zbog oblika proteina, a isti protein se moze zapisati razlicitom DNK,
pa se ocekuje da opis preko proteina bolje prepoznaje gene iz nevidjenih familija.

Pokretanje:  python -I -X utf8 treniraj_rezistenciju.py
"""
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

import joblib
import numpy as np
from Bio.Seq import Seq
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, confusion_matrix, f1_score

OVDE = Path(__file__).resolve().parent
PODACI = OVDE / "podaci"
sys.path.insert(0, str(OVDE.parent / "model_bakterije"))
from kmer import kodiraj, ucitaj_fasta  # noqa: E402

NIJE_REZISTENCIJA = "NIJE GEN REZISTENCIJE"
OBICNI_GEN_FAJL = "ecoli_k12.gb"   # anotirani genom E. coli K-12, izvor obicnih gena
BROJ_OBICNIH = 700                 # koliko obicnih gena ulazi kao protivprimeri
# Obicni geni cije ime ili opis sadrzi nesto od ovoga se NE uzimaju, jer i u obicnoj
# bakteriji postoje geni povezani sa otpornoscu (npr. efluks pumpe acrAB, mdfA).
SUMNJIVE_RECI = ("resistance", "efflux", "beta-lactamase", "lactamase", "multidrug",
                 "antibiotic", "drug", "acriflavine", "tetracycline", "macrolide",
                 "aminoglycoside", "chloramphenicol", "fosfomycin", "bacitracin",
                 "transporter", "mdt", "acr", "tol", "mar")

K_DNK = 5                  # duzina k-mera u DNK
K_PROTEIN = 3              # duzina k-mera aminokiselina
NAJMANJE_FAMILIJA = 25     # klasa ulazi u model samo ako ima bar toliko razlicitih familija
MAKS_PO_KLASI = 700        # da BETA-LACTAM (vise od 6000 gena) ne pregazi ostale
SEME = 0


def _rc(k):
    i = np.arange(4 ** k, dtype=np.int64)
    r = np.zeros_like(i)
    for j in range(k):
        r = r * 4 + (3 - ((i >> (2 * j)) & 3))
    return r


_RCK = _rc(K_DNK)
AMINO = "ACDEFGHIKLMNPQRSTVWY"
_AKOD = {a: i for i, a in enumerate(AMINO)}


def osobine_dnk(sekvenca):
    """Gen -> 4**K_DNK vrednosti: koren ucestalosti svakog k-mera, sabrano po oba lanca."""
    kod = kodiraj(sekvenca)
    n = len(kod) - K_DNK + 1
    if n < 1:
        return np.zeros(4 ** K_DNK, dtype=np.float32)
    idx = np.zeros(n, dtype=np.int64)
    ok = np.ones(n, dtype=bool)
    for j in range(K_DNK):
        d = kod[j:n + j]
        idx = idx * 4 + np.minimum(d, 3)
        ok &= d < 4
    b = np.bincount(idx[ok], minlength=4 ** K_DNK).astype(np.float32)
    b = b + b[_RCK]
    uk = b.sum()
    return np.sqrt(b / uk) if uk > 0 else b


def u_protein(sekvenca):
    """Prevodi DNK u protein po standardnom genetickom kodu (prvi okvir citanja)."""
    return str(Seq(sekvenca[:len(sekvenca) - len(sekvenca) % 3]).translate(to_stop=True))


def osobine_proteina(sekvenca):
    """Gen -> 20**K_PROTEIN vrednosti: koren ucestalosti k-mera aminokiselina."""
    p = u_protein(sekvenca)
    b = np.zeros(len(AMINO) ** K_PROTEIN, dtype=np.float32)
    for i in range(len(p) - K_PROTEIN + 1):
        deo = p[i:i + K_PROTEIN]
        if all(c in _AKOD for c in deo):
            idx = 0
            for c in deo:
                idx = idx * len(AMINO) + _AKOD[c]
            b[idx] += 1
    uk = b.sum()
    return np.sqrt(b / uk) if uk > 0 else b


def obicni_geni(rng):
    """Geni iz E. coli K-12 koji nemaju veze sa otpornoscu: protivprimeri za model.

    Bez njih model svaki uneseni gen gura u neku klasu antibiotika, jer drugu
    mogucnost nije ni video.
    """
    from Bio import SeqIO
    put = PODACI / OBICNI_GEN_FAJL
    if not put.exists():
        print(f"  (nema {OBICNI_GEN_FAJL}, model radi bez klase '{NIJE_REZISTENCIJA}')")
        return []
    kandidati = []
    for zapis in SeqIO.parse(put, "genbank"):
        for f in zapis.features:
            if f.type != "CDS" or "pseudo" in f.qualifiers:
                continue
            opis = " ".join(f.qualifiers.get("product", []) + f.qualifiers.get("gene", [])).lower()
            if any(r in opis for r in SUMNJIVE_RECI):
                continue
            sekv = str(f.extract(zapis.seq))
            if 300 <= len(sekv) <= 3000 and len(sekv) % 3 == 0:
                ime = (f.qualifiers.get("gene") or f.qualifiers.get("locus_tag") or ["?"])[0]
                kandidati.append((sekv, f"ecoli_{ime}"))
    if len(kandidati) > BROJ_OBICNIH:
        kandidati = [kandidati[i] for i in rng.choice(len(kandidati), BROJ_OBICNIH, replace=False)]
    return kandidati


def ucitaj_katalog():
    """Mapa: oznaka proteina -> (klasa antibiotika, genska familija)."""
    mapa = {}
    with open(PODACI / "ReferenceGeneCatalog.txt", encoding="utf-8") as f:
        for red in csv.DictReader(f, delimiter="\t"):
            if red["type"] != "AMR" or not red["class"]:
                continue   # preskoci gene virulencije i one bez klase
            for kolona in ("genbank_protein_accession", "refseq_protein_accession"):
                if red[kolona]:
                    mapa[red[kolona]] = (red["class"], red["gene_family"] or red["allele"] or red[kolona])
    return mapa


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    rng = np.random.default_rng(SEME)
    katalog = ucitaj_katalog()
    print(f"Katalog: {len(katalog):,} gena rezistencije sa poznatom klasom", flush=True)

    # Geni iz FASTA fajla, povezani sa klasom preko oznake proteina iz zaglavlja
    po_klasi = defaultdict(list)
    bez_klase = 0
    for zaglavlje, sekv in ucitaj_fasta(PODACI / "AMR_CDS.fa"):
        oznaka = zaglavlje.split("|")[0]
        if oznaka not in katalog or len(sekv) < 200:
            bez_klase += 1
            continue
        klasa, familija = katalog[oznaka]
        po_klasi[klasa].append((sekv, familija))
    print(f"Povezano sa katalogom: {sum(len(v) for v in po_klasi.values()):,} gena "
          f"({bez_klase:,} preskoceno: virulencija, stres ili prekratki)", flush=True)

    # Obicni geni kao protivprimeri: svaki je svoja "familija", pa podela ostaje postena
    obicni = obicni_geni(rng)
    if obicni:
        po_klasi[NIJE_REZISTENCIJA] = obicni
        print(f"Dodato {len(obicni):,} obicnih gena iz E. coli K-12 kao protivprimera")

    # Zadrzi samo klase sa dovoljno razlicitih familija
    klase = sorted(k for k, v in po_klasi.items() if len({f for _, f in v}) >= NAJMANJE_FAMILIJA)
    print(f"\nKlase antibiotika u modelu ({len(klase)}):")
    for k in klase:
        print(f"  {k:28s} {len(po_klasi[k]):5d} gena, {len({f for _, f in po_klasi[k]}):4d} familija")

    # Dve podele: po familijama (postena) i nasumicna (za poredjenje)
    trening_f, test_f, trening_n, test_n = [], [], [], []
    for i, k in enumerate(klase):
        stavke = po_klasi[k]
        if len(stavke) > MAKS_PO_KLASI:
            stavke = [stavke[j] for j in rng.choice(len(stavke), MAKS_PO_KLASI, replace=False)]
        familije = sorted({f for _, f in stavke})
        rng.shuffle(familije)
        u_testu = set(familije[:max(1, len(familije) // 5)])
        for sekv, fam in stavke:
            (test_f if fam in u_testu else trening_f).append((sekv, i))
        izmesano = rng.permutation(len(stavke))
        granica = len(stavke) // 5
        for j in izmesano[:granica]:
            test_n.append((stavke[j][0], i))
        for j in izmesano[granica:]:
            trening_n.append((stavke[j][0], i))

    def matrica(stavke, opis):
        f = osobine_dnk if opis == "DNK" else osobine_proteina
        X = np.array([f(s) for s, _ in stavke], dtype=np.float32)
        return X, np.array([y for _, y in stavke])

    rezultati = {}
    print("\nTacnost (udeo tacno prepoznatih klasa):")
    print(f"  {'opis gena':9s} {'podela':14s} {'trening':>8s} {'test':>7s} {'tacnost':>9s} {'F1':>7s}")
    for opis in ("DNK", "protein"):
        for podela, (tr, te) in {"po familijama": (trening_f, test_f), "nasumicno": (trening_n, test_n)}.items():
            Xtr, ytr = matrica(tr, opis)
            Xte, yte = matrica(te, opis)
            model = LogisticRegression(max_iter=3000, class_weight="balanced").fit(Xtr, ytr)
            pred = model.predict(Xte)
            t = accuracy_score(yte, pred)
            f1 = f1_score(yte, pred, average="macro", zero_division=0)
            rezultati[(opis, podela)] = (model, Xte, yte)
            print(f"  {opis:9s} {podela:14s} {len(tr):>8,} {len(te):>7,} {t * 100:>8.1f}% {f1:>7.2f}")
    najcesca = Counter(y for _, y in trening_f).most_common(1)[0][0]
    yte_f = np.array([y for _, y in test_f])
    print(f"  {'-':9s} {'uvek najcesca':14s} {'':>8s} {len(yte_f):>7,} "
          f"{accuracy_score(yte_f, np.full(len(yte_f), najcesca)) * 100:>8.1f}%")

    model, Xte, yte = rezultati[("protein", "po familijama")]
    print("\nMatrica zabune (protein, podela po familijama (redovi = stvarna klasa, kolone = predvidjena):")
    print("  " + " ".join(f"{k[:6]:>7s}" for k in klase))
    for k, red in zip(klase, confusion_matrix(yte, model.predict(Xte), labels=range(len(klase)))):
        print(f"  {' '.join(f'{v:7d}' for v in red)}   {k}")

    izlaz = OVDE / "model_rezistencija.joblib"
    joblib.dump({"model": model, "klase": klase, "k": K_PROTEIN, "opis": "protein"}, izlaz, compress=3)
    print(f"\nModel sacuvan: {izlaz}")
    print("(sacuvan je model nad proteinima, trenirani na podeli po familijama)")


if __name__ == "__main__":
    main()
